"""Eight-checkpoint Cerberus ensemble (Baskerville ``SeqNN``, PyTorch).

Copied from the frozen Task 14 scorer (``code/score_task14_cerberus.py``,
sha256 ``6263e8e9...``) without numerical changes. Each checkpoint is
restored with ``output_slice`` set to the selected RNA tracks, run in
bfloat16 mixed precision, forward orientation only (``ensemble_rc=False``,
``ensemble_shifts=[0]``). The geometry check requires 786,432 bp input,
24,576 bins of 32 bp and no cropping.

``predict_sums(sequence, weights, matrix)``
    ``(n_checkpoints, n_categories)`` exon sums of the inverse-transformed
    coverage (no gradients).
``gradient(sequence, weights, matrix)``
    Base-resolution ``|sum_b X_b * dS/dX_b|`` for
    ``S = mean_c ln(mean_m Q_{m,c} + 1e-8)``, accumulated over checkpoints by
    the chain rule (signed gradients summed before the absolute value), plus
    the per-checkpoint sums.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import torch

from .reductions import BIN, EPS, LENGTH, inverse_rna, onehot


class Ensemble:
    def __init__(self, config):
        from baskerville.seqnn import SeqNN

        if not torch.cuda.is_available():
            raise RuntimeError("CUDA is required")
        torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", os.environ.get("SLURM_CPUS_PER_TASK", "2"))))
        self.config = config
        self.models = []
        self.scales = torch.tensor(config["scales"], dtype=torch.float32, device="cuda")
        for checkpoint in config["checkpoints"]:
            params = json.loads(Path(config["params"]).read_text())["model"]
            params["verbose"] = False
            model = SeqNN(params, output_slice=config["track_indices"])
            model.restore(checkpoint, strict=True)
            model.model.eval()
            model.model.requires_grad_(False)
            model.mix_dtype = torch.bfloat16
            model.ensemble_rc = False
            model.ensemble_shifts = [0]
            if (
                model.seq_length,
                model.output_length(),
                model.output_stride(),
                model.output_crop_bp(),
            ) != (LENGTH, LENGTH // BIN, BIN, 0):
                raise ValueError("Unexpected Cerberus geometry")
            self.models.append(model)
            print(
                json.dumps(
                    {
                        "loaded_checkpoint": checkpoint,
                        "gpu_allocated_gb": torch.cuda.memory_allocated() / 1e9,
                    }
                ),
                flush=True,
            )

    def inputs(self, sequence, weights, matrix):
        x = torch.from_numpy(onehot(sequence)).unsqueeze(0).to("cuda")
        w = torch.as_tensor(weights, dtype=torch.float32, device="cuda")
        m = torch.as_tensor(matrix, dtype=torch.float32, device="cuda")
        return x, w, m

    def sums(self, model, x, weights, matrix, gradients=False):
        prediction = model(x, hi=0, keep_gradients=gradients).coverage[0]
        if prediction.shape != (len(self.scales), LENGTH // BIN):
            raise ValueError(f"Unexpected RNA shape {prediction.shape}")
        native = inverse_rna(prediction.float(), self.scales)
        sums = matrix @ (native @ weights)
        if not torch.isfinite(sums).all() or torch.any(sums < 0):
            raise FloatingPointError("Nonfinite or negative RNA sum")
        return sums

    def predict_sums(self, sequence, weights, matrix):
        x, w, m = self.inputs(sequence, weights, matrix)
        with torch.no_grad():
            values = torch.stack([self.sums(model, x, w, m) for model in self.models])
        return values.cpu().numpy()

    def gradient(self, sequence, weights, matrix, check=False):
        x, w, m = self.inputs(sequence, weights, matrix)
        with torch.no_grad():
            member_sums = torch.stack(
                [self.sums(model, x, w, m) for model in self.models]
            )
            average = member_sums.mean(dim=0)
            coefficients = 1 / (len(self.models) * len(average) * (average + EPS))
        accumulated = torch.zeros_like(x)
        checks = {}
        for index, model in enumerate(self.models):
            leaf = x.detach().requires_grad_(True)
            q = self.sums(model, leaf, w, m, gradients=True)
            if check and index == 0:
                reference = torch.log(q + EPS).mean()
                direct = torch.autograd.grad(reference, leaf, retain_graph=True)[0]
                surrogate = (q / (len(q) * (q.detach() + EPS))).sum()
                chained = torch.autograd.grad(surrogate, leaf, retain_graph=True)[0]
                checks["chain_rule_max_abs_error"] = float(
                    (direct - chained).abs().max().item()
                )
                torch.testing.assert_close(direct, chained, rtol=1e-5, atol=1e-7)
                del direct, chained
            gradient = torch.autograd.grad((q * coefficients).sum(), leaf)[0]
            if gradient.shape != (1, 4, LENGTH) or not torch.isfinite(gradient).all():
                raise FloatingPointError("Invalid base-resolution gradient")
            accumulated += gradient.detach()
            del q, gradient, leaf
        contribution = (accumulated * x).sum(dim=1).abs()[0]
        if not torch.isfinite(contribution).all() or contribution.sum() <= 0:
            raise FloatingPointError("Empty or nonfinite attribution")
        if check:
            checks["finite_difference"] = self.finite_difference(x, w, m)
        return contribution.cpu().numpy(), member_sums.cpu().numpy(), checks

    def finite_difference(self, x, weights, matrix):
        """Check an input directional derivative in float32 on one checkpoint."""
        model = self.models[0]
        previous = model.mix_dtype
        model.mix_dtype = torch.float32
        try:
            leaf = x.detach().requires_grad_(True)
            q = self.sums(model, leaf, weights, matrix, gradients=True)
            scalar = torch.log(q.double() + EPS).mean()
            gradient = torch.autograd.grad(scalar, leaf)[0]
            direction = torch.zeros_like(gradient)
            active = gradient.abs() * (x.sum(dim=1, keepdim=True) > 0)
            indices = active.flatten().topk(256).indices
            direction.flatten()[indices] = gradient.flatten()[indices].sign()
            expected = float((gradient * direction).double().sum().item())
            del leaf, q, scalar, gradient, active
            observations = []
            for epsilon in [0.01, 0.003]:
                with torch.no_grad():
                    plus = torch.log(
                        self.sums(
                            model, x + epsilon * direction, weights, matrix
                        ).double()
                        + EPS
                    ).mean()
                    minus = torch.log(
                        self.sums(
                            model, x - epsilon * direction, weights, matrix
                        ).double()
                        + EPS
                    ).mean()
                observed = float(((plus - minus) / (2 * epsilon)).item())
                observations.append(
                    {
                        "epsilon": epsilon,
                        "finite_difference": observed,
                        "relative_error": abs(observed - expected)
                        / max(abs(expected), 1e-8),
                    }
                )
            if expected <= 0 or min(v["relative_error"] for v in observations) > 0.2:
                raise FloatingPointError(
                    f"Directional derivative check failed: {expected}, {observations}"
                )
            return {
                "autograd": expected,
                "measurements": observations,
                "relative_tolerance": 0.2,
            }
        finally:
            model.mix_dtype = previous


