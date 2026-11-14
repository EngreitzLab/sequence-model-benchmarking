"""Retain native Cerberus profiles using Task 12's atomic checkpoint runner."""

import argparse
import json
import os
from pathlib import Path
import sys

import numpy as np

import score_profiles as profiles
from native_sequence import digest_file


def backend(config, checkpoint):
    import torch
    from baskerville.seqnn import SeqNN

    if not torch.cuda.is_available():
        raise RuntimeError("Cerberus requires an NVIDIA GPU")
    torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "2")))
    params = json.loads(Path(config["cerberus_params"]).read_text())["model"]
    params["verbose"] = False
    model = SeqNN(params, output_slice=config["tracks"]["human"])
    model.restore(checkpoint, strict=True)
    model.model.eval()
    model.mix_dtype = torch.bfloat16
    model.ensemble_rc = False
    model.ensemble_shifts = [0]
    geometry = (
        model.seq_length,
        model.output_length(),
        model.output_stride(),
        model.output_crop_bp(),
    )
    expected = (
        config["input_length"],
        config["output_bins"],
        config["bin_width"],
        config["output_crop_bp"],
    )
    if geometry != expected:
        raise ValueError(f"Cerberus geometry changed: {geometry} != {expected}")
    print(
        json.dumps(
            {
                "torch": torch.__version__,
                "cuda": torch.version.cuda,
                "checkpoint": checkpoint,
                "geometry": geometry,
                "inference_dtype": "bfloat16",
                "saved_dtype": "float32",
            }
        ),
        flush=True,
    )

    def predict(sequence):
        with torch.inference_mode():
            x = torch.from_numpy(profiles.onehot(sequence)).transpose(1, 2).to("cuda")
            coverage = model(x, hi=0).coverage
            return {
                "human": coverage[0]
                .transpose(0, 1)
                .float()
                .cpu()
                .numpy()
                .astype(np.float32, copy=False)
            }

    return predict

