"""AlphaGenome checkpoint loading and explicit-sequence prediction.

Uses the PyTorch port ``alphagenome_pytorch`` (upstream revision and the
local patch are recorded in ``workflow/envs/``). Weights are loaded with the
default float32 dtype policy. Organism index 0 is human.

Public functions used by the scorers and by area-specific drivers:

``load_model(checkpoint, device, gradient_checkpointing=False)``
    ``AlphaGenome.from_pretrained`` in eval mode.
``onehot(sequence, device)``
    ``(L, 4)`` float32 one-hot in A, C, G, T order; N and other bases are
    all-zero rows (upstream ``sequence_to_onehot_tensor``).
``predict(model, sequences, device, head, resolution, track_indices)``
    Forward pass without gradients on a batch of equal-length sequences;
    returns ``(batch, positions, tracks)`` restricted to ``track_indices``
    on the device before transfer.
``is_cuda_recoverable(exc)``
    True for CUDA out-of-memory and int32 index-overflow errors.
"""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import torch

HUMAN = 0


def load_model(
    checkpoint: str | Path, device: str | torch.device, gradient_checkpointing: bool = False
):
    from alphagenome_pytorch import AlphaGenome

    kwargs = {"device": device}
    if gradient_checkpointing:
        kwargs["gradient_checkpointing"] = True
    model = AlphaGenome.from_pretrained(str(checkpoint), **kwargs)
    model.eval()
    return model


def onehot(sequence: str, device: str | torch.device) -> torch.Tensor:
    from alphagenome_pytorch.utils.sequence import sequence_to_onehot_tensor

    return sequence_to_onehot_tensor(sequence, dtype=torch.float32, device=device)


@torch.no_grad()
def predict(
    model,
    sequences: Sequence[str],
    device: str | torch.device,
    head: str = "rna_seq",
    resolution: int = 1,
    track_indices: Sequence[int] | None = None,
) -> torch.Tensor:
    batch = torch.stack([onehot(seq, device) for seq in sequences], dim=0)
    organism = torch.full((len(sequences),), HUMAN, dtype=torch.long, device=batch.device)
    outputs = model(batch, organism, resolutions=(resolution,), heads=(head,))
    preds = outputs[head][resolution]
    if track_indices is not None:
        preds = preds[:, :, list(track_indices)]
    return preds


def is_cuda_recoverable(exc: BaseException) -> bool:
    if isinstance(exc, torch.cuda.OutOfMemoryError):
        return True
    message = str(exc).lower()
    return "out of memory" in message or "integer out of range" in message
