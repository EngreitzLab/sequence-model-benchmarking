"""Gene annotation and exon-mask helpers for AlphaGenome scoring."""

from __future__ import annotations

from typing import Any

import torch

from .models import Gene


def load_gene_from_annotation(annotation: Any, gene_id: str) -> Gene | None:
    """Load a shared Gene object from a GeneAnnotation-like object."""
    gene_info = annotation.get_gene_info(gene_id)
    if gene_info is None:
        return None

    gene_id_base = gene_id.split(".")[0]
    exon_coords = annotation._get_exons_for_gene(gene_id_base)
    return Gene(
        gene_id=gene_id_base,
        gene_name=gene_info.get("gene_name"),
        chromosome=gene_info["chromosome"],
        start=gene_info["start"],
        end=gene_info["end"],
        strand=gene_info["strand"],
        exon_coords=exon_coords,
    )


def align_exon_mask_for_padding(
    exon_mask_unpadded: torch.Tensor,
    *,
    actual_len: int,
    seq_length: int,
    pad_left: int,
    device=None,
) -> torch.Tensor:
    """Shift an exon mask right by pad_left for chromosome-edge N-padding."""
    if pad_left == 0 and actual_len == seq_length:
        return exon_mask_unpadded

    kwargs = {"dtype": torch.bool}
    if device is not None:
        kwargs["device"] = device
    exon_mask = torch.zeros(seq_length, **kwargs)
    copy_len = min(actual_len, seq_length - pad_left)
    exon_mask[pad_left:pad_left + copy_len] = exon_mask_unpadded[:copy_len]
    return exon_mask
