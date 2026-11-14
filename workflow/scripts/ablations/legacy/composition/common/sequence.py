"""Sequence padding and exon-mask alignment helpers."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from alphagenome_pytorch.variant_scoring.types import Interval


@dataclass(frozen=True)
class PaddedIntervalSequence:
    interval: Interval
    sequence: str
    actual_start: int
    actual_end: int
    desired_end: int
    pad_left: int
    pad_right: int

    @property
    def actual_len(self) -> int:
        return self.actual_end - self.actual_start


def pad_sequence(seq: str, target_len: int, pad_left: int = 0) -> str:
    """Pad chromosome-edge-clipped sequence asymmetrically with N bases."""
    if len(seq) + pad_left >= target_len:
        return "N" * pad_left + seq[: target_len - pad_left]
    pad_right = target_len - pad_left - len(seq)
    return "N" * pad_left + seq + "N" * pad_right


def extract_padded_sequence(
    fasta_extractor: Any,
    *,
    chromosome: str,
    desired_start: int,
    desired_end: int,
    context_window: int,
) -> PaddedIntervalSequence:
    """Extract a chromosome-clipped interval and pad to context_window."""
    actual_start = max(0, desired_start)
    interval = Interval(chromosome=chromosome, start=actual_start, end=desired_end)
    seq = fasta_extractor.extract(interval)
    pad_left = actual_start - desired_start
    max_real_len = max(0, context_window - pad_left)
    actual_len = min(len(seq), max_real_len)
    actual_end = actual_start + actual_len
    pad_right = max(0, context_window - pad_left - actual_len)
    return PaddedIntervalSequence(
        interval=Interval(chromosome=chromosome, start=actual_start, end=actual_end),
        sequence=pad_sequence(seq, context_window, pad_left=pad_left),
        actual_start=actual_start,
        actual_end=actual_end,
        desired_end=desired_end,
        pad_left=pad_left,
        pad_right=pad_right,
    )
