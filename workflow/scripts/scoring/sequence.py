"""Indexed FASTA access and chromosome-edge padding.

Coordinates are 0-based and half-open. ``IndexedFasta`` reads a FASTA file
through its ``.fai`` index without pyfaidx (the Cerberus runtime does not
provide pyfaidx) and returns upper-case sequence. It is the reader used by
the Cerberus scorer; for the AlphaGenome scorers it replaces the upstream
``FastaExtractor`` (pyfaidx slice, upper-cased), which returns the same
string for every in-chromosome interval (``tests/scoring``).

``extract_padded`` implements the shared edge rule: the requested window
``[desired_start, desired_start + length)`` is clipped to the chromosome and
the missing bases are filled with ``N`` on the side where the window leaves
the chromosome. Exon masks and element positions are expressed relative to
``desired_start`` so that they stay aligned with the padded sequence.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class FastaRecord:
    length: int
    offset: int
    line_bases: int
    line_width: int


class IndexedFasta:
    """Minimal faidx-backed FASTA reader using 0-based half-open intervals."""

    def __init__(self, fasta_path: str | Path):
        self.fasta_path = Path(fasta_path)
        index_path = Path(str(self.fasta_path) + ".fai")
        if not index_path.exists():
            raise FileNotFoundError(f"Missing FASTA index: {index_path}")
        self.records: dict[str, FastaRecord] = {}
        with index_path.open() as handle:
            for line in handle:
                name, length, offset, line_bases, line_width = line.rstrip().split("\t")[:5]
                self.records[name] = FastaRecord(
                    length=int(length),
                    offset=int(offset),
                    line_bases=int(line_bases),
                    line_width=int(line_width),
                )
        self._handle = self.fasta_path.open("rb")

    def length(self, name: str) -> int:
        return self.records[name].length

    def chrom_sizes(self) -> dict[str, int]:
        return {name: record.length for name, record in self.records.items()}

    def fetch(self, name: str, start: int, end: int) -> str:
        if name not in self.records:
            raise KeyError(f"FASTA record not found: {name}")
        record = self.records[name]
        if start < 0 or end > record.length or start > end:
            raise ValueError(f"Invalid interval {name}:{start}-{end}")
        if start == end:
            return ""
        byte_start = (
            record.offset
            + (start // record.line_bases) * record.line_width
            + start % record.line_bases
        )
        byte_end = (
            record.offset
            + ((end - 1) // record.line_bases) * record.line_width
            + (end - 1) % record.line_bases
            + 1
        )
        self._handle.seek(byte_start)
        raw = self._handle.read(byte_end - byte_start)
        sequence = re.sub(rb"\s+", b"", raw).decode("ascii").upper()
        if len(sequence) != end - start:
            raise RuntimeError(
                f"Short FASTA extraction for {name}:{start}-{end}: {len(sequence)} bp"
            )
        return sequence

    def close(self) -> None:
        self._handle.close()

    def __enter__(self) -> "IndexedFasta":
        return self

    def __exit__(self, *_args: object) -> None:
        self.close()


@dataclass(frozen=True)
class PaddedSequence:
    """A model input window after chromosome clipping and N padding."""

    chromosome: str
    desired_start: int
    length: int
    actual_start: int
    actual_end: int
    sequence: str

    @property
    def pad_left(self) -> int:
        return self.actual_start - self.desired_start

    @property
    def pad_right(self) -> int:
        return self.length - self.pad_left - (self.actual_end - self.actual_start)

    @property
    def real_start(self) -> int:
        """First window position holding genomic (non-padding) sequence."""
        return self.pad_left

    @property
    def real_end(self) -> int:
        """End (exclusive) of the genomic part in window coordinates."""
        return self.pad_left + (self.actual_end - self.actual_start)


def clip_window(desired_start: int, length: int, chrom_size: int) -> tuple[int, int]:
    """Return ``(actual_start, actual_end)`` of a window clipped to the chromosome."""
    return max(0, desired_start), min(chrom_size, desired_start + length)


def extract_padded(
    fasta: IndexedFasta, chromosome: str, desired_start: int, length: int
) -> PaddedSequence:
    """Extract ``[desired_start, desired_start + length)`` with N padding at edges."""
    actual_start, actual_end = clip_window(desired_start, length, fasta.length(chromosome))
    if actual_end <= actual_start:
        raise ValueError(f"Window does not intersect {chromosome}")
    seq = fasta.fetch(chromosome, actual_start, actual_end)
    padded = "N" * (actual_start - desired_start) + seq
    padded += "N" * (length - len(padded))
    if len(padded) != length:
        raise ValueError("Unexpected padded sequence length")
    return PaddedSequence(
        chromosome=chromosome,
        desired_start=desired_start,
        length=length,
        actual_start=actual_start,
        actual_end=actual_end,
        sequence=padded,
    )
