"""GENCODE gene records, exon unions and exon masks.

Definitions (unchanged from the research scorers):

- Gene identifiers are Ensembl IDs with the ``.N`` version suffix removed
  (``ENSG00000123456.7`` and ``ENSG00000123456`` are the same gene).
- A gene's coordinates, strand and name come from its ``Feature == "gene"``
  row; ``midpoint = (start + end) // 2``.
- The exon union is built from every ``Feature == "exon"`` row with the same
  version-stripped gene ID (all transcripts). Intervals are sorted and merged
  when ``next_start <= current_end``, so overlapping and abutting exons are
  counted once.
- The AlphaGenome exon mask marks every window position whose genomic
  coordinate lies in the exon union. Window position ``i`` corresponds to
  genomic coordinate ``window_start + i``; positions in left or right N
  padding never overlap an exon.
- The Cerberus exon weights give each 32 bp output bin the fraction of its
  bases inside the exon union (constant coverage density within a bin).

``load_genes`` reads the annotation parquet directly instead of through
``alphagenome_pytorch.variant_scoring.annotations.GeneAnnotation``. The
equivalence of gene records, exon unions and masks with ``GeneAnnotation`` is
tested in ``tests/scoring/test_annotation_equivalence.py``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd


def strip_version(gene_id: str) -> str:
    """Remove an Ensembl ``.N`` version suffix."""
    return str(gene_id).split(".", 1)[0]


@dataclass(frozen=True)
class Gene:
    gene_id: str
    gene_name: str | None
    chromosome: str
    start: int
    end: int
    strand: str
    exons: tuple[tuple[int, int], ...]

    @property
    def midpoint(self) -> int:
        return (self.start + self.end) // 2


@dataclass(frozen=True)
class Element:
    element_id: str
    chromosome: str
    start: int
    end: int

    @property
    def center(self) -> int:
        return (self.start + self.end) // 2


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    """Sort and merge overlapping or abutting half-open intervals."""
    ordered = sorted((int(s), int(e)) for s, e in intervals)
    if not ordered:
        return []
    merged = [ordered[0]]
    for start, end in ordered[1:]:
        if start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def load_genes(
    annotation_path: str | Path, gene_ids: Iterable[str] | None = None
) -> dict[str, Gene]:
    """Return ``{version-stripped gene ID: Gene}`` from a GENCODE parquet.

    When ``gene_ids`` is given only those genes are returned. Duplicate
    version-stripped gene rows raise an error (GENCODE v46 has none; the
    research code resolved them differently in different scripts).
    """
    columns = ["Chromosome", "Feature", "Start", "End", "Strand", "gene_id", "gene_name"]
    df = pd.read_parquet(annotation_path, columns=columns)
    df = df[df["Feature"].isin(["gene", "exon"])]
    base = df["gene_id"].astype(str).str.split(".", n=1).str[0]
    if gene_ids is not None:
        wanted = {strip_version(g) for g in gene_ids}
        keep = base.isin(wanted)
        df, base = df[keep], base[keep]
    genes_df = df[df["Feature"] == "gene"].assign(base=base)
    duplicated = genes_df["base"].duplicated(keep=False)
    if duplicated.any():
        raise ValueError(
            "Duplicate version-stripped gene rows: "
            + ", ".join(sorted(set(genes_df.loc[duplicated, "base"])))
        )
    exon_df = df[df["Feature"] == "exon"].assign(base=base)
    exon_map: dict[str, list[tuple[int, int]]] = {}
    for gid, s, e in zip(exon_df["base"], exon_df["Start"], exon_df["End"]):
        exon_map.setdefault(gid, []).append((int(s), int(e)))
    genes: dict[str, Gene] = {}
    for row in genes_df.itertuples(index=False):
        name = row.gene_name if isinstance(row.gene_name, str) else None
        genes[row.base] = Gene(
            gene_id=row.base,
            gene_name=name,
            chromosome=str(row.Chromosome),
            start=int(row.Start),
            end=int(row.End),
            strand=str(row.Strand),
            exons=tuple(merge_intervals(exon_map.get(row.base, []))),
        )
    return genes


def exon_mask(exons: Iterable[tuple[int, int]], window_start: int, length: int) -> np.ndarray:
    """Boolean base-resolution mask of the exon union in window coordinates."""
    mask = np.zeros(length, dtype=bool)
    for start, end in exons:
        left = max(start - window_start, 0)
        right = min(end - window_start, length)
        if right > left:
            mask[left:right] = True
    return mask


def exon_bin_weights(
    exons: Iterable[tuple[int, int]], window_start: int, length: int, bin_width: int
) -> np.ndarray:
    """Fraction of each output bin covered by the exon union (Cerberus)."""
    exons = list(exons)
    if any(end <= start for start, end in exons):
        raise ValueError("Empty or inverted exon")
    weights = np.zeros(length // bin_width, dtype=np.float32)
    for left, right in merge_intervals(exons):
        left, right = max(left, window_start), min(right, window_start + length)
        if right <= left:
            continue
        first = (left - window_start) // bin_width
        last = (right - 1 - window_start) // bin_width
        bins = np.arange(first, last + 1)
        overlap = np.minimum(right, window_start + (bins + 1) * bin_width) - np.maximum(
            left, window_start + bins * bin_width
        )
        weights[bins] += overlap / bin_width
    if np.any(weights > 1 + 1e-6):
        raise ValueError("Exon union counted a base twice")
    return weights
