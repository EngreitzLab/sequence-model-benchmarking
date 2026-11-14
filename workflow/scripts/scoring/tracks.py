"""AlphaGenome RNA-seq track selection.

Track indices are zero-based within the human ``rna_seq`` output head and are
validated against ``track_metadata_human.parquet``. Strand rule: unstranded
tracks (``strand == "."``) are used for every gene; stranded tracks are used
only when their strand equals the target-gene strand. Metadata row order is
preserved because it fixes the order of the per-track mean in the
RNA-gradient scalar.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class TrackInfo:
    index: int
    strand: str
    assay_title: str
    ontology_curie: str
    biosample_name: str = ""


def rna_tracks(metadata_path: str | Path, ontology_curie: str) -> list[TrackInfo]:
    """All RNA-seq tracks for one ontology term, in metadata row order."""
    df = pd.read_parquet(metadata_path)
    df = df[(df["output_type"] == "rna_seq") & (df["ontology_curie"] == ontology_curie)]
    tracks = []
    for row in df.itertuples(index=False):
        strand = row.strand if isinstance(row.strand, str) else "."
        tracks.append(
            TrackInfo(
                index=int(row.track_index),
                strand=strand,
                assay_title=str(row.assay_title),
                ontology_curie=str(row.ontology_curie),
                biosample_name=str(row.biosample_name),
            )
        )
    return tracks


def strand_matched(tracks: list[TrackInfo], gene_strand: str) -> list[int]:
    """Unstranded tracks plus tracks on the gene strand, in input order."""
    return [t.index for t in tracks if t.strand == "." or t.strand == gene_strand]


def select_tracks(
    metadata_path: str | Path, ontology_curie: str, indices: list[int]
) -> dict[int, TrackInfo]:
    """Validate requested track indices for one ontology term.

    Every index must be an RNA-seq track of ``ontology_curie``, and the set
    must provide at least one track for genes on each strand.
    """
    available = {t.index: t for t in rna_tracks(metadata_path, ontology_curie)}
    missing = sorted(set(indices) - set(available))
    if missing:
        raise ValueError(f"Tracks {missing} are not {ontology_curie} RNA-seq tracks")
    info = {i: available[i] for i in sorted(set(indices))}
    strands = {t.strand for t in info.values()}
    for gene_strand in ("+", "-"):
        if not strands & {".", gene_strand}:
            raise ValueError(f"No selected track serves {gene_strand}-strand genes")
    return info


def permutation_gene_tracks(info: dict[int, TrackInfo], gene_strand: str) -> list[int]:
    """Tracks used for one gene in permutation scoring (sorted by index).

    With a single selected track this is that track for every gene (the
    research ``--track-mode single``); with several it applies the strand rule
    (the research ``--track-mode custom``).
    """
    if len(info) == 1:
        return list(info)
    if gene_strand not in ("+", "-"):
        raise ValueError(f"Gene strand must be '+' or '-', got {gene_strand!r}")
    return [i for i in sorted(info) if info[i].strand in (".", gene_strand)]
