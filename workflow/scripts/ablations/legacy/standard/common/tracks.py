"""Track metadata and strand-aware track selection helpers."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from .models import TrackInfo


K562_ONTOLOGY_CURIE = "EFO:0002067"


def get_rnaseq_track_info(
    metadata_path: str | Path,
    ontology_curie: str = K562_ONTOLOGY_CURIE,
    assay_types: list[str] | None = None,
) -> list[TrackInfo]:
    """Get RNA-seq track indices and strand information for a cell type."""
    df = pd.read_parquet(metadata_path)
    rna_df = df[df["output_type"] == "rna_seq"].copy()
    mask = rna_df["ontology_curie"] == ontology_curie
    if assay_types is not None:
        mask &= rna_df["assay_title"].isin(assay_types)

    tracks = []
    for _, row in rna_df[mask].iterrows():
        strand = row.get("strand", ".")
        if pd.isna(strand):
            strand = "."
        assay_title = row.get("assay_title", "unknown")
        if pd.isna(assay_title):
            assay_title = "unknown"
        tracks.append(
            TrackInfo(
                index=int(row["track_index"]),
                strand=str(strand),
                assay_title=str(assay_title),
                ontology_curie=str(row["ontology_curie"]),
            )
        )
    return tracks


def filter_tracks_by_strand(tracks: list[TrackInfo], gene_strand: str) -> list[int]:
    """Return unstranded tracks plus tracks matching the gene strand."""
    indices = []
    for track in tracks:
        if track.strand == "." or track.strand == gene_strand:
            indices.append(track.index)
    return indices


def get_selected_track_info(
    metadata_path: str | Path | None,
    track_index: int,
    ontology_curie: str = K562_ONTOLOGY_CURIE,
) -> TrackInfo:
    if metadata_path is None:
        return TrackInfo(
            index=track_index,
            strand=".",
            assay_title="unknown",
            ontology_curie=ontology_curie,
        )

    matches = [
        track for track in get_rnaseq_track_info(metadata_path, ontology_curie)
        if track.index == track_index
    ]
    if not matches:
        raise ValueError(
            f"Track index {track_index} was not found among {ontology_curie} RNA-seq tracks"
        )
    return matches[0]


def get_custom_track_info(
    metadata_path: str | Path,
    ontology_curie: str,
    custom_track_indices: list[int],
) -> dict[int, TrackInfo]:
    """Load validated custom RNA-seq track metadata."""
    if not custom_track_indices:
        raise ValueError("--track-indices is required when --track-mode is 'custom'")

    all_tracks = {
        track.index: track for track in get_rnaseq_track_info(metadata_path, ontology_curie)
    }
    track_info: dict[int, TrackInfo] = {}
    for track_idx in sorted(set(custom_track_indices)):
        if track_idx not in all_tracks:
            raise ValueError(
                f"Track {track_idx} was not found among {ontology_curie} RNA-seq tracks"
            )
        info = all_tracks[track_idx]
        if info.strand not in ("+", "-", "."):
            raise ValueError(f"Track {track_idx} has unsupported strand value '{info.strand}'")
        track_info[track_idx] = info

    strands = {info.strand for info in track_info.values()}
    if not any(strand in strands for strand in (".", "+")):
        raise ValueError(
            "Custom track set has no unstranded or plus-strand tracks; "
            "plus-strand genes would have no tracks to score"
        )
    if not any(strand in strands for strand in (".", "-")):
        raise ValueError(
            "Custom track set has no unstranded or minus-strand tracks; "
            "minus-strand genes would have no tracks to score"
        )
    return track_info


def resolve_gene_track_indices(
    track_mode: str,
    gene_strand: str,
    multi_track_defs: dict[str, dict[str, list[int]]],
    single_track_index: int | None = None,
    custom_track_indices: list[int] | None = None,
    custom_track_info: dict[int, TrackInfo] | None = None,
) -> list[int]:
    """Return absolute track indices appropriate for a gene's strand."""
    if track_mode == "single":
        return [single_track_index]
    if track_mode == "custom":
        if custom_track_info is None:
            raise ValueError("Custom track mode requires validated custom track metadata")
        if gene_strand not in ("+", "-"):
            raise ValueError(
                f"Custom track mode requires gene strand '+' or '-', got '{gene_strand}'"
            )
        selected = [
            track_idx
            for track_idx in sorted(custom_track_indices)
            if custom_track_info[track_idx].strand in (".", gene_strand)
        ]
        if not selected:
            raise ValueError(
                f"No custom tracks match gene strand '{gene_strand}'. "
                "Provide unstranded tracks or tracks for both gene strands."
            )
        return selected
    if gene_strand not in ("+", "-"):
        raise ValueError(
            f"Multi-track mode '{track_mode}' requires gene strand '+' or '-', "
            f"got '{gene_strand}'"
        )
    return list(multi_track_defs[track_mode][gene_strand])
