"""Shared prediction-target definitions for AlphaGenome E-G scorers.

The mature scorers differ in how they perturb or differentiate the input, but
they can share the definition of the model output being reduced.  This module
keeps promoter geometry, 128-bp overlap weighting, and H3K27ac track validation
in one place while leaving the legacy RNA-exon target numerics unchanged.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Literal

import pandas as pd

from .models import Gene


TargetMode = Literal["rna-exons", "promoter-h3k27ac"]

RNA_EXONS = "rna-exons"
PROMOTER_H3K27AC = "promoter-h3k27ac"
TARGET_EPSILON = 1e-8
PROMOTER_H3K27AC_HEAD = "chip_histone"
PROMOTER_H3K27AC_RESOLUTION = 128


@dataclass(frozen=True)
class TargetTrackMetadata:
    """Metadata for one validated, head-local AlphaGenome output track."""

    head: str
    track_index: int
    organism: str
    ontology_curie: str
    biosample_name: str
    assay_title: str
    histone_mark: str
    strand: str
    data_source: str
    track_name: str
    nonzero_mean: float


@dataclass(frozen=True)
class PredictionTarget:
    """Run-level definition of the output reduced by a scorer."""

    mode: TargetMode
    head: str
    resolution: int
    epsilon: float = TARGET_EPSILON
    aggregation: str = "exon_sum"
    transform: str = "log"
    track: TargetTrackMetadata | None = None
    promoter_upstream_bp: int | None = None
    promoter_downstream_bp: int | None = None
    tss_source: str = "gencode_gene_feature"

    @property
    def track_indices(self) -> list[int] | None:
        if self.track is None:
            return None
        return [self.track.track_index]

    def run_metadata(self) -> dict[str, object]:
        track = asdict(self.track) if self.track is not None else None
        return {
            "target_mode": self.mode,
            "target_head": self.head,
            "target_resolution": self.resolution,
            "target_aggregation": self.aggregation,
            "target_transform": self.transform,
            "target_epsilon": self.epsilon,
            "target_track": track,
            "target_track_index": self.track.track_index if self.track is not None else None,
            "promoter_upstream_bp": self.promoter_upstream_bp,
            "promoter_downstream_bp": self.promoter_downstream_bp,
            "tss_source": self.tss_source,
        }


@dataclass(frozen=True)
class PromoterRegion:
    """Resolved 0-based, half-open gene-level promoter coordinates."""

    tss: int
    tss_source: str
    upstream_bp: int
    downstream_bp: int
    unclipped_start: int
    unclipped_end: int
    clipped_start: int
    clipped_end: int

    @property
    def clipped_bp(self) -> int:
        return self.clipped_end - self.clipped_start

    def output_metadata(self) -> dict[str, object]:
        return {
            "tss_coordinate": self.tss,
            "tss_source": self.tss_source,
            "promoter_upstream_bp": self.upstream_bp,
            "promoter_downstream_bp": self.downstream_bp,
            "promoter_unclipped_start": self.unclipped_start,
            "promoter_unclipped_end": self.unclipped_end,
            "promoter_start": self.clipped_start,
            "promoter_end": self.clipped_end,
            "promoter_clipped_bp": self.clipped_bp,
        }


def load_chrom_sizes(fasta_path: str | Path) -> dict[str, int]:
    """Read chromosome lengths from a faidx index without loading sequences."""
    index_path = Path(str(fasta_path) + ".fai")
    if not index_path.exists():
        raise FileNotFoundError(f"Missing FASTA index: {index_path}")
    sizes: dict[str, int] = {}
    with index_path.open() as handle:
        for line in handle:
            fields = line.rstrip().split("\t")
            if len(fields) >= 2:
                sizes[fields[0]] = int(fields[1])
    return sizes


def gene_tss(gene: Gene) -> int:
    """Return the documented 0-based gene-feature TSS coordinate."""
    if gene.strand == "+":
        return gene.start
    if gene.strand == "-":
        return gene.end - 1
    raise ValueError(f"Gene {gene.gene_id} has unsupported strand {gene.strand!r}")


def resolve_promoter_region(
    gene: Gene,
    *,
    chrom_size: int,
    upstream_bp: int,
    downstream_bp: int,
    tss_source: str = "gencode_gene_feature",
) -> PromoterRegion:
    """Resolve and chromosome-clip the promoter around a gene-feature TSS."""
    if upstream_bp <= 0 or downstream_bp <= 0:
        raise ValueError("Promoter upstream and downstream sides must both be positive")
    if chrom_size <= 0:
        raise ValueError(f"Chromosome size must be positive, got {chrom_size}")
    tss = gene_tss(gene)
    unclipped_start = tss - upstream_bp
    unclipped_end = tss + downstream_bp
    clipped_start = max(0, unclipped_start)
    clipped_end = min(chrom_size, unclipped_end)
    if clipped_start >= clipped_end:
        raise ValueError(
            f"Promoter for {gene.gene_id} is empty after clipping: "
            f"{unclipped_start}-{unclipped_end} against chromosome size {chrom_size}"
        )
    return PromoterRegion(
        tss=tss,
        tss_source=tss_source,
        upstream_bp=upstream_bp,
        downstream_bp=downstream_bp,
        unclipped_start=unclipped_start,
        unclipped_end=unclipped_end,
        clipped_start=clipped_start,
        clipped_end=clipped_end,
    )


def promoter_bin_weights(
    promoter: PromoterRegion,
    *,
    interval_start: int,
    actual_len: int,
    sequence_length: int,
    pad_left: int,
    resolution: int = PROMOTER_H3K27AC_RESOLUTION,
) -> list[float]:
    """Map a genomic promoter to exact fractional output-bin overlaps.

    The prediction grid is defined over the padded model input. A bin receives
    ``overlap_bp / resolution`` so partial edge bins do not contribute as full
    128-bp bins.
    """
    if resolution <= 0 or sequence_length % resolution:
        raise ValueError(
            f"Resolution {resolution} must evenly divide sequence length {sequence_length}"
        )
    if actual_len < 0 or pad_left < 0 or pad_left + actual_len > sequence_length:
        raise ValueError("Invalid actual sequence length or left padding")

    actual_end = interval_start + actual_len
    if (
        promoter.clipped_start < interval_start
        or promoter.clipped_end > actual_end
    ):
        raise ValueError(
            f"Promoter {promoter.clipped_start}-{promoter.clipped_end} is not fully "
            f"contained in extracted interval {interval_start}-{actual_end}"
        )

    local_start = promoter.clipped_start - interval_start + pad_left
    local_end = promoter.clipped_end - interval_start + pad_left
    n_bins = sequence_length // resolution
    weights = [0.0] * n_bins
    first_bin = local_start // resolution
    last_bin = (local_end - 1) // resolution
    for bin_index in range(first_bin, last_bin + 1):
        bin_start = bin_index * resolution
        bin_end = bin_start + resolution
        overlap = max(0, min(local_end, bin_end) - max(local_start, bin_start))
        weights[bin_index] = overlap / resolution
    return weights


def validate_promoter_h3k27ac_track(
    metadata_path: str | Path,
    *,
    track_index: int,
    ontology_curie: str,
) -> TargetTrackMetadata:
    """Validate a human, non-padding H3K27ac track within chip_histone."""
    metadata = pd.read_parquet(metadata_path)
    matches = metadata[
        metadata["output_type"].eq(PROMOTER_H3K27AC_HEAD)
        & metadata["track_index"].eq(track_index)
    ]
    if matches.empty:
        raise ValueError(
            f"Track {PROMOTER_H3K27AC_HEAD}:{track_index} was not found in {metadata_path}"
        )
    if len(matches) != 1:
        raise ValueError(
            f"Track {PROMOTER_H3K27AC_HEAD}:{track_index} resolved to {len(matches)} rows"
        )
    row = matches.iloc[0]

    errors: list[str] = []
    organism = str(row.get("organism", ""))
    if organism.lower() not in {"0", "human"}:
        errors.append(f"organism={organism!r}, expected human/0")
    actual_ontology = str(row.get("ontology_curie", ""))
    if actual_ontology != ontology_curie:
        errors.append(f"ontology_curie={actual_ontology!r}, expected {ontology_curie!r}")
    histone_mark = str(row.get("histone_mark", ""))
    if histone_mark.lower() != "h3k27ac":
        errors.append(f"histone_mark={histone_mark!r}, expected 'H3K27ac'")
    assay_title = str(row.get("assay_title", ""))
    if assay_title.lower() != "histone chip-seq":
        errors.append(f"assay_title={assay_title!r}, expected 'Histone ChIP-seq'")
    strand = str(row.get("strand", "."))
    if strand != ".":
        errors.append(f"strand={strand!r}, expected '.'")
    track_name = str(row.get("track_name", ""))
    nonzero_mean = row.get("nonzero_mean")
    if track_name.lower() == "padding" or pd.isna(nonzero_mean):
        errors.append("track is a padding/empty channel")
    if errors:
        raise ValueError(
            f"Invalid {PROMOTER_H3K27AC_HEAD}:{track_index}: " + "; ".join(errors)
        )

    return TargetTrackMetadata(
        head=PROMOTER_H3K27AC_HEAD,
        track_index=int(track_index),
        organism=organism,
        ontology_curie=actual_ontology,
        biosample_name=str(row.get("biosample_name", "")),
        assay_title=assay_title,
        histone_mark=histone_mark,
        strand=strand,
        data_source=str(row.get("data_source", "")),
        track_name=track_name,
        nonzero_mean=float(nonzero_mean),
    )


def build_prediction_target(
    *,
    target_mode: TargetMode,
    metadata_path: str | Path | None,
    ontology_curie: str,
    transform: str,
    target_track_index: int | None = None,
    promoter_upstream_bp: int | None = None,
    promoter_downstream_bp: int | None = None,
) -> PredictionTarget:
    """Build and validate one run-level target definition."""
    if target_mode == RNA_EXONS:
        if target_track_index is not None:
            raise ValueError("--target-track-index is incompatible with --target-mode rna-exons")
        if promoter_upstream_bp is not None or promoter_downstream_bp is not None:
            raise ValueError("Promoter-side arguments are incompatible with rna-exons")
        return PredictionTarget(
            mode=RNA_EXONS,
            head="rna_seq",
            resolution=1,
            aggregation="exon_sum",
            transform=transform,
        )

    if target_mode != PROMOTER_H3K27AC:
        raise ValueError(f"Unsupported target mode: {target_mode}")
    if metadata_path is None:
        raise ValueError("--metadata is required for promoter-h3k27ac")
    if target_track_index is None:
        raise ValueError("--target-track-index is required for promoter-h3k27ac")
    if promoter_upstream_bp is None or promoter_downstream_bp is None:
        raise ValueError(
            "--promoter-upstream-bp and --promoter-downstream-bp are required "
            "for promoter-h3k27ac"
        )
    track = validate_promoter_h3k27ac_track(
        metadata_path,
        track_index=target_track_index,
        ontology_curie=ontology_curie,
    )
    return PredictionTarget(
        mode=PROMOTER_H3K27AC,
        head=PROMOTER_H3K27AC_HEAD,
        resolution=PROMOTER_H3K27AC_RESOLUTION,
        aggregation="promoter_overlap_weighted_sum",
        transform=transform,
        track=track,
        promoter_upstream_bp=promoter_upstream_bp,
        promoter_downstream_bp=promoter_downstream_bp,
    )
