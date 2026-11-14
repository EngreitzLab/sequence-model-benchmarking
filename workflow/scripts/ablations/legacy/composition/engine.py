"""Shared implementation for enhancer-gene permutation scorers.

This module keeps the current chromosome-edge behavior unchanged: intervals are
clipped at chromosome boundaries and short extracts are padded with ``N`` bases
to the requested model input length.

Multi-track scoring modes (``--track-mode``) average log-fold-change across
strand-appropriate RNA-seq tracks for added prediction stability.
"""

from __future__ import annotations

import argparse
import csv
import gc
import hashlib
import json
import math
import os
import random
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, IO, Literal

import pandas as pd
import torch
from tqdm import tqdm

from alphagenome_pytorch import AlphaGenome
from alphagenome_pytorch.variant_scoring.annotations import GeneAnnotation
from alphagenome_pytorch.variant_scoring.sequence import FastaExtractor
from alphagenome_pytorch.variant_scoring.types import Interval
from alphagenome_pytorch.utils.sequence import sequence_to_onehot_tensor

from .common.checkpoints import (
    build_run_metadata,
    checkpoint_mismatches_from_dataframe,
    checkpoint_mismatches_from_sidecar,
    write_run_metadata,
)
from .common.annotation import (
    align_exon_mask_for_padding,
    load_gene_from_annotation as _common_load_gene_from_annotation,
)
from .common.constants import CONTEXT_TIERS, GENE_MARGIN_BP
from .common.models import Element, Gene, TrackInfo
from .common.pairs import (
    load_element_gene_pairs as _common_load_element_gene_pairs,
    merge_input_metadata,
)
from .common.prediction_targets import (
    PROMOTER_H3K27AC,
    RNA_EXONS,
    PredictionTarget,
    PromoterRegion,
    build_prediction_target,
    load_chrom_sizes,
    promoter_bin_weights,
    resolve_promoter_region,
)
from .common.neighborhood_geometry import expand_context
from .common.sequence import pad_sequence as _common_pad_sequence
from .common.tracks import (
    get_custom_track_info as _common_get_custom_track_info,
    get_selected_track_info as _common_get_selected_track_info,
    resolve_gene_track_indices as _resolve_gene_track_indices,
)


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

K562_ONTOLOGY_CURIE = "EFO:0002067"

DEFAULT_PERMUTE_WIDTH = 2000
EPS = 1e-8
COMPACT_PERTURBATION_ENGINE_VERSION = "compact_internal_distributed_v1"
COMPOSITION_SPEC_SCHEMA = "internal_composition_v1"
LEGACY_SEED_POLICY = "legacy-sequential"
STABLE_SEED_POLICY = "stable-pair-v1"
AUTO_SHUFFLE_ENGINE = "auto"
INREPO_SHUFFLE_ENGINE = "inrepo-altschul"
FOCAL_SEED_NAMESPACE = "task9-focal-v1"
REFERENCE_SEED_NAMESPACE = "task9-reference-v1"

CenterStrategy = Literal["midpoint", "element"]
ShuffleMode = Literal["dinucleotide", "random"]
TrackMode = Literal["single", "polyA-2track", "all-rna-3track", "custom"]
SeedPolicy = Literal["legacy-sequential", "stable-pair-v1"]
ShuffleEngine = Literal["auto", "inrepo-altschul"]

# ---------------------------------------------------------------------------
# Multi-track definitions
# ---------------------------------------------------------------------------

# {mode: {gene_strand: [track_indices]}}
MULTI_TRACK_DEFS: dict[str, dict[str, list[int]]] = {
    "polyA-2track": {
        "+": [571, 119],
        "-": [571, 390],
    },
    "all-rna-3track": {
        "+": [571, 119, 120],
        "-": [571, 390, 391],
    },
}

# Expected metadata for hardcoded track indices — validated at startup.
_EXPECTED_TRACKS: dict[int, tuple[str, str]] = {
    571: ("polyA plus RNA-seq", "."),
    119: ("polyA plus RNA-seq", "+"),
    390: ("polyA plus RNA-seq", "-"),
    120: ("total RNA-seq", "+"),
    391: ("total RNA-seq", "-"),
}


def _track_config_string(
    track_mode: TrackMode,
    single_track_index: int | None,
    custom_track_indices: list[int] | None = None,
) -> str:
    """Return a stable string encoding for checkpoint validation.

    Examples::

        single:571
        polyA-2track:+571,119|-571,390
        all-rna-3track:+571,119,120|-571,390,391
        custom:119,120,390,391,571
    """
    if track_mode == "single":
        return f"single:{single_track_index}"
    if track_mode == "custom":
        indices = ",".join(str(i) for i in sorted(set(custom_track_indices)))
        return f"custom:{indices}"
    parts = []
    for strand in ("+", "-"):
        indices = ",".join(str(i) for i in MULTI_TRACK_DEFS[track_mode][strand])
        parts.append(f"{strand}{indices}")
    return f"{track_mode}:{parts[0]}|{parts[1]}"


def get_all_track_indices(
    track_mode: TrackMode,
    single_track_index: int | None = None,
    custom_track_indices: list[int] | None = None,
) -> list[int]:
    """Return the sorted union of all track indices needed for forward passes."""
    if track_mode == "single":
        return [single_track_index]
    if track_mode == "custom":
        return sorted(set(custom_track_indices))
    all_indices: set[int] = set()
    for strand_tracks in MULTI_TRACK_DEFS[track_mode].values():
        all_indices.update(strand_tracks)
    return sorted(all_indices)


def resolve_gene_track_indices(
    track_mode: TrackMode,
    gene_strand: str,
    single_track_index: int | None = None,
    custom_track_indices: list[int] | None = None,
    custom_track_info: dict[int, "TrackInfo"] | None = None,
) -> list[int]:
    """Return absolute track indices appropriate for a gene's strand."""
    return _resolve_gene_track_indices(
        track_mode,
        gene_strand,
        MULTI_TRACK_DEFS,
        single_track_index,
        custom_track_indices,
        custom_track_info,
    )


def validate_multi_track_config(
    metadata_path: str | Path,
    track_mode: TrackMode,
    ontology_curie: str = K562_ONTOLOGY_CURIE,
    custom_track_indices: list[int] | None = None,
) -> None:
    """Validate track indices against the metadata parquet.

    For legacy K562 modes (polyA-2track, all-rna-3track), validates against
    hardcoded expected assay/strand. For custom mode, validates that each track
    index exists as an RNA-seq track for the requested ontology CURIE and
    prints the resolved assay/strand for user confirmation.

    Raises ``ValueError`` if any track index is missing from the metadata.
    """
    if track_mode == "single":
        return

    if track_mode == "custom":
        track_info = get_custom_track_info(metadata_path, ontology_curie, custom_track_indices)
        for track_idx in sorted(track_info):
            info = track_info[track_idx]
            print(
                f"  Track {track_idx}: assay={info.assay_title}, "
                f"strand={info.strand}, ontology={info.ontology_curie}"
            )
        print(
            f"  Validated {len(track_info)} tracks for custom mode "
            f"against {ontology_curie} metadata"
        )
        return

    # Legacy K562 hardcoded modes
    df = pd.read_parquet(metadata_path)
    rna_df = df[df["output_type"] == "rna_seq"]
    rna_df = rna_df[rna_df["ontology_curie"] == ontology_curie]
    all_indices = get_all_track_indices(track_mode)
    for track_idx in all_indices:
        expected_assay, expected_strand = _EXPECTED_TRACKS[track_idx]
        matches = rna_df[rna_df["track_index"] == track_idx]
        if matches.empty:
            raise ValueError(
                f"Track {track_idx} not found among {ontology_curie} RNA-seq tracks in metadata"
            )
        row = matches.iloc[0]
        actual_assay = str(row.get("assay_title", ""))
        actual_strand = str(row.get("strand", "."))
        if pd.isna(actual_strand):
            actual_strand = "."
        if actual_assay != expected_assay:
            raise ValueError(
                f"Track {track_idx}: expected assay '{expected_assay}', got '{actual_assay}'"
            )
        if actual_strand != expected_strand:
            raise ValueError(
                f"Track {track_idx}: expected strand '{expected_strand}', got '{actual_strand}'"
            )

    print(f"  Validated {len(all_indices)} tracks for {track_mode} mode against metadata")


# ---------------------------------------------------------------------------
# Diagnostics
# ---------------------------------------------------------------------------

def _report_memory(label: str) -> None:
    """Print current system and GPU memory usage for diagnostics."""
    rss_gb = 0.0
    try:
        with open("/proc/self/status") as f:
            for line in f:
                if line.startswith("VmRSS:"):
                    rss_gb = int(line.split()[1]) / 1e6  # kB -> GB
                    break
    except OSError:
        pass
    gpu_str = ""
    if torch.cuda.is_available():
        alloc = torch.cuda.memory_allocated() / 1e9
        reserved = torch.cuda.memory_reserved() / 1e9
        gpu_str = f", GPU alloc={alloc:.1f}GB reserved={reserved:.1f}GB"
    print(f"[mem] {label}: RSS={rss_gb:.1f}GB{gpu_str}", flush=True)


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

@dataclass
class VariantScore:
    element: Element
    gene: Gene
    mean_lfc: float
    std_lfc: float
    n_permutations: int
    context_window: int
    is_within_context: bool
    track_indices: list[int] = field(default_factory=list)
    track_mean_lfcs: list[float] = field(default_factory=list)
    perm_mean_lfcs: list[float] = field(default_factory=list)
    failure_reason: str = "scored"
    perturbation_condition: str | None = None
    n_intervals_perturbed: int | None = None
    bp_perturbed: int | None = None
    internal_bp_available: int | None = None
    internal_bp_perturbed: int | None = None
    n_ctcf_internal: int | None = None
    n_ctcf_external: int | None = None
    n_ctcf_perturbed: int | None = None
    ctcf_bp_internal: int | None = None
    ctcf_bp_external: int | None = None
    ctcf_bp_perturbed: int | None = None
    ctcf_score_sum: float | None = None
    ctcf_score_max: float | None = None
    ctcf_strand_plus: int | None = None
    ctcf_strand_minus: int | None = None
    protected_element_start: int | None = None
    protected_element_end: int | None = None
    protected_gene_start: int | None = None
    protected_gene_end: int | None = None
    ref_log2_sum: float | None = None
    mean_alt_log2_sum: float | None = None
    source_chr: str | None = None
    source_start: int | None = None
    source_end: int | None = None
    perturbation_layout: str | None = None
    perturbation_fraction: float | None = None
    perturbation_block_size: int | None = None
    selected_bp_target: int | None = None
    shuffle_kind: str | None = None
    compact_spec_schema: str | None = None
    selection_seed: int | None = None
    reference_target_sum: float | None = None
    promoter_region: PromoterRegion | None = None
    seed_policy: str | None = None
    shuffle_engine: str | None = None
    pair_id: str | None = None
    feature_class: str | None = None
    spatial_range: str | None = None
    mask_condition: str | None = None
    identity_perturbation: bool | None = None
    mask_bp: int | None = None
    actual_mask_bp: int | None = None
    translated_mask_bp: int | None = None
    translated_offset: int | None = None
    translation_seed: int | None = None
    control_replicate: int | None = None
    background_replicate: int | None = None
    reference_shuffle_seed: int | None = None
    seed_policy_version: str | None = None
    manifest_schema: str | None = None
    feature_control_intersection_bp: int | None = None
    feature_control_jaccard: float | None = None
    focal_permutation_seeds: list[int] = field(default_factory=list)
    ref_sequence_sha256: str | None = None
    focal_sequence_sha256s: list[str] = field(default_factory=list)
    reference_changed_bp: int | None = None
    focal_changed_bp: list[int] = field(default_factory=list)


@dataclass(frozen=True)
class IntervalSpec:
    chromosome: str
    interval_start: int
    context_window: int
    element_id: str
    pad_left: int = 0
    perturbation_signature: tuple[tuple[int, int], ...] = ()
    compact_perturbation_signature: tuple[object, ...] = ()
    stable_pair_id: str = ""


@dataclass(frozen=True)
class RawPairPerturbation:
    """Chromosome-coordinate perturbation rows loaded from a manifest."""

    chromosome: str
    intervals_chrom: tuple[tuple[int, int], ...]
    n_intervals_raw: int
    pair_status: str = "ok"
    internal_bp_available: int | None = None
    internal_bp_perturbed: int | None = None
    n_ctcf_internal: int | None = None
    n_ctcf_external: int | None = None
    n_ctcf_perturbed: int | None = None
    ctcf_bp_internal: int | None = None
    ctcf_bp_external: int | None = None
    ctcf_score_sum: float | None = None
    ctcf_score_max: float | None = None
    ctcf_strand_plus: int | None = None
    ctcf_strand_minus: int | None = None
    protected_element_start: int | None = None
    protected_element_end: int | None = None
    protected_gene_start: int | None = None
    protected_gene_end: int | None = None
    pair_id: str | None = None
    feature_class: str | None = None
    spatial_range: str | None = None
    mask_condition: str | None = None
    identity_perturbation: bool = False
    mask_bp: int | None = None
    actual_mask_bp: int | None = None
    translated_mask_bp: int | None = None
    translated_offset: int | None = None
    translation_seed: int | None = None
    control_replicate: int | None = None
    background_replicate: int | None = None
    reference_shuffle_seed: int | None = None
    seed_policy_version: str | None = None
    manifest_schema: str | None = None
    feature_control_intersection_bp: int | None = None
    feature_control_jaccard: float | None = None


@dataclass(frozen=True)
class RawCompactPerturbation:
    """Chromosome-coordinate compact perturbation recipe for one pair."""

    chromosome: str
    source_chrom: str | None
    source_start: int | None
    source_end: int | None
    layout: str | None
    fraction: float | None
    block_size: int | None
    selected_bp_target: int
    shuffle_kind: str | None
    compact_spec_schema: str | None
    selection_seed: int | None
    n_intervals_raw: int
    pair_status: str = "ok"
    internal_bp_available: int | None = None
    internal_bp_perturbed: int | None = None
    protected_element_start: int | None = None
    protected_element_end: int | None = None
    protected_gene_start: int | None = None
    protected_gene_end: int | None = None


@dataclass(frozen=True)
class PairPerturbation:
    """Per-pair perturbation context for one condition."""

    chromosome: str
    intervals_local: tuple[tuple[int, int], ...]
    n_intervals_raw: int
    bp_perturbed: int
    internal_bp_available: int | None = None
    internal_bp_perturbed: int | None = None
    n_ctcf_internal: int | None = None
    n_ctcf_external: int | None = None
    n_ctcf_perturbed: int | None = None
    ctcf_bp_internal: int | None = None
    ctcf_bp_external: int | None = None
    ctcf_bp_perturbed: int | None = None
    ctcf_score_sum: float | None = None
    ctcf_score_max: float | None = None
    ctcf_strand_plus: int | None = None
    ctcf_strand_minus: int | None = None
    protected_element_start: int | None = None
    protected_element_end: int | None = None
    protected_gene_start: int | None = None
    protected_gene_end: int | None = None
    failure_reason: str | None = None
    source_chr: str | None = None
    source_start: int | None = None
    source_end: int | None = None
    source_local: tuple[int, int] | None = None
    perturbation_layout: str | None = None
    perturbation_fraction: float | None = None
    perturbation_block_size: int | None = None
    selected_bp_target: int | None = None
    shuffle_kind: str | None = None
    compact_spec_schema: str | None = None
    selection_seed: int | None = None
    pair_id: str | None = None
    feature_class: str | None = None
    spatial_range: str | None = None
    mask_condition: str | None = None
    identity_perturbation: bool = False
    mask_bp: int | None = None
    actual_mask_bp: int | None = None
    translated_mask_bp: int | None = None
    translated_offset: int | None = None
    translation_seed: int | None = None
    control_replicate: int | None = None
    background_replicate: int | None = None
    reference_shuffle_seed: int | None = None
    seed_policy_version: str | None = None
    manifest_schema: str | None = None
    feature_control_intersection_bp: int | None = None
    feature_control_jaccard: float | None = None


@dataclass
class _GeneMask:
    """Per-gene state used during permutation scoring."""
    pair_idx: int
    mask_f: torch.Tensor | None
    ref_sums: list[float]        # ref exon sum per gene track
    gene_positions: list[int]    # indices into union_indices
    gene_track_indices: list[int]  # absolute track indices
    ref_log2_sum: float | None = None
    reference_target_sum: float | None = None
    promoter_region: PromoterRegion | None = None


# ---------------------------------------------------------------------------
# Track metadata helpers
# ---------------------------------------------------------------------------

def get_selected_track_info(
    metadata_path: str | Path | None,
    track_index: int,
    ontology_curie: str = K562_ONTOLOGY_CURIE,
) -> TrackInfo:
    return _common_get_selected_track_info(metadata_path, track_index, ontology_curie)


def get_custom_track_info(
    metadata_path: str | Path,
    ontology_curie: str,
    custom_track_indices: list[int],
) -> dict[int, TrackInfo]:
    """Load validated metadata for custom strand-aware track routing.

    Custom mode accepts a user-provided list of RNA-seq track indices for one
    cell type. At scoring time, unstranded tracks are used for every gene and
    stranded tracks are used only when they match the target-gene strand.
    """
    return _common_get_custom_track_info(metadata_path, ontology_curie, custom_track_indices)


# ---------------------------------------------------------------------------
# Load / parse helpers
# ---------------------------------------------------------------------------

def load_gene_from_annotation(annotation: GeneAnnotation, gene_id: str) -> Gene | None:
    return _common_load_gene_from_annotation(annotation, gene_id)


def load_element_gene_pairs(
    pairs_file: str | Path,
    annotation: GeneAnnotation,
) -> list[tuple[Element, Gene]]:
    return _common_load_element_gene_pairs(pairs_file, annotation)


# ---------------------------------------------------------------------------
# Context window helpers
# ---------------------------------------------------------------------------

def choose_context_window(
    window_center: int,
    element_center: int,
    exon_coords: list[tuple[int, int]],
    fixed_context: int | None = None,
) -> int | None:
    """Return the context tier that fits the element and exons, or None.

    When *fixed_context* is provided, the chosen tier is pinned to that value.
    Pairs whose required half-window exceeds ``fixed_context // 2`` return
    ``None`` and are marked out-of-context by callers. The default adaptive
    behavior (smallest tier that fits) is preserved when ``fixed_context`` is
    ``None``.
    """
    if not exon_coords:
        return None

    max_dist = abs(window_center - element_center)
    for start, end in exon_coords:
        max_dist = max(max_dist, abs(window_center - start), abs(window_center - end))

    required_half = max_dist + GENE_MARGIN_BP

    if fixed_context is not None:
        return fixed_context if fixed_context // 2 >= required_half else None

    for tier in CONTEXT_TIERS:
        if tier // 2 >= required_half:
            return tier
    return None


def choose_window_center(
    element: Element,
    gene: Gene,
    center_strategy: CenterStrategy,
) -> int:
    if center_strategy == "midpoint":
        return (element.center + gene.midpoint) // 2
    if center_strategy == "element":
        return element.center
    raise ValueError(f"Unknown center strategy: {center_strategy}")


# ---------------------------------------------------------------------------
# Shuffle helpers
# ---------------------------------------------------------------------------

def _dinucleotide_shuffle_altschul(seq: str, rng: random.Random) -> str:
    if len(seq) <= 2:
        return seq

    seq = seq.upper()
    edges: dict[str, list[str]] = {}
    for i in range(len(seq) - 1):
        source, target = seq[i], seq[i + 1]
        edges.setdefault(source, []).append(target)

    for source in edges:
        rng.shuffle(edges[source])

    edge_idx: dict[str, int] = {source: 0 for source in edges}
    stack = [seq[0]]
    path: list[str] = []

    while stack:
        source = stack[-1]
        if source in edges and edge_idx[source] < len(edges[source]):
            target = edges[source][edge_idx[source]]
            edge_idx[source] += 1
            stack.append(target)
        else:
            path.append(stack.pop())

    path.reverse()
    if len(path) != len(seq):
        result = list(seq)
        rng.shuffle(result)
        return "".join(result)

    return "".join(path)


def shuffle_region(seq: str, rng: random.Random, shuffle_mode: ShuffleMode) -> str:
    if shuffle_mode == "random":
        shuffled = list(seq)
        rng.shuffle(shuffled)
        return "".join(shuffled)
    if shuffle_mode == "dinucleotide":
        try:
            import ushuffle

            # Historical optional fast path. The current project environment
            # does not install ushuffle; if a future environment does, document
            # the resulting method difference because this call does not consume
            # the Python RNG stream passed by the scorer.
            return ushuffle.shuffle(seq.encode(), 2).decode()
        except Exception:
            return _dinucleotide_shuffle_altschul(seq, rng)
    raise ValueError(f"Unknown shuffle mode: {shuffle_mode}")


def stable_seed(namespace: str, *parts: object) -> int:
    """Return a versioned, order-independent seed bounded for ``random.Random``."""
    payload = "\x1f".join([namespace, *(str(part) for part in parts)])
    return int.from_bytes(hashlib.sha256(payload.encode()).digest()[:8], "big") % (2**31)


def stable_pair_id(element: Element, gene: Gene) -> str:
    """Stable biological pair identity shared with the Task 9 manifest builder."""
    return (
        f"{element.chromosome}:{element.start}-{element.end}|"
        f"{gene.gene_id.split('.')[0]}"
    )


def focal_permutation_seed(
    global_seed: int,
    pair_id: str,
    permutation_index: int,
) -> int:
    return stable_seed(
        FOCAL_SEED_NAMESPACE,
        global_seed,
        pair_id,
        permutation_index,
    )


def reference_shuffle_seed(
    global_seed: int,
    pair_id: str,
    feature_class: str,
    spatial_range: str,
    background_replicate: int,
) -> int:
    return stable_seed(
        REFERENCE_SEED_NAMESPACE,
        global_seed,
        pair_id,
        feature_class,
        spatial_range,
        background_replicate,
    )


def _shuffle_region_with_engine(
    seq: str,
    rng: random.Random,
    shuffle_mode: ShuffleMode,
    shuffle_engine: ShuffleEngine,
) -> str:
    if shuffle_engine == AUTO_SHUFFLE_ENGINE:
        return shuffle_region(seq, rng, shuffle_mode)
    if shuffle_engine == INREPO_SHUFFLE_ENGINE:
        return _shuffle_region_deterministic(seq, rng, shuffle_mode)
    raise ValueError(f"Unknown shuffle engine: {shuffle_engine}")


def permute_interval(
    seq: str,
    element_rel_center: int,
    permute_width: int,
    rng: random.Random,
    shuffle_mode: ShuffleMode,
) -> str:
    half = permute_width // 2
    lo = max(0, element_rel_center - half)
    hi = min(len(seq), lo + permute_width)
    region = seq[lo:hi]
    shuffled = shuffle_region(region, rng, shuffle_mode)
    return seq[:lo] + shuffled + seq[hi:]


def permute_interval_with_engine(
    seq: str,
    element_rel_center: int,
    permute_width: int,
    rng: random.Random,
    shuffle_mode: ShuffleMode,
    shuffle_engine: ShuffleEngine,
) -> str:
    half = permute_width // 2
    lo = max(0, element_rel_center - half)
    hi = min(len(seq), lo + permute_width)
    shuffled = _shuffle_region_with_engine(seq[lo:hi], rng, shuffle_mode, shuffle_engine)
    return seq[:lo] + shuffled + seq[hi:]


def _merge_intervals(intervals: list[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    if not intervals:
        return ()
    merged: list[tuple[int, int]] = []
    for start, end in sorted(intervals):
        if end <= start:
            continue
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return tuple(merged)


def _interval_bp(intervals: tuple[tuple[int, int], ...]) -> int:
    return sum(end - start for start, end in intervals)


def permute_intervals(
    seq: str,
    intervals_local: tuple[tuple[int, int], ...],
    rng: random.Random,
    shuffle_mode: ShuffleMode,
) -> str:
    """Shuffle each interval in ascending order with one RNG."""
    if not intervals_local:
        return seq
    out = list(seq)
    for lo, hi in intervals_local:
        lo = max(0, lo)
        hi = min(len(seq), hi)
        if hi <= lo:
            continue
        region = "".join(out[lo:hi])
        shuffled = shuffle_region(region, rng, shuffle_mode)
        out[lo:hi] = list(shuffled)
    return "".join(out)


def permute_intervals_with_engine(
    seq: str,
    intervals_local: tuple[tuple[int, int], ...],
    rng: random.Random,
    shuffle_mode: ShuffleMode,
    shuffle_engine: ShuffleEngine,
) -> str:
    if not intervals_local:
        return seq
    out = list(seq)
    for lo, hi in intervals_local:
        lo = max(0, lo)
        hi = min(len(seq), hi)
        if hi <= lo:
            continue
        region = "".join(out[lo:hi])
        out[lo:hi] = list(
            _shuffle_region_with_engine(region, rng, shuffle_mode, shuffle_engine)
        )
    return "".join(out)


def _shuffle_region_deterministic(seq: str, rng: random.Random, shuffle_mode: ShuffleMode) -> str:
    if shuffle_mode == "random":
        shuffled = list(seq)
        rng.shuffle(shuffled)
        return "".join(shuffled)
    if shuffle_mode == "dinucleotide":
        return _dinucleotide_shuffle_altschul(seq, rng)
    raise ValueError(f"Unknown shuffle mode: {shuffle_mode}")


def _even_block_intervals(
    source_lo: int,
    source_hi: int,
    selected_bp_target: int,
    block_size: int,
) -> tuple[tuple[int, int], ...]:
    source_len = source_hi - source_lo
    if selected_bp_target <= 0 or source_len <= 0:
        return ()
    if selected_bp_target > source_len:
        raise ValueError(
            f"selected_bp_target={selected_bp_target} exceeds source_len={source_len}"
        )
    if block_size <= 0:
        raise ValueError(f"block_size must be positive, got {block_size}")

    n_blocks = math.ceil(selected_bp_target / block_size)
    sizes = [block_size] * n_blocks
    remainder = selected_bp_target % block_size
    if remainder:
        sizes[-1] = remainder

    gap_total = source_len - selected_bp_target
    consumed = 0
    intervals: list[tuple[int, int]] = []
    for idx, size in enumerate(sizes):
        # Spread the unselected sequence as evenly as possible before, between,
        # and after blocks. This yields non-overlapping exact-bp blocks without
        # a clipping/repair pass.
        gap_before = ((idx + 1) * gap_total) // (n_blocks + 1)
        start = source_lo + gap_before + consumed
        end = start + size
        intervals.append((start, end))
        consumed += size
    return tuple(intervals)


def _permute_intervals_deterministic(
    seq: str,
    intervals_local: tuple[tuple[int, int], ...],
    rng: random.Random,
    shuffle_mode: ShuffleMode,
) -> str:
    if not intervals_local:
        return seq
    out = list(seq)
    for lo, hi in intervals_local:
        lo = max(0, lo)
        hi = min(len(seq), hi)
        if hi <= lo:
            continue
        region = "".join(out[lo:hi])
        shuffled = _shuffle_region_deterministic(region, rng, shuffle_mode)
        out[lo:hi] = list(shuffled)
    return "".join(out)


def _apply_composition_perturbation(
    seq: str, perturbation: PairPerturbation, rng: random.Random
) -> str:
    """Apply a composition control without changing the focal shuffle method."""
    lo, hi = perturbation.source_local
    target = perturbation.selected_bp_target
    if not 0 < target <= hi - lo:
        raise ValueError("Composition target must fit its source interval")
    layout = perturbation.perturbation_layout
    kind = perturbation.shuffle_kind
    out = list(seq)
    if layout == "random_bases":
        if kind != "sparse_uniform_replacement":
            raise ValueError(f"Unsupported composition layout/kind: {layout}/{kind}")
        # Keep historical sparse-position selection, including its RNG stream.
        positions = (
            range(lo, hi)
            if target == hi - lo
            else sorted(rng.sample(range(lo, hi), target))
        )
        for pos in positions:
            out[pos] = rng.choice("ACGT")
    else:
        if kind not in {"random_block", "uniform_block"}:
            raise ValueError(f"Unsupported composition layout/kind: {layout}/{kind}")
        if layout == "centered_block":
            if target != hi - lo:
                raise ValueError("Centered source must be the exact historical mask")
            intervals = ((lo, hi),)
        elif layout == "even_blocks":
            intervals = _even_block_intervals(
                lo, hi, target, perturbation.perturbation_block_size or 100
            )
        else:
            raise ValueError(f"Unknown composition layout: {layout}")
        for start, end in intervals:
            if kind == "random_block":
                bases = list(seq[start:end])
                rng.shuffle(bases)
            else:
                bases = [rng.choice("ACGT") for _ in range(end - start)]
            out[start:end] = bases
    return "".join(out)


def compact_engine_version(perturbations: dict | None) -> str | None:
    if perturbations is None:
        return None
    if any(p.compact_spec_schema == COMPOSITION_SPEC_SCHEMA for p in perturbations.values()):
        return COMPOSITION_SPEC_SCHEMA
    return COMPACT_PERTURBATION_ENGINE_VERSION


def apply_compact_perturbation(seq: str, perturbation: PairPerturbation) -> str:
    if perturbation.source_local is None or perturbation.selected_bp_target is None:
        return seq
    if perturbation.selected_bp_target <= 0:
        return seq
    if perturbation.selection_seed is None:
        raise ValueError("Compact perturbation is missing selection_seed")
    source_lo, source_hi = perturbation.source_local
    if source_lo < 0 or source_hi > len(seq) or source_hi <= source_lo:
        raise ValueError(
            f"Compact perturbation source {perturbation.source_local} is outside sequence length {len(seq)}"
        )
    rng = random.Random(perturbation.selection_seed)
    if perturbation.compact_spec_schema == COMPOSITION_SPEC_SCHEMA:
        return _apply_composition_perturbation(seq, perturbation, rng)
    layout = perturbation.perturbation_layout
    if layout == "even_blocks":
        intervals = _even_block_intervals(
            source_lo,
            source_hi,
            perturbation.selected_bp_target,
            perturbation.perturbation_block_size or 1,
        )
        return _permute_intervals_deterministic(seq, intervals, rng, "dinucleotide")
    if layout == "random_bases":
        target = perturbation.selected_bp_target
        source_len = source_hi - source_lo
        if target > source_len:
            raise ValueError(
                f"selected_bp_target={target} exceeds source_len={source_len}"
            )
        if target == source_len:
            positions = list(range(source_lo, source_hi))
        else:
            positions = sorted(rng.sample(range(source_lo, source_hi), target))
        out = list(seq)
        selected = "".join(out[pos] for pos in positions)
        shuffled = _shuffle_region_deterministic(selected, rng, "random")
        for pos, base in zip(positions, shuffled):
            out[pos] = base
        return "".join(out)
    raise ValueError(f"Unknown compact perturbation layout: {layout}")


def _optional_int(value) -> int | None:
    if pd.isna(value) or str(value).strip() == "":
        return None
    return int(value)


def _optional_float(value) -> float | None:
    if pd.isna(value) or str(value).strip() == "":
        return None
    return float(value)


def _optional_str(value) -> str | None:
    if pd.isna(value) or str(value).strip() == "":
        return None
    return str(value)


def _optional_bool(value, default: bool = False) -> bool:
    if pd.isna(value) or str(value).strip() == "":
        return default
    if isinstance(value, bool):
        return value
    normalized = str(value).strip().lower()
    if normalized in {"true", "1", "yes"}:
        return True
    if normalized in {"false", "0", "no"}:
        return False
    raise ValueError(f"Cannot parse boolean value: {value!r}")


def _pair_key(element: Element, gene: Gene) -> tuple[str, int, int, str]:
    return (element.chromosome, element.start, element.end, gene.gene_id)


def perturbation_manifest_hash(path: str | Path, condition: str) -> str:
    """Return a stable SHA256 over sorted manifest rows for one condition."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "condition" not in df.columns:
        raise ValueError("Perturbation manifest is missing required column: condition")
    cond_df = df[df["condition"] == condition].copy()
    if cond_df.empty:
        raise ValueError(f"No rows for perturbation condition: {condition}")
    cond_df = cond_df.reindex(sorted(cond_df.columns), axis=1)
    cond_df = cond_df.sort_values(list(cond_df.columns), kind="mergesort").reset_index(drop=True)
    payload = cond_df.to_csv(sep="\t", index=False, lineterminator="\n")
    return hashlib.sha256(payload.encode()).hexdigest()


def load_pair_perturbations(
    path: str | Path,
    condition: str,
) -> dict[tuple[str, int, int, str], RawPairPerturbation]:
    """Load chromosome-coordinate perturbation intervals for one condition."""
    df = pd.read_csv(path, sep="\t")
    required = {
        "element_chr",
        "element_start",
        "element_end",
        "gene_id",
        "condition",
        "pair_status",
        "interval_chr",
        "interval_start",
        "interval_end",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Perturbation manifest missing required columns: {sorted(missing)}")

    df = df[df["condition"] == condition].copy()
    if df.empty:
        raise ValueError(f"Perturbation manifest has no rows for condition: {condition}")

    perturbations: dict[tuple[str, int, int, str], RawPairPerturbation] = {}
    group_cols = ["element_chr", "element_start", "element_end", "gene_id"]
    for key_values, sub in df.groupby(group_cols, sort=False, dropna=False):
        element_chr, element_start, element_end, gene_id = key_values
        key = (str(element_chr), int(element_start), int(element_end), str(gene_id).split(".")[0])
        statuses = set(str(x) for x in sub["pair_status"].dropna().unique())
        status = "ok" if statuses == {"ok"} else sorted(statuses - {"ok"} or statuses)[0]
        intervals: list[tuple[int, int]] = []
        if status == "ok":
            for _, row in sub.iterrows():
                if pd.isna(row["interval_start"]) or pd.isna(row["interval_end"]):
                    continue
                if str(row["interval_start"]).strip() == "" or str(row["interval_end"]).strip() == "":
                    continue
                intervals.append((int(row["interval_start"]), int(row["interval_end"])))

        first = sub.iloc[0]
        n_raw = _optional_int(first.get("n_intervals_perturbed")) if "n_intervals_perturbed" in sub.columns else None
        if n_raw is None:
            n_raw = len(intervals)
        if "n_ctcf_perturbed" in sub.columns and not pd.isna(first.get("n_ctcf_perturbed")):
            n_ctcf = _optional_int(first.get("n_ctcf_perturbed"))
        else:
            n_ctcf = None

        perturbations[key] = RawPairPerturbation(
            chromosome=(
                _optional_str(first.get("interval_chr"))
                if status == "ok" and intervals
                else str(element_chr)
            ) or str(element_chr),
            intervals_chrom=tuple(sorted(intervals)),
            n_intervals_raw=n_raw,
            pair_status=status,
            internal_bp_available=_optional_int(first.get("internal_bp_available")),
            internal_bp_perturbed=_optional_int(first.get("internal_bp_perturbed")),
            n_ctcf_internal=_optional_int(first.get("n_ctcf_internal")),
            n_ctcf_external=_optional_int(first.get("n_ctcf_external")),
            n_ctcf_perturbed=n_ctcf,
            ctcf_bp_internal=_optional_int(first.get("ctcf_bp_internal")),
            ctcf_bp_external=_optional_int(first.get("ctcf_bp_external")),
            ctcf_score_sum=_optional_float(first.get("ctcf_score_sum")),
            ctcf_score_max=_optional_float(first.get("ctcf_score_max")),
            ctcf_strand_plus=_optional_int(first.get("ctcf_strand_plus")),
            ctcf_strand_minus=_optional_int(first.get("ctcf_strand_minus")),
            protected_element_start=_optional_int(first.get("protected_element_start")),
            protected_element_end=_optional_int(first.get("protected_element_end")),
            protected_gene_start=_optional_int(first.get("protected_gene_start")),
            protected_gene_end=_optional_int(first.get("protected_gene_end")),
            pair_id=_optional_str(first.get("pair_id")),
            feature_class=_optional_str(first.get("feature_class")),
            spatial_range=_optional_str(first.get("spatial_range")),
            mask_condition=_optional_str(first.get("mask_condition")),
            identity_perturbation=_optional_bool(
                first.get("identity_perturbation"), default=False
            ),
            mask_bp=_optional_int(first.get("mask_bp")),
            actual_mask_bp=_optional_int(first.get("actual_mask_bp")),
            translated_mask_bp=_optional_int(first.get("translated_mask_bp")),
            translated_offset=_optional_int(first.get("translated_offset")),
            translation_seed=_optional_int(first.get("translation_seed")),
            control_replicate=_optional_int(first.get("control_replicate")),
            background_replicate=_optional_int(first.get("background_replicate")),
            reference_shuffle_seed=_optional_int(first.get("reference_shuffle_seed")),
            seed_policy_version=_optional_str(first.get("seed_policy_version")),
            manifest_schema=_optional_str(first.get("manifest_schema")),
            feature_control_intersection_bp=_optional_int(
                first.get("feature_control_intersection_bp")
            ),
            feature_control_jaccard=_optional_float(
                first.get("feature_control_jaccard")
            ),
        )
    return perturbations


def load_compact_perturbations(
    path: str | Path,
    condition: str,
) -> dict[tuple[str, int, int, str], RawCompactPerturbation]:
    """Load compact perturbation recipes for one condition."""
    df = pd.read_csv(path, sep="\t")
    required = {
        "element_chr",
        "element_start",
        "element_end",
        "gene_id",
        "condition",
        "pair_status",
        "source_chr",
        "source_start",
        "source_end",
        "perturbation_layout",
        "perturbation_fraction",
        "perturbation_block_size",
        "selected_bp_target",
        "shuffle_kind",
        "compact_spec_schema",
        "selection_seed",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Compact perturbation spec missing required columns: {sorted(missing)}")

    df = df[df["condition"] == condition].copy()
    if df.empty:
        raise ValueError(f"Compact perturbation spec has no rows for condition: {condition}")

    perturbations: dict[tuple[str, int, int, str], RawCompactPerturbation] = {}
    group_cols = ["element_chr", "element_start", "element_end", "gene_id"]
    for key_values, sub in df.groupby(group_cols, sort=False, dropna=False):
        if len(sub) != 1:
            raise ValueError(f"Compact perturbation spec has duplicate pair rows for {key_values}")
        element_chr, element_start, element_end, gene_id = key_values
        key = (str(element_chr), int(element_start), int(element_end), str(gene_id).split(".")[0])
        row = sub.iloc[0]
        status = str(row["pair_status"])
        selected_target = _optional_int(row.get("selected_bp_target")) or 0
        seed = _optional_int(row.get("selection_seed"))
        source_start = _optional_int(row.get("source_start"))
        source_end = _optional_int(row.get("source_end"))
        block_size = _optional_int(row.get("perturbation_block_size"))
        fraction = _optional_float(row.get("perturbation_fraction"))
        n_raw = _optional_int(row.get("n_intervals_perturbed")) if "n_intervals_perturbed" in sub.columns else None
        if n_raw is None:
            if status == "ok" and str(row.get("perturbation_layout")) == "random_bases":
                n_raw = selected_target
            elif status == "ok" and block_size:
                n_raw = math.ceil(selected_target / block_size)
            else:
                n_raw = 0

        perturbations[key] = RawCompactPerturbation(
            chromosome=str(row.get("source_chr") if status == "ok" else element_chr),
            source_chrom=str(row.get("source_chr")) if status == "ok" else None,
            source_start=source_start,
            source_end=source_end,
            layout=str(row.get("perturbation_layout")),
            fraction=fraction,
            block_size=block_size,
            selected_bp_target=selected_target,
            shuffle_kind=str(row.get("shuffle_kind")),
            compact_spec_schema=str(row.get("compact_spec_schema")),
            selection_seed=seed,
            n_intervals_raw=n_raw,
            pair_status=status,
            internal_bp_available=_optional_int(row.get("internal_bp_available")),
            internal_bp_perturbed=_optional_int(row.get("internal_bp_perturbed")),
            protected_element_start=_optional_int(row.get("protected_element_start")),
            protected_element_end=_optional_int(row.get("protected_element_end")),
            protected_gene_start=_optional_int(row.get("protected_gene_start")),
            protected_gene_end=_optional_int(row.get("protected_gene_end")),
        )
    return perturbations


def _task9_perturbation_kwargs(raw: RawPairPerturbation) -> dict[str, object]:
    return {
        "pair_id": raw.pair_id,
        "feature_class": raw.feature_class,
        "spatial_range": raw.spatial_range,
        "mask_condition": raw.mask_condition,
        "identity_perturbation": raw.identity_perturbation,
        "mask_bp": raw.mask_bp,
        "actual_mask_bp": raw.actual_mask_bp,
        "translated_mask_bp": raw.translated_mask_bp,
        "translated_offset": raw.translated_offset,
        "translation_seed": raw.translation_seed,
        "control_replicate": raw.control_replicate,
        "background_replicate": raw.background_replicate,
        "reference_shuffle_seed": raw.reference_shuffle_seed,
        "seed_policy_version": raw.seed_policy_version,
        "manifest_schema": raw.manifest_schema,
        "feature_control_intersection_bp": raw.feature_control_intersection_bp,
        "feature_control_jaccard": raw.feature_control_jaccard,
    }


def _localize_pair_perturbation(
    raw: RawPairPerturbation,
    spec: IntervalSpec,
) -> PairPerturbation:
    if raw.pair_status != "ok":
        return PairPerturbation(
            chromosome=raw.chromosome,
            intervals_local=(),
            n_intervals_raw=raw.n_intervals_raw,
            bp_perturbed=0,
            internal_bp_available=raw.internal_bp_available,
            internal_bp_perturbed=raw.internal_bp_perturbed,
            n_ctcf_internal=raw.n_ctcf_internal,
            n_ctcf_external=raw.n_ctcf_external,
            n_ctcf_perturbed=raw.n_ctcf_perturbed,
            ctcf_bp_internal=raw.ctcf_bp_internal,
            ctcf_bp_external=raw.ctcf_bp_external,
            ctcf_bp_perturbed=0,
            ctcf_score_sum=raw.ctcf_score_sum,
            ctcf_score_max=raw.ctcf_score_max,
            ctcf_strand_plus=raw.ctcf_strand_plus,
            ctcf_strand_minus=raw.ctcf_strand_minus,
            protected_element_start=raw.protected_element_start,
            protected_element_end=raw.protected_element_end,
            protected_gene_start=raw.protected_gene_start,
            protected_gene_end=raw.protected_gene_end,
            failure_reason=raw.pair_status,
            **_task9_perturbation_kwargs(raw),
        )

    local: list[tuple[int, int]] = []
    for start, end in raw.intervals_chrom:
        lo = start - spec.interval_start + spec.pad_left
        hi = end - spec.interval_start + spec.pad_left
        if lo < 0 or hi > spec.context_window:
            raise ValueError(
                f"Manifest interval {(start, end)} maps outside context "
                f"for {spec.chromosome}:{spec.interval_start}-{spec.interval_start + spec.context_window}"
            )
        local.append((lo, hi))
    merged = _merge_intervals(local)
    bp = _interval_bp(merged)
    return PairPerturbation(
        chromosome=raw.chromosome,
        intervals_local=merged,
        n_intervals_raw=raw.n_intervals_raw,
        bp_perturbed=bp,
        internal_bp_available=raw.internal_bp_available,
        internal_bp_perturbed=raw.internal_bp_perturbed,
        n_ctcf_internal=raw.n_ctcf_internal,
        n_ctcf_external=raw.n_ctcf_external,
        n_ctcf_perturbed=raw.n_ctcf_perturbed,
        ctcf_bp_internal=raw.ctcf_bp_internal,
        ctcf_bp_external=raw.ctcf_bp_external,
        ctcf_bp_perturbed=bp if raw.n_ctcf_perturbed is not None else None,
        ctcf_score_sum=raw.ctcf_score_sum,
        ctcf_score_max=raw.ctcf_score_max,
        ctcf_strand_plus=raw.ctcf_strand_plus,
        ctcf_strand_minus=raw.ctcf_strand_minus,
        protected_element_start=raw.protected_element_start,
        protected_element_end=raw.protected_element_end,
        protected_gene_start=raw.protected_gene_start,
        protected_gene_end=raw.protected_gene_end,
        **_task9_perturbation_kwargs(raw),
    )


def _localize_compact_perturbation(
    raw: RawCompactPerturbation,
    spec: IntervalSpec,
) -> PairPerturbation:
    if raw.pair_status != "ok":
        return PairPerturbation(
            chromosome=raw.chromosome,
            intervals_local=(),
            n_intervals_raw=raw.n_intervals_raw,
            bp_perturbed=0,
            internal_bp_available=raw.internal_bp_available,
            internal_bp_perturbed=raw.internal_bp_perturbed,
            protected_element_start=raw.protected_element_start,
            protected_element_end=raw.protected_element_end,
            protected_gene_start=raw.protected_gene_start,
            protected_gene_end=raw.protected_gene_end,
            failure_reason=raw.pair_status,
            source_chr=raw.source_chrom,
            source_start=raw.source_start,
            source_end=raw.source_end,
            perturbation_layout=raw.layout,
            perturbation_fraction=raw.fraction,
            perturbation_block_size=raw.block_size,
            selected_bp_target=raw.selected_bp_target,
            shuffle_kind=raw.shuffle_kind,
            compact_spec_schema=raw.compact_spec_schema,
            selection_seed=raw.selection_seed,
        )

    if raw.source_start is None or raw.source_end is None:
        raise ValueError("Compact perturbation ok row is missing source coordinates")
    lo = raw.source_start - spec.interval_start + spec.pad_left
    hi = raw.source_end - spec.interval_start + spec.pad_left
    if lo < 0 or hi > spec.context_window:
        raise ValueError(
            f"Compact perturbation source {(raw.source_start, raw.source_end)} maps outside context "
            f"for {spec.chromosome}:{spec.interval_start}-{spec.interval_start + spec.context_window}"
        )
    return PairPerturbation(
        chromosome=raw.chromosome,
        intervals_local=(),
        n_intervals_raw=raw.n_intervals_raw,
        bp_perturbed=raw.selected_bp_target,
        internal_bp_available=raw.internal_bp_available,
        internal_bp_perturbed=raw.internal_bp_perturbed,
        protected_element_start=raw.protected_element_start,
        protected_element_end=raw.protected_element_end,
        protected_gene_start=raw.protected_gene_start,
        protected_gene_end=raw.protected_gene_end,
        source_chr=raw.source_chrom,
        source_start=raw.source_start,
        source_end=raw.source_end,
        source_local=(lo, hi),
        perturbation_layout=raw.layout,
        perturbation_fraction=raw.fraction,
        perturbation_block_size=raw.block_size,
        selected_bp_target=raw.selected_bp_target,
        shuffle_kind=raw.shuffle_kind,
        compact_spec_schema=raw.compact_spec_schema,
        selection_seed=raw.selection_seed,
    )


def _compact_signature(perturbation: PairPerturbation) -> tuple[object, ...]:
    return (
        perturbation.source_local,
        perturbation.perturbation_layout,
        perturbation.perturbation_fraction,
        perturbation.perturbation_block_size,
        perturbation.selected_bp_target,
        perturbation.shuffle_kind,
        perturbation.compact_spec_schema,
        perturbation.selection_seed,
    )


def _is_stable_identity_perturbation(
    perturbation: PairPerturbation,
    seed_policy: SeedPolicy,
) -> bool:
    """Whether an empty, valid Task 9 mask must follow the scoring path."""
    return (
        seed_policy == STABLE_SEED_POLICY
        and perturbation.failure_reason is None
        and perturbation.identity_perturbation
        and not perturbation.intervals_local
    )


def _variant_score_with_perturbation(
    *,
    element: Element,
    gene: Gene,
    mean_lfc: float,
    std_lfc: float,
    n_permutations: int,
    context_window: int,
    is_within_context: bool,
    track_indices: list[int],
    perturbation_condition: str | None,
    perturbation: PairPerturbation | None,
    track_mean_lfcs: list[float] | None = None,
    perm_mean_lfcs: list[float] | None = None,
    failure_reason: str = "scored",
    ref_log2_sum: float | None = None,
    mean_alt_log2_sum: float | None = None,
    reference_target_sum: float | None = None,
    promoter_region: PromoterRegion | None = None,
    seed_policy: str | None = None,
    shuffle_engine: str | None = None,
    focal_permutation_seeds: list[int] | None = None,
    ref_sequence_sha256: str | None = None,
    focal_sequence_sha256s: list[str] | None = None,
    reference_changed_bp: int | None = None,
    focal_changed_bp: list[int] | None = None,
) -> VariantScore:
    kwargs = {}
    if perturbation is not None:
        kwargs = {
            "n_intervals_perturbed": perturbation.n_intervals_raw,
            "bp_perturbed": perturbation.bp_perturbed,
            "internal_bp_available": perturbation.internal_bp_available,
            "internal_bp_perturbed": perturbation.internal_bp_perturbed,
            "n_ctcf_internal": perturbation.n_ctcf_internal,
            "n_ctcf_external": perturbation.n_ctcf_external,
            "n_ctcf_perturbed": perturbation.n_ctcf_perturbed,
            "ctcf_bp_internal": perturbation.ctcf_bp_internal,
            "ctcf_bp_external": perturbation.ctcf_bp_external,
            "ctcf_bp_perturbed": perturbation.ctcf_bp_perturbed,
            "ctcf_score_sum": perturbation.ctcf_score_sum,
            "ctcf_score_max": perturbation.ctcf_score_max,
            "ctcf_strand_plus": perturbation.ctcf_strand_plus,
            "ctcf_strand_minus": perturbation.ctcf_strand_minus,
            "protected_element_start": perturbation.protected_element_start,
            "protected_element_end": perturbation.protected_element_end,
            "protected_gene_start": perturbation.protected_gene_start,
            "protected_gene_end": perturbation.protected_gene_end,
            "source_chr": perturbation.source_chr,
            "source_start": perturbation.source_start,
            "source_end": perturbation.source_end,
            "perturbation_layout": perturbation.perturbation_layout,
            "perturbation_fraction": perturbation.perturbation_fraction,
            "perturbation_block_size": perturbation.perturbation_block_size,
            "selected_bp_target": perturbation.selected_bp_target,
            "shuffle_kind": perturbation.shuffle_kind,
            "compact_spec_schema": perturbation.compact_spec_schema,
            "selection_seed": perturbation.selection_seed,
            "pair_id": perturbation.pair_id,
            "feature_class": perturbation.feature_class,
            "spatial_range": perturbation.spatial_range,
            "mask_condition": perturbation.mask_condition,
            "identity_perturbation": perturbation.identity_perturbation,
            "mask_bp": perturbation.mask_bp,
            "actual_mask_bp": perturbation.actual_mask_bp,
            "translated_mask_bp": perturbation.translated_mask_bp,
            "translated_offset": perturbation.translated_offset,
            "translation_seed": perturbation.translation_seed,
            "control_replicate": perturbation.control_replicate,
            "background_replicate": perturbation.background_replicate,
            "reference_shuffle_seed": perturbation.reference_shuffle_seed,
            "seed_policy_version": perturbation.seed_policy_version,
            "manifest_schema": perturbation.manifest_schema,
            "feature_control_intersection_bp": perturbation.feature_control_intersection_bp,
            "feature_control_jaccard": perturbation.feature_control_jaccard,
        }
    return VariantScore(
        element=element,
        gene=gene,
        mean_lfc=mean_lfc,
        std_lfc=std_lfc,
        n_permutations=n_permutations,
        context_window=context_window,
        is_within_context=is_within_context,
        track_indices=track_indices,
        track_mean_lfcs=track_mean_lfcs or [],
        perm_mean_lfcs=perm_mean_lfcs or [],
        failure_reason=failure_reason,
        perturbation_condition=perturbation_condition,
        ref_log2_sum=ref_log2_sum,
        mean_alt_log2_sum=mean_alt_log2_sum,
        reference_target_sum=reference_target_sum,
        promoter_region=promoter_region,
        seed_policy=seed_policy,
        shuffle_engine=shuffle_engine,
        focal_permutation_seeds=focal_permutation_seeds or [],
        ref_sequence_sha256=ref_sequence_sha256,
        focal_sequence_sha256s=focal_sequence_sha256s or [],
        reference_changed_bp=reference_changed_bp,
        focal_changed_bp=focal_changed_bp or [],
        **kwargs,
    )


# ---------------------------------------------------------------------------
# Model inference
# ---------------------------------------------------------------------------

# Preferred batch sizes per context tier, from most aggressive to safest.
_TIER_BATCH_SIZES: dict[int, list[int]] = {
    131072: [5, 3, 2, 1],
    262144: [5, 3, 2, 1],
    524288: [3, 2, 1],
    1048576: [2, 1],
}
_DEFAULT_BATCH_SIZES = [2, 1]


def _is_cuda_recoverable(exc: BaseException) -> bool:
    """Return True if *exc* is a known CUDA memory or indexing error."""
    if isinstance(exc, torch.cuda.OutOfMemoryError):
        return True
    msg = str(exc).lower()
    return "out of memory" in msg or "integer out of range" in msg


def _batch_sizes_for_tier(context_window: int) -> list[int]:
    return list(_TIER_BATCH_SIZES.get(context_window, _DEFAULT_BATCH_SIZES))


@torch.no_grad()
def run_model_batch(
    model: AlphaGenome,
    sequences: list[str],
    device: torch.device,
    track_indices: list[int] | None = None,
    head: str = "rna_seq",
    resolution: int = 1,
) -> torch.Tensor:
    """Run model inference and return predictions.

    When *track_indices* is given (a list of one or more track indices),
    the returned tensor has shape ``(batch, seq_len, n_tracks)`` — only
    the selected tracks, sliced on the GPU before CPU transfer.
    Otherwise the full ``(batch, seq_len, n_tracks_total)`` tensor is returned.
    """
    batch = []
    for seq in sequences:
        batch.append(sequence_to_onehot_tensor(seq, dtype=torch.float32, device=device))

    dna_batch = torch.stack(batch, dim=0)
    organism_index = torch.zeros(len(sequences), dtype=torch.long, device=device)
    outputs = model(
        dna_batch,
        organism_index,
        resolutions=(resolution,),
        heads=(head,),
    )
    preds = outputs[head][resolution]
    if track_indices is not None:
        return preds[:, :, track_indices]  # (batch, seq_len, n_tracks)
    return preds


def pad_sequence(seq: str, target_len: int, pad_left: int = 0) -> str:
    return _common_pad_sequence(seq, target_len, pad_left)


# ---------------------------------------------------------------------------
# Core scoring loop
# ---------------------------------------------------------------------------

def _reduce_permutation_batch(
    alt_tracks_cpu: torch.Tensor,
    gene_masks_valid: list[_GeneMask],
    gene_track_sums: dict[int, list[float]],
    gene_alt_log2_sums: dict[int, list[float]],
    gene_perm_lfcs: dict[int, list[float]],
    detail_writer: csv.writer | None,
    detail_pairs: dict[int, tuple[Element, Gene]] | None,
    perms_processed: int,
) -> None:
    """Reduce a micro-batch of permutations into per-gene accumulators.

    Args:
        alt_tracks_cpu: (bs, seq_len, n_union_tracks) on CPU
        gene_masks_valid: list of _GeneMask with valid masks
        gene_track_sums: pair_idx -> list of per-track LFC sums (mutated)
        gene_alt_log2_sums: pair_idx -> list of per-track alt log2-sum sums (mutated)
        gene_perm_lfcs: pair_idx -> list of per-perm track-averaged LFCs (mutated)
        detail_writer: optional CSV writer for per-perm-per-track detail rows
        detail_pairs: pair_idx -> (element, gene) for detail output
        perms_processed: how many permutations have been processed so far (for detail indexing)
    """
    bs = alt_tracks_cpu.shape[0]
    for gm in gene_masks_valid:
        # Extract gene-specific tracks: (bs, seq_len, n_gene_tracks)
        gene_alt = alt_tracks_cpu[:, :, gm.gene_positions]
        # Apply exon mask and sum across positions: (bs, n_gene_tracks)
        alt_sums = (gene_alt * gm.mask_f.unsqueeze(0).unsqueeze(-1)).sum(dim=1)
        # LFC per track per permutation: (bs, n_gene_tracks)
        ref_sums_t = torch.tensor(gm.ref_sums, dtype=torch.float32)
        alt_log2 = torch.log2(alt_sums + EPS)
        lfcs = alt_log2 - torch.log2(ref_sums_t + EPS)

        # Accumulate per-track sums
        track_sums_batch = lfcs.sum(dim=0)  # (n_gene_tracks,)
        alt_log2_sums_batch = alt_log2.sum(dim=0)  # (n_gene_tracks,)
        for t in range(len(gm.gene_positions)):
            gene_track_sums[gm.pair_idx][t] += track_sums_batch[t].item()
            gene_alt_log2_sums[gm.pair_idx][t] += alt_log2_sums_batch[t].item()

        # Per-permutation track-averaged LFC
        perm_avgs = lfcs.mean(dim=1)  # (bs,)
        gene_perm_lfcs[gm.pair_idx].extend(perm_avgs.tolist())

        # Detail output
        if detail_writer is not None and detail_pairs is not None:
            elem, gene = detail_pairs[gm.pair_idx]
            for k in range(bs):
                for t_idx in range(len(gm.gene_positions)):
                    detail_writer.writerow([
                        elem.chromosome, elem.start, elem.end, elem.element_id,
                        gene.gene_id, perms_processed + k,
                        gm.gene_track_indices[t_idx], f"{lfcs[k, t_idx].item():.8f}",
                    ])


def score_element_gene_pairs(
    model: AlphaGenome,
    pairs: list[tuple[Element, Gene]],
    fasta_extractor: FastaExtractor,
    annotation: GeneAnnotation,
    track_mode: TrackMode,
    single_track_index: int | None,
    center_strategy: CenterStrategy,
    n_permutations: int,
    permute_width: int,
    shuffle_mode: ShuffleMode,
    permute_batch_size: int = 10,
    device: str | torch.device = "cuda",
    seed: int = 42,
    progress: bool = True,
    completed_pairs: set[tuple[str, int, int, str]] | None = None,
    checkpoint_callback: Callable[[list[VariantScore]], None] | None = None,
    checkpoint_every: int = 50,
    detail_file: IO | None = None,
    detail_write_header: bool = True,
    custom_track_indices: list[int] | None = None,
    custom_track_info: dict[int, TrackInfo] | None = None,
    fixed_context: int | None = None,
    pair_perturbations: (
        dict[tuple[str, int, int, str], RawPairPerturbation] | None
    ) = None,
    compact_perturbations: (
        dict[tuple[str, int, int, str], RawCompactPerturbation] | None
    ) = None,
    perturbation_condition: str | None = None,
    perturbation_as_reference: bool = False,
    score_reference_only: bool = False,
    prediction_target: PredictionTarget | None = None,
    chrom_sizes: dict[str, int] | None = None,
    seed_policy: SeedPolicy = LEGACY_SEED_POLICY,
    shuffle_engine: ShuffleEngine = AUTO_SHUFFLE_ENGINE,
    context_flank_bp: int = 0,
    require_nonempty_mask: bool = False,
) -> list[VariantScore]:
    if context_flank_bp < 0 or (
        context_flank_bp
        and (center_strategy != "midpoint" or fixed_context is not None)
    ):
        raise ValueError(
            "context_flank_bp requires nonnegative padding and adaptive midpoint centering"
        )
    if require_nonempty_mask and not perturbation_as_reference:
        raise ValueError("require_nonempty_mask requires perturbation-as-reference")
    model.eval()
    device = torch.device(device)
    nan_impute = fixed_context is not None
    unscored_value = float("nan") if nan_impute else 0.0
    if prediction_target is None:
        prediction_target = build_prediction_target(
            target_mode=RNA_EXONS,
            metadata_path=None,
            ontology_curie=K562_ONTOLOGY_CURIE,
            transform="log2",
        )
    if prediction_target.mode == PROMOTER_H3K27AC and chrom_sizes is None:
        raise ValueError("Chromosome sizes are required for promoter-h3k27ac")
    if seed_policy == STABLE_SEED_POLICY and shuffle_engine != INREPO_SHUFFLE_ENGINE:
        raise ValueError(
            "stable-pair-v1 requires --shuffle-engine inrepo-altschul"
        )

    def _make_score(**kwargs) -> VariantScore:
        score = _variant_score_with_perturbation(
            seed_policy=seed_policy if seed_policy == STABLE_SEED_POLICY else None,
            shuffle_engine=(
                shuffle_engine if seed_policy == STABLE_SEED_POLICY else None
            ),
            **kwargs,
        )
        if seed_policy == STABLE_SEED_POLICY and score.pair_id is None:
            score.pair_id = stable_pair_id(score.element, score.gene)
        return score

    # Resolve track indices for forward passes
    if prediction_target.mode == PROMOTER_H3K27AC:
        union_indices = prediction_target.track_indices
    else:
        union_indices = get_all_track_indices(
            track_mode, single_track_index, custom_track_indices
        )
    idx_to_pos = {idx: pos for pos, idx in enumerate(union_indices)}

    def _gene_track_indices(gene: Gene) -> list[int]:
        if prediction_target.mode == PROMOTER_H3K27AC:
            return list(union_indices)
        return resolve_gene_track_indices(
            track_mode,
            gene.strand,
            single_track_index,
            custom_track_indices,
            custom_track_info,
        )

    # Set up detail writer
    detail_writer: csv.writer | None = None
    if detail_file is not None:
        detail_writer = csv.writer(detail_file, delimiter="\t")
        if detail_write_header:
            detail_writer.writerow([
                "chr", "start", "end", "element_id", "TargetGeneEnsemblID",
                "permutation_index", "track_index", "lfc",
            ])

    # Group pairs by IntervalSpec
    interval_mode = pair_perturbations is not None
    compact_mode = compact_perturbations is not None
    grouped: dict[IntervalSpec, list[tuple[Element, Gene]]] = defaultdict(list)
    localized_perturbations: dict[tuple[str, int, int, str], PairPerturbation] = {}
    out_of_range: list[tuple[Element, Gene]] = []
    no_perturbation: list[tuple[Element, Gene, PairPerturbation, int]] = []

    for element, gene in pairs:
        pair_id = stable_pair_id(element, gene)
        window_center = choose_window_center(element, gene, center_strategy)
        context_window = choose_context_window(
            window_center, element.center, gene.exon_coords,
            fixed_context=fixed_context,
        )
        if context_flank_bp:
            if chrom_sizes is None:
                raise ValueError("Chromosome sizes required for context-flank-bp")
            context_window = expand_context(
                context_window,
                window_center,
                (element.start, element.end),
                (gene.start, gene.end),
                chrom_sizes[element.chromosome],
                context_flank_bp,
            )
        if context_window is None:
            out_of_range.append((element, gene))
            continue

        desired_start = window_center - context_window // 2
        actual_start = max(0, desired_start)
        spec = IntervalSpec(
            chromosome=element.chromosome,
            interval_start=actual_start,
            context_window=context_window,
            element_id=element.element_id,
            pad_left=actual_start - desired_start,
            stable_pair_id=(pair_id if seed_policy == STABLE_SEED_POLICY else ""),
        )

        perturbation: PairPerturbation | None = None
        key = _pair_key(element, gene)
        if interval_mode:
            raw = pair_perturbations.get(key)
            if raw is None:
                raise ValueError(f"Perturbation manifest missing pair: {key}")
            if require_nonempty_mask and (
                raw.pair_status != "ok" or not raw.intervals_chrom
            ):
                raise ValueError(
                    f"Filtered ablation input contains invalid or empty mask: {pair_id}"
                )
            perturbation = _localize_pair_perturbation(raw, spec)
            localized_perturbations[key] = perturbation
            if seed_policy == STABLE_SEED_POLICY:
                if perturbation.pair_id != pair_id:
                    raise ValueError(
                        f"Task 9 manifest pair_id mismatch: manifest={perturbation.pair_id}, "
                        f"scorer={pair_id}"
                    )
                if perturbation.seed_policy_version != STABLE_SEED_POLICY:
                    raise ValueError(
                        "stable-pair-v1 requires manifest seed_policy_version="
                        f"{STABLE_SEED_POLICY}; got {perturbation.seed_policy_version!r}"
                    )
                # Only an *ok* pair with no eligible bases must be an identity
                # perturbation. A non-ok pair (no_internal_span,
                # focal_overlaps_gene_protection, ...) legitimately carries an
                # empty mask with identity_perturbation=False and is routed to a
                # failure row below.
                if (
                    perturbation.failure_reason is None
                    and not perturbation.intervals_local
                    and not perturbation.identity_perturbation
                ):
                    raise ValueError(
                        f"Empty ok manifest mask is not marked identity_perturbation for {pair_id}"
                    )
                if perturbation_as_reference and perturbation.reference_shuffle_seed is None:
                    raise ValueError(
                        f"Task 9 manifest is missing reference_shuffle_seed for {pair_id}"
                    )
            if perturbation.failure_reason is not None or (
                not perturbation.intervals_local
                and not _is_stable_identity_perturbation(perturbation, seed_policy)
            ):
                no_perturbation.append((element, gene, perturbation, context_window))
                continue
            spec = IntervalSpec(
                chromosome=spec.chromosome,
                interval_start=spec.interval_start,
                context_window=spec.context_window,
                element_id=spec.element_id,
                pad_left=spec.pad_left,
                perturbation_signature=perturbation.intervals_local,
                stable_pair_id=spec.stable_pair_id,
            )
        elif compact_mode:
            raw_compact = compact_perturbations.get(key)
            if raw_compact is None:
                raise ValueError(f"Compact perturbation spec missing pair: {key}")
            perturbation = _localize_compact_perturbation(raw_compact, spec)
            localized_perturbations[key] = perturbation
            if (
                perturbation.failure_reason is not None
                or perturbation.source_local is None
                or not perturbation.selected_bp_target
            ):
                no_perturbation.append((element, gene, perturbation, context_window))
                continue
            spec = IntervalSpec(
                chromosome=spec.chromosome,
                interval_start=spec.interval_start,
                context_window=spec.context_window,
                element_id=spec.element_id,
                pad_left=spec.pad_left,
                compact_perturbation_signature=_compact_signature(perturbation),
                stable_pair_id=spec.stable_pair_id,
            )
        grouped[spec].append((element, gene))

    # --- Out-of-range pairs ---
    results: list[VariantScore] = []
    oor_batch: list[VariantScore] = []
    for element, gene in out_of_range:
        if completed_pairs and (element.chromosome, element.start, element.end, gene.gene_id) in completed_pairs:
            continue
        gene_ti = _gene_track_indices(gene)
        raw = pair_perturbations.get(_pair_key(element, gene)) if pair_perturbations else None
        raw_compact = compact_perturbations.get(_pair_key(element, gene)) if compact_perturbations else None
        perturbation = None
        if raw is not None:
            perturbation = PairPerturbation(
                chromosome=raw.chromosome,
                intervals_local=(),
                n_intervals_raw=raw.n_intervals_raw,
                bp_perturbed=0,
                internal_bp_available=raw.internal_bp_available,
                internal_bp_perturbed=raw.internal_bp_perturbed,
                n_ctcf_internal=raw.n_ctcf_internal,
                n_ctcf_external=raw.n_ctcf_external,
                n_ctcf_perturbed=raw.n_ctcf_perturbed,
                ctcf_bp_internal=raw.ctcf_bp_internal,
                ctcf_bp_external=raw.ctcf_bp_external,
                ctcf_bp_perturbed=0 if raw.n_ctcf_perturbed is not None else None,
                ctcf_score_sum=raw.ctcf_score_sum,
                ctcf_score_max=raw.ctcf_score_max,
                ctcf_strand_plus=raw.ctcf_strand_plus,
                ctcf_strand_minus=raw.ctcf_strand_minus,
                protected_element_start=raw.protected_element_start,
                protected_element_end=raw.protected_element_end,
                protected_gene_start=raw.protected_gene_start,
                protected_gene_end=raw.protected_gene_end,
                failure_reason="out_of_context",
                **_task9_perturbation_kwargs(raw),
            )
        elif raw_compact is not None:
            perturbation = PairPerturbation(
                chromosome=raw_compact.chromosome,
                intervals_local=(),
                n_intervals_raw=raw_compact.n_intervals_raw,
                bp_perturbed=0,
                internal_bp_available=raw_compact.internal_bp_available,
                internal_bp_perturbed=raw_compact.internal_bp_perturbed,
                protected_element_start=raw_compact.protected_element_start,
                protected_element_end=raw_compact.protected_element_end,
                protected_gene_start=raw_compact.protected_gene_start,
                protected_gene_end=raw_compact.protected_gene_end,
                failure_reason="out_of_context",
                source_chr=raw_compact.source_chrom,
                source_start=raw_compact.source_start,
                source_end=raw_compact.source_end,
                perturbation_layout=raw_compact.layout,
                perturbation_fraction=raw_compact.fraction,
                perturbation_block_size=raw_compact.block_size,
                selected_bp_target=raw_compact.selected_bp_target,
                shuffle_kind=raw_compact.shuffle_kind,
                compact_spec_schema=raw_compact.compact_spec_schema,
                selection_seed=raw_compact.selection_seed,
            )
        score = _make_score(
            element=element,
            gene=gene,
            mean_lfc=unscored_value,
            std_lfc=unscored_value,
            n_permutations=0,
            context_window=0,
            is_within_context=False,
            track_indices=gene_ti,
            perturbation_condition=perturbation_condition,
            perturbation=perturbation,
            failure_reason="out_of_context",
        )
        results.append(score)
        oor_batch.append(score)
    if checkpoint_callback and oor_batch:
        checkpoint_callback(oor_batch)

    # --- In-context pairs with no eligible perturbation intervals ---
    no_perturb_batch: list[VariantScore] = []
    for element, gene, perturbation, no_perturb_context_window in no_perturbation:
        if completed_pairs and _pair_key(element, gene) in completed_pairs:
            continue
        gene_ti = _gene_track_indices(gene)
        failure = perturbation.failure_reason or "no_perturbation_intervals"
        score = _make_score(
            element=element,
            gene=gene,
            mean_lfc=0.0,
            std_lfc=0.0,
            n_permutations=0,
            context_window=no_perturb_context_window,
            is_within_context=True,
            track_indices=gene_ti,
            perturbation_condition=perturbation_condition,
            perturbation=perturbation,
            failure_reason=failure,
        )
        results.append(score)
        no_perturb_batch.append(score)
    if checkpoint_callback and no_perturb_batch:
        checkpoint_callback(no_perturb_batch)

    rng_master = random.Random(seed)
    batch: list[VariantScore] = []
    groups_since_checkpoint = 0
    groups_processed = 0
    iterator = grouped.items()
    if progress:
        iterator = tqdm(iterator, desc="Scoring element groups", total=len(grouped))

    for spec, group_pairs in iterator:
        # Filter already-completed pairs
        if completed_pairs:
            group_pairs = [
                (elem, gene) for elem, gene in group_pairs
                if (elem.chromosome, elem.start, elem.end, gene.gene_id) not in completed_pairs
            ]
            if not group_pairs:
                if seed_policy == LEGACY_SEED_POLICY:
                    for _ in range(n_permutations):
                        rng_master.randint(0, 2**31 - 1)
                continue

        results_before = len(results)
        element = group_pairs[0][0]
        interval = Interval(
            chromosome=spec.chromosome,
            start=spec.interval_start,
            end=spec.interval_start + spec.context_window,
        )

        # --- Extract reference sequence ---
        try:
            ref_seq = fasta_extractor.extract(interval)
        except ValueError:
            for elem, gene in group_pairs:
                gene_ti = _gene_track_indices(gene)
                perturbation = localized_perturbations.get(_pair_key(elem, gene))
                results.append(
                    _make_score(
                        element=elem, gene=gene,
                        mean_lfc=unscored_value, std_lfc=unscored_value, n_permutations=0,
                        context_window=spec.context_window, is_within_context=False,
                        track_indices=gene_ti,
                        perturbation_condition=perturbation_condition,
                        perturbation=perturbation,
                        failure_reason="sequence_extract_failed",
                    )
                )
            new_group = results[results_before:]
            if new_group:
                batch.extend(new_group)
                groups_since_checkpoint += 1
            if checkpoint_callback and checkpoint_every > 0 and groups_since_checkpoint >= checkpoint_every:
                checkpoint_callback(batch)
                batch = []
                groups_since_checkpoint = 0
            continue

        actual_len = min(len(ref_seq), max(0, spec.context_window - spec.pad_left))
        extracted_actual_len = actual_len
        real_start = spec.pad_left
        real_end = spec.pad_left + actual_len
        ref_seq = pad_sequence(ref_seq, spec.context_window, pad_left=spec.pad_left)
        out_of_real_sequence = [
            (elem, gene)
            for elem, gene in group_pairs
            if not (
                real_start <= elem.start - spec.interval_start + spec.pad_left
                and elem.end - spec.interval_start + spec.pad_left <= real_end
            )
        ]
        if out_of_real_sequence:
            out_keys = {_pair_key(elem, gene) for elem, gene in out_of_real_sequence}
            kept_pairs = [
                (elem, gene)
                for elem, gene in group_pairs
                if _pair_key(elem, gene) not in out_keys
            ]
            for elem, gene in out_of_real_sequence:
                gene_ti = _gene_track_indices(gene)
                perturbation = localized_perturbations.get(_pair_key(elem, gene))
                results.append(
                    _make_score(
                        element=elem, gene=gene,
                        mean_lfc=unscored_value, std_lfc=unscored_value, n_permutations=0,
                        context_window=spec.context_window, is_within_context=False,
                        track_indices=gene_ti,
                        perturbation_condition=perturbation_condition,
                        perturbation=perturbation,
                        failure_reason="out_of_context",
                    )
                )
            group_pairs = kept_pairs
            if not group_pairs:
                new_group = results[results_before:]
                if new_group:
                    batch.extend(new_group)
                    groups_since_checkpoint += 1
                if checkpoint_callback and checkpoint_every > 0 and groups_since_checkpoint >= checkpoint_every:
                    checkpoint_callback(batch)
                    batch = []
                    groups_since_checkpoint = 0
                continue
            element = group_pairs[0][0]
        native_ref_seq = ref_seq
        reference_changed_bp: int | None = None
        ref_sequence_sha256: str | None = None
        if interval_mode and perturbation_as_reference:
            group_perturbation = localized_perturbations.get(
                _pair_key(element, group_pairs[0][1])
            )
            if seed_policy == STABLE_SEED_POLICY:
                if group_perturbation is None:
                    raise ValueError(f"Missing stable perturbation for {spec.stable_pair_id}")
                reference_seed_value = group_perturbation.reference_shuffle_seed
                if reference_seed_value is None:
                    raise ValueError(
                        f"Missing reference shuffle seed for {spec.stable_pair_id}"
                    )
                expected_reference_seed = reference_shuffle_seed(
                    seed,
                    spec.stable_pair_id,
                    group_perturbation.feature_class or "",
                    group_perturbation.spatial_range or "",
                    group_perturbation.background_replicate or 0,
                )
                if reference_seed_value != expected_reference_seed:
                    raise ValueError(
                        f"Reference shuffle seed mismatch for {spec.stable_pair_id}: "
                        f"manifest={reference_seed_value}, expected={expected_reference_seed}"
                    )
                ref_rng = random.Random(reference_seed_value)
                ref_seq = permute_intervals_with_engine(
                    ref_seq,
                    spec.perturbation_signature,
                    ref_rng,
                    shuffle_mode,
                    shuffle_engine,
                )
            else:
                ref_rng = random.Random(rng_master.randint(0, 2**31 - 1))
                ref_seq = permute_intervals(
                    ref_seq, spec.perturbation_signature, ref_rng, shuffle_mode
                )
        elif compact_mode and perturbation_as_reference:
            compact_perturbation = localized_perturbations.get(_pair_key(element, group_pairs[0][1]))
            if compact_perturbation is None:
                raise ValueError(f"Missing compact perturbation for {element.element_id}")
            ref_seq = apply_compact_perturbation(ref_seq, compact_perturbation)
        if seed_policy == STABLE_SEED_POLICY:
            reference_changed_bp = sum(
                before != after for before, after in zip(native_ref_seq, ref_seq)
            )
            ref_sequence_sha256 = hashlib.sha256(ref_seq.encode()).hexdigest()
        element_rel_center = element.center - spec.interval_start + spec.pad_left

        # --- Reference forward pass (multi-track slice) ---
        try:
            ref_tracks_cpu = run_model_batch(
                model,
                [ref_seq],
                device,
                track_indices=union_indices,
                head=prediction_target.head,
                resolution=prediction_target.resolution,
            ).cpu()  # (1, seq_len, n_union)
        except (torch.cuda.OutOfMemoryError, RuntimeError) as exc:
            if not _is_cuda_recoverable(exc):
                raise
            print(f"Warning: ref forward pass failed for {element.element_id}: {type(exc).__name__}: {exc}", flush=True)
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            for elem, gene in group_pairs:
                gene_ti = _gene_track_indices(gene)
                perturbation = localized_perturbations.get(_pair_key(elem, gene))
                results.append(
                    _make_score(
                        element=elem, gene=gene,
                        mean_lfc=unscored_value, std_lfc=unscored_value, n_permutations=0,
                        context_window=spec.context_window, is_within_context=False,
                        track_indices=gene_ti,
                        perturbation_condition=perturbation_condition,
                        perturbation=perturbation,
                        failure_reason="model_failed",
                    )
                )
            new_group = results[results_before:]
            if new_group:
                batch.extend(new_group)
                groups_since_checkpoint += 1
            if checkpoint_callback and checkpoint_every > 0 and groups_since_checkpoint >= checkpoint_every:
                checkpoint_callback(batch)
                batch = []
                groups_since_checkpoint = 0
            continue

        # --- Pre-compute target masks/weights and reference sums per gene ---
        actual_len = interval.end - interval.start
        model_seq_len = ref_tracks_cpu.shape[1]
        ref_mat = ref_tracks_cpu[0]  # (seq_len, n_union)

        gene_masks_all: list[_GeneMask] = []
        detail_pairs: dict[int, tuple[Element, Gene]] = {}

        for pair_idx, (elem, gene) in enumerate(group_pairs):
            gene_ti = _gene_track_indices(gene)
            gene_positions = [idx_to_pos[ti] for ti in gene_ti]

            promoter_region: PromoterRegion | None = None
            try:
                if prediction_target.mode == RNA_EXONS:
                    target_mask_raw = annotation.get_exon_mask(
                        gene.gene_id,
                        interval,
                        resolution=1,
                        seq_length=actual_len,
                        device=torch.device("cpu"),
                    )
                    target_mask = align_exon_mask_for_padding(
                        target_mask_raw,
                        actual_len=actual_len,
                        seq_length=model_seq_len,
                        pad_left=spec.pad_left,
                    )
                else:
                    promoter_region = resolve_promoter_region(
                        gene,
                        chrom_size=chrom_sizes[gene.chromosome],
                        upstream_bp=prediction_target.promoter_upstream_bp,
                        downstream_bp=prediction_target.promoter_downstream_bp,
                        tss_source=prediction_target.tss_source,
                    )
                    weights = promoter_bin_weights(
                        promoter_region,
                        interval_start=interval.start,
                        actual_len=extracted_actual_len,
                        sequence_length=spec.context_window,
                        pad_left=spec.pad_left,
                        resolution=prediction_target.resolution,
                    )
                    target_mask = torch.tensor(weights, dtype=torch.float32)
            except Exception as exc:
                print(
                    f"Warning: target mask failed for gene {gene.gene_id}: {exc}",
                    flush=True,
                )
                gene_masks_all.append(_GeneMask(
                    pair_idx=pair_idx, mask_f=None,
                    ref_sums=[], gene_positions=gene_positions,
                    gene_track_indices=gene_ti,
                    ref_log2_sum=None,
                    promoter_region=promoter_region,
                ))
                continue

            if not target_mask.any():
                gene_masks_all.append(_GeneMask(
                    pair_idx=pair_idx, mask_f=None,
                    ref_sums=[], gene_positions=gene_positions,
                    gene_track_indices=gene_ti,
                    ref_log2_sum=None,
                    promoter_region=promoter_region,
                ))
                continue

            mask_f = target_mask.float()
            ref_sums = [(ref_mat[:, pos] * mask_f).sum().item() for pos in gene_positions]
            ref_log2_sum = (
                sum(math.log2(rs + EPS) for rs in ref_sums) / len(ref_sums)
                if ref_sums else None
            )

            gene_masks_all.append(_GeneMask(
                pair_idx=pair_idx, mask_f=mask_f,
                ref_sums=ref_sums, gene_positions=gene_positions,
                gene_track_indices=gene_ti,
                ref_log2_sum=ref_log2_sum,
                reference_target_sum=(
                    sum(ref_sums) / len(ref_sums) if ref_sums else None
                ),
                promoter_region=promoter_region,
            ))
            detail_pairs[pair_idx] = (elem, gene)

        del ref_tracks_cpu, ref_mat

        # --- Streaming permutation loop ---
        gene_masks_valid = [gm for gm in gene_masks_all if gm.mask_f is not None]
        gene_track_sums: dict[int, list[float]] = {
            gm.pair_idx: [0.0] * len(gm.gene_positions) for gm in gene_masks_valid
        }
        gene_alt_log2_sums: dict[int, list[float]] = {
            gm.pair_idx: [0.0] * len(gm.gene_positions) for gm in gene_masks_valid
        }
        gene_perm_lfcs: dict[int, list[float]] = {
            gm.pair_idx: [] for gm in gene_masks_valid
        }

        if score_reference_only:
            for gm in gene_masks_all:
                pair_idx = gm.pair_idx
                elem, gene = group_pairs[pair_idx]
                perturbation = localized_perturbations.get(_pair_key(elem, gene))
                if gm.mask_f is None or gm.ref_log2_sum is None:
                    results.append(_make_score(
                        element=elem, gene=gene,
                        mean_lfc=unscored_value, std_lfc=unscored_value, n_permutations=0,
                        context_window=spec.context_window, is_within_context=False,
                        track_indices=gm.gene_track_indices,
                        perturbation_condition=perturbation_condition,
                        perturbation=perturbation,
                        failure_reason="missing_exon_mask",
                        ref_log2_sum=gm.ref_log2_sum,
                        reference_target_sum=gm.reference_target_sum,
                        promoter_region=gm.promoter_region,
                    ))
                else:
                    results.append(_make_score(
                        element=elem, gene=gene,
                        mean_lfc=float("nan"),
                        std_lfc=float("nan"),
                        n_permutations=0,
                        context_window=spec.context_window,
                        is_within_context=True,
                        track_indices=gm.gene_track_indices,
                        perturbation_condition=perturbation_condition,
                        perturbation=perturbation,
                        failure_reason="scored_ref_only",
                        ref_log2_sum=gm.ref_log2_sum,
                        reference_target_sum=gm.reference_target_sum,
                        promoter_region=gm.promoter_region,
                        mean_alt_log2_sum=None,
                        ref_sequence_sha256=ref_sequence_sha256,
                        reference_changed_bp=reference_changed_bp,
                    ))
            new_group = results[results_before:]
            if new_group:
                batch.extend(new_group)
                groups_since_checkpoint += 1
            groups_processed += 1
            if groups_processed <= 10 or groups_processed % 100 == 0:
                _report_memory(f"after group {groups_processed} (tier={spec.context_window // 1024}kb)")
            if checkpoint_callback and checkpoint_every > 0 and groups_since_checkpoint >= checkpoint_every:
                checkpoint_callback(batch)
                batch = []
                groups_since_checkpoint = 0
            continue

        # Determine tier-adaptive batch size cascade
        batch_sizes = [bs for bs in _batch_sizes_for_tier(spec.context_window) if bs <= permute_batch_size]
        if not batch_sizes:
            batch_sizes = [1]
        current_bs_idx = 0
        current_batch_size = batch_sizes[current_bs_idx]

        perms_processed = 0
        fatal_failure = False
        generated_focal_seeds: list[int] = []
        focal_sequence_sha256s: list[str] = []
        focal_changed_bp: list[int] = []

        while perms_processed < n_permutations and not fatal_failure:
            n_remaining = n_permutations - perms_processed
            bs = min(current_batch_size, n_remaining)
            perm_seqs: list[str] = []
            for batch_index in range(bs):
                permutation_index = perms_processed + batch_index
                if seed_policy == STABLE_SEED_POLICY:
                    focal_seed_value = focal_permutation_seed(
                        seed, spec.stable_pair_id, permutation_index
                    )
                else:
                    focal_seed_value = rng_master.randint(0, 2**31 - 1)
                rng = random.Random(focal_seed_value)
                if interval_mode and not perturbation_as_reference:
                    if seed_policy == STABLE_SEED_POLICY:
                        permuted = permute_intervals_with_engine(
                            ref_seq,
                            spec.perturbation_signature,
                            rng,
                            shuffle_mode,
                            shuffle_engine,
                        )
                    else:
                        permuted = permute_intervals(
                            ref_seq, spec.perturbation_signature, rng, shuffle_mode
                        )
                else:
                    if seed_policy == STABLE_SEED_POLICY:
                        permuted = permute_interval_with_engine(
                            ref_seq,
                            element_rel_center,
                            permute_width,
                            rng,
                            shuffle_mode,
                            shuffle_engine,
                        )
                    else:
                        permuted = permute_interval(
                            ref_seq,
                            element_rel_center,
                            permute_width,
                            rng,
                            shuffle_mode,
                        )
                perm_seqs.append(permuted)
                if seed_policy == STABLE_SEED_POLICY:
                    generated_focal_seeds.append(focal_seed_value)
                    focal_sequence_sha256s.append(
                        hashlib.sha256(permuted.encode()).hexdigest()
                    )
                    focal_changed_bp.append(
                        sum(before != after for before, after in zip(ref_seq, permuted))
                    )

            # Forward pass with fallback
            alt_tracks_cpu = None
            try:
                alt_tracks_cpu = run_model_batch(
                    model,
                    perm_seqs,
                    device,
                    track_indices=union_indices,
                    head=prediction_target.head,
                    resolution=prediction_target.resolution,
                ).cpu()  # (bs, seq_len, n_union)
            except (torch.cuda.OutOfMemoryError, RuntimeError) as exc:
                if not _is_cuda_recoverable(exc):
                    raise
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()
                # Try smaller batch sizes
                if current_bs_idx + 1 < len(batch_sizes):
                    current_bs_idx += 1
                    current_batch_size = batch_sizes[current_bs_idx]
                    # Fall back to single-sequence processing of already-generated seqs
                    for seq_idx, seq in enumerate(perm_seqs):
                        try:
                            chunk = run_model_batch(
                                model,
                                [seq],
                                device,
                                track_indices=union_indices,
                                head=prediction_target.head,
                                resolution=prediction_target.resolution,
                            ).cpu()  # (1, seq_len, n_union)
                        except (torch.cuda.OutOfMemoryError, RuntimeError) as inner_exc:
                            if not _is_cuda_recoverable(inner_exc):
                                raise
                            print(
                                f"Warning: permutation failed for {element.element_id} "
                                f"at batch_size=1: {inner_exc}", flush=True,
                            )
                            fatal_failure = True
                            break
                        _reduce_permutation_batch(
                            chunk, gene_masks_valid,
                            gene_track_sums, gene_alt_log2_sums, gene_perm_lfcs,
                            detail_writer, detail_pairs if detail_writer else None,
                            perms_processed + seq_idx,
                        )
                        del chunk
                    perms_processed += len(perm_seqs)
                    continue
                else:
                    print(
                        f"Warning: all batch sizes exhausted for {element.element_id}, "
                        f"skipping remaining permutations", flush=True,
                    )
                    remaining = n_permutations - perms_processed - len(perm_seqs)
                    if seed_policy == LEGACY_SEED_POLICY:
                        for _ in range(remaining):
                            rng_master.randint(0, 2**31 - 1)
                    fatal_failure = True
                    break

            if alt_tracks_cpu is not None:
                _reduce_permutation_batch(
                    alt_tracks_cpu, gene_masks_valid,
                    gene_track_sums, gene_alt_log2_sums, gene_perm_lfcs,
                    detail_writer, detail_pairs if detail_writer else None,
                    perms_processed,
                )
                del alt_tracks_cpu
                perms_processed += bs

        if torch.cuda.is_available():
            torch.cuda.empty_cache()

        # --- Emit results per gene ---
        for gm in gene_masks_all:
            pair_idx = gm.pair_idx
            elem, gene = group_pairs[pair_idx]
            perturbation = localized_perturbations.get(_pair_key(elem, gene))

            if gm.mask_f is None:
                results.append(_make_score(
                    element=elem, gene=gene,
                    mean_lfc=unscored_value, std_lfc=unscored_value, n_permutations=0,
                    context_window=spec.context_window, is_within_context=False,
                    track_indices=gm.gene_track_indices,
                    perturbation_condition=perturbation_condition,
                    perturbation=perturbation,
                    failure_reason="missing_exon_mask",
                    ref_log2_sum=gm.ref_log2_sum,
                    reference_target_sum=gm.reference_target_sum,
                    promoter_region=gm.promoter_region,
                ))
                continue

            perm_lfcs = gene_perm_lfcs.get(pair_idx, [])
            track_sums = gene_track_sums.get(pair_idx, [])
            alt_log2_sums = gene_alt_log2_sums.get(pair_idx, [])
            count = len(perm_lfcs)

            if count == 0:
                results.append(_make_score(
                    element=elem, gene=gene,
                    mean_lfc=unscored_value, std_lfc=unscored_value, n_permutations=0,
                    context_window=spec.context_window, is_within_context=False,
                    track_indices=gm.gene_track_indices,
                    perturbation_condition=perturbation_condition,
                    perturbation=perturbation,
                    failure_reason="model_failed",
                    ref_log2_sum=gm.ref_log2_sum,
                    reference_target_sum=gm.reference_target_sum,
                    promoter_region=gm.promoter_region,
                ))
            else:
                mean_lfc = sum(perm_lfcs) / count
                if count > 1:
                    variance = sum((x - mean_lfc) ** 2 for x in perm_lfcs) / (count - 1)
                    std_lfc = math.sqrt(variance)
                else:
                    std_lfc = 0.0
                track_mean_lfcs = [s / count for s in track_sums]
                mean_alt_log2_sum = (
                    sum(s / count for s in alt_log2_sums) / len(alt_log2_sums)
                    if alt_log2_sums else None
                )

                results.append(_make_score(
                    element=elem, gene=gene,
                    mean_lfc=mean_lfc,
                    std_lfc=std_lfc,
                    n_permutations=count,
                    context_window=spec.context_window,
                    is_within_context=True,
                    track_indices=gm.gene_track_indices,
                    track_mean_lfcs=track_mean_lfcs,
                    perm_mean_lfcs=list(perm_lfcs),
                    perturbation_condition=perturbation_condition,
                    perturbation=perturbation,
                    ref_log2_sum=gm.ref_log2_sum,
                    reference_target_sum=gm.reference_target_sum,
                    promoter_region=gm.promoter_region,
                    mean_alt_log2_sum=mean_alt_log2_sum,
                    focal_permutation_seeds=generated_focal_seeds[:count],
                    ref_sequence_sha256=ref_sequence_sha256,
                    focal_sequence_sha256s=focal_sequence_sha256s[:count],
                    reference_changed_bp=reference_changed_bp,
                    focal_changed_bp=focal_changed_bp[:count],
                ))

        # Checkpoint: collect newly added results for this group
        new_group = results[results_before:]
        if new_group:
            batch.extend(new_group)
            groups_since_checkpoint += 1
        groups_processed += 1
        if groups_processed <= 10 or groups_processed % 100 == 0:
            _report_memory(f"after group {groups_processed} (tier={spec.context_window // 1024}kb)")
        if checkpoint_callback and checkpoint_every > 0 and groups_since_checkpoint >= checkpoint_every:
            checkpoint_callback(batch)
            batch = []
            groups_since_checkpoint = 0

    # Flush any remaining batch
    if checkpoint_callback and batch:
        checkpoint_callback(batch)

    return results


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

def _compute_score_oriented(mean_lfc: float) -> float:
    """Return analysis-ready oriented score: ``-mean_lfc`` with NaN preserved.

    Real ref/alt cancellation produces ``mean_lfc == 0`` with
    ``is_within_context=True`` / ``failure_reason="scored"``; that 0 is a real
    score and is preserved as a plain ``0.0`` (no signed zero in output).
    Out-of-context zero fill (``is_within_context=False``) also maps to ``0``
    but is masked downstream by ``is_within_context`` + ``failure_reason``.
    NaN-imputed out-of-context rows propagate NaN.
    """
    if isinstance(mean_lfc, float) and math.isnan(mean_lfc):
        return float("nan")
    if mean_lfc == 0.0:
        return 0.0
    return -mean_lfc


def scores_to_dataframe(
    scores: list[VariantScore],
    track_mode: TrackMode,
    track_config: str,
    center_strategy: CenterStrategy,
    shuffle_mode: ShuffleMode,
    cell_type_name: str,
    permute_width: int = DEFAULT_PERMUTE_WIDTH,
    seed: int = 42,
    single_track_info: TrackInfo | None = None,
    fixed_context: int | None = None,
    prediction_target: PredictionTarget | None = None,
    chrom_sizes: dict[str, int] | None = None,
    seed_policy: SeedPolicy = LEGACY_SEED_POLICY,
    shuffle_engine: ShuffleEngine = AUTO_SHUFFLE_ENGINE,
) -> pd.DataFrame:
    if prediction_target is None:
        prediction_target = build_prediction_target(
            target_mode=RNA_EXONS,
            metadata_path=None,
            ontology_curie=K562_ONTOLOGY_CURIE,
            transform="log2",
        )
    fixed_context_value = fixed_context if fixed_context is not None else ""
    include_perturbation_columns = any(
        score.perturbation_condition is not None or score.bp_perturbed is not None
        for score in scores
    )
    include_compact_columns = any(
        score.compact_spec_schema is not None or score.shuffle_kind is not None
        for score in scores
    )
    include_stable_seed_columns = seed_policy == STABLE_SEED_POLICY
    include_task9_columns = any(score.pair_id is not None for score in scores)

    def _blank_if_none(value):
        return "" if value is None else value

    rows = []
    for score in scores:
        promoter_region = score.promoter_region
        if (
            promoter_region is None
            and prediction_target.mode == PROMOTER_H3K27AC
            and chrom_sizes is not None
        ):
            promoter_region = resolve_promoter_region(
                score.gene,
                chrom_size=chrom_sizes[score.gene.chromosome],
                upstream_bp=prediction_target.promoter_upstream_bp,
                downstream_bp=prediction_target.promoter_downstream_bp,
                tss_source=prediction_target.tss_source,
            )
        target_track = prediction_target.track
        row = {
            "chr": score.element.chromosome,
            "start": score.element.start,
            "end": score.element.end,
            "element_id": score.element.element_id,
            "TargetGene": score.gene.gene_name,
            "TargetGeneEnsemblID": score.gene.gene_id,
            "gene_chr": score.gene.chromosome,
            "gene_start": score.gene.start,
            "gene_end": score.gene.end,
            "gene_midpoint": score.gene.midpoint,
            "gene_strand": score.gene.strand,
            "distance": abs(score.element.center - score.gene.midpoint),
            "CellType": cell_type_name,
            "track_mode": track_mode,
            "track_config": track_config,
            "track_indices": ",".join(str(i) for i in score.track_indices),
            "center_strategy": center_strategy,
            "shuffle_mode": shuffle_mode,
            "permute_width": permute_width,
            "seed": seed,
            "context_window": score.context_window,
            "fixed_context": fixed_context_value,
            "mean_lfc": score.mean_lfc,
            "score_oriented": _compute_score_oriented(score.mean_lfc),
            "ref_log2_sum": score.ref_log2_sum,
            "mean_alt_log2_sum": score.mean_alt_log2_sum,
            "std_lfc": score.std_lfc,
            "n_permutations": score.n_permutations,
            "is_within_context": score.is_within_context,
            "failure_reason": score.failure_reason,
            "track_mean_lfcs": ",".join(f"{v:.6f}" for v in score.track_mean_lfcs) if score.track_mean_lfcs else "",
            "perm_mean_lfcs": ",".join(f"{v:.6f}" for v in score.perm_mean_lfcs) if score.perm_mean_lfcs else "",
            "target_mode": prediction_target.mode,
            "target_head": prediction_target.head,
            "target_resolution": prediction_target.resolution,
            "target_aggregation": prediction_target.aggregation,
            "target_transform": prediction_target.transform,
            "target_epsilon": prediction_target.epsilon,
            "target_track_index": (
                target_track.track_index if target_track is not None else ""
            ),
            "target_track_ontology_curie": (
                target_track.ontology_curie if target_track is not None else ""
            ),
            "target_track_biosample_name": (
                target_track.biosample_name if target_track is not None else ""
            ),
            "target_track_assay_title": (
                target_track.assay_title if target_track is not None else ""
            ),
            "target_track_histone_mark": (
                target_track.histone_mark if target_track is not None else ""
            ),
            "target_track_data_source": (
                target_track.data_source if target_track is not None else ""
            ),
            "reference_target_sum": score.reference_target_sum,
        }
        if promoter_region is not None:
            row.update(promoter_region.output_metadata())
        else:
            row.update({
                "tss_coordinate": "",
                "tss_source": prediction_target.tss_source,
                "promoter_upstream_bp": "",
                "promoter_downstream_bp": "",
                "promoter_unclipped_start": "",
                "promoter_unclipped_end": "",
                "promoter_start": "",
                "promoter_end": "",
                "promoter_clipped_bp": "",
            })
        if include_perturbation_columns:
            row.update({
                "perturbation_condition": _blank_if_none(score.perturbation_condition),
                "n_intervals_perturbed": _blank_if_none(score.n_intervals_perturbed),
                "bp_perturbed": _blank_if_none(score.bp_perturbed),
                "internal_bp_available": _blank_if_none(score.internal_bp_available),
                "internal_bp_perturbed": _blank_if_none(score.internal_bp_perturbed),
                "n_ctcf_internal": _blank_if_none(score.n_ctcf_internal),
                "n_ctcf_external": _blank_if_none(score.n_ctcf_external),
                "n_ctcf_perturbed": _blank_if_none(score.n_ctcf_perturbed),
                "ctcf_bp_internal": _blank_if_none(score.ctcf_bp_internal),
                "ctcf_bp_external": _blank_if_none(score.ctcf_bp_external),
                "ctcf_bp_perturbed": _blank_if_none(score.ctcf_bp_perturbed),
                "ctcf_score_sum": _blank_if_none(score.ctcf_score_sum),
                "ctcf_score_max": _blank_if_none(score.ctcf_score_max),
                "ctcf_strand_plus": _blank_if_none(score.ctcf_strand_plus),
                "ctcf_strand_minus": _blank_if_none(score.ctcf_strand_minus),
                "protected_element_start": _blank_if_none(score.protected_element_start),
                "protected_element_end": _blank_if_none(score.protected_element_end),
                "protected_gene_start": _blank_if_none(score.protected_gene_start),
                "protected_gene_end": _blank_if_none(score.protected_gene_end),
            })
        if include_task9_columns:
            row.update({
                "pair_id": _blank_if_none(score.pair_id),
                "feature_class": _blank_if_none(score.feature_class),
                "spatial_range": _blank_if_none(score.spatial_range),
                "mask_condition": _blank_if_none(score.mask_condition),
                "identity_perturbation": _blank_if_none(score.identity_perturbation),
                "mask_bp": _blank_if_none(score.mask_bp),
                "actual_mask_bp": _blank_if_none(score.actual_mask_bp),
                "translated_mask_bp": _blank_if_none(score.translated_mask_bp),
                "translated_offset": _blank_if_none(score.translated_offset),
                "translation_seed": _blank_if_none(score.translation_seed),
                "control_replicate": _blank_if_none(score.control_replicate),
                "background_replicate": _blank_if_none(score.background_replicate),
                "reference_shuffle_seed": _blank_if_none(score.reference_shuffle_seed),
                "seed_policy_version": _blank_if_none(score.seed_policy_version),
                "manifest_schema": _blank_if_none(score.manifest_schema),
                "feature_control_intersection_bp": _blank_if_none(
                    score.feature_control_intersection_bp
                ),
                "feature_control_jaccard": _blank_if_none(
                    score.feature_control_jaccard
                ),
            })
        if include_stable_seed_columns:
            row.update({
                "seed_policy": seed_policy,
                "shuffle_engine": shuffle_engine,
                "focal_permutation_seeds": json.dumps(
                    score.focal_permutation_seeds, separators=(",", ":")
                ),
                "ref_sequence_sha256": _blank_if_none(score.ref_sequence_sha256),
                "focal_sequence_sha256s": json.dumps(
                    score.focal_sequence_sha256s, separators=(",", ":")
                ),
                "reference_changed_bp": _blank_if_none(score.reference_changed_bp),
                "focal_changed_bp": json.dumps(
                    score.focal_changed_bp, separators=(",", ":")
                ),
            })
        if include_compact_columns:
            row.update({
                "source_chr": _blank_if_none(score.source_chr),
                "source_start": _blank_if_none(score.source_start),
                "source_end": _blank_if_none(score.source_end),
                "perturbation_layout": _blank_if_none(score.perturbation_layout),
                "perturbation_fraction": _blank_if_none(score.perturbation_fraction),
                "perturbation_block_size": _blank_if_none(score.perturbation_block_size),
                "selected_bp_target": _blank_if_none(score.selected_bp_target),
                "shuffle_kind": _blank_if_none(score.shuffle_kind),
                "compact_spec_schema": _blank_if_none(score.compact_spec_schema),
                "selection_seed": _blank_if_none(score.selection_seed),
            })
        # Backward-compatible columns for single-track mode
        if (
            prediction_target.mode == RNA_EXONS
            and track_mode == "single"
            and single_track_info is not None
        ):
            row["track_index"] = single_track_info.index
            row["track_strand"] = single_track_info.strand
            row["track_assay_title"] = single_track_info.assay_title
        rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# File-level orchestration
# ---------------------------------------------------------------------------


def score_from_files(
    model_path: str | Path,
    fasta_path: str | Path,
    annotation_path: str | Path,
    metadata_path: str | Path | None,
    pairs_file: str | Path,
    output_path: str | Path | None,
    track_mode: TrackMode,
    single_track_index: int | None,
    center_strategy: CenterStrategy,
    shuffle_mode: ShuffleMode,
    n_permutations: int,
    permute_width: int,
    permute_batch_size: int,
    device: str,
    seed: int,
    ontology_curie: str,
    cell_type_name: str,
    checkpoint_every: int = 50,
    lfc_detail_output: str | Path | None = None,
    custom_track_indices: list[int] | None = None,
    fixed_context: int | None = None,
    allow_stale_checkpoint_delete: bool = False,
    perturbation_intervals: str | Path | None = None,
    perturbation_condition: str | None = None,
    interval_detail_output: str | Path | None = None,
    perturbation_as_reference: bool = False,
    score_reference_only: bool = False,
    compact_perturbation_spec: str | Path | None = None,
    target_mode: str = RNA_EXONS,
    target_track_index: int | None = None,
    promoter_upstream_bp: int | None = None,
    promoter_downstream_bp: int | None = None,
    seed_policy: SeedPolicy = LEGACY_SEED_POLICY,
    shuffle_engine: ShuffleEngine = AUTO_SHUFFLE_ENGINE,
    context_flank_bp: int = 0,
    require_nonempty_mask: bool = False,
) -> pd.DataFrame:
    if context_flank_bp < 0 or (
        context_flank_bp
        and (center_strategy != "midpoint" or fixed_context is not None)
    ):
        raise ValueError(
            "context_flank_bp requires nonnegative padding and adaptive midpoint centering"
        )
    if require_nonempty_mask and not perturbation_as_reference:
        raise ValueError("require_nonempty_mask requires perturbation-as-reference")
    if seed_policy == STABLE_SEED_POLICY and shuffle_engine != INREPO_SHUFFLE_ENGINE:
        raise ValueError(
            "--seed-policy stable-pair-v1 requires "
            "--shuffle-engine inrepo-altschul"
        )
    if perturbation_intervals is not None and compact_perturbation_spec is not None:
        raise ValueError("--perturbation-intervals and --compact-perturbation-spec are mutually exclusive")
    if perturbation_intervals is not None:
        if perturbation_condition is None:
            raise ValueError("--perturbation-condition is required when --perturbation-intervals is set")
        if fixed_context is not None:
            raise ValueError("--fixed-context is incompatible with --perturbation-intervals")
    if compact_perturbation_spec is not None:
        if perturbation_condition is None:
            raise ValueError("--perturbation-condition is required when --compact-perturbation-spec is set")
        if fixed_context is not None:
            raise ValueError("--fixed-context is incompatible with --compact-perturbation-spec")
        if not perturbation_as_reference:
            raise ValueError("--compact-perturbation-spec currently requires --perturbation-as-reference")
    if perturbation_as_reference and perturbation_intervals is None and compact_perturbation_spec is None:
        raise ValueError("--perturbation-as-reference requires --perturbation-intervals or --compact-perturbation-spec")
    if (
        score_reference_only
        and (perturbation_intervals is not None or compact_perturbation_spec is not None)
        and not perturbation_as_reference
    ):
        raise ValueError(
            "--score-reference-only with a perturbation manifest requires "
            "--perturbation-as-reference"
        )
    if score_reference_only:
        n_permutations = 0

    prediction_target = build_prediction_target(
        target_mode=target_mode,
        metadata_path=metadata_path,
        ontology_curie=ontology_curie,
        transform="log2",
        target_track_index=target_track_index,
        promoter_upstream_bp=promoter_upstream_bp,
        promoter_downstream_bp=promoter_downstream_bp,
    )
    chrom_sizes = load_chrom_sizes(fasta_path)
    print(
        f"Prediction target: mode={prediction_target.mode}, "
        f"head={prediction_target.head}, resolution={prediction_target.resolution}"
    )

    # --- Validate track configuration ---
    if prediction_target.mode == PROMOTER_H3K27AC:
        if single_track_index is not None or custom_track_indices:
            raise ValueError(
                "RNA --track-index/--track-indices are incompatible with "
                "promoter-h3k27ac; use --target-track-index"
            )
        if track_mode != "single":
            raise ValueError(
                "--track-mode must remain 'single' for promoter-h3k27ac"
            )
    elif track_mode == "single":
        if single_track_index is None:
            raise ValueError("--track-index is required when --track-mode is 'single'")
    elif track_mode == "custom":
        if not custom_track_indices:
            raise ValueError("--track-indices is required when --track-mode is 'custom'")
        if single_track_index is not None:
            raise ValueError(
                "--track-index must not be specified when --track-mode is 'custom'. "
                "Use --track-indices instead."
            )
        if metadata_path is None:
            raise ValueError(
                "--metadata is required for --track-mode 'custom' "
                "(needed to validate track indices)"
            )
    else:
        if single_track_index is not None:
            raise ValueError(
                f"--track-index must not be specified when --track-mode is '{track_mode}'. "
                f"Track indices are determined automatically by gene strand."
            )
        if metadata_path is None:
            raise ValueError(
                f"--metadata is required for --track-mode '{track_mode}' "
                f"(needed to validate track definitions)"
            )

    custom_track_info: dict[int, TrackInfo] | None = None
    if prediction_target.mode == RNA_EXONS and track_mode == "custom":
        custom_track_info = get_custom_track_info(
            metadata_path, ontology_curie, custom_track_indices
        )

    if prediction_target.mode == PROMOTER_H3K27AC:
        track_config = (
            f"{prediction_target.head}:{prediction_target.track.track_index}"
        )
    else:
        track_config = _track_config_string(
            track_mode, single_track_index, custom_track_indices
        )

    _report_memory("before model load")
    print(f"Loading model from {model_path}...")
    model = AlphaGenome.from_pretrained(str(model_path), device=device)
    model.eval()
    gc.collect()
    _report_memory("after model load")

    print("Loading annotation and sequence data...")
    fasta = FastaExtractor(str(fasta_path))
    annotation = GeneAnnotation(annotation_path)

    # Track setup and validation
    single_track_info: TrackInfo | None = None
    if prediction_target.mode == PROMOTER_H3K27AC:
        target_track = prediction_target.track
        print(
            f"Using validated target track {target_track.head}:"
            f"{target_track.track_index} ({target_track.biosample_name}, "
            f"{target_track.histone_mark}, {target_track.ontology_curie})"
        )
    elif track_mode == "single":
        single_track_info = get_selected_track_info(metadata_path, single_track_index, ontology_curie)
        print(
            f"Using single RNA-seq track "
            f"{single_track_info.index} (assay={single_track_info.assay_title}, strand={single_track_info.strand})"
        )
    elif track_mode == "custom":
        union = get_all_track_indices(track_mode, custom_track_indices=custom_track_indices)
        print(f"Using custom mode: union track indices = {union}")
        for track_idx in union:
            info = custom_track_info[track_idx]
            print(
                f"  Track {track_idx}: assay={info.assay_title}, "
                f"strand={info.strand}, ontology={info.ontology_curie}"
            )
        print("  Gene routing: unstranded tracks plus tracks matching target-gene strand")
    else:
        validate_multi_track_config(metadata_path, track_mode, ontology_curie)
        union = get_all_track_indices(track_mode)
        print(f"Using {track_mode} mode: union track indices = {union}")
        for strand in ("+", "-"):
            strand_tracks = MULTI_TRACK_DEFS[track_mode][strand]
            print(f"  {strand} strand genes: tracks {strand_tracks}")

    print("Loading element-gene pairs...")
    pairs = load_element_gene_pairs(pairs_file, annotation)
    print(f"  Loaded {len(pairs)} element-gene pairs")

    pair_perturbations: dict[tuple[str, int, int, str], RawPairPerturbation] | None = None
    compact_perturbations: dict[tuple[str, int, int, str], RawCompactPerturbation] | None = None
    perturbation_hash: str | None = None
    perturbation_path_for_metadata: str | None = None
    compact_hash: str | None = None
    compact_path_for_metadata: str | None = None
    if perturbation_intervals is not None:
        perturbation_path_for_metadata = str(Path(perturbation_intervals).resolve())
        print(f"Loading perturbation manifest {perturbation_intervals} condition={perturbation_condition}...")
        perturbation_hash = perturbation_manifest_hash(perturbation_intervals, perturbation_condition)
        pair_perturbations = load_pair_perturbations(perturbation_intervals, perturbation_condition)
        print(
            f"  Loaded perturbation definitions for {len(pair_perturbations)} pairs "
            f"(sha256={perturbation_hash[:12]}...)"
        )
    if compact_perturbation_spec is not None:
        compact_path_for_metadata = str(Path(compact_perturbation_spec).resolve())
        print(f"Loading compact perturbation spec {compact_perturbation_spec} condition={perturbation_condition}...")
        compact_hash = perturbation_manifest_hash(compact_perturbation_spec, perturbation_condition)
        compact_perturbations = load_compact_perturbations(compact_perturbation_spec, perturbation_condition)
        print(
            f"  Loaded compact perturbation definitions for {len(compact_perturbations)} pairs "
            f"(sha256={compact_hash[:12]}...)"
        )

    # --- Checkpointing setup ---
    checkpoint_path: Path | None = None
    completed_pairs: set[tuple[str, int, int, str]] | None = None
    checkpoint_callback = None
    use_checkpointing = checkpoint_every > 0 and output_path is not None

    if use_checkpointing:
        checkpoint_path = Path(str(output_path) + ".checkpoint.tsv")
        run_metadata_path = Path(str(output_path) + ".run.json")
        checkpoint_df: pd.DataFrame | None = None
        prior_checkpoint_columns: list[str] | None = None
        run_metadata = build_run_metadata(
            track_config=track_config,
            center_strategy=center_strategy,
            shuffle_mode=shuffle_mode,
            n_permutations=n_permutations,
            permute_width=permute_width,
            seed=seed,
            seed_policy=seed_policy,
            shuffle_engine=shuffle_engine,
            fixed_context=fixed_context,
            perturbation_intervals_path=perturbation_path_for_metadata,
            perturbation_condition=perturbation_condition,
            perturbation_manifest_sha256=perturbation_hash,
            perturbation_as_reference=perturbation_as_reference,
            score_reference_only=score_reference_only,
            compact_perturbation_spec_path=compact_path_for_metadata,
            compact_perturbation_spec_sha256=compact_hash,
            compact_perturbation_engine_version=compact_engine_version(compact_perturbations),
            target_metadata=prediction_target.run_metadata(),
        )
        if context_flank_bp or require_nonempty_mask:
            run_metadata.update(
                {
                    "context_flank_bp": context_flank_bp,
                    "require_nonempty_mask": require_nonempty_mask,
                    "neighborhood_geometry_sha256": hashlib.sha256(
                        (
                            Path(__file__).parent / "common/neighborhood_geometry.py"
                        ).read_bytes()
                    ).hexdigest(),
                    "pairs_sha256": hashlib.sha256(
                        Path(pairs_file).read_bytes()
                    ).hexdigest(),
                }
            )
        if seed_policy == STABLE_SEED_POLICY:
            run_metadata.update(
                {
                    "command": [str(arg) for arg in sys.argv],
                    "scorer_source_sha256": hashlib.sha256(
                        Path(__file__).read_bytes()
                    ).hexdigest(),
                    "model_path": str(Path(model_path).resolve()),
                    "fasta_path": str(Path(fasta_path).resolve()),
                    "annotation_path": str(Path(annotation_path).resolve()),
                    "metadata_path": (
                        str(Path(metadata_path).resolve()) if metadata_path else None
                    ),
                    "pairs_path": str(Path(pairs_file).resolve()),
                    "focal_seed_namespace": FOCAL_SEED_NAMESPACE,
                    "reference_seed_namespace": REFERENCE_SEED_NAMESPACE,
                }
            )

        if checkpoint_path.exists():
            try:
                checkpoint_df = pd.read_csv(checkpoint_path, sep="\t")
            except (pd.errors.ParserError, pd.errors.EmptyDataError):
                if allow_stale_checkpoint_delete:
                    print(
                        f"  WARNING: Checkpoint file {checkpoint_path.name} is corrupted. "
                        "Deleting because --allow-stale-checkpoint-delete was passed."
                    )
                    checkpoint_path.unlink()
                    if run_metadata_path.exists():
                        run_metadata_path.unlink()
                    checkpoint_df = None
                else:
                    raise RuntimeError(
                        f"Checkpoint file {checkpoint_path} is corrupted. Refusing to "
                        "delete it automatically. Move/delete it manually or rerun with "
                        "--allow-stale-checkpoint-delete to discard it."
                    )

            if checkpoint_df is not None and not checkpoint_df.empty:
                mismatches = checkpoint_mismatches_from_dataframe(checkpoint_df, run_metadata)
                if run_metadata_path.exists():
                    mismatches.extend(
                        checkpoint_mismatches_from_sidecar(run_metadata_path, run_metadata)
                    )
                else:
                    if context_flank_bp or require_nonempty_mask:
                        raise RuntimeError("Neighborhood checkpoint requires its run metadata sidecar")
                    print(
                        f"  WARNING: Checkpoint {checkpoint_path.name} has no "
                        f"{run_metadata_path.name} sidecar; using TSV metadata only."
                    )

                if mismatches:
                    print("  ERROR: Checkpoint config does not match current run:")
                    for m in mismatches:
                        print(f"    {m}")
                    if allow_stale_checkpoint_delete:
                        print(
                            "  Deleting stale checkpoint because "
                            "--allow-stale-checkpoint-delete was passed."
                        )
                        checkpoint_path.unlink()
                        if run_metadata_path.exists():
                            run_metadata_path.unlink()
                        checkpoint_df = None
                    else:
                        raise RuntimeError(
                            "Refusing to resume permutation checkpoint with mismatched "
                            "settings. Move/delete the checkpoint file or rerun with "
                            "--allow-stale-checkpoint-delete to discard it."
                        )

            if checkpoint_df is not None and not checkpoint_df.empty:
                prior_checkpoint_columns = list(checkpoint_df.columns)
                completed_pairs = set(
                    (str(c), int(s), int(e), str(g))
                    for c, s, e, g in zip(
                        checkpoint_df["chr"], checkpoint_df["start"],
                        checkpoint_df["end"], checkpoint_df["TargetGeneEnsemblID"],
                    )
                )
                print(
                    f"  Resuming from checkpoint: {len(completed_pairs)} pairs already scored "
                    f"({len(checkpoint_df)} rows in {checkpoint_path.name})"
                )
            else:
                print(f"  Checkpointing enabled: saving every {checkpoint_every} groups to {checkpoint_path.name}")
        else:
            print(f"  Checkpointing enabled: saving every {checkpoint_every} groups to {checkpoint_path.name}")

        if checkpoint_df is None or checkpoint_df.empty or not run_metadata_path.exists():
            write_run_metadata(run_metadata_path, run_metadata)

        def _flush_checkpoint(batch_scores: list[VariantScore]) -> None:
            if not batch_scores:
                return
            batch_df = scores_to_dataframe(
                batch_scores,
                track_mode=track_mode,
                track_config=track_config,
                center_strategy=center_strategy,
                shuffle_mode=shuffle_mode,
                cell_type_name=cell_type_name,
                permute_width=permute_width,
                seed=seed,
                single_track_info=single_track_info,
                fixed_context=fixed_context,
                prediction_target=prediction_target,
                chrom_sizes=chrom_sizes,
                seed_policy=seed_policy,
                shuffle_engine=shuffle_engine,
            )
            if prior_checkpoint_columns is not None:
                missing_columns = [
                    col for col in prior_checkpoint_columns if col not in batch_df.columns
                ]
                for col in missing_columns:
                    batch_df[col] = ""
                batch_df = batch_df.loc[:, prior_checkpoint_columns]
            write_header = not checkpoint_path.exists()
            batch_df.to_csv(
                checkpoint_path, sep="\t", index=False, mode="a", header=write_header
            )

        checkpoint_callback = _flush_checkpoint

    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    _report_memory("before scoring loop")
    print(
        f"Scoring with track_mode={track_mode}, center_strategy={center_strategy}, "
        f"shuffle_mode={shuffle_mode}, n_permutations={n_permutations}, "
        f"permute_width={permute_width}bp..."
    )

    # Open detail output file if requested (append mode for resume safety)
    detail_fh: IO | None = None
    detail_is_resume = False
    try:
        if lfc_detail_output is not None:
            detail_path = Path(lfc_detail_output)
            detail_is_resume = detail_path.exists() and detail_path.stat().st_size > 0 and bool(completed_pairs)
            detail_mode = "a" if detail_is_resume else "w"
            detail_fh = open(lfc_detail_output, detail_mode, newline="")
            if detail_is_resume:
                print(f"  Appending per-permutation per-track detail to {lfc_detail_output} (resume)")
            else:
                print(f"  Writing per-permutation per-track detail to {lfc_detail_output}")

        results = score_element_gene_pairs(
            model=model,
            pairs=pairs,
            fasta_extractor=fasta,
            annotation=annotation,
            track_mode=track_mode,
            single_track_index=single_track_index,
            center_strategy=center_strategy,
            n_permutations=n_permutations,
            permute_width=permute_width,
            shuffle_mode=shuffle_mode,
            permute_batch_size=permute_batch_size,
            device=device,
            seed=seed,
            completed_pairs=completed_pairs,
            checkpoint_callback=checkpoint_callback,
            checkpoint_every=checkpoint_every,
            detail_file=detail_fh,
            detail_write_header=not detail_is_resume,
            custom_track_indices=custom_track_indices,
            custom_track_info=custom_track_info,
            fixed_context=fixed_context,
            pair_perturbations=pair_perturbations,
            compact_perturbations=compact_perturbations,
            perturbation_condition=perturbation_condition,
            perturbation_as_reference=perturbation_as_reference,
            score_reference_only=score_reference_only,
            prediction_target=prediction_target,
            chrom_sizes=chrom_sizes,
            seed_policy=seed_policy,
            shuffle_engine=shuffle_engine,
            context_flank_bp=context_flank_bp,
            require_nonempty_mask=require_nonempty_mask,
        )
    finally:
        if detail_fh is not None:
            detail_fh.close()

    # --- Assemble final DataFrame ---
    if use_checkpointing and checkpoint_path.exists():
        df = pd.read_csv(checkpoint_path, sep="\t")
        if "score_oriented" not in df.columns and "mean_lfc" in df.columns:
            df.insert(
                df.columns.get_loc("mean_lfc") + 1,
                "score_oriented",
                df["mean_lfc"].map(_compute_score_oriented),
            )
            print(
                "  Legacy checkpoint missing score_oriented column; "
                "derived from -mean_lfc on load"
            )
        print(f"  Loaded {len(df)} total rows from checkpoint")
    else:
        df = scores_to_dataframe(
            scores=results,
            track_mode=track_mode,
            track_config=track_config,
            center_strategy=center_strategy,
            shuffle_mode=shuffle_mode,
            cell_type_name=cell_type_name,
            permute_width=permute_width,
            seed=seed,
            single_track_info=single_track_info,
            fixed_context=fixed_context,
            prediction_target=prediction_target,
            chrom_sizes=chrom_sizes,
            seed_policy=seed_policy,
            shuffle_engine=shuffle_engine,
        )

    df = merge_input_metadata(df, pairs_file)

    if interval_detail_output is not None:
        detail_cols = [
            col for col in [
                "chr", "start", "end", "element_id", "TargetGeneEnsemblID",
                "perturbation_condition", "context_window", "is_within_context",
                "failure_reason", "n_intervals_perturbed", "bp_perturbed",
                "internal_bp_available", "internal_bp_perturbed",
                "n_ctcf_internal", "n_ctcf_external", "n_ctcf_perturbed",
                "ctcf_bp_internal", "ctcf_bp_external", "ctcf_bp_perturbed",
                "ctcf_score_sum", "ctcf_score_max", "ctcf_strand_plus",
                "ctcf_strand_minus", "protected_element_start",
                "protected_element_end", "protected_gene_start",
                "protected_gene_end", "source_chr", "source_start", "source_end",
                "perturbation_layout", "perturbation_fraction",
                "perturbation_block_size", "selected_bp_target", "shuffle_kind",
                "compact_spec_schema", "selection_seed",
                "pair_id", "feature_class", "spatial_range", "mask_condition",
                "identity_perturbation", "mask_bp", "actual_mask_bp",
                "translated_mask_bp", "translated_offset", "translation_seed",
                "control_replicate", "background_replicate",
                "reference_shuffle_seed", "seed_policy_version",
                "manifest_schema", "feature_control_intersection_bp",
                "feature_control_jaccard", "seed_policy", "shuffle_engine",
                "focal_permutation_seeds", "ref_sequence_sha256",
                "focal_sequence_sha256s", "reference_changed_bp",
                "focal_changed_bp",
            ] if col in df.columns
        ]
        Path(interval_detail_output).parent.mkdir(parents=True, exist_ok=True)
        df[detail_cols].to_csv(interval_detail_output, sep="\t", index=False)
        print(f"Saved interval diagnostics to {interval_detail_output}")

    if output_path is not None:
        df.to_csv(output_path, sep="\t", index=False)
        print(f"Saved results to {output_path}")

    if checkpoint_path is not None and checkpoint_path.exists():
        checkpoint_path.unlink()
        print(f"  Removed checkpoint file {checkpoint_path.name}")

    fasta.close()
    return df


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser(
    description: str,
    default_n_permutations: int,
    default_shuffle_mode: ShuffleMode,
) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--model", required=True, help="Path to model weights")
    parser.add_argument("--fasta", required=True, help="Reference genome FASTA")
    parser.add_argument("--annotation", required=True, help="Gene annotations (parquet or GTF)")
    parser.add_argument("--metadata", default=None, help="Track metadata parquet (required for track validation and multi-track modes)")
    parser.add_argument("--pairs", required=True, help="Element-gene pairs TSV file")
    parser.add_argument("--output", required=True, help="Output TSV file")
    parser.add_argument(
        "--track-mode", choices=["single", "polyA-2track", "all-rna-3track", "custom"],
        default="single",
        help=(
            "Track averaging mode. 'single': score one track (requires --track-index). "
            "'polyA-2track': strand-aware 2-track average (K562: 571 + 119/390). "
            "'all-rna-3track': strand-aware 3-track average (K562: 571 + 119/390 + 120/391). "
            "'custom': strand-aware average across user-specified tracks "
            "(requires --track-indices). "
            "(default: single)"
        ),
    )
    parser.add_argument(
        "--track-index", type=int, default=None,
        help="Specific RNA-seq track index (required for --track-mode single, "
             "must not be specified for other modes)",
    )
    parser.add_argument(
        "--track-indices", type=str, default=None,
        help="Comma-separated list of RNA-seq track indices to average across "
             "(required for --track-mode custom, e.g. '119,390,571,120,391'). "
             "Unstranded tracks are used for every gene; stranded tracks are "
             "used only when they match the target-gene strand.",
    )
    parser.add_argument("--device", default="cuda", help="Device (cuda/cpu)")
    parser.add_argument(
        "--context-flank-bp",
        type=int,
        default=0,
        help="Require full element/gene body neighborhoods in adaptive midpoint context",
    )
    parser.add_argument(
        "--require-nonempty-mask",
        action="store_true",
        help="Reject invalid or empty ablation masks before inference",
    )
    parser.add_argument("--n-permutations", type=int, default=default_n_permutations, help=f"Number of permutations per element (default: {default_n_permutations})")
    parser.add_argument("--permute-width", type=int, default=DEFAULT_PERMUTE_WIDTH, help="Width of permuted interval in bp (default: 2000)")
    parser.add_argument("--permute-batch-size", type=int, default=5, help="Max permuted sequences per forward pass; actual size is adaptive per context tier (default: 5)")
    parser.add_argument("--shuffle-mode", choices=["dinucleotide", "random"], default=default_shuffle_mode, help=f"Permutation algorithm (default: {default_shuffle_mode})")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42)")
    parser.add_argument(
        "--seed-policy",
        choices=[LEGACY_SEED_POLICY, STABLE_SEED_POLICY],
        default=LEGACY_SEED_POLICY,
        help=(
            "Random-seed policy. legacy-sequential preserves historical behavior; "
            "stable-pair-v1 derives pair/permutation seeds with SHA-256 (default: "
            "legacy-sequential)."
        ),
    )
    parser.add_argument(
        "--shuffle-engine",
        choices=[AUTO_SHUFFLE_ENGINE, INREPO_SHUFFLE_ENGINE],
        default=AUTO_SHUFFLE_ENGINE,
        help=(
            "Dinucleotide shuffle implementation. auto preserves the historical "
            "optional-ushuffle behavior; inrepo-altschul pins the deterministic "
            "repository implementation (required by stable-pair-v1)."
        ),
    )
    parser.add_argument("--ontology-curie", default=K562_ONTOLOGY_CURIE, help=f"Cell type ontology CURIE for track validation (default: {K562_ONTOLOGY_CURIE})")
    parser.add_argument("--cell-type-name", default="K562", help="Cell type label written to output CellType column (default: K562)")
    parser.add_argument(
        "--target-mode",
        choices=[RNA_EXONS, PROMOTER_H3K27AC],
        default=RNA_EXONS,
        help="Prediction target (default: rna-exons).",
    )
    parser.add_argument(
        "--target-track-index",
        type=int,
        default=None,
        help="Head-local chip_histone track index for promoter-h3k27ac.",
    )
    parser.add_argument(
        "--promoter-upstream-bp",
        type=int,
        default=None,
        help="Genomic bases upstream of the gene-feature TSS.",
    )
    parser.add_argument(
        "--promoter-downstream-bp",
        type=int,
        default=None,
        help="Genomic bases downstream of the gene-feature TSS.",
    )
    parser.add_argument("--checkpoint-every", type=int, default=50, help="Save checkpoint every N element groups (default: 50). Set to 0 to disable.")
    parser.add_argument(
        "--allow-stale-checkpoint-delete",
        action="store_true",
        help=(
            "Discard a corrupt or run-mismatched checkpoint and start fresh. "
            "By default, mismatched checkpoints are preserved and the run exits."
        ),
    )
    parser.add_argument("--lfc-detail-output", default=None, help="Optional path for per-permutation per-track LFC detail TSV")
    parser.add_argument(
        "--perturbation-intervals",
        default=None,
        help=(
            "TSV manifest of pre-computed perturbation intervals. When set, "
            "the per-pair perturbation set replaces the default element-centered "
            "permute window. Required columns include element_chr, element_start, "
            "element_end, gene_id, condition, interval_chr, interval_start, "
            "interval_end, and pair_status."
        ),
    )
    parser.add_argument(
        "--perturbation-condition",
        default=None,
        help=(
            "Manifest condition to load (e.g. internal_50, ctcf_all). Required "
            "when --perturbation-intervals or --compact-perturbation-spec is set."
        ),
    )
    parser.add_argument(
        "--compact-perturbation-spec",
        default=None,
        help=(
            "Compact TSV recipe for per-pair perturbations. This is separate "
            "from --perturbation-intervals and currently supports only "
            "--perturbation-as-reference mode."
        ),
    )
    parser.add_argument(
        "--interval-detail-output",
        default=None,
        help="Optional TSV of per-pair perturbation-set diagnostics.",
    )
    parser.add_argument(
        "--perturbation-as-reference",
        action="store_true",
        help=(
            "With --perturbation-intervals or --compact-perturbation-spec, first "
            "scramble the manifest/spec perturbation to define the reference "
            "baseline, then run the default element-centered permutations "
            "against that perturbed reference."
        ),
    )
    parser.add_argument(
        "--score-reference-only",
        action="store_true",
        help=(
            "Score reference RNA-seq sums only. This writes ref_log2_sum, skips "
            "focal permutations, and may be combined with a perturbation manifest "
            "when --perturbation-as-reference is also set."
        ),
    )
    parser.add_argument(
        "--fixed-context", type=int, default=None, choices=CONTEXT_TIERS,
        help=(
            "Pin every pair to this context tier (one of 131072, 262144, "
            "524288, 1048576). Pairs that do not fit are flagged "
            "is_within_context=False with NaN scalar scores. Default is "
            "adaptive: smallest tier that fits each pair."
        ),
    )
    return parser


def run_cli(
    *,
    description: str,
    center_strategy: CenterStrategy,
    default_n_permutations: int,
    default_shuffle_mode: ShuffleMode,
) -> None:
    parser = build_parser(description, default_n_permutations, default_shuffle_mode)
    args = parser.parse_args()

    # Parse --track-indices into a list of ints
    custom_track_indices: list[int] | None = None
    if args.track_indices is not None:
        custom_track_indices = [int(x.strip()) for x in args.track_indices.split(",")]

    if args.perturbation_intervals is not None:
        if args.perturbation_condition is None:
            parser.error("--perturbation-condition is required when --perturbation-intervals is set")
        if args.fixed_context is not None:
            parser.error("--fixed-context is incompatible with --perturbation-intervals")
    if args.compact_perturbation_spec is not None:
        if args.perturbation_intervals is not None:
            parser.error("--perturbation-intervals and --compact-perturbation-spec are mutually exclusive")
        if args.perturbation_condition is None:
            parser.error("--perturbation-condition is required when --compact-perturbation-spec is set")
        if args.fixed_context is not None:
            parser.error("--fixed-context is incompatible with --compact-perturbation-spec")
        if not args.perturbation_as_reference:
            parser.error("--compact-perturbation-spec currently requires --perturbation-as-reference")
    if args.perturbation_as_reference and args.perturbation_intervals is None and args.compact_perturbation_spec is None:
        parser.error("--perturbation-as-reference requires --perturbation-intervals or --compact-perturbation-spec")
    if (
        args.score_reference_only
        and (
            args.perturbation_intervals is not None
            or args.compact_perturbation_spec is not None
        )
        and not args.perturbation_as_reference
    ):
        parser.error(
            "--score-reference-only with a perturbation manifest requires "
            "--perturbation-as-reference"
        )
    if (
        args.seed_policy == STABLE_SEED_POLICY
        and args.shuffle_engine != INREPO_SHUFFLE_ENGINE
    ):
        parser.error(
            "--seed-policy stable-pair-v1 requires "
            "--shuffle-engine inrepo-altschul"
        )

    df = score_from_files(
        model_path=args.model,
        fasta_path=args.fasta,
        annotation_path=args.annotation,
        metadata_path=args.metadata,
        pairs_file=args.pairs,
        output_path=args.output,
        track_mode=args.track_mode,
        single_track_index=args.track_index,
        center_strategy=center_strategy,
        shuffle_mode=args.shuffle_mode,
        n_permutations=args.n_permutations,
        permute_width=args.permute_width,
        permute_batch_size=args.permute_batch_size,
        device=args.device,
        seed=args.seed,
        ontology_curie=args.ontology_curie,
        cell_type_name=args.cell_type_name,
        checkpoint_every=args.checkpoint_every,
        lfc_detail_output=args.lfc_detail_output,
        custom_track_indices=custom_track_indices,
        fixed_context=args.fixed_context,
        allow_stale_checkpoint_delete=args.allow_stale_checkpoint_delete,
        perturbation_intervals=args.perturbation_intervals,
        perturbation_condition=args.perturbation_condition,
        interval_detail_output=args.interval_detail_output,
        perturbation_as_reference=args.perturbation_as_reference,
        score_reference_only=args.score_reference_only,
        compact_perturbation_spec=args.compact_perturbation_spec,
        target_mode=args.target_mode,
        target_track_index=args.target_track_index,
        promoter_upstream_bp=args.promoter_upstream_bp,
        promoter_downstream_bp=args.promoter_downstream_bp,
        seed_policy=args.seed_policy,
        shuffle_engine=args.shuffle_engine,
        context_flank_bp=args.context_flank_bp,
        require_nonempty_mask=args.require_nonempty_mask,
    )

    print(f"\nScored {len(df)} element-gene pairs")
    print(f"  Track mode: {args.track_mode}")
    print(f"  Target mode: {args.target_mode}")
    if args.fixed_context is not None:
        print(f"  Fixed context: {args.fixed_context} bp")
    print(f"  Within context: {df['is_within_context'].sum()}")
    print(f"  Out of context: {(~df['is_within_context']).sum()}")
    context_counts = df[df["is_within_context"]]["context_window"].value_counts().sort_index()
    for context_window, count in context_counts.items():
        print(f"  Context {context_window // 1024}kb: {count} pairs")
