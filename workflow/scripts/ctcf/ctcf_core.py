"""Shared definitions and estimators for the CTCF-architecture analyses.

Every estimator used by Figure 2j-n and Supplementary Figure 4 lives here so
that the tests exercise the same code as the analysis scripts.

Conventions
-----------
* Coordinates are 0-based, half-open. Insertions have
  ``reference_start == reference_end``.
* RNA readouts are condition/baseline ratios formed within one locus and one
  background; means and SEM across loci are taken afterwards (n = 10).
* Contact readouts are mean model log-enrichment over enhancer-by-promoter
  pixels. ``contact_change`` is condition minus matched control in model
  units. ``enrichment_ratio`` is ``exp`` of that change; the natural-log
  convention is an inference (see docs/benchmarks/ctcf.md), not a documented
  property of the model output.
* Simulation readouts: Q (rosette-weighted bridged fraction, the expression
  proxy) and B (unweighted bridged fraction). Their fold changes are distinct
  from both AlphaGenome contact readouts.
"""

from __future__ import annotations

import json
import math
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

ARCH_ORDER = ["I", "P+I", "E+I", "P+E+I", "baseline", "P", "E", "P+E"]
ARCH_LABELS = ["I", "I + P", "I + E", "I + P + E", "Nothing", "P", "E", "P + E"]
ARCH_NUMBERS = [f"({i})" for i in range(1, 9)]
SIM_ARCH = ["I", "P_I", "E_I", "P_E_I", "baseline", "P", "E", "P_E"]
CAR2_CONDITIONS = ["I58", "P_I58", "E_I58", "P_E_I58", "deltaCE1", "P", "E", "P_E"]
CAR2_BASELINE = "deltaCE1"
BACKGROUNDS = ["Native", "Scrubbed"]
HUMAN_CONDITIONS = {
    "Native": ["native_I", "native_P_I", "native_E_I", "native_P_E_I", "native",
               "native_P", "native_E", "native_P_E"],
    "Scrubbed": ["I", "P_I", "E_I", "P_E_I", "clean_base", "P", "E", "P_E"],
}
LOCI = ["ccnd2", "decr1", "ppp1r14c", "rab31", "st3gal5", "syngr1", "syt10",
        "tfrc", "tpd52l1", "trim24"]
LOCUS_IDS = [f"k562_lr_{locus}" for locus in LOCI]
CONTACT_BIN_BP = 2048
BASELINE_INDEX = ARCH_ORDER.index("baseline")


# ----------------------------------------------------------------------------
# Ratios, differences and across-locus summaries
# ----------------------------------------------------------------------------

def ratio_to_baseline(values: Mapping[str, float], baseline: str) -> dict[str, float]:
    """Divide every condition by the matched baseline (no pseudocount)."""
    base = float(values[baseline])
    if not base > 0:
        raise ValueError(f"Nonpositive baseline {baseline}: {base}")
    return {key: float(value) / base for key, value in values.items()}


def contact_change(values: Mapping[str, float], baseline: str) -> dict[str, float]:
    """Condition minus matched control, in model log-enrichment units."""
    base = float(values[baseline])
    return {key: float(value) - base for key, value in values.items()}


def enrichment_ratio(change):
    """exp(change): fold change in geometric-mean contact enrichment.

    Valid only under the inferred natural-log convention of the contact head.
    """
    return np.exp(np.asarray(change, dtype=float))


def summarize_loci(frame: pd.DataFrame, value: str, by: Sequence[str]) -> pd.DataFrame:
    """Mean, sample SD (ddof=1) and SEM = SD / sqrt(n) across loci."""
    grouped = frame.groupby(list(by), sort=False)[value]
    out = grouped.agg(n="size", mean="mean", minimum="min", maximum="max", sd="std").reset_index()
    out["sem"] = out["sd"] / np.sqrt(out["n"])
    return out


# ----------------------------------------------------------------------------
# Coordinates, masks and contact pixels
# ----------------------------------------------------------------------------

def overlapped_bins(start: int, end: int, size: int = CONTACT_BIN_BP) -> tuple[int, int]:
    """Half-open bin range containing every bin that overlaps [start, end)."""
    if end <= start:
        raise ValueError("Empty interval")
    return start // size, math.ceil(end / size)


def map_reference_position(x: int, reference_start: int, edits: pd.DataFrame) -> int:
    """Edited-sequence coordinate of reference position ``x``.

    Edits whose reference end lies at or before ``x`` contribute their length
    change. Insertions at ``x`` itself therefore shift ``x``.
    """
    shift = int(edits.loc[edits.reference_end <= x, "delta"].sum()) if len(edits) else 0
    return int(x) - int(reference_start) + shift


def map_reference_interval(start: int, end: int, reference_start: int,
                           edits: pd.DataFrame) -> tuple[int, int]:
    """Map a reference interval that no edit overlaps into sequence coordinates."""
    for row in edits.itertuples(index=False):
        overlaps = row.reference_start < end and row.reference_end > start
        inside = start < row.reference_start < end and row.reference_start == row.reference_end
        if overlaps or inside:
            raise ValueError(f"Edit {row.edit_id} overlaps interval {start}-{end}")
    return (map_reference_position(start, reference_start, edits),
            map_reference_position(end, reference_start, edits))


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[list[int]] = []
    for start, end in sorted((int(a), int(b)) for a, b in intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [tuple(x) for x in merged]


def promoter_transcripts(annotation: pd.DataFrame, gene_id: str, tss: int,
                         tolerance_bp: int = 500) -> pd.DataFrame:
    """GENCODE transcripts of ``gene_id`` whose TSS lies within the tolerance.

    Plus-strand TSS = transcript Start; minus-strand TSS = transcript End
    (the half-open end, matching the nominated-TSS convention upstream).
    """
    key = str(gene_id).split(".")[0]
    rows = annotation.loc[annotation.gene_id.astype(str).str.split(".").str[0].eq(key)]
    tx = rows.loc[rows.Feature.eq("transcript")].copy()
    tx["annotation_tss"] = np.where(tx.Strand.eq("+"), tx.Start, tx.End).astype(int)
    tx["tss_offset_bp"] = tx.annotation_tss - int(tss)
    return tx.loc[tx.tss_offset_bp.abs().le(tolerance_bp)].sort_values(["annotation_tss", "transcript_id"])


def exon_union(annotation: pd.DataFrame, transcript_ids: Iterable[str]) -> list[tuple[int, int]]:
    exons = annotation.loc[annotation.Feature.eq("exon") & annotation.transcript_id.isin(list(transcript_ids))]
    return merge_intervals(zip(exons.Start.astype(int), exons.End.astype(int)))


def block_pixels(pixels: pd.DataFrame, row_bins: Sequence[tuple[int, int]],
                 col_bins: Sequence[tuple[int, int]]) -> np.ndarray:
    """float32 pixel vector in the order used upstream.

    Rows iterate over ``row_bins`` intervals then bins, columns likewise,
    matching ``np.concatenate([M[a0:a1, b0:b1].reshape(-1) ...])``.
    """
    lookup = {(int(r), int(c)): v for r, c, v in zip(pixels.row_bin, pixels.col_bin, pixels.value)}
    out = []
    for a0, a1 in row_bins:
        for b0, b1 in col_bins:
            for r in range(a0, a1):
                for c in range(b0, b1):
                    if (r, c) not in lookup:
                        raise KeyError(f"Pixel ({r}, {c}) not staged")
                    out.append(lookup[(r, c)])
    return np.asarray(out, dtype=np.float32)


def block_mean(values: np.ndarray) -> float:
    """Mean of float32 pixels with numpy's float32 accumulation (as upstream)."""
    values = np.asarray(values)
    if values.dtype != np.float32:
        raise TypeError("Contact pixels must be float32")
    return float(values.mean())


# ----------------------------------------------------------------------------
# Axis compressions (display only)
# ----------------------------------------------------------------------------

def compress_sixfold(x):
    """Figure 2k/l: identity through 1, sixfold compression above 1."""
    x = np.asarray(x, dtype=float)
    return np.where(x <= 1, x, 1 + (x - 1) / 6)


def expand_sixfold(y):
    y = np.asarray(y, dtype=float)
    return np.where(y <= 1, y, 1 + (y - 1) * 6)


def compress_s4(x):
    """S4b: identity through 2, eightfold to 10, fortyfold above 10."""
    x = np.asarray(x, dtype=float)
    return np.where(x <= 2, x, np.where(x <= 10, 2 + (x - 2) / 8, 3 + (x - 10) / 40))


def expand_s4(y):
    y = np.asarray(y, dtype=float)
    return np.where(y <= 2, y, np.where(y <= 3, 2 + (y - 2) * 8, 10 + (y - 3) * 40))


# ----------------------------------------------------------------------------
# Simulation pooling and trajectory bootstrap
# ----------------------------------------------------------------------------

COUNT_COLUMNS = ["n_ordinary_bridged_steps", "n_rosette_bridged_steps", "n_measured_steps"]
GROUP_COLUMNS = ["geometry_id", "processivity_bp", "capture_probability", "threshold_bp", "alpha"]


def resample_key(seed: int, geometry_id: str, processivity_bp: int, capture_probability: float,
                 baseline: bool = False) -> str:
    """Text hashed (SHA-256) to seed the trajectory resample of one physical condition.

    The published intervals hashed ``repr((seed, physical))`` under numpy 2,
    where ``physical`` was a pandas group key for cassette conditions, giving
    ``np.int64(p)`` and ``np.float64(c)``. A baseline's resample was first
    created from its comparison key, whose capture element was the Python
    float ``1.0``, giving ``... np.int64(p), 1.0))``. Both forms are spelled
    out so that the seeds do not depend on the numpy or pandas version.
    """
    capture = repr(float(capture_probability)) if baseline else f"np.float64({float(capture_probability)!r})"
    return f"({int(seed)}, ({geometry_id!r}, np.int64({int(processivity_bp)}), {capture}))"


def resample_indices(seed: int, physical: tuple[str, int, float], n_boot: int, n_traj: int,
                     baseline: bool = False) -> np.ndarray:
    import hashlib

    digest = hashlib.sha256(resample_key(seed, *physical, baseline=baseline).encode()).digest()
    rng = np.random.default_rng(int.from_bytes(digest[:8], "little"))
    return rng.integers(0, n_traj, (n_boot, n_traj))


def pooled_readouts(counts: np.ndarray, alpha: float) -> np.ndarray:
    """(Q, B) from pooled counts [ordinary, rosette, measured] (rows summed)."""
    total = np.asarray(counts, dtype=float).sum(axis=0)
    return np.array([total[0] + alpha * total[1], total[0] + total[1]]) / total[2]


def summarize_simulation(readouts: pd.DataFrame, n_boot: int = 5000, seed: int = 20261105,
                         reuse_baseline_for: Sequence[float] = (0.90, 0.95)) -> pd.DataFrame:
    """Pool trajectories, normalize to the matched baseline and bootstrap.

    Each physical condition (geometry, processivity, capture probability) has
    one (n_boot x 5) trajectory-index matrix, shared by Q and B and by both
    scoring parameters. Every comparison divides its resampled readout by the
    *same* resample of its baseline. Baselines have no cassette and were run
    at capture 1.0; their summaries are reused for the other capture levels.
    """
    groups = {key: g.sort_values("replicate") for key, g in readouts.groupby(GROUP_COLUMNS, sort=True)}
    indices: dict[tuple, np.ndarray] = {}
    cache: dict[tuple, tuple[np.ndarray, np.ndarray]] = {}

    def pooled(key, baseline=False):
        if key not in cache:
            g = groups[key]
            if len(g) != 5 or g.seed.nunique() != 5:
                raise ValueError(f"Expected five independent trajectories: {key}")
            physical = (str(key[0]), int(key[1]), float(key[2]))
            if physical not in indices:
                indices[physical] = resample_indices(seed, physical, n_boot, len(g), baseline=baseline)
            counts = g[COUNT_COLUMNS].to_numpy(dtype=float)
            alpha = float(key[4])
            point = pooled_readouts(counts, alpha)
            boot_sum = counts[indices[physical]].sum(axis=1)
            boot = np.column_stack((boot_sum[:, 0] + alpha * boot_sum[:, 1],
                                    boot_sum[:, 0] + boot_sum[:, 1])) / boot_sum[:, 2, None]
            cache[key] = (point, boot)
        return cache[key]

    rows = []
    for key, g in groups.items():
        first = g.iloc[0]
        base_key = (first.baseline_geometry_id, key[1], 1.0, key[3], key[4])
        is_baseline = key == base_key
        if not is_baseline:
            # Baseline resamples are drawn once, from the comparison key, and
            # reused by every condition that shares the baseline.
            pooled(base_key, baseline=True)
        point, boot = pooled(key, baseline=is_baseline)
        base, base_boot = pooled(base_key, baseline=True)
        if not np.all(base > 0):
            raise ValueError(f"Baseline without bridging: {base_key}")
        fold = point / base
        if key == base_key:
            low = high = fold.copy()
        else:
            low, high = np.quantile(boot / base_boot, [0.025, 0.975], axis=0)
        out = dict(zip(GROUP_COLUMNS, key))
        for column in ["locus_id", "architecture", "geometry_family", "lattice_bp", "baseline_geometry_id"]:
            out[column] = first[column]
        out.update(n_seeds=len(g), measured_steps=int(g.n_measured_steps.sum()))
        for j, metric in enumerate(["Q", "B"]):
            out.update({f"{metric}_raw": point[j], f"{metric}_baseline": base[j],
                        f"{metric}_fc": fold[j], f"{metric}_low": low[j], f"{metric}_high": high[j]})
        rows.append(out)
    summary = pd.DataFrame(rows)
    baseline = summary.loc[summary.architecture.eq("baseline")]
    summary = pd.concat([summary] + [baseline.assign(capture_probability=c) for c in reuse_baseline_for],
                        ignore_index=True)
    if summary.duplicated(GROUP_COLUMNS).any():
        raise ValueError("Duplicate simulation summaries")
    return summary


def coerce_readouts(frame: pd.DataFrame) -> pd.DataFrame:
    """Typed copy of a staged replicate_readouts table."""
    frame = frame.copy()
    for column in ["processivity_bp", "replicate", "seed", "threshold_bp", "lattice_bp",
                   "n_measured_steps", "n_ordinary_bridged_steps", "n_rosette_bridged_steps"]:
        frame[column] = frame[column].astype(np.int64)
    for column in ["capture_probability", "alpha", "Q", "fraction_time_bridged"]:
        frame[column] = frame[column].astype(float)
    q = (frame.n_ordinary_bridged_steps + frame.alpha * frame.n_rosette_bridged_steps) / frame.n_measured_steps
    b = (frame.n_ordinary_bridged_steps + frame.n_rosette_bridged_steps) / frame.n_measured_steps
    if not (np.allclose(frame.Q, q, rtol=0, atol=1e-14)
            and np.allclose(frame.fraction_time_bridged, b, rtol=0, atol=1e-14)):
        raise ValueError("Recorded Q/B disagree with raw counts")
    return frame


# ----------------------------------------------------------------------------
# CTCF motif orientation (JASPAR MA0139.1)
# ----------------------------------------------------------------------------

# JASPAR MA0139.1 (CTCF) position frequency matrix, rows A, C, G, T.
MA0139_1 = np.array([
    [87, 167, 281, 56, 8, 744, 40, 107, 851, 5, 333, 54, 12, 56, 104, 372, 82, 117, 402],
    [291, 145, 49, 800, 903, 13, 528, 433, 11, 0, 3, 12, 0, 8, 733, 13, 482, 322, 181],
    [76, 414, 449, 21, 0, 65, 334, 48, 32, 903, 566, 504, 890, 775, 5, 507, 307, 73, 266],
    [459, 187, 134, 36, 2, 91, 11, 324, 18, 3, 9, 341, 8, 71, 67, 17, 37, 396, 59],
], dtype=float)
PWM = np.log2((MA0139_1 + 0.25) / (MA0139_1.sum(axis=0) + 1) / 0.25)
_PWM_LOW, _PWM_HIGH = PWM.min(axis=0).sum(), PWM.max(axis=0).sum()


def revcomp(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def pwm_scores(sequence: str) -> tuple[np.ndarray, np.ndarray]:
    """Normalized (0-1) MA0139.1 scores for every 19-mer on each strand.

    Plus-strand score at i reads sequence[i:i+19]; minus-strand score reads its
    reverse complement. A plus-strand hit is a motif in forward orientation.
    """
    seq = sequence.upper()
    width = PWM.shape[1]
    index = {"A": 0, "C": 1, "G": 2, "T": 3}
    codes = np.array([index.get(base, -1) for base in seq])
    n = len(seq) - width + 1
    plus, minus = np.full(n, -np.inf), np.full(n, -np.inf)
    rc_pwm = PWM[::-1, ::-1]  # complement rows (A<->T, C<->G) and reverse columns
    for i in range(n):
        window = codes[i:i + width]
        if (window < 0).any():
            continue
        plus[i] = PWM[window, np.arange(width)].sum()
        minus[i] = rc_pwm[window, np.arange(width)].sum()
    norm = lambda s: (s - _PWM_LOW) / (_PWM_HIGH - _PWM_LOW)
    return norm(plus), norm(minus)


def motif_hits(sequence: str, threshold: float = 0.8) -> list[dict]:
    """Non-overlapping strand-assigned MA0139.1 hits with score >= threshold."""
    plus, minus = pwm_scores(sequence)
    best = np.maximum(plus, minus)
    order = np.argsort(-best, kind="stable")
    taken = np.zeros(len(sequence), dtype=bool)
    hits = []
    for i in order:
        if best[i] < threshold:
            break
        if taken[i:i + PWM.shape[1]].any():
            continue
        taken[i:i + PWM.shape[1]] = True
        hits.append(dict(start=int(i), end=int(i) + PWM.shape[1],
                         strand=1 if plus[i] >= minus[i] else -1, score=float(best[i])))
    return sorted(hits, key=lambda h: h["start"])


def cassette_orientation(sequence: str, end_block_bp: int | None = None) -> dict:
    """Motif strands at the two ends of a cassette.

    With ``end_block_bp`` (used for the 1,297 bp I cassette), only hits whose
    centre lies within that distance of either end are assigned to the left or
    right block; hits in between (the human spacer) are reported separately.
    Without it, hits are split at the cassette midpoint.
    """
    hits = motif_hits(sequence)
    n = len(sequence)
    centre = lambda h: (h["start"] + h["end"]) / 2
    if end_block_bp is None:
        left = [h for h in hits if centre(h) < n / 2]
        right = [h for h in hits if centre(h) >= n / 2]
        middle = []
    else:
        left = [h for h in hits if centre(h) < end_block_bp]
        right = [h for h in hits if centre(h) > n - end_block_bp]
        middle = [h for h in hits if end_block_bp <= centre(h) <= n - end_block_bp]
    block_hits = left + right
    return dict(n_hits=len(block_hits), strands=json.dumps([h["strand"] for h in block_hits]),
                left_strands=sorted({h["strand"] for h in left}),
                right_strands=sorted({h["strand"] for h in right}),
                min_score=min((h["score"] for h in block_hits), default=float("nan")),
                n_left=len(left), n_right=len(right), n_spacer_hits=len(middle),
                spacer_hits=json.dumps([[h["start"], h["strand"], round(h["score"], 4)] for h in middle]))


# ----------------------------------------------------------------------------
# Car2 ChIP profile alignment
# ----------------------------------------------------------------------------

def align_car2_profile(common, common_edits: pd.DataFrame, source, source_edits: pd.DataFrame,
                       values: np.ndarray, bins: int = 8192, resolution: int = 128,
                       length: int = 1048576) -> np.ndarray:
    """Interpolate a source profile at the bin centers of the common allele.

    Homologous bases are mapped through the edit manifests. Inserted DNA
    present in both alleles maps to itself; inserted DNA absent from the
    source takes the source value at the insertion junction.
    """
    centers = np.arange(bins, dtype=float) * resolution + resolution / 2
    query = np.full(bins, np.nan)

    def reference_to_source(reference):
        reference = np.asarray(reference, dtype=float)
        position = reference - float(source.reference_start)
        for edit in source_edits.itertuples(index=False):
            if edit.reference_end > edit.reference_start:
                assert not np.any((reference >= edit.reference_start) & (reference < edit.reference_end))
            position += np.where(reference >= edit.reference_end, edit.delta, 0)
        return position

    cursor_reference = int(common.reference_start)
    cursor_sequence = 0
    for edit in common_edits.sort_values("reference_start").itertuples(index=False):
        assert cursor_sequence + edit.reference_start - cursor_reference == edit.sequence_start
        mask = (centers >= cursor_sequence) & (centers < edit.sequence_start)
        query[mask] = reference_to_source(cursor_reference + centers[mask] - cursor_sequence)
        if edit.alt_length:
            assert edit.reference_start == edit.reference_end
            mask = (centers >= edit.sequence_start) & (centers < edit.sequence_end)
            own = source_edits.loc[source_edits.edit_id.eq(edit.edit_id)]
            if own.empty:
                query[mask] = reference_to_source(edit.reference_start)
            else:
                own = own.iloc[0]
                assert int(own.alt_length) == edit.alt_length and own.alt_sha256 == edit.alt_sha256
                query[mask] = own.sequence_start + centers[mask] - edit.sequence_start
        cursor_reference = int(edit.reference_end)
        cursor_sequence = int(edit.sequence_end)
    assert cursor_sequence + common.reference_end - cursor_reference == length
    mask = centers >= cursor_sequence
    query[mask] = reference_to_source(cursor_reference + centers[mask] - cursor_sequence)
    assert np.isfinite(query).all() and (np.diff(query) >= 0).all()
    assert query.min() >= centers[0] and query.max() <= centers[-1]
    return np.interp(query, centers, values)


def linear_enrichment_mean(log_pixels):
    """Arithmetic linear enrichment from AG1 natural-log contact pixels."""
    values = np.asarray(log_pixels, dtype=np.float64)
    if values.size == 0 or not np.isfinite(values).all():
        raise ValueError("Expected nonempty finite AG1 contact pixels")
    return float(np.exp(values).mean())
