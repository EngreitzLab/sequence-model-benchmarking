"""Calculations for the sequence-edit benchmark (Figure 1e-i).

Profile reduction (native-bin integration, reference-coordinate indel
alignment, reverse-complement restoration and model inverse transforms),
member averaging and construct effects, the SWAP-seq experimental weighting,
and agreement metrics. Migrated from the research scripts
``figures/figure_1/scripts/{prepare_task12_data,prepare_task12_cerberus_data,
task12_swap_aggregation}.py`` without changing the estimators.
"""

from __future__ import annotations

import re
from typing import Iterable, Sequence

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr



def read_table(path, **kwargs) -> pd.DataFrame:
    """Read a TSV written by these scripts; floats parsed exactly (round trip)."""
    return pd.read_csv(path, sep="\t", float_precision="round_trip", **kwargs)


# ------------------------------------------------------------------ reduction


def integrate(values: np.ndarray, intervals: Iterable[tuple[int, int]], crop: int, width: int) -> np.ndarray:
    """Sum binned signal over sequence intervals with fractional edge bins.

    ``values`` has shape (bins, tracks); bin ``i`` covers sequence positions
    ``[crop + i*width, crop + (i+1)*width)``. A bin partly inside an interval
    contributes in proportion to its overlap (constant density within a bin).
    """
    total = np.zeros(values.shape[1], dtype=np.float64)
    for start, end in intervals:
        if end <= start:
            continue
        if start < crop or end > crop + width * len(values):
            raise ValueError(f"Readout outside output: {start}:{end}, crop={crop}")
        lo, hi = (start - crop) // width, (end - crop + width - 1) // width
        bins = np.arange(lo, hi)
        weights = np.minimum(end, crop + (bins + 1) * width) - np.maximum(start, crop + bins * width)
        total += (values[lo:hi] * (weights / width)[:, None]).sum(axis=0)
    return total


def map_reference_intervals(intervals, start: int, ref_len: int, alt_len: int):
    """Map reference-coordinate intervals onto an alternate sequence.

    AlphaGenome's ``align_alternate`` convention: the shared-length part of a
    replacement stays at the edit start; excess deleted reference bases have
    no alternate counterpart (contribute zero); excess inserted bases are
    max-pooled into the anchor position (last shared base). Returns the
    mapped alternate intervals and the reference bases that fall on the
    insertion anchor (``pooled_weight``).
    """
    delta = alt_len - ref_len
    anchor = start + min(ref_len, alt_len) - 1
    mapped, pooled_weight = [], 0
    for a, b in intervals:
        if delta < 0:
            cut, gap_end = anchor + 1, anchor + 1 - delta
            if a < min(b, cut):
                mapped.append((a, min(b, cut)))
            if max(a, gap_end) < b:
                mapped.append((max(a, gap_end) + delta, b + delta))
        elif delta > 0:
            if a < min(b, anchor):
                mapped.append((a, min(b, anchor)))
            pooled_weight += max(0, min(b, anchor + 1) - max(a, anchor))
            if max(a, anchor + 1) < b:
                mapped.append((max(a, anchor + 1) + delta, b + delta))
        else:
            mapped.append((a, b))
    return mapped, pooled_weight, anchor, delta


def aligned_integrate(values, intervals, crop, width, start, ref_len, alt_len):
    """Integrate a reference mask over an alternate profile after alignment.

    ``start`` is the edit start in sequence coordinates. For a net insertion
    the anchor value is the maximum over the bins spanning the anchor and the
    inserted bases, weighted by the reference bases mapped to the anchor.
    """
    if alt_len == ref_len:
        return integrate(values, intervals, crop, width)
    mapped, pooled_weight, anchor, delta = map_reference_intervals(intervals, start, ref_len, alt_len)
    result = integrate(values, mapped, crop, width)
    if pooled_weight:
        lo = (anchor - crop) // width
        hi = (anchor + delta + 1 - crop + width - 1) // width
        if lo < 0 or hi > len(values):
            raise ValueError("Insertion pool outside output")
        result += values[lo:hi].max(axis=0) * pooled_weight / width
    return result


def restore_reverse_complement(values: np.ndarray, columns: Sequence[int] | None) -> np.ndarray:
    """Reverse bins and exchange paired strand columns of a stored RC profile."""
    values = values[::-1]
    return values[:, list(columns)] if columns is not None else values


def strand_pair_columns(track_ids: Sequence[int], strand_pair: dict[int, int]) -> list[int]:
    """Column permutation that swaps each track with its strand partner."""
    position = {int(t): i for i, t in enumerate(track_ids)}
    return [position[int(strand_pair[int(t)])] for t in track_ids]


def inverse_borzoi(values: np.ndarray, scale, clip_soft, power) -> np.ndarray:
    """Undo the original Borzoi target transform, per track.

    Training applied ``x**power``, soft clipping above ``clip_soft``
    (``c + sqrt(x - c)``) and multiplication by ``scale``. The inverse divides
    by ``scale``, maps ``y > c`` to ``(y - c)**2 + c`` and raises to
    ``1/power``. RNA: scale 0.3, power 0.75; CAGE: scale 1, power 1; c = 384.
    """
    result = values.astype(np.float64) / np.asarray(scale, dtype=float)[None, :]
    c = np.asarray(clip_soft, dtype=float)[None, :]
    result = np.where(result > c, (result - c) ** 2 + c, result)
    return result ** (1.0 / np.asarray(power, dtype=float))[None, :]


def inverse_cerberus(values: np.ndarray, targets: pd.DataFrame) -> np.ndarray:
    """Baskerville ``untransform_preds`` with bins on the first axis.

    Undo ``clip_soft`` only when that column exists (``clip`` is a hard clip
    and is not inverted), then ``_sqrt`` (``(x+1)**2 - 1``) or ``_exp75``
    (``(x+1)**(4/3) - 1``), then divide by ``scale``.
    """
    result = values.astype(np.float64, copy=True)
    if "clip_soft" in targets:
        clip = targets.clip_soft.to_numpy(dtype=float)[None, :]
        result = np.where(result > clip, clip - 1 + (result - clip + 1) ** 2, result)
    for token, power in [("_sqrt", 2), ("_exp75", 4 / 3)]:
        columns = targets.sum_stat.str.contains(token, regex=False).to_numpy()
        result[:, columns] = (result[:, columns] + 1) ** power - 1
    scales = targets.scale.to_numpy(dtype=float)
    if not (np.isfinite(scales).all() and (scales > 0).all()):
        raise ValueError("Invalid Cerberus scales")
    return result / scales[None, :]


# --------------------------------------------------------- construct effects


def log_ratio(ref: float, alt: float, mask_bp: int, pseudocount_per_base: float) -> float:
    """Natural log of (alt + eps) / (ref + eps), eps = pseudocount * mask bp."""
    eps = pseudocount_per_base * mask_bp
    if ref + eps <= 0 or alt + eps < 0:
        raise ValueError("Invalid signal ratio")
    return np.log(alt + eps) - np.log(ref + eps) if alt + eps else -np.inf


def construct_effects(members: pd.DataFrame, expected_members: dict[str, int],
                      pseudocounts: dict[str, float]) -> pd.DataFrame:
    """Average reference and alternate sums over members, then take the ratio.

    One row per (study, model, construct, readout). ``eligible`` requires the
    edit to lie in the complete effective context of every member.
    """
    rows = []
    keys = ["study", "model", "genome", "allele_id", "edit_id", "readout"]
    for key, group in members.groupby(keys, sort=False):
        base = dict(zip(keys, key))
        if len(group) != expected_members[base["model"]]:
            raise ValueError(f"{key}: {len(group)} members, expected {expected_members[base['model']]}")
        if group[["checkpoint", "orientation"]].duplicated().any():
            raise ValueError(f"Duplicate members for {key}")
        if not np.isfinite(group[["reference_sum", "alternate_sum"]].to_numpy(float)).all():
            raise ValueError(f"Nonfinite member sums for {key}")
        for column in ["reference_mask_bp", "observed_construct", "tss_deleted"]:
            if group[column].nunique(dropna=False) != 1 or group[column].isna().any():
                raise ValueError(f"Inconsistent {column} for {key}")
        ref, alt = group[["reference_sum", "alternate_sum"]].mean()
        bp = int(group.reference_mask_bp.iloc[0])
        lfc = log_ratio(ref, alt, bp, pseudocounts[base["readout"]])
        rows.append({**base, "n_members": len(group), "reference_sum": ref, "alternate_sum": alt,
                     "ln_fc": lfc, "predicted_percent": 100 * np.expm1(lfc),
                     "eligible": bool(group.eligible.all()),
                     "observed_construct": bool(group.observed_construct.iloc[0]),
                     "tss_deleted": bool(group.tss_deleted.iloc[0])})
    return pd.DataFrame(rows)


def single_construct_edits(constructs: pd.DataFrame) -> pd.DataFrame:
    """Variant-EFFECTS: one observed alternate per edit; mean log ratio."""
    rows = []
    keys = ["study", "model", "genome", "edit_id", "readout"]
    for key, group in constructs.groupby(keys, sort=False):
        subset = group[group.observed_construct]
        if subset.empty:
            raise ValueError(f"No observed constructs for {key}")
        lfc = subset.ln_fc.mean()
        rows.append({**dict(zip(keys, key)), "construct_set": "observed", "n_constructs": len(subset),
                     "ln_fc": lfc, "predicted_percent": 100 * np.expm1(lfc),
                     "eligible": bool(subset.eligible.all()), "tss_deleted": bool(subset.tss_deleted.any())})
    return pd.DataFrame(rows)


# ------------------------------------------------- SWAP-seq experimental weights

GROUP_KEYS = ["edit_id", "design_group", "BioRep", "FFRep"]


def design_group(allele_id: str) -> str:
    """Source ``edit_name`` parser: strip the barcode suffix.

    ``newOverlap`` constructs keep their design name (barcode tag and trailing
    index removed) so each added design is its own group.
    """
    if "newOverlap" in allele_id:
        return re.sub(r"_\d+$", "", re.sub(r"_Barcode-\d+", "", allele_id))
    return re.sub(r"_Barcode.*$", "", allele_id)


def experimental_weights(measurements: pd.DataFrame, edit_ids: Iterable[str], policy: dict):
    """Per-construct weights reproducing the experimental edit effect.

    Within each edit: drop excluded (BioRep, FFRep) replicates; drop design
    groups with fewer than the minimum barcodes in a replicate (newOverlap
    groups exempt); average barcodes within a group, groups within a
    replicate, then replicates. Each measurement row therefore has weight
    1 / (barcodes_in_group * groups_in_replicate * replicates_in_edit), and a
    construct's weight is the sum over its retained rows.
    """
    frame = measurements[measurements["Swap-seq edit name (per edit)"].isin(set(edit_ids))].copy()
    frame["edit_id"] = frame["Swap-seq edit name (per edit)"]
    frame["allele_id"] = frame["Deletion Pair Name (per barcode)"]
    frame["design_group"] = frame.allele_id.map(design_group)
    frame[["BioRep", "FFRep"]] = frame[["BioRep", "FFRep"]].astype(int)
    if frame.duplicated(["edit_id", "allele_id", "BioRep", "FFRep"]).any():
        raise ValueError("Duplicated construct measurement in a replicate")
    excluded = {tuple(pair) for pair in policy["excluded_replicates"]}
    frame = frame.loc[[pair not in excluded for pair in zip(frame.BioRep, frame.FFRep)]].copy()
    support = frame.groupby(GROUP_KEYS).allele_id.transform("size")
    keep = support.ge(policy["minimum_barcodes_per_design_group"])
    if policy.get("new_overlap_groups_exempt_from_minimum", True):
        keep |= frame.design_group.str.contains("newOverlap")
    frame = frame[keep].copy()
    frame["barcodes_in_group"] = frame.groupby(GROUP_KEYS).allele_id.transform("size")
    frame["groups_in_replicate"] = frame.groupby(["edit_id", "BioRep", "FFRep"]).design_group.transform("nunique")
    replicate_counts = frame[["edit_id", "BioRep", "FFRep"]].drop_duplicates().groupby("edit_id").size()
    frame["replicates_in_edit"] = frame.edit_id.map(replicate_counts)
    frame["weight"] = 1.0 / (frame.barcodes_in_group * frame.groups_in_replicate * frame.replicates_in_edit)
    totals = frame.groupby("edit_id").weight.sum()
    if not np.allclose(totals, 1.0, atol=1e-12, rtol=0):
        raise ValueError("Weights do not sum to one within edits")
    weights = frame.groupby(["edit_id", "allele_id"], as_index=False).weight.sum()
    return weights, frame


def aggregate_swap(constructs: pd.DataFrame, weights: pd.DataFrame) -> pd.DataFrame:
    """Weighted percent-space mean of construct predictions within each edit.

    ``observed`` uses the experimental weights (constructs without retained
    measurements get no weight). ``all_constructs`` is an unweighted
    arithmetic mean over all designed constructs (diagnostic only).
    """
    rows = []
    keys = ["study", "model", "genome", "edit_id", "readout"]
    for key, group in constructs.groupby(keys, sort=False):
        primary = group.merge(weights, on=["edit_id", "allele_id"], how="inner", validate="one_to_one")
        if len(primary) != int(weights.edit_id.eq(key[3]).sum()):
            raise ValueError(f"Missing retained construct predictions for {key}")
        for mode, subset in [("observed", primary), ("all_constructs", group)]:
            if mode == "observed":
                percent = float(np.dot(subset.weight, subset.predicted_percent))
            else:
                percent = float(subset.predicted_percent.mean())
            if percent < -100 - 1e-10:
                raise ValueError(f"Invalid percent effect for {key}: {percent}")
            percent = max(-100.0, percent)
            rows.append({**dict(zip(keys, key)), "construct_set": mode, "n_constructs": len(subset),
                         "ln_fc": float(np.log1p(percent / 100)) if percent > -100 else -np.inf,
                         "predicted_percent": percent, "eligible": bool(subset.eligible.all()),
                         "tss_deleted": bool(subset.tss_deleted.any())})
    return pd.DataFrame(rows)


# -------------------------------------------------------------------- metrics


def ccc(x, y) -> float:
    """Lin's concordance correlation coefficient with population moments."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    return float(2 * np.mean((x - x.mean()) * (y - y.mean()))
                 / (x.var() + y.var() + (x.mean() - y.mean()) ** 2))


def metrics(x, y) -> dict:
    x, y = np.asarray(x, float), np.asarray(y, float)
    valid = np.isfinite(x) & np.isfinite(y)
    x, y = x[valid], y[valid]
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        raise ValueError("Insufficient data for correlation")
    return {"n": len(x), "pearson_r": float(pearsonr(x, y).statistic),
            "spearman_rho": float(spearmanr(x, y).statistic), "ccc": ccc(x, y),
            "mae_pp": float(np.abs(x - y).mean()), "max_absolute_error_pp": float(np.abs(x - y).max()),
            "bias_pp": float((y - x).mean())}


def interval_overlap(a: int, b: int, intervals: Iterable[tuple[int, int]]) -> int:
    return int(sum(max(0, min(b, e) - max(a, s)) for s, e in intervals))
