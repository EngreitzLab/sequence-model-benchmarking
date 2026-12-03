"""AG2 RNA-gradient scoring: call reductions and score reducer.

Research method: Task 15 r1 (``scoring/ag2_gradient_scorer.py``,
``scoring/common/gradient_reduction.py``) and Task 16
(``scoring/ag2_task16_gradients.py``) for the single-cell and conditioned arms.

Call. One ``predict_interval_gradients`` call per target gene and arm:
``gene_id=<unversioned Ensembl ID>``, ``organism=HOMO_SAPIENS``,
``requested_output`` ``RNA_SEQ``, ``SC_GENE_EXPRESSION`` or
``SC_GENE_EXPRESSION_DENOISED``, ``sequence_length=1048576`` and either
``condition=<CURIE>`` or ``cell_conditioning=<AnnData>,
cell_condition_name=<name>``. The request has no window and no track field:
the server centres the 1,048,576 bp interval on the gene's median TSS
(positions past chromosome ends are N-padded), chooses the tracks (for
``RNA_SEQ`` the condition's tracks on the gene strand plus unstranded tracks;
the response's ``track_metadata`` lists them) and differentiates
``log(mean_t S_t + 1e-6)``, where ``S_t`` is track ``t`` summed over the gene's
exons. It returns the mean-centred gradient times the one-hot input
(1,048,576 x 4, float32; one nonzero channel per base, zero at N).

Reduction (float32 unless noted, as in the research reducer):

1. ``c_i = sum over channels`` (signed per-base contribution).
2. ``mean_abs_gradient = mean_i |c_i|`` over all positions, N padding
   included (float64).
3. For each element with midpoint ``m``: ``raw_score`` is the Gaussian-weighted
   sum of ``|c|`` over ``[m - 1200, m + 1200)`` with weights
   ``exp(-0.5 (d / 300)^2)`` normalized to sum 1; ``raw_score_signed`` uses
   signed ``c``; ``normalized_score = raw_score / (mean_abs_gradient + 1e-10)``.
4. AG1 context rule: a pair is scored when the full element and the full
   2,400 bp Gaussian interval lie in the genomic (non-padded) part of the
   returned interval (``geometry.gradient_eligible``); otherwise its scores are
   NaN and ``failure_reason`` is ``out_of_context``.

The call stage stores step 2 and the signed contributions of every element's
2,400 bp support (``crops``), so the reducer recomputes steps 3 and 4 without
the network. Whole gradient arrays are not stored, as in the research runs.
"""

from __future__ import annotations

import io
import math

import numpy as np
import pandas as pd

from ..annotation import Element
from ..geometry import GAUSSIAN_SIGMA_BP, GAUSSIAN_WINDOW_BP, gradient_eligible
from .arms import ARMS

SEQUENCE_LENGTH = 1048576
NORM_EPS = 1e-10
HALF = GAUSSIAN_WINDOW_BP // 2
RESERVED_INPUT = {"element_chr", "element_start", "element_end", "element_id", "gene_id"}


def contributions(gradients: np.ndarray) -> np.ndarray:
    if gradients.ndim != 2 or gradients.shape[1] != 4:
        raise ValueError(f"Expected (L, 4) gradients, got {gradients.shape}")
    return gradients.astype(np.float32, copy=False).sum(axis=1, dtype=np.float32)


def element_center(start: int, end: int) -> int:
    return (int(start) + int(end)) // 2


def pack(centers: np.ndarray, crops: np.ndarray) -> bytes:
    buffer = io.BytesIO()
    np.savez(buffer, centers=centers.astype(np.int64), crops=crops.astype(np.float32))
    return buffer.getvalue()


def unpack(blob: bytes) -> dict[int, np.ndarray]:
    with np.load(io.BytesIO(blob)) as data:
        return {int(c): data["crops"][i] for i, c in enumerate(data["centers"])}


def track_lists(meta: pd.DataFrame) -> dict:
    def column(name):
        if name in meta.columns:
            return [None if pd.isna(v) else str(v) for v in meta[name]]
        return []

    return {"n_tracks": int(len(meta)), "track_names": column("name"),
            "track_strands": column("strand"), "track_endedness": column("endedness"),
            "track_data_sources": column("data_source"), "track_assays": column("Assay title"),
            "track_imputation_modes": column("imputation_mode")}


def reduce_response(result, centers: list[int], length: int = SEQUENCE_LENGTH) -> tuple[dict, bytes]:
    """Gene record and packed crops of one gradient response."""
    gradients = np.asarray(result.gradients)
    interval = result.interval
    if gradients.shape != (length, 4) or interval.width != length:
        raise ValueError(f"Unexpected response geometry {gradients.shape}, {interval}")
    if not np.isfinite(gradients).all():
        raise ValueError("Non-finite gradients in response")
    contrib = contributions(gradients)
    start = int(interval.start)
    kept, crops = [], []
    for center in sorted(set(centers)):
        rel = center - start
        if HALF <= rel <= length - HALF:
            kept.append(center)
            crops.append(contrib[rel - HALF:rel + HALF])
    blob = pack(np.array(kept, dtype=np.int64),
                np.array(crops, dtype=np.float32).reshape(len(kept), GAUSSIAN_WINDOW_BP))
    target = result.target_gene
    gi = target.interval
    output_type = getattr(result, "output_type", None)
    record = {
        "returned_gene_id": target.gene_id, "gene_name": target.gene_name,
        "gene_type": target.gene_type, "gene_chr": gi.chromosome, "gene_start": int(gi.start),
        "gene_end": int(gi.end), "gene_strand": str(gi.strand),
        "biosample_name": getattr(result, "biosample_name", None),
        "interval_chr": interval.chromosome, "interval_start": start,
        "interval_end": int(interval.end), "tss_coordinate": start + length // 2,
        "scalar_score": float(result.scalar_score),
        "output_type_returned": str(getattr(output_type, "name", output_type)),
        "mean_abs_gradient": float(np.abs(contrib).mean(dtype=np.float64)),
        "contrib_sum": float(contrib.sum(dtype=np.float64)),
        **track_lists(result.track_metadata),
    }
    return record, blob


def gaussian_weights(window: int = GAUSSIAN_WINDOW_BP, sigma: int = GAUSSIAN_SIGMA_BP) -> np.ndarray:
    positions = np.arange(-(window // 2), window // 2, dtype=np.float32)
    weights = np.exp(np.float32(-0.5) * (positions / np.float32(sigma)) ** 2)
    return (weights / weights.sum(dtype=np.float32)).astype(np.float32)


def gaussian_score(values: np.ndarray, weights: np.ndarray) -> float:
    return float((values.astype(np.float32, copy=False) * weights).sum(dtype=np.float32))


def unscored(reason: str) -> dict:
    nan = float("nan")
    return {"raw_score": nan, "raw_score_signed": nan, "normalized_score": nan,
            "mean_abs_gradient": nan, "is_within_context": False, "score_window": "none",
            "failure_reason": reason}


def score_gene(record: dict, crops: dict[int, np.ndarray], elements: list[tuple[str, int, int]],
               chrom_sizes: dict[str, int], weights: np.ndarray) -> list[dict]:
    chrom, start = record["interval_chr"], int(record["interval_start"])
    length = int(record["interval_end"]) - start
    size = chrom_sizes[chrom]
    rows = []
    for element_chr, s, e in elements:
        center = element_center(s, e)
        element = Element("", str(element_chr), int(s), int(e))
        if element_chr != chrom or not gradient_eligible(element, start, length, size):
            rows.append(unscored("out_of_context"))
            continue
        crop = crops[center]
        raw = gaussian_score(np.abs(crop), weights)
        mean_abs = float(record["mean_abs_gradient"])
        rows.append({"raw_score": raw, "raw_score_signed": gaussian_score(crop, weights),
                     "normalized_score": raw / (mean_abs + NORM_EPS), "mean_abs_gradient": mean_abs,
                     "is_within_context": True, "score_window": "center", "failure_reason": "scored"})
    return rows


def score_arm(pairs: pd.DataFrame, entries: dict[str, dict], arm_name: str, settings: dict,
              cell_type: str, chrom_sizes: dict[str, int]) -> pd.DataFrame:
    """Pair scores of one gradient arm from the stored gene calls."""
    arm = ARMS[arm_name]
    weights = gaussian_weights()
    nan = float("nan")
    rows = []
    for gene_id, frame in pairs.groupby(pairs["gene_id"].astype(str), sort=False):
        entry = entries.get(gene_id)
        if entry is None:
            raise ValueError(f"{arm.name}: gene {gene_id} has no stored call")
        record = entry["vals"]
        elements = list(zip(frame["element_chr"].astype(str), frame["element_start"].astype(int),
                            frame["element_end"].astype(int)))
        if record.get("status") != "ok":
            scores = [unscored(record["failure_reason"]) for _ in elements]
            shared = {}
        else:
            scores = score_gene(record, unpack(entry["blob"]), elements, chrom_sizes, weights)
            midpoint = (record["gene_start"] + record["gene_end"]) // 2
            shared = {"TargetGene": record.get("gene_name"), "gene_chr": record["gene_chr"],
                      "gene_start": record["gene_start"], "gene_end": record["gene_end"],
                      "gene_midpoint": midpoint, "gene_strand": record["gene_strand"],
                      "context_start": record["interval_start"],
                      "context_end": record["interval_end"],
                      "tss_coordinate": record["tss_coordinate"]}
        for index, (chrom, s, e), score in zip(frame.index, elements, scores):
            midpoint = shared.get("gene_midpoint")
            symbol = shared.get("TargetGene") or (frame.at[index, "measuredGeneSymbol"]
                                                  if "measuredGeneSymbol" in frame else "")
            rows.append((index, {
                "chr": chrom, "start": s, "end": e, "element_id": frame.at[index, "element_id"],
                "TargetGene": symbol, "TargetGeneEnsemblID": gene_id,
                "gene_chr": shared.get("gene_chr", ""), "gene_start": shared.get("gene_start", nan),
                "gene_end": shared.get("gene_end", nan),
                "gene_midpoint": nan if midpoint is None else midpoint,
                "gene_strand": shared.get("gene_strand", ""),
                "distance": nan if midpoint is None else abs(element_center(s, e) - midpoint),
                "CellType": cell_type, "context_window": SEQUENCE_LENGTH,
                "ontology_curie": "" if arm.conditioned else settings.get("condition"),
                "context_start": shared.get("context_start", nan),
                "context_end": shared.get("context_end", nan),
                "tss_coordinate": shared.get("tss_coordinate", nan), **score,
                "arm": arm.name, "readout": arm.readout,
                "conditioning": settings.get("conditioning_name") if arm.conditioned else "",
            }))
    rows.sort(key=lambda item: item[0])
    table = pd.DataFrame([r for _, r in rows], index=[i for i, _ in rows])
    extra = [c for c in pairs.columns if c not in table.columns and c not in RESERVED_INPUT]
    table = pd.concat([table, pairs.loc[table.index, extra]], axis=1).reset_index(drop=True)
    unscored_rows = table["failure_reason"] != "scored"
    if table.loc[unscored_rows, ["raw_score", "normalized_score"]].notna().any().any():
        raise RuntimeError("Unscored rows carry scores")
    finite = table.loc[~unscored_rows, "normalized_score"].map(math.isfinite)
    if not finite.all():
        raise RuntimeError("Scored rows carry non-finite scores")
    return table


def compare_repeat(first: dict, first_crops: dict, repeat: dict, repeat_crops: dict) -> dict:
    """End repeat of the first resolved gene (tolerances of the research config)."""
    scalar = abs(repeat["scalar_score"] - first["scalar_score"])
    diffs = [float(np.abs(first_crops[c].astype(np.float64) - repeat_crops[c]).max())
             for c in first_crops if c in repeat_crops]
    same = (set(first_crops) == set(repeat_crops)
            and all(np.allclose(first_crops[c], repeat_crops[c], rtol=1e-5, atol=1e-12)
                    for c in first_crops)
            and math.isclose(first["mean_abs_gradient"], repeat["mean_abs_gradient"],
                             rel_tol=1e-5, abs_tol=1e-12)
            and first["interval_start"] == repeat["interval_start"]
            and first["track_names"] == repeat["track_names"])
    return {"passed": bool(same and scalar <= 1e-6), "scalar_abs_diff": scalar,
            "crop_max_abs_diff": max(diffs) if diffs else 0.0,
            "tolerance": {"scalar_atol": 1e-6, "rtol": 1e-5, "atol": 1e-12}}


def elements_by_gene(pairs: pd.DataFrame) -> dict[str, list[int]]:
    """Element midpoints per gene, for the crops stored at call time."""
    out: dict[str, list[int]] = {}
    for gene_id, s, e in zip(pairs["gene_id"].astype(str), pairs["element_start"].astype(int),
                             pairs["element_end"].astype(int)):
        out.setdefault(gene_id, []).append(element_center(s, e))
    return out


def summary(table: pd.DataFrame) -> dict:
    return {"rows": int(len(table)),
            "scored": int(table["failure_reason"].eq("scored").sum()),
            "failure_reason": {k: int(v) for k, v in table["failure_reason"].value_counts().items()}}

