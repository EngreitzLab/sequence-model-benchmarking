"""Shared readers and small numerical helpers for the ablation analyses.

Only used by scripts in ``workflow/scripts/ablations/``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1]
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

EPS = 1e-8


def boolean(values: pd.Series) -> pd.Series:
    """Map text booleans (True/TRUE/true) to bool; fail on anything else."""
    out = values.astype(str).str.lower().map({"true": True, "false": False})
    assert out.notna().all(), "non-boolean label value"
    return out.astype(bool)


def read_scores(path, conditions=None) -> pd.DataFrame:
    """Read a staged ``scores.tsv.gz`` with exact float parsing."""
    frame = pd.read_csv(path, sep="\t", float_precision="round_trip", low_memory=False,
                        dtype={"focal_permutation_seeds": str, "perm_mean_lfcs": str,
                               "failure_reason": str, "condition": str, "pair_id": str})
    if conditions is not None:
        frame = frame.loc[frame.condition.isin(conditions)]
    return frame


def read_labels(path) -> pd.DataFrame:
    labels = pd.read_csv(path, sep="\t", dtype={"pair_id": str, "gene_id": str})
    labels = labels.set_index("pair_id", verify_integrity=True)
    for column in ["Regulated", "ValidConnection"]:
        labels[column] = boolean(labels[column])
    return labels


def perm_mean(series: pd.Series) -> pd.Series:
    """Mean of the comma-separated per-shuffle focal LFCs."""
    return series.str.split(",", expand=True).astype(float).mean(axis=1)


def percent_decrease(edited_sum, native_sum, eps: float = EPS):
    """Linear percent decrease ``100 * (1 - (edited + eps) / (native + eps))``.

    Increases give negative values; both sums are untransformed exon sums.
    """
    edited_sum, native_sum = np.asarray(edited_sum, float), np.asarray(native_sum, float)
    return 100.0 * (1.0 - (edited_sum + eps) / (native_sum + eps))


def relative_auprc_decrease(native_auprc: float, edited_auprc) -> np.ndarray:
    """Percent of native AUPRC lost: ``100 * (native - edited) / native``."""
    return 100.0 * (native_auprc - np.asarray(edited_auprc, float)) / native_auprc


def translated_contrasts(actual_auprc: float, translated_auprcs) -> dict:
    """Actual-minus-translated AUPRC contrasts and their arithmetic mean."""
    diffs = actual_auprc - np.asarray(translated_auprcs, float)
    return {"contrasts": diffs, "mean": float(diffs.mean())}


def gene_bootstrap_class_means(values: np.ndarray, genes: np.ndarray, groups: np.ndarray,
                               n_boot: int, seed: int, batch: int = 250):
    """Paired target-gene bootstrap of per-class means.

    ``values`` is (pairs x outcomes), ``groups`` an integer class per pair.
    Each draw samples all genes with replacement (NumPy PCG64 ``seed``) and
    keeps every pair of a sampled gene with its multiplicity; one draw is
    shared by all classes and outcomes. Draws are generated in blocks of
    ``batch`` rows, matching the original S2b computation.
    Returns (estimates[class, outcome], draws[draw, class, outcome]).
    """
    gene_ids = np.unique(genes)
    codes = np.searchsorted(gene_ids, genes)
    n_groups = int(groups.max()) + 1
    counts = np.zeros((len(gene_ids), n_groups), dtype=np.int64)
    sums = np.zeros((len(gene_ids), n_groups, values.shape[1]))
    for g in range(n_groups):
        mask = groups == g
        np.add.at(counts[:, g], codes[mask], 1)
        np.add.at(sums[:, g], codes[mask], values[mask])
    estimates = sums.sum(axis=0) / counts.sum(axis=0)[:, None]
    rng = np.random.default_rng(seed)
    out = []
    for start in range(0, n_boot, batch):
        sampled = rng.integers(0, len(gene_ids), size=(min(batch, n_boot - start), len(gene_ids)))
        weights = np.stack([np.bincount(row, minlength=len(gene_ids)) for row in sampled])
        denominators = weights @ counts
        assert np.all(denominators > 0)
        numerators = (weights @ sums.reshape(len(gene_ids), -1)).reshape(len(sampled), n_groups, -1)
        out.append(numerators / denominators[:, :, None])
    return estimates, np.concatenate(out)


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False, default=str) + "\n")
