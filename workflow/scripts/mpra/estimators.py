"""MPRA estimators shared by the reporter and in-genome analyses.

All quantities are in log2 units. These functions reproduce the definitions
in ``upstream_mpra_parameters_logmeans_v2`` and the S3 analysis scripts:

* alignment: z' = a z + b with a = sd(obs)/sd(z), b = mean(obs) - a mean(z),
  sample SD (ddof=1), fitted on one pooled cohort;
* basal strength: mean log2 expression over negative-control enhancers;
* enhancer activity: mean over promoters of (log2 expression - log2 basal),
  eligible with at least ``min_promoters`` distinct promoters;
* responsiveness: no-intercept least-squares slope of (log2 expression -
  log2 basal) on enhancer activity, over eligible enhancers, requiring at
  least ``min_enhancers`` pairs with nonzero activity variance. This is the
  log form of the source model Expr = P_basal * E_act ** P_resp with the
  basal held fixed: log2 Expr - log2 P_basal = P_resp * log2 E_act;
* residualized responsiveness: OLS residual of responsiveness on an
  intercept and log2 basal within each group, not standardized;
* reconstructions: b + a, b + R a and b - b a (inverse basal, exponent
  -log2 P_basal).
"""

from __future__ import annotations

import hashlib

import numpy as np
import pandas as pd
from scipy import stats

PROMOTER = ["library", "promoter_id"]
ENHANCER = ["library", "enhancer_id"]


def fit_alignment(predicted_log2, observed_log2) -> tuple[float, float]:
    """Mean/sample-SD matching slope and intercept."""
    x = np.asarray(predicted_log2, float)
    y = np.asarray(observed_log2, float)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("nonfinite alignment input")
    a = float(np.std(y, ddof=1) / np.std(x, ddof=1))
    return a, float(np.mean(y) - a * np.mean(x))


def basal_strength(pairs: pd.DataFrame, value: str, negative: str = "is_negative_enhancer",
                   keys=PROMOTER) -> pd.DataFrame:
    """Mean ``value`` over negative-control pairs per promoter."""
    controls = pairs.loc[pairs[negative]]
    return (controls.groupby(keys, dropna=False)
            .agg(basal_log2=(value, "mean"), n_negative_enhancers=("enhancer_id", "nunique"))
            .reset_index())


def enhancer_activity(effects: pd.DataFrame, effect: str, min_promoters: int,
                      keys=ENHANCER) -> pd.DataFrame:
    """Mean basal-subtracted log2 expression per enhancer with eligibility."""
    out = (effects.groupby(keys, dropna=False)
           .agg(activity_log2=(effect, "mean"), n_promoters=("promoter_id", "nunique"))
           .reset_index())
    out["eligible"] = out.n_promoters.ge(min_promoters)
    return out


def responsiveness(effects: pd.DataFrame, effect: str, activity: pd.DataFrame,
                   min_enhancers: int, keys=PROMOTER) -> tuple[pd.DataFrame, pd.DataFrame]:
    """No-intercept slope of ``effect`` on eligible enhancer activity per promoter."""
    fit_input = effects.merge(activity.loc[activity.eligible, ENHANCER + ["activity_log2"]],
                              on=ENHANCER, how="inner", validate="many_to_one")
    rows = []
    for key, group in fit_input.groupby(keys, dropna=False):
        x = group.activity_log2.to_numpy(float)
        y = group[effect].to_numpy(float)
        if not (np.isfinite(x).all() and np.isfinite(y).all()):
            raise ValueError(f"nonfinite fit input for {key}")
        if len(x) < min_enhancers or np.std(x) == 0 or x @ x <= 0:
            continue
        slope = float(x @ y / (x @ x))
        rows.append(dict(zip(keys, key)) | dict(
            responsiveness=slope, n_enhancers_fit=len(x),
            fit_mse=float(np.mean((y - slope * x) ** 2))))
    return pd.DataFrame(rows, columns=keys + ["responsiveness", "n_enhancers_fit", "fit_mse"]), fit_input


def residualize(x, y) -> tuple[np.ndarray, np.ndarray, dict]:
    """OLS of y on an intercept and x; returns fitted, residual and coefficients."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    fit = stats.linregress(x, y)
    fitted = fit.intercept + fit.slope * x
    return fitted, y - fitted, dict(intercept=float(fit.intercept), slope=float(fit.slope),
                                    r_squared=float(fit.rvalue ** 2))


def equal_compatibility(basal_log2, activity_log2):
    return np.asarray(basal_log2, float) + np.asarray(activity_log2, float)


def responsiveness_model(basal_log2, activity_log2, resp):
    return np.asarray(basal_log2, float) + np.asarray(resp, float) * np.asarray(activity_log2, float)


def inverse_basal(basal_log2, activity_log2):
    """log2 of P_basal * E_act ** (-log2 P_basal)."""
    b = np.asarray(basal_log2, float)
    return b - b * np.asarray(activity_log2, float)


def correlation(x, y) -> dict:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    return dict(n=int(len(x)), pearson_r=float(stats.pearsonr(x, y).statistic),
                spearman_rho=float(stats.spearmanr(x, y).statistic))


def ccc(x, y) -> float:
    """Lin's concordance correlation coefficient (population moments)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    cov = np.mean((x - x.mean()) * (y - y.mean()))
    return float(2 * cov / (x.var() + y.var() + (x.mean() - y.mean()) ** 2))


def box_statistics(values) -> dict:
    """Linear-interpolation quartiles; whiskers at observations within 1.5 IQR."""
    v = np.asarray(values, float)
    q1, med, q3 = np.quantile(v, [0.25, 0.5, 0.75])
    lo, hi = q1 - 1.5 * (q3 - q1), q3 + 1.5 * (q3 - q1)
    return dict(n=int(len(v)), median=float(med), q1=float(q1), q3=float(q3),
                whislo=float(min(q1, v[v >= lo].min())), whishi=float(max(q3, v[v <= hi].max())),
                minimum=float(v.min()), maximum=float(v.max()))


def jitter(*parts, width: float = 0.12) -> float:
    """Deterministic display jitter in [-width/2, width/2] from SHA-256 of the key."""
    value = int(hashlib.sha256("|".join(map(str, parts)).encode()).hexdigest()[:16], 16)
    return (value / (16**16 - 1) - 0.5) * width
