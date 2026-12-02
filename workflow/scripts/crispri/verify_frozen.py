#!/usr/bin/env python3
"""Compare regenerated CRISPRi results with the frozen publication tables.

Reads results/crispri/* and figures/*/source_data/*. Writes one row per
compared quantity: panel, quantity, n compared, maximum absolute difference
(or mismatch count for identities) and pass/fail at the stated tolerance.
Bootstrap quantities are compared only when the regenerated run used the
publication iteration count.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import crispri_lib as lib  # noqa: E402

REPO = HERE.parents[2]
SRC = {"1": REPO / "figures/figure_1/source_data", "s1": REPO / "figures/supplementary/figure_s1/source_data",
       "2": REPO / "figures/figure_2/source_data", "s2": REPO / "figures/supplementary/figure_s2/source_data"}
TOL = 1e-12
ROWS = []
INPUTS = set()


def record(panel, quantity, new, old, tol=TOL):
    new, old = np.asarray(new, dtype=float), np.asarray(old, dtype=float)
    if new.shape != old.shape:
        ROWS.append(dict(panel=panel, quantity=quantity, n=int(old.size), max_abs_diff=np.nan, tolerance=tol,
                         status="shape_mismatch"))
        return
    finite = np.isfinite(new) & np.isfinite(old)
    diff = float(np.max(np.abs(new[finite] - old[finite]))) if finite.any() else 0.0
    same_special = np.array_equal(new[~finite], old[~finite], equal_nan=True)
    ROWS.append(dict(panel=panel, quantity=quantity, n=int(new.size), max_abs_diff=diff, tolerance=tol,
                     status="pass" if diff <= tol and same_special else "FAIL"))


def identity(panel, quantity, new, old):
    new, old = list(map(str, new)), list(map(str, old))
    mismatches = abs(len(new) - len(old)) + sum(a != b for a, b in zip(new, old))
    ROWS.append(dict(panel=panel, quantity=quantity, n=len(old), max_abs_diff=float(mismatches), tolerance=0,
                     status="pass" if mismatches == 0 else "FAIL"))


def read(path):
    INPUTS.add(path.resolve())
    return lib.read_tsv(path)


def auprc(results, full):
    k562 = results / "crispri/auprc/k562_figure1"
    held = results / "crispri/auprc/heldout_figure1d"
    obs = read(results / "crispri/cohorts/k562/observations.tsv.gz")
    frozen = read(SRC["1"] / "1b_cohort_links.tsv")
    ksel = obs.loc[lib.boolean(obs.cohort__figure1)]
    identity("1b/1c", "ordered K562 cohort link names", ksel.name, frozen.name)
    record("1b/1c", "K562 cohort labels", lib.boolean(ksel.Regulated), lib.boolean(frozen.Regulated), 0)
    hobs = read(results / "crispri/cohorts/heldout/observations.tsv.gz")
    hfrozen = read(SRC["1"] / "1d_cohort_links.tsv")
    sel = hobs.loc[lib.boolean(hobs.cohort__figure1d)]
    identity("1d/S1c/S1d", "ordered held-out cohort link names", sel.name, hfrozen.name)
    identity("1d/S1c/S1d", "held-out cell types", sel.ExperimentCellType, hfrozen.cell)
    record("1d/S1c/S1d", "held-out cohort labels", lib.boolean(sel.Regulated), lib.boolean(hfrozen.Regulated), 0)
    record("1d/S1c/S1d", "held-out case weights", sel.weight, hfrozen.weight, 0)
    stats = read(k562 / "statistics.tsv").set_index(["group_id", "model_id"])
    point = read(SRC["1"] / "1b_statistics.tsv").set_index("model_id")
    record("1b", "point AUPRC (11 predictors)", stats.loc["all"].loc[point.index, "auprc"], point.auprc)
    if (k562 / "pr_curves.tsv").exists():
        curves = read(k562 / "pr_curves.tsv")
        record("1b", "ROCR trapezoid vs estimator", read(k562 / "all/point_statistics.tsv").rocr_trapezoid,
               read(k562 / "all/point_statistics.tsv").auprc)
        ROWS.append(dict(panel="1b", quantity="ROCR PR vertices", n=len(curves), max_abs_diff=np.nan,
                         tolerance=np.nan, status="info"))
    c = read(SRC["1"] / "1c_statistics.tsv").set_index(["group_id", "model_id"])
    record("1c", "point AUPRC by distance group", stats.loc[c.index, "auprc"], c.auprc)
    counts = stats.loc[c.index, ["n_pairs", "n_positive", "n_negative"]]
    record("1c", "group counts", counts.to_numpy(), c[["n_pairs", "n_positive", "n_negative"]].to_numpy(), 0)
    hstats = read(held / "statistics.tsv").set_index(["group_id", "model_id"])
    d = read(SRC["1"] / "1d_statistics.tsv").set_index("model_id")
    record("1d", "weighted AUPRC", hstats.loc["all"].loc[d.index, "auprc"], d.auprc)
    record("1d", "weighted baseline precision", hstats.loc["all"].loc[d.index, "baseline_precision"],
           d.baseline_precision)
    s1c = read(SRC["s1"] / "s1c_statistics.tsv").set_index("id")
    record("S1c", "weighted AUPRC", hstats.loc["all"].loc[s1c.index, "auprc"], s1c.full)
    s1d = read(SRC["s1"] / "s1d_statistics.tsv").rename(columns={"id": "model_id", "group": "group_id"})
    s1d = s1d.set_index(["group_id", "model_id"])
    record("S1d", "weighted AUPRC by distance group", hstats.loc[s1d.index, "auprc"], s1d.full)
    if not full:
        return
    record("1c", "95% interval bounds", stats.loc[c.index, ["ci_lower", "ci_upper"]].to_numpy(),
           c[["ci_lower", "ci_upper"]].to_numpy())
    record("1c", "bootstrap min/max", stats.loc[c.index, ["min", "max"]].to_numpy(), c[["min", "max"]].to_numpy())
    record("1d", "95% interval bounds", hstats.loc["all"].loc[d.index, ["ci_lower", "ci_upper"]].to_numpy(),
           d[["ci_lower", "ci_upper"]].to_numpy())
    record("S1c", "95% interval bounds", hstats.loc["all"].loc[s1c.index, ["ci_lower", "ci_upper"]].to_numpy(),
           s1c[["lower", "upper"]].to_numpy())
    record("S1d", "95% interval bounds", hstats.loc[s1d.index, ["ci_lower", "ci_upper"]].to_numpy(),
           s1d[["lower", "upper"]].to_numpy())
    pv = read(k562 / "pvalues.tsv").set_index(["group_id", "model_id", "reference_id"])
    for name, group in [("1b1_pvalues.tsv", "all"), ("1b2_pvalues.tsv", "all"), ("1c_100kb_plus_pvalues.tsv", "100kb_plus")]:
        old = read(SRC["1"] / name)
        new = pv.loc[[(group, m, r) for m, r in zip(old.model_id, old.reference_id)]]
        panel = name.split("_")[0]
        record(panel, f"P values ({name})", new.p_raw, old.p_raw)
        record(panel, f"BH-adjusted P values ({name})", new.p_adj_bh, old.p_adj_bh)
        record(panel, f"P value resolution flags ({name})", lib.boolean(new.below_resolution),
               lib.boolean(old.below_resolution), 0)
        record(panel, f"delta AUPRC intervals ({name})", new[["delta_auprc", "ci_lower", "ci_upper"]].to_numpy(),
               old[["delta_auprc", "ci_lower", "ci_upper"]].to_numpy())
    hp = read(held / "pvalues.tsv").set_index(["model_id", "reference_id"])
    old = read(SRC["1"] / "1d_pvalues.tsv")
    new = hp.loc[list(zip(old.model_id, old.reference_id))]
    record("1d", "P values vs ENCODE-rE2G DNase", new.p_raw, old.p_raw)
    record("1d", "BH-adjusted P values vs ENCODE-rE2G DNase", new.p_adj_bh, old.p_adj_bh)
    record("1d", "P value resolution flags", lib.boolean(new.below_resolution), lib.boolean(old.below_resolution), 0)
    record("1d", "delta AUPRC intervals", new[["delta_auprc", "ci_lower", "ci_upper"]].to_numpy(),
           old[["delta_auprc", "ci_lower", "ci_upper"]].to_numpy())


def context(results):
    stats = read(results / "crispri/context_comparisons/statistics.tsv")
    for panel in ["s1e", "s1f", "s1g", "s1h"]:
        old = read(SRC["s1"] / f"{panel}_statistics.tsv")
        new = stats.loc[stats.panel.eq(panel)]
        record(panel.upper(), "n", new.n, old.n, 0)
        record(panel.upper(), "Spearman, Pearson, OLS slope/intercept",
               new[["spearman_r", "pearson_r", "slope", "intercept"]].to_numpy(),
               old[["spearman_r", "pearson_r", "slope", "intercept"]].to_numpy(), 1e-12)
        points = read(results / f"crispri/context_comparisons/{panel}_source_data.tsv.gz")
        frozen = read(SRC["s1"] / f"{panel}_points.tsv")
        if "name" in frozen:
            merged = frozen.merge(points, on="name", how="left", validate="one_to_one")
        else:
            frozen["context_bp"] = frozen.context_kb * 1024
            merged = frozen.merge(points, on=["context_bp", "chr", "start", "end", "TargetGeneEnsemblID"],
                                  how="left", validate="one_to_one")
        record(panel.upper(), "plotted x/y scores", merged[["x_score", "y_score"]].to_numpy(),
               merged[["x", "y"]].to_numpy(), TOL)


def agreement(results):
    new = read(results / "crispri/model_agreement/statistics.tsv")
    old = read(SRC["2"] / "2b_statistics.tsv")
    identity("2b", "correlated predictor pairs", zip(new.model_x, new.model_y), zip(old.model_x, old.model_y))
    record("2b", "Spearman rho (10 pairs)", new.spearman_rho, old.spearman_rho)
    record("2b", "cohort counts", new[["n_pairs", "n_positive", "n_negative"]].to_numpy(),
           old[["n_pairs", "n_positive", "n_negative"]].to_numpy(), 0)


def features(results, full):
    for panel, key, comp, src in [("2c", "fig2c", "rE2G_DNase", SRC["2"]), ("S2a", "s2a", "rE2G", SRC["s2"])]:
        out = results / f"crispri/feature_separation/{key}"
        stem = "2c" if key == "fig2c" else "s2a"
        new = read(out / "cliffs_delta_statistics.tsv").replace({"model": {"comparator": comp}})
        old = read(src / f"{stem}_statistics.tsv")
        identity(panel, "feature and predictor coverage", sorted(zip(new.feature, new.model)),
                 sorted(zip(old.feature, old.model)))
        merged = old.merge(new, on=["feature", "model"], suffixes=("_old", ""), validate="one_to_one")
        record(panel, "Cliff's delta", merged.cliffs_delta, merged.cliffs_delta_old)
        cols = ["n_positive", "n_negative", "n_positive_higher", "n_negative_higher", "n_tied"]
        record(panel, "comparison counts", merged[cols].to_numpy(), merged[[c + "_old" for c in cols]].to_numpy(), 0)
        observed = read(out / "crispri_cliffs_delta.tsv").set_index("feature")
        frozen_observed = read(src / f"{stem}_crispri_cliffs_delta.tsv").set_index("feature")
        record(panel, "observed-label Cliff's delta", observed.loc[frozen_observed.index, "cliffs_delta"],
               frozen_observed.cliffs_delta)
        record(panel, "observed-label class counts", observed.loc[frozen_observed.index, ["n_positive", "n_negative"]],
               frozen_observed[["n_positive", "n_negative"]], 0)
        newc = read(out / "classification_statistics.tsv")
        oldc = read(src / f"{stem}_classification.tsv")
        record(panel, "thresholds and call counts",
               newc[["threshold", "n_pairs", "n_regulated", "n_positive", "n_true_positive"]].to_numpy(),
               oldc[["threshold", "n_pairs", "n_regulated", "n_positive", "n_true_positive"]].to_numpy(), 1e-15)
        if not full:
            continue
        newi = read(out / "cliffs_delta_intervals.tsv")
        oldi = read(src / f"{stem}_intervals.tsv")
        record(panel, "gene-bootstrap 95% interval of delta difference",
               newi[["difference_ci_low", "difference_ci_high"]].to_numpy(),
               oldi[["difference_ci_low", "difference_ci_high"]].to_numpy(), 1e-12)
        record(panel, "interval excludes zero", newi.significant_95pct.astype(bool), oldi.significant_95pct.astype(bool), 0)
        if key == "fig2c":
            newp = read(out / "pvalues.tsv")
            oldp = read(src / "2c_pvalues.tsv")
            identity(panel, "gene-bootstrap P value features", newp.feature, oldp.feature)
            record(panel, "tail counts (D<=0, D>=0)", newp[["n_le_zero", "n_ge_zero"]].to_numpy(),
                   oldp[["n_le_zero", "n_ge_zero"]].to_numpy(), 0)
            pcols = ["bootstrap_tail_fraction", "p_value", "p_upper_display_bound"]
            record(panel, "gene-bootstrap P values and resolution bounds", newp[pcols], oldp[pcols])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--iterations", type=int, default=10000,
                        help="Bootstrap count of the regenerated run; intervals are compared only at 10,000")
    args = parser.parse_args()
    full = args.iterations == 10000
    auprc(args.results, full)
    context(args.results)
    agreement(args.results)
    features(args.results, full)
    table = pd.DataFrame(ROWS)
    args.outdir.mkdir(parents=True, exist_ok=True)
    path = args.outdir / "comparison.tsv"
    table.to_csv(path, sep="\t", index=False)
    inputs = {str(p.relative_to(REPO)) if p.is_relative_to(REPO) else str(p.relative_to(args.results.resolve())): p
              for p in sorted(INPUTS)}
    provenance.write(args.outdir, step="crispri_verify_frozen", inputs=inputs, outputs={"comparison": path},
                     parameters={"iterations": args.iterations, "tolerance": TOL}, code=[__file__])
    print(table.to_string(index=False))
    if table.status.eq("FAIL").any() or table.status.eq("shape_mismatch").any():
        sys.exit(1)


if __name__ == "__main__":
    main()
