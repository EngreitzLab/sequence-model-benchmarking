#!/usr/bin/env python3
"""In-genome matched-background MPRA parameters (S3b, S3j-o).

Per pair, enhancer-present (focal) and matched background RNA sums are
log2-transformed and averaged over three shuffle replicates. A pooled
mean/sample-SD alignment fitted on the calibration cohort (focal means versus
measured expression) is applied to both focal and background means. Basal
strength at a host is the aligned background mean; enhancer effects subtract
the pair's own matched background. Reporter basal values are never used in
in-genome effects; reporter parameters enter only as x-axis references.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import config, provenance  # noqa: E402
import estimators as est  # noqa: E402

KEYS = ["library", "enhancer_id", "promoter_id"]
PROM = ["library", "promoter_id"]
ENH = ["library", "enhancer_id"]
HOST = PROM + ["host_id"]


def flag(series):
    return series.astype(str).str.lower().eq("true")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--ingenome-dir", required=True, help="mpra_ingenome_alphagenome_v1 artifact")
    parser.add_argument("--reporter-observations", required=True)
    parser.add_argument("--benchmark-config", default=str(config.REPO_ROOT / "config/benchmarks/mpra.yaml"))
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    bench = config.benchmark_config({"benchmarks": {"mpra": args.benchmark_config}}, "mpra")
    cfg, exp = bench["ingenome"], bench["ingenome"]["expected"]
    art = Path(args.ingenome_dir)
    paths = {"sequence_scores": art / "sequence_scores.tsv.gz", "pair_replicates": art / "pair_replicates.tsv.gz",
             "pair_inventory": art / "pair_inventory.tsv.gz", "reporter_observations": Path(args.reporter_observations),
             "benchmark_config": Path(args.benchmark_config)}
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    scores = pd.read_csv(paths["sequence_scores"], sep="\t", usecols=["sequence_id", "score_sum"])
    assert scores.sequence_id.is_unique and np.isfinite(scores.score_sum).all() and scores.score_sum.ge(0).all()
    links = pd.read_csv(paths["pair_replicates"], sep="\t", dtype={"promoter_id": str})
    rep = links.merge(scores.rename(columns={"sequence_id": "focal_sequence_id", "score_sum": "focal_rna"}),
                      on="focal_sequence_id", validate="many_to_one")
    rep = rep.merge(scores.rename(columns={"sequence_id": "background_sequence_id", "score_sum": "background_rna"}),
                    on="background_sequence_id", validate="many_to_one")
    assert len(rep) == len(links)
    # One background per donor promoter, host and replicate (matched design).
    assert rep.groupby(["promoter_id", "host_id", "replicate"]).background_sequence_id.nunique().eq(1).all()
    for c in ["focal", "background"]:
        rep[f"{c}_log2"] = np.log2(rep[f"{c}_rna"] + cfg["epsilon"])
    means = rep.groupby(KEYS).agg(ep_log_mean=("focal_log2", "mean"), background_log_mean=("background_log2", "mean"),
                                  n_replicates=("replicate", "nunique"), ep_shuffle_sd=("focal_log2", "std"),
                                  background_shuffle_sd=("background_log2", "std")).reset_index()
    assert means.n_replicates.eq(cfg["replicates"]).all()

    inv = pd.read_csv(paths["pair_inventory"], sep="\t", low_memory=False, dtype={"promoter_id": str})
    inv = inv.merge(means, on=KEYS, how="left", validate="one_to_one")
    inv["primary_included"] = (flag(inv.parameter_eligible_prior) & inv.primary_exclusion.isna()
                               & inv.ep_log_mean.notna())
    pairs = inv.loc[inv.primary_included].copy()
    assert len(pairs) == exp["calibration_pairs"]
    assert pairs.library.value_counts().to_dict() == exp["calibration_pairs_by_library"]
    a, c = est.fit_alignment(pairs.ep_log_mean, pairs.median_log2p1_bc_score)
    pairs["ag_log2_rna_aligned"] = a * pairs.ep_log_mean + c
    pairs["ag_basal_log2"] = a * pairs.background_log_mean + c
    pairs["ag_effect_log2"] = pairs.ag_log2_rna_aligned - pairs.ag_basal_log2
    alignment = dict(a=a, c=c, n_pairs=len(pairs), mean_ep=float(pairs.ep_log_mean.mean()),
                     sd_ep=float(pairs.ep_log_mean.std(ddof=1)), mean_mpra=float(pairs.median_log2p1_bc_score.mean()),
                     sd_mpra=float(pairs.median_log2p1_bc_score.std(ddof=1)),
                     scope="pooled libraries; focal log2 means; same a and c applied to background means")

    enh = est.enhancer_activity(pairs, "ag_effect_log2", cfg["minimum_promoters_per_enhancer"])
    fits, fit_input = est.responsiveness(pairs, "ag_effect_log2", enh, cfg["minimum_enhancers_per_promoter_fit"])
    enh = enh.rename(columns={"activity_log2": "ag_enhancer_log2"})
    fits = fits.rename(columns={"responsiveness": "ag_responsiveness"})

    # Equal-host mean basal within the parameter cohort (S3l/S3m only; never used in effects).
    assert pairs.groupby(HOST).ag_basal_log2.agg(lambda s: s.max() - s.min()).max() < 1e-12
    host_basal = pairs.groupby(HOST, as_index=False).agg(host_gene=("host_gene", "first"),
                                                         ag_basal_log2=("ag_basal_log2", "first"))
    basal = host_basal.groupby(PROM, as_index=False).agg(ag_basal_log2=("ag_basal_log2", "mean"),
                                                         n_hosts=("host_id", "nunique"),
                                                         basal_host_sd=("ag_basal_log2", "std"))
    info = pairs[PROM + ["gene_name"]].drop_duplicates()
    assert not info.duplicated(PROM).any()
    prom = info.merge(basal, on=PROM, validate="one_to_one").merge(fits, on=PROM, how="left", validate="one_to_one")

    obs = pd.read_csv(paths["reporter_observations"], sep="\t", dtype={"sequence_id": str})
    sel = lambda p: obs.loc[obs.parameter.eq(p)]  # noqa: E731
    ref_enh = sel("enhancer_activity")[["library", "sequence_id", "mpra_value", "eligible"]].rename(
        columns={"sequence_id": "enhancer_id", "mpra_value": "mpra_enhancer_log2", "eligible": "reference_eligible"})
    ref_presp = sel("responsiveness")[["library", "sequence_id", "mpra_value", "eligible"]].rename(
        columns={"sequence_id": "promoter_id", "mpra_value": "observed_presp", "eligible": "reference_eligible"})
    ref_basal = sel("basal_strength")[["library", "sequence_id", "mpra_value"]].rename(
        columns={"sequence_id": "promoter_id", "mpra_value": "mpra_basal_log2"})
    enh = enh.merge(ref_enh, on=ENH, how="left", validate="one_to_one")
    enh["included"] = enh.eligible & enh.reference_eligible.eq(True)
    prom = prom.merge(ref_presp, on=PROM, how="left", validate="one_to_one").merge(
        ref_basal, on=PROM, how="left", validate="one_to_one")
    prom["reference_eligible"] = prom.reference_eligible.eq(True)
    prom["included"] = prom.reference_eligible & prom.ag_responsiveness.notna()

    # S3k: every scored promoter-host/library value, no fit or barcode filters.
    scored = inv.loc[inv.background_log_mean.notna()]
    assert scored.groupby(HOST).background_log_mean.agg(lambda s: s.max() - s.min()).max() < 1e-12
    hosts = scored.groupby(HOST, as_index=False).agg(gene_name=("gene_name", "first"), host_gene=("host_gene", "first"),
                                                     background_log_mean=("background_log_mean", "first"),
                                                     n_replicates=("n_replicates", "first"))
    hosts["ag_basal_log2"] = a * hosts.background_log_mean + c
    hosts = hosts.merge(ref_basal, on=PROM, how="left", validate="many_to_one")
    hosts["included"] = np.isfinite(hosts.mpra_basal_log2)
    hosts["exclusion_reason"] = np.where(hosts.included, "", "missing_mpra_basal_reference")
    inc = hosts.loc[hosts.included]
    assert len(inc) == exp["host_basal_values"] and (~hosts.included).sum() == exp["host_basal_missing_reference"]
    assert inc.host_id.nunique() == exp["hosts"] and len(inc[PROM].drop_duplicates()) == exp["mean_basal_estimates"]

    # S3n: equal-weight mean across distinct scored hosts per promoter/library.
    g = hosts.groupby(PROM, sort=True)
    mean_basal = g.agg(gene_name=("gene_name", "first"), n_hosts=("host_id", "nunique"),
                       background_log_mean=("background_log_mean", "mean"), ag_basal_log2=("ag_basal_log2", "mean"),
                       mpra_basal_log2=("mpra_basal_log2", "first"), included=("included", "first")).reset_index()
    assert g.included.nunique().eq(1).all()
    sel_mean = mean_basal.loc[mean_basal.included]
    assert len(sel_mean) == exp["mean_basal_estimates"] and sel_mean.promoter_id.nunique() == exp["mean_basal_promoters"]
    assert (~mean_basal.included).sum() == exp["mean_basal_missing_reference"]
    assert sel_mean.n_hosts.sum() == exp["host_basal_values"]

    # S3b in-genome records: every scored pair with measured expression.
    expression = inv[KEYS + ["pair_uid", "gene_name", "host_id", "median_log2p1_bc_score", "ep_log_mean",
                             "n_replicates", "construction_exclusion", "primary_included"]].copy()
    expression["context"] = "ag_endogenous"
    expression["x"] = expression.median_log2p1_bc_score
    expression["y"] = a * expression.ep_log_mean + c
    expression["included"] = np.isfinite(expression.x) & np.isfinite(expression.y)
    expression["exclusion_reason"] = np.select(
        [~np.isfinite(expression.x), expression.construction_exclusion.notna(), ~np.isfinite(expression.y)],
        ["missing_experimental_expression", expression.construction_exclusion.fillna(""), "not_scored"], "")
    assert expression.included.sum() == exp["expression_records"]

    # S3l: residualize responsiveness on own basal within assay and library.
    resid = prom.loc[prom.included].copy()
    assert len(resid) == exp["responsiveness_estimates"]
    regressions = []
    for library, group in resid.groupby("library"):
        for assay, x, y in [("mpra", "mpra_basal_log2", "observed_presp"),
                            ("endogenous", "ag_basal_log2", "ag_responsiveness")]:
            fitted, residual, coef = est.residualize(group[x], group[y])
            resid.loc[group.index, f"{assay}_fitted_responsiveness"] = fitted
            resid.loc[group.index, f"{assay}_residual"] = residual
            regressions.append(dict(library=library, assay=assay, n=len(group), basal_column=x,
                                    response_column=y, **coef))
    hl = bench["highlights"]["promoters"]
    resid["highlight"] = np.where(resid.library.eq("203Ex78P"), resid.promoter_id.map(hl), None)

    # S3m: basal versus responsiveness, both assays.
    measured = ref_presp.loc[ref_presp.reference_eligible].merge(ref_basal, on=PROM, validate="one_to_one")
    basal_resp = pd.concat([
        measured.assign(assay="mpra", x=measured.mpra_basal_log2, y=measured.observed_presp),
        prom.loc[prom.included].assign(assay="ag", x=lambda d: d.ag_basal_log2, y=lambda d: d.ag_responsiveness)],
        ignore_index=True)

    panels = {"expression": (expression.loc[expression.included], None),
              "enhancer_activity": (enh.loc[enh.included], ("mpra_enhancer_log2", "ag_enhancer_log2")),
              "host_basal": (inc, ("mpra_basal_log2", "ag_basal_log2")),
              "responsiveness": (prom.loc[prom.included], ("observed_presp", "ag_responsiveness")),
              "residual_responsiveness": (resid, ("mpra_residual", "endogenous_residual")),
              "mean_basal": (sel_mean, ("mpra_basal_log2", "ag_basal_log2"))}
    corr, by_lib = [], []
    for name, (frame, cols) in panels.items():
        frame = frame.copy()
        if cols:
            frame["x"], frame["y"] = frame[cols[0]], frame[cols[1]]
        corr.append(dict(panel=name, subgroup="pooled", **est.correlation(frame.x, frame.y)))
        for library, group in frame.groupby("library"):
            by_lib.append(dict(panel=name, library=library, **est.correlation(group.x, group.y)))
    for assay, group in basal_resp.groupby("assay"):
        corr.append(dict(panel="basal_response", subgroup=assay, **est.correlation(group.x, group.y)))
    corr = pd.DataFrame(corr)

    files = {name: out / f"{name}.tsv" for name in [
        "enhancer_parameters", "promoter_parameters", "host_basal", "mean_basal", "residual_responsiveness",
        "residual_regressions", "basal_response", "correlations", "correlations_by_library"]}
    files |= {"pair_metrics": out / "pair_metrics.tsv.gz", "expression_records": out / "expression_records.tsv.gz",
              "fit_input": out / "fit_input.tsv.gz", "alignment": out / "alignment.json"}
    enh.to_csv(files["enhancer_parameters"], sep="\t", index=False)
    prom.to_csv(files["promoter_parameters"], sep="\t", index=False)
    hosts.to_csv(files["host_basal"], sep="\t", index=False)
    mean_basal.to_csv(files["mean_basal"], sep="\t", index=False)
    resid.to_csv(files["residual_responsiveness"], sep="\t", index=False)
    pd.DataFrame(regressions).to_csv(files["residual_regressions"], sep="\t", index=False)
    basal_resp.to_csv(files["basal_response"], sep="\t", index=False)
    corr.to_csv(files["correlations"], sep="\t", index=False)
    pd.DataFrame(by_lib).to_csv(files["correlations_by_library"], sep="\t", index=False)
    pairs.to_csv(files["pair_metrics"], sep="\t", index=False)
    expression.to_csv(files["expression_records"], sep="\t", index=False)
    fit_input.to_csv(files["fit_input"], sep="\t", index=False)
    files["alignment"].write_text(json.dumps(alignment, indent=2) + "\n")
    provenance.write(out, step="mpra_ingenome_parameters", inputs=paths, outputs=files, parameters=cfg,
                     code=[__file__, Path(__file__).with_name("estimators.py")])
    print(json.dumps(alignment))
    print(corr.to_string(index=False))


if __name__ == "__main__":
    main()
