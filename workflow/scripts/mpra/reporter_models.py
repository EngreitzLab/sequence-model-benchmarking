#!/usr/bin/env python3
"""Reporter residualized responsiveness and expression reconstructions.

Outputs (under --outdir):

* ``residuals/``: Figure 2h. Responsiveness regressed on an intercept and the
  assay's own log2 basal strength within each assay and library (325
  promoter/library estimates); residuals in original units.
* ``basal_response/``: S3c. Basal strength versus original responsiveness.
* ``reconstructions/``: Figure 2e/2i and S3d-i. Equal compatibility,
  individual responsiveness and inverse-basal reconstructions of each assay's
  own log2 expression on the 203Ex78P pairs with finite parameters.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import config, provenance  # noqa: E402
import estimators as est  # noqa: E402

KEYS = ["library", "sequence_id"]


def promoter_table(observations):
    eligible = observations.loc[observations.eligible]
    basal = eligible.loc[eligible.parameter.eq("basal_strength")]
    resp = eligible.loc[eligible.parameter.eq("responsiveness")]
    table = basal[KEYS + ["gene_name", "biological_label", "mpra_value", "ag_value"]].merge(
        resp[KEYS + ["mpra_value", "ag_value"]], on=KEYS, suffixes=("_basal", "_resp"),
        validate="one_to_one")
    return table


def residuals(observations, highlights, expected):
    data = promoter_table(observations)
    assert len(data) == expected
    fits = []
    for library, group in data.groupby("library", sort=True):
        for assay in ["mpra", "ag"]:
            fitted, residual, coef = est.residualize(group[f"{assay}_value_basal"], group[f"{assay}_value_resp"])
            data.loc[group.index, f"{assay}_fitted_responsiveness"] = fitted
            data.loc[group.index, f"{assay}_residual"] = residual
            fits.append(dict(library=library, assay=assay, n=len(group), **coef))
    data["highlight"] = ""
    for promoter, gene in highlights.items():
        mask = data.sequence_id.eq(promoter) & data.library.eq("203Ex78P")
        assert mask.sum() == 1
        data.loc[mask, "highlight"] = gene
    stats = [dict(library=name, **est.correlation(g.mpra_residual, g.ag_residual),
                  ccc=est.ccc(g.mpra_residual, g.ag_residual))
             for name, g in [("pooled", data), *data.groupby("library", sort=True)]]
    return data, pd.DataFrame(fits), pd.DataFrame(stats)


def basal_response(observations):
    data = promoter_table(observations)
    frames, stats = [], []
    for assay in ["mpra", "ag"]:
        frame = data.copy()
        frame["assay"] = assay
        frame["x_value"] = frame[f"{assay}_value_basal"]
        frame["y_value"] = frame[f"{assay}_value_resp"]
        frames.append(frame)
        stats.append(dict(assay=assay, n_unique_sequences=frame.sequence_id.nunique(),
                          **est.correlation(frame.x_value, frame.y_value)))
    return pd.concat(frames, ignore_index=True), pd.DataFrame(stats)


def reconstructions(pairs, observations, cfg, highlights):
    pairs = pairs.loc[pairs.library.eq(cfg["library"])].copy()
    assert pairs.pair_uid.is_unique
    limits = cfg["display_limits"]
    tables, stats, exclusions = {}, [], {}
    for assay, value, expression in [("mpra", "mpra_value", "median_log2p1_bc_score"),
                                     ("ag", "ag_value", "ag_log2_rna_aligned")]:
        frame = pairs.copy()
        for parameter, key, column in [("basal_strength", "promoter_id", "basal_log2"),
                                       ("enhancer_activity", "enhancer_id", "enhancer_activity_log2"),
                                       ("responsiveness", "promoter_id", "responsiveness")]:
            sel = observations.loc[observations.parameter.eq(parameter) & observations.eligible,
                                   ["library", "sequence_id", value]].rename(
                columns={"sequence_id": key, value: column})
            frame = frame.merge(sel, on=["library", key], how="left", validate="many_to_one")
        frame["expression_log2"] = frame[expression]
        columns = ["basal_log2", "enhancer_activity_log2", "responsiveness", "expression_log2"]
        good = np.isfinite(frame[columns].to_numpy(float)).all(axis=1)
        excluded = frame.loc[~good].copy()
        excluded["exclusion_reason"] = excluded[columns].apply(
            lambda r: ";".join(f"missing_{c}" for c in columns if not np.isfinite(r[c])), axis=1)
        exclusions[assay] = excluded
        frame = frame.loc[good].copy()
        assert len(frame) == cfg["expected_pairs"], (assay, len(frame))
        frame["equal_compatibility_log2"] = est.equal_compatibility(frame.basal_log2, frame.enhancer_activity_log2)
        frame["responsiveness_model_log2"] = est.responsiveness_model(
            frame.basal_log2, frame.enhancer_activity_log2, frame.responsiveness)
        frame["inverse_basal_exponent"] = -frame.basal_log2
        frame["inverse_basal_log2"] = est.inverse_basal(frame.basal_log2, frame.enhancer_activity_log2)
        frame["highlight"] = frame.promoter_id.map({p: g for g, p in highlights.items()}).fillna("")
        long = []
        for model in cfg["models"]:
            m = frame.copy()
            m["assay"], m["model"] = assay, model
            m["x"], m["y"] = m.expression_log2, m[f"{model}_log2"]
            m["within_display_limits"] = m.x.between(*limits) & m.y.between(*limits)
            long.append(m)
            stats.append(dict(assay=assay, model=model, **est.correlation(m.x, m.y),
                              rmse=float(np.sqrt(np.mean((m.y - m.x) ** 2))),
                              n_outside_display=int((~m.within_display_limits).sum())))
        tables[assay] = pd.concat(long, ignore_index=True)
    return tables, pd.DataFrame(stats), exclusions


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--parameters-dir", required=True, help="reporter_parameters output directory")
    parser.add_argument("--benchmark-config", default=str(config.REPO_ROOT / "config/benchmarks/mpra.yaml"))
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    bench = config.benchmark_config({"benchmarks": {"mpra": args.benchmark_config}}, "mpra")
    src = Path(args.parameters_dir)
    obs_path, pairs_path = src / "observations.tsv", src / "pair_metrics.parquet"
    observations = pd.read_csv(obs_path, sep="\t", dtype={"sequence_id": str})
    pairs = pd.read_parquet(pairs_path)
    out = Path(args.outdir)
    code = [__file__, Path(__file__).with_name("estimators.py")]
    inputs = {"observations": obs_path, "pair_metrics": pairs_path, "benchmark_config": args.benchmark_config}

    d = out / "residuals"
    d.mkdir(parents=True, exist_ok=True)
    data, fits, stats = residuals(observations, bench["highlights"]["promoters"],
                                  bench["reporter"]["expected"]["promoter_estimates"])
    files = {"residuals": d / "residuals.tsv", "regressions": d / "regressions.tsv", "statistics": d / "statistics.tsv"}
    data.to_csv(files["residuals"], sep="\t", index=False)
    fits.to_csv(files["regressions"], sep="\t", index=False)
    stats.to_csv(files["statistics"], sep="\t", index=False)
    provenance.write(d, step="mpra_reporter_residuals", inputs=inputs, outputs=files,
                     parameters=bench["residuals"], code=code)
    print(stats.to_string(index=False))

    d = out / "basal_response"
    d.mkdir(parents=True, exist_ok=True)
    data, stats = basal_response(observations)
    files = {"basal_response": d / "basal_response.tsv", "statistics": d / "statistics.tsv"}
    data.to_csv(files["basal_response"], sep="\t", index=False)
    stats.to_csv(files["statistics"], sep="\t", index=False)
    provenance.write(d, step="mpra_reporter_basal_response", inputs=inputs, outputs=files, code=code)
    print(stats.to_string(index=False))

    d = out / "reconstructions"
    d.mkdir(parents=True, exist_ok=True)
    tables, stats, exclusions = reconstructions(pairs, observations, bench["reconstructions"],
                                                bench["highlights"]["formula_promoters"])
    files = {"statistics": d / "statistics.tsv"}
    for assay, table in tables.items():
        files[f"{assay}_comparisons"] = d / f"{assay}_formula_comparisons.tsv.gz"
        files[f"{assay}_exclusions"] = d / f"{assay}_formula_exclusions.tsv"
        table.to_csv(files[f"{assay}_comparisons"], sep="\t", index=False)
        exclusions[assay].to_csv(files[f"{assay}_exclusions"], sep="\t", index=False)
    stats.to_csv(files["statistics"], sep="\t", index=False)
    provenance.write(d, step="mpra_reporter_reconstructions", inputs=inputs, outputs=files,
                     parameters=bench["reconstructions"], code=code)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
