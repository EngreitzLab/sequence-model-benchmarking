#!/usr/bin/env python3
"""Reporter MPRA alignment and parameter estimation (Figure 2f/g, inputs to 2e/h/i, S3b/c).

Reads released pair observations and AlphaGenome reporter exon sums, applies
the pair filters, fits the pooled mean/sample-SD alignment, estimates basal
strength, enhancer activity and responsiveness within each library for both
assays, and writes observations, statistics and pair tables.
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

PROMOTER = ["library", "promoter_id"]


def load_pairs(pairs_path, scores_path, cfg):
    pairs = pd.read_csv(pairs_path, sep="\t", dtype={"promoter_id": str, "enhancer_id": str})
    assert pairs.pair_uid.is_unique
    assert not pairs.duplicated(["library", "enhancer_id", "promoter_id"]).any()
    track = cfg["track"]
    if cfg.get("model") == "ag2":
        metadata = pd.read_parquet(scores_path, columns=["model", "model_version", "imputation_mode", "track_biosample_name", "column", "ag2_track_name"])
        selected = pd.read_csv(Path(scores_path).parent / "selected_tracks.tsv", sep="\t")
        selected = selected.loc[selected["head"].eq(track["head"]) & selected.ag1_equivalent.eq(track["track_index"])]
        assert len(selected) == 1
        row = selected.iloc[0]
        assert row.column == track["request_column"] and row.response_column == track["response_column"]
        assert row["name"] == track["api_name"]
        assert metadata["column"].eq(track["request_column"]).all() and metadata.ag2_track_name.eq(track["api_name"]).all()
        assert metadata.model.eq("ag2").all() and metadata.model_version.eq(cfg["model_version"]).all()
        assert metadata.imputation_mode.eq("observed").all() and metadata.track_biosample_name.eq("K562").all()
    scores = pd.read_parquet(scores_path, columns=[
        "pair_uid", "construct_condition", "head", "track_index", "region_name", "score_sum",
        "construct_within_model_window", "model_sequence_length"])
    rna = scores.loc[scores.construct_condition.eq(cfg["construct_condition"])
                     & scores["head"].eq(track["head"]) & scores.track_index.eq(track["track_index"])
                     & scores.region_name.eq(cfg["region"])]
    assert rna.pair_uid.is_unique and set(rna.pair_uid) == set(pairs.pair_uid)
    assert rna.construct_within_model_window.all()
    assert rna.model_sequence_length.eq(cfg["model_sequence_length_bp"]).all()
    assert np.isfinite(rna.score_sum).all() and rna.score_sum.ge(0).all()
    return pairs.merge(rna[["pair_uid", "score_sum"]].rename(columns={"score_sum": "ag_rna_raw"}),
                       on="pair_uid", validate="one_to_one")


def apply_filters(pairs, cfg):
    pairs = pairs.copy()
    pairs["is_negative_enhancer"] = pairs.enhancer_id.isin(cfg["negative_enhancers"])
    pairs["exclusion_reason"] = ""
    enh = pairs.enhancer_id.str
    for reason, mask in [
        ("missing_source_parameters", pairs.presp.isna() | pairs.basal.isna()),
        ("seq14780", enh.contains("seq14780", case=False, regex=False)),
        ("gabpa", enh.contains("gabpa", case=False, regex=False)),
        ("barcode_count_below_10", pairs.BC_count.lt(cfg["minimum_barcode_count"])),
    ]:
        pairs.loc[mask & pairs.exclusion_reason.eq(""), "exclusion_reason"] = reason
    return pairs


def derive(kept, value, cfg):
    """Basal, effects, activity and responsiveness for one log2 column."""
    basal = est.basal_strength(kept, value)
    effects = kept.merge(basal[PROMOTER + ["basal_log2"]], on=PROMOTER, how="inner",
                         validate="many_to_one")
    effects["effect_log2"] = effects[value] - effects.basal_log2
    activity = est.enhancer_activity(effects, "effect_log2", cfg["minimum_promoters_per_enhancer"])
    resp, _ = est.responsiveness(effects, "effect_log2", activity,
                                 cfg["minimum_enhancers_per_promoter_fit"])
    return basal, effects, activity, resp


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pairs", required=True)
    parser.add_argument("--scores", required=True)
    parser.add_argument("--benchmark-config", default=str(config.REPO_ROOT / "config/benchmarks/mpra.yaml"))
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    bench = config.benchmark_config({"benchmarks": {"mpra": args.benchmark_config}}, "mpra")
    cfg = bench["reporter"]
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    pairs = apply_filters(load_pairs(args.pairs, args.scores, cfg), cfg)
    kept = pairs.loc[pairs.exclusion_reason.eq("")].copy()
    assert len(kept) == cfg["expected"]["retained_pairs"]
    for library, group in kept.groupby("library"):
        counts = dict(pairs=len(group), promoters=group.promoter_id.nunique(),
                      enhancers=group.enhancer_id.nunique())
        assert counts == cfg["expected"]["kept_counts"][library], (library, counts)

    # Pooled alignment over both libraries (in-sample distribution matching).
    kept["ag_log2_rna_raw"] = np.log2(kept.ag_rna_raw + cfg["epsilon"])
    a, b = est.fit_alignment(kept.ag_log2_rna_raw, kept.median_log2p1_bc_score)
    kept["ag_log2_rna_aligned"] = a * kept.ag_log2_rna_raw + b
    alignment = dict(a=a, b=b, n_pairs=len(kept), mean_ag=float(kept.ag_log2_rna_raw.mean()),
                     sd_ag=float(kept.ag_log2_rna_raw.std(ddof=1)),
                     mean_mpra=float(kept.median_log2p1_bc_score.mean()),
                     sd_mpra=float(kept.median_log2p1_bc_score.std(ddof=1)),
                     fitting_cohort="retained pairs, both libraries pooled",
                     interpretation="in-sample distribution alignment; not an independent calibration")

    results = {name: derive(kept, column, cfg) for name, column in [
        ("ag", "ag_log2_rna_aligned"), ("ag_raw", "ag_log2_rna_raw"), ("mpra", "median_log2p1_bc_score")]}
    ag_basal, ag_effects, ag_act, ag_resp = results["ag"]
    mp_basal, mp_effects, mp_act, _ = results["mpra"]
    _, _, raw_act, raw_resp = results["ag_raw"]
    raw_basal = results["ag_raw"][0]

    # Pair-level table with both assays' basal-subtracted effects.
    effects = ag_effects.rename(columns={"basal_log2": "ag_basal_log2", "effect_log2": "ag_effect_log2"})
    effects = effects.merge(mp_basal[PROMOTER + ["basal_log2"]].rename(columns={"basal_log2": "mpra_basal_log2"}),
                            on=PROMOTER, validate="many_to_one")
    effects["mpra_effect_log2"] = effects.median_log2p1_bc_score - effects.mpra_basal_log2

    labels = pairs.loc[pairs.library.eq("203Ex78P"), ["enhancer_id", "enhancer_altname"]].drop_duplicates()
    assert labels.enhancer_id.is_unique
    series = {e: s for s, ids in bench["highlights"]["enhancer_series"].items() for e in ids}
    promoter_series = {p: f"mpra_{g.lower()}" for p, g in bench["highlights"]["promoters"].items()}

    enh = ag_act.merge(mp_act[["library", "enhancer_id", "activity_log2"]].rename(columns={"activity_log2": "mpra"}),
                       on=["library", "enhancer_id"], validate="one_to_one")
    enh = enh.merge(raw_act[["library", "enhancer_id", "activity_log2"]].rename(columns={"activity_log2": "raw"}),
                    on=["library", "enhancer_id"], validate="one_to_one")
    enh = enh.merge(labels, on="enhancer_id", how="left", validate="many_to_one")
    rows = [dict(parameter="enhancer_activity", library=r.library, sequence_id=r.enhancer_id, gene_name="",
                 biological_label=r.enhancer_altname if isinstance(r.enhancer_altname, str) else "",
                 series_id=series.get(r.enhancer_id, "mpra_background"), mpra_value=r.mpra,
                 ag_value=r.activity_log2, ag_raw_value=r.raw, n_partners=r.n_promoters,
                 eligible=bool(r.eligible), exclusion_reason="" if r.eligible else "fewer_than_15_promoters")
            for r in enh.itertuples()]
    prom = ag_basal.rename(columns={"basal_log2": "ag"}).merge(
        mp_basal[PROMOTER + ["basal_log2"]].rename(columns={"basal_log2": "mpra"}), on=PROMOTER, validate="one_to_one")
    prom = prom.merge(raw_basal[PROMOTER + ["basal_log2"]].rename(columns={"basal_log2": "raw"}), on=PROMOTER)
    prom = prom.merge(ag_resp, on=PROMOTER, how="left", validate="one_to_one")
    prom = prom.merge(raw_resp[PROMOTER + ["responsiveness"]].rename(columns={"responsiveness": "raw_resp"}),
                      on=PROMOTER, how="left", validate="one_to_one")
    source = kept.groupby(PROMOTER).agg(gene_name=("gene_name", "first"), presp=("presp", "first"),
                                         presp_values=("presp", "nunique")).reset_index()
    assert source.presp_values.eq(1).all()
    prom = prom.merge(source, on=PROMOTER, validate="one_to_one")
    for r in prom.itertuples():
        common = dict(library=r.library, sequence_id=r.promoter_id, gene_name=r.gene_name,
                      biological_label=r.gene_name, series_id=promoter_series.get(r.promoter_id, "mpra_background"))
        rows.append(dict(parameter="basal_strength", **common, mpra_value=r.mpra, ag_value=r.ag,
                         ag_raw_value=r.raw, n_partners=r.n_negative_enhancers, eligible=True, exclusion_reason=""))
        ok = bool(np.isfinite(r.responsiveness))
        rows.append(dict(parameter="responsiveness", **common, mpra_value=r.presp, ag_value=r.responsiveness,
                         ag_raw_value=r.raw_resp, n_partners=r.n_enhancers_fit, eligible=ok,
                         exclusion_reason="" if ok else "insufficient_fit_enhancers"))
    observations = pd.DataFrame(rows)
    assert not observations.duplicated(["parameter", "library", "sequence_id"]).any()
    eligible = observations.loc[observations.eligible]
    counts = eligible.groupby("parameter").size().to_dict()
    assert counts["enhancer_activity"] == cfg["expected"]["enhancer_estimates"], counts
    assert counts["basal_strength"] == counts["responsiveness"] == cfg["expected"]["promoter_estimates"], counts

    stats_rows = []
    for parameter, group in eligible.groupby("parameter"):
        for library in sorted(group.library.unique()) + ["pooled"]:
            d = group if library == "pooled" else group.loc[group.library.eq(library)]
            for scale, column in [("aligned", "ag_value"), ("raw", "ag_raw_value")]:
                stats_rows.append(dict(parameter=parameter, library=library, ag_scale=scale,
                                       n_unique_sequences=d.sequence_id.nunique(),
                                       **est.correlation(d.mpra_value, d[column])))
    statistics = pd.DataFrame(stats_rows)

    # S3b reporter records: every pair, the same alignment, no pair filters.
    pairs["ag_log2_rna_raw"] = np.log2(pairs.ag_rna_raw + cfg["epsilon"])
    expression = pairs[["pair_uid", "library", "enhancer_id", "promoter_id", "gene_name", "BC_count",
                        "median_log2p1_bc_score", "ag_rna_raw", "ag_log2_rna_raw", "exclusion_reason"]].copy()
    expression["context"] = "ag_mpra"
    expression["x"] = expression.median_log2p1_bc_score
    expression["y"] = a * expression.ag_log2_rna_raw + b
    assert len(expression) == cfg["expected"]["expression_records"]
    expression_stats = pd.DataFrame([dict(context="ag_mpra", **est.correlation(expression.x, expression.y))])

    coverage = pairs.groupby(["library", "exclusion_reason"]).size().rename("n_pairs").reset_index()
    coverage["exclusion_reason"] = coverage.exclusion_reason.replace("", "kept")
    files = {
        "observations": out / "observations.tsv", "statistics": out / "statistics.tsv",
        "coverage": out / "coverage.tsv", "excluded_pairs": out / "excluded_pairs.tsv.gz",
        "pair_metrics": out / "pair_metrics.parquet", "pair_effects": out / "pair_effects.parquet", "expression_records": out / "expression_records.tsv.gz",
        "expression_statistics": out / "expression_statistics.tsv",
        "alignment": out / "alignment.json",
    }
    observations.to_csv(files["observations"], sep="\t", index=False)
    statistics.to_csv(files["statistics"], sep="\t", index=False)
    coverage.to_csv(files["coverage"], sep="\t", index=False)
    pairs.loc[pairs.exclusion_reason.ne("")].to_csv(files["excluded_pairs"], sep="\t", index=False)
    kept.to_parquet(files["pair_metrics"], index=False)
    effects.to_parquet(files["pair_effects"], index=False)
    expression.to_csv(files["expression_records"], sep="\t", index=False)
    expression_stats.to_csv(files["expression_statistics"], sep="\t", index=False)
    files["alignment"].write_text(json.dumps(alignment, indent=2) + "\n")
    inputs = {"pairs": args.pairs, "scores": args.scores, "benchmark_config": args.benchmark_config}
    if cfg.get("model") == "ag2":
        inputs["selected_tracks"] = Path(args.scores).parent / "selected_tracks.tsv"
    provenance.write(out, step="mpra_reporter_parameters",
                     inputs=inputs,
                     outputs=files, parameters=cfg,
                     code=[__file__, Path(__file__).with_name("estimators.py")])
    print(statistics.query("library == 'pooled' and ag_scale == 'aligned'").to_string(index=False))


if __name__ == "__main__":
    main()
