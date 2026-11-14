"""Feature-specific ablations with translated controls: S2d and S2e.

prepare    Build each feature/range cohort (pairs scored in the actual-mask
           run, i.e. actual mask_bp > 0), check that native, actual and the
           four translated controls share pair IDs, contexts and focal seeds,
           and write the per-condition AUPRC input.
summarize  From the vendored-R AUPRCs and bootstrap draws, write the four
           actual-minus-translated contrasts and their mean (S2d), the
           bootstrap interval table, and S2e Spearman agreement.

    python feature.py prepare --scores S --labels L --conditions C --config Y --out DIR/cohort
    Rscript auprc_bootstrap.R DIR/cohort/auprc_input.tsv DIR/auprc 1000 42 combo
    python feature.py summarize --dir DIR --config Y
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import spearmanr

import ablation_io as io
from common import provenance

HERE = Path(__file__).resolve()
SERIES = ["native", "actual", "pooled_translated"] + [f"translated_{i}" for i in range(4)]


def prepare(args):
    cfg = yaml.safe_load(Path(args.config).read_text())["feature"]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    scores = io.read_scores(args.scores)
    labels = io.read_labels(args.labels)
    plan = pd.read_csv(args.conditions, sep="\t")

    def block(condition):
        frame = scores.loc[scores.condition.eq(condition)].set_index("pair_id", verify_integrity=True)
        assert frame.failure_reason.eq("scored").all() and io.boolean(frame.is_within_context).all(), condition
        assert frame.n_permutations.eq(cfg["focal_permutations"]).all(), condition
        lab = labels.loc[frame.index]
        assert lab.ValidConnection.all() and io.boolean(frame.Regulated).equals(lab.Regulated)
        np.testing.assert_allclose(frame.score_oriented, -frame.mean_lfc, atol=5e-6, rtol=0)
        np.testing.assert_allclose(-io.perm_mean(frame.perm_mean_lfcs), frame.score_oriented, atol=5e-6, rtol=0)
        return frame.sort_index()

    native = block("native_n3")
    assert native.reference_changed_bp.eq(0).all()
    blocks, counts, empty, checks = [], [], [], []
    for group, rows in plan.groupby("group", sort=True):
        actual_row = rows.loc[rows.mask_condition.eq("actual")].iloc[0]
        actual = block(actual_row.condition)
        ids = actual.index
        assert len(ids) == actual_row.n_pairs and actual.mask_bp.gt(0).all()
        assert set(ids) <= set(native.index)
        for column in ["context_window", "focal_permutation_seeds"]:
            assert native.loc[ids, column].equals(actual[column]), (group, column)
        feature, region = actual_row.feature, actual_row.spatial_range
        combo = f"t9_{region}_{feature}"
        lab = labels.loc[ids]
        data = pd.DataFrame({"pair_id": ids, "gene_id": lab.gene_id.to_numpy(), "Regulated": lab.Regulated.to_numpy(),
                             "native": native.loc[ids, "score_oriented"].to_numpy(),
                             "actual": actual.score_oriented.to_numpy(),
                             "native_rna_log2_sum": native.loc[ids, "ref_log2_sum"].to_numpy(),
                             "actual_rna_log2_sum": actual.ref_log2_sum.to_numpy()})
        for name in ["mask_bp", "reference_changed_bp", "internal_bp_available", "context_window"]:
            data[name] = actual[name].to_numpy()
        seeds = {tuple(actual.reference_shuffle_seed.astype("int64"))}
        for i in range(cfg["translated_controls"]):
            row = rows.loc[rows.control.eq(f"t{i}")].iloc[0]
            control = block(row.condition)
            assert control.index.equals(ids), row.condition
            for column in ["mask_bp", "context_window", "focal_permutation_seeds"]:
                assert control[column].equals(actual[column]), (row.condition, column)
            assert control.translated_mask_bp.equals(actual.mask_bp)
            assert control.mask_condition.eq("translated").all() and control.translated_offset.ne(0).all()
            seeds.add(tuple(control.reference_shuffle_seed.astype("int64")))
            data[f"translated_{i}"] = control.score_oriented.to_numpy()
        assert len(seeds) == 1 + cfg["translated_controls"], "backgrounds must use distinct reference seeds"
        data["pooled_translated"] = data[[f"translated_{i}" for i in range(4)]].mean(axis=1)
        data = data.assign(combo=combo, spatial_range=region, feature=feature)
        assert not data.isna().any().any()
        blocks.append(data)
        counts.append(dict(combo=combo, spatial_range=region, feature=feature, parent_n=len(native),
                           parent_n_positive=int(labels.loc[native.index, "Regulated"].sum()), n=len(ids),
                           n_positive=int(data.Regulated.sum()), n_negative=int((~data.Regulated).sum()),
                           n_genes=int(data.gene_id.nunique()), n_identity=int(data.reference_changed_bp.eq(0).sum())))
        empty.extend(dict(condition=combo, pair_id=p, reason="empty_actual_mask")
                     for p in sorted(set(native.index) - set(ids)))
        checks.append(dict(combo=combo, native_actual_seeds_equal=True, controls_share_pairs=True,
                           controls_share_mask_bp=True, distinct_background_seeds=len(seeds)))
    source = pd.concat(blocks, ignore_index=True)
    source.to_csv(out / "source_table.tsv.gz", sep="\t", index=False, float_format="%.17g",
                  compression={"method": "gzip", "mtime": 0})
    pd.DataFrame(counts).to_csv(out / "cohort_counts.tsv", sep="\t", index=False)
    pd.DataFrame(empty).to_csv(out / "excluded_empty_masks.tsv.gz", sep="\t", index=False,
                               compression={"method": "gzip", "mtime": 0})
    metric = source[["combo", "gene_id", "Regulated"] + SERIES].rename(columns={s: f"score__{s}" for s in SERIES})
    metric["Regulated"] = metric.Regulated.map({True: "TRUE", False: "FALSE"})
    metric.to_csv(out / "auprc_input.tsv", sep="\t", index=False, float_format="%.17g")
    io.write_json(out / "checks.json", dict(conditions=checks, n_native=len(native),
                                            n_pair_conditions=len(source)))
    provenance.write(out, step="ablations_feature_prepare",
                     inputs={"scores": args.scores, "labels": args.labels, "conditions": args.conditions,
                             "config": args.config},
                     outputs={n: out / n for n in ["source_table.tsv.gz", "cohort_counts.tsv",
                                                   "excluded_empty_masks.tsv.gz", "auprc_input.tsv", "checks.json"]},
                     parameters=cfg, code=[HERE, Path(io.__file__)])


def summarize(args):
    cfg = yaml.safe_load(Path(args.config).read_text())["feature"]
    out = Path(args.dir)
    points = pd.read_csv(out / "auprc/auprc_points.tsv", sep="\t", float_precision="round_trip")
    points["series_id"] = points.series_id.str.removeprefix("score__")
    wide = points.pivot(index="group", columns="series_id", values="estimate")
    meta = points.drop_duplicates("group").set_index("group")
    contributors, stats = [], []
    draws_path = out / "auprc/bootstrap_draws.tsv"
    draws = pd.read_csv(draws_path, sep="\t", float_precision="round_trip") if draws_path.exists() else None
    for combo, full in wide.iterrows():
        n, n_pos = int(meta.loc[combo, "n"]), int(meta.loc[combo, "n_positive"])
        translated = [full[f"translated_{i}"] for i in range(cfg["translated_controls"])]
        contrast = io.translated_contrasts(full["actual"], translated)
        for i, value in enumerate(contrast["contrasts"]):
            contributors.append(dict(combo=combo, replicate=i, actual_auprc=full["actual"],
                                     translated_auprc=translated[i], native_auprc=full["native"],
                                     actual_minus_translated=value, actual_minus_native=full["actual"] - full["native"],
                                     actual_minus_pooled_translated=full["actual"] - full["pooled_translated"],
                                     n=n, n_positive=n_pos))
        if draws is None:
            continue
        d = draws.loc[draws.group.eq(combo)].rename(columns=lambda c: c.removeprefix("score__"))
        boot = d[SERIES].copy()
        boot["actual_minus_mean_translated"] = d.actual - d[[f"translated_{i}" for i in range(4)]].mean(axis=1)
        boot["actual_minus_native"] = d.actual - d.native
        boot["actual_minus_pooled_translated"] = d.actual - d.pooled_translated
        values = dict(full[SERIES])
        values.update(actual_minus_mean_translated=contrast["mean"], actual_minus_native=full["actual"] - full["native"],
                      actual_minus_pooled_translated=full["actual"] - full["pooled_translated"])
        for name, estimate in values.items():
            low, high = np.quantile(boot[name], [0.025, 0.975])
            stats.append(dict(combo=combo, statistic=name, estimate=estimate, ci_lower=low, ci_upper=high, n=n,
                              n_positive=n_pos, n_negative=n - n_pos, n_genes=int(meta.loc[combo, "n_genes"])))
    contributors = pd.DataFrame(contributors)
    contributors.to_csv(out / "s2d_contributors.tsv", sep="\t", index=False, float_format="%.17g")
    means = contributors.groupby("combo").agg(mean_adjusted_auprc_change=("actual_minus_translated", "mean"),
                                              n_contributors=("replicate", "size"), n=("n", "first"),
                                              n_positive=("n_positive", "first")).reset_index()
    means.to_csv(out / "s2d_means.tsv", sep="\t", index=False, float_format="%.17g")
    outputs = {"contributors": out / "s2d_contributors.tsv", "means": out / "s2d_means.tsv"}
    if stats:
        pd.DataFrame(stats).to_csv(out / "s2d_bootstrap_statistics.tsv", sep="\t", index=False, float_format="%.17g")
        outputs["bootstrap_statistics"] = out / "s2d_bootstrap_statistics.tsv"
    # S2e: native versus actual-feature agreement; translated controls do not enter.
    source = pd.read_csv(out / "cohort/source_table.tsv.gz", sep="\t", float_precision="round_trip")
    rows = []
    for combo, block in source.groupby("combo", sort=False):
        for readout, x, y in [("score", "native", "actual"), ("rna", "native_rna_log2_sum", "actual_rna_log2_sum")]:
            rows.append(dict(condition=combo, readout=readout, n_all=len(block), n_positive=int(block.Regulated.sum()),
                             n_negative=int((~block.Regulated).sum()),
                             spearman_all=float(spearmanr(block[x], block[y]).statistic)))
    pd.DataFrame(rows).to_csv(out / "s2e_spearman.tsv", sep="\t", index=False, float_format="%.17g")
    outputs["s2e_spearman"] = out / "s2e_spearman.tsv"
    inputs = {"auprc_points": out / "auprc/auprc_points.tsv", "source_table": out / "cohort/source_table.tsv.gz",
              "config": args.config}
    if draws is not None:
        inputs["bootstrap_draws"] = draws_path
    provenance.write(out, step="ablations_feature", inputs=inputs, outputs=outputs, parameters=cfg,
                     code=[HERE, Path(io.__file__), HERE.parent / "auprc_bootstrap.R"],
                     notes="Contrasts are actual-mask AUPRC minus each translated-control AUPRC on identical pairs; "
                           "intervals are pointwise 95% paired target-gene bootstrap percentiles.")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    for name in ["scores", "labels", "conditions", "config", "out"]:
        p.add_argument(f"--{name}", required=True)
    s = sub.add_parser("summarize")
    s.add_argument("--dir", required=True)
    s.add_argument("--config", required=True)
    args = parser.parse_args()
    {"prepare": prepare, "summarize": summarize}[args.command](args)


if __name__ == "__main__":
    main()
