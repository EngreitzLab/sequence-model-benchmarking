"""Internal composition controls: S2f (AUPRC and RNA changes) and S2g.

prepare    Rebuild the common cohort (ValidConnection pairs scored, in
           context and finite in all 34 inputs), check focal-permutation
           count, matched selected bp and contexts, and write the AUPRC input
           (score__* AUPRC columns, rna__* log2 RNA changes).
summarize  From vendored-R point estimates and paired gene-bootstrap draws,
           write edited-minus-native AUPRC and mean log2 RNA change with 95%
           percentile intervals (S2f), and S2g Spearman agreement for the
           distributed layout.

    python composition.py prepare --scores S --labels L --conditions C --run-metadata M --config Y --out DIR/cohort
    Rscript auprc_bootstrap.R DIR/cohort/auprc_input.tsv DIR/auprc 1000 42
    python composition.py summarize --dir DIR --config Y
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import spearmanr

import ablation_io as io
from common import provenance

HERE = Path(__file__).resolve()


def prepare(args):
    cfg = yaml.safe_load(Path(args.config).read_text())["composition"]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    scores = io.read_scores(args.scores)
    labels = io.read_labels(args.labels)
    conditions = pd.read_csv(args.conditions, sep="\t")
    runs = json.loads(Path(args.run_metadata).read_text())["conditions"]
    eligible = [set(labels.index[labels.ValidConnection])]
    frames, coverage = {}, []

    def read(name, ref_only=False, require_rna=True):
        run = runs[name]["run"]
        assert run["center_strategy"] == "midpoint" and run["fixed_context"] is None
        assert run["track_config"] == "single:571" and run["permute_width"] == 2000
        assert run["shuffle_mode"] == "dinucleotide"
        assert run["n_permutations"] == (0 if ref_only else cfg["focal_permutations"])
        d = scores.loc[scores.condition.eq(name)].set_index("pair_id", verify_integrity=True)
        ok = d.failure_reason.eq("scored_ref_only" if ref_only else "scored") & io.boolean(d.is_within_context)
        if require_rna:
            ok &= np.isfinite(d.ref_log2_sum)
        if not ref_only:
            ok &= np.isfinite(d.score_oriented) & np.isfinite(d.mean_lfc)
            assert d.loc[ok, "n_permutations"].eq(cfg["focal_permutations"]).all()
            np.testing.assert_allclose(d.loc[ok, "score_oriented"], -d.loc[ok, "mean_lfc"], atol=5e-6)
        ids = set(d.index[ok]) & eligible[0]
        eligible.append(ids)
        coverage.append(dict(condition=name, rows=len(d), successful_valid=len(ids),
                             statuses=json.dumps(d.failure_reason.value_counts().to_dict())))
        frames[name] = d
        return run

    read("native", require_rna=False)
    read("native_rna", ref_only=True)
    for item in conditions.itertuples():
        run = read(item.condition)
        assert run["perturbation_as_reference"]
        if item.round == "round4":
            assert run["seed_policy"] == "stable-pair-v1" and run["shuffle_engine"] == "inrepo-altschul"
    ids = sorted(set.intersection(*eligible))
    lab = labels.loc[ids]
    assert len(ids) == cfg["n_pairs"] and lab.Regulated.sum() == cfg["n_positive"]
    d = pd.DataFrame({"pair_id": ids, "gene_id": lab.gene_id.to_numpy(), "Regulated": lab.Regulated.to_numpy()})
    d["score__native"] = frames["native"].loc[ids, "score_oriented"].to_numpy()
    d["native_log2_rna"] = frames["native_rna"].loc[ids, "ref_log2_sum"].to_numpy()
    selected = {f: frames[f"centered_dinucleotide_{f}"].loc[ids, "internal_bp_perturbed"] for f in cfg["fractions"]}
    for f in cfg["fractions"]:
        d[f"selected_bp__{f}"] = selected[f].to_numpy()
    for item in conditions.itertuples():
        x = frames[item.condition].loc[ids]
        np.testing.assert_array_equal(x.context_window, frames["native"].loc[ids, "context_window"])
        np.testing.assert_array_equal(x.internal_bp_perturbed, selected[item.fraction])
        d[f"score__{item.condition}"] = x.score_oriented.to_numpy()
        d[f"rna__{item.condition}"] = (x.ref_log2_sum - frames["native_rna"].loc[ids, "ref_log2_sum"]).to_numpy()
    assert np.isfinite(d.filter(regex="^(score__|rna__|native_log2)").to_numpy()).all()
    d.to_csv(out / "source_table.tsv.gz", sep="\t", index=False, float_format="%.17g",
             compression={"method": "gzip", "mtime": 0})
    metric = d[["gene_id", "Regulated"] + [c for c in d if c.startswith(("score__", "rna__"))]].copy()
    metric["Regulated"] = metric.Regulated.map({True: "TRUE", False: "FALSE"})
    metric.to_csv(out / "auprc_input.tsv", sep="\t", index=False, float_format="%.17g")
    excluded = labels.loc[~labels.index.isin(ids), ["Regulated", "ValidConnection"]].copy()
    excluded["reason"] = np.where(excluded.ValidConnection, "not_successful_in_every_condition", "invalid_connection")
    excluded.reset_index().to_csv(out / "excluded_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(coverage).to_csv(out / "coverage.tsv", sep="\t", index=False)
    conditions.to_csv(out / "conditions.tsv", sep="\t", index=False)
    provenance.write(out, step="ablations_composition_prepare",
                     inputs={"scores": args.scores, "labels": args.labels, "conditions": args.conditions,
                             "run_metadata": args.run_metadata, "config": args.config},
                     outputs={n: out / n for n in ["source_table.tsv.gz", "auprc_input.tsv", "excluded_pairs.tsv",
                                                   "coverage.tsv", "conditions.tsv"]},
                     parameters=cfg, code=[HERE, Path(io.__file__)],
                     notes=f"{len(ids)} pairs, {int(lab.Regulated.sum())} positives, {lab.gene_id.nunique()} genes")


def summarize(args):
    cfg = yaml.safe_load(Path(args.config).read_text())["composition"]
    out = Path(args.dir)
    conditions = pd.read_csv(out / "cohort/conditions.tsv", sep="\t")
    points = pd.read_csv(out / "auprc/auprc_points.tsv", sep="\t", float_precision="round_trip")
    point = points.set_index("series_id").estimate
    n, n_pos, n_genes = (int(points[c].iloc[0]) for c in ["n", "n_positive", "n_genes"])
    draws = pd.read_csv(out / "auprc/bootstrap_draws.tsv", sep="\t", float_precision="round_trip")
    rows = []
    for item in conditions.itertuples():
        for metric, prefix in [("delta_auprc", "score__"), ("rna_log2_fc", "rna__")]:
            name = prefix + item.condition
            if metric == "delta_auprc":
                value = point[name] - point["score__native"]
                boot = draws[name] - draws["score__native"]  # difference within each draw
            else:
                value, boot = point[name], draws[name]
            low, high = np.quantile(boot, [0.025, 0.975])
            rows.append(dict(layout=item.layout, style=item.style, fraction=item.fraction, metric=metric,
                             estimate=value, ci_lower=low, ci_upper=high, n=n, n_positive=n_pos, n_genes=n_genes,
                             absolute_auprc=point["score__" + item.condition]))
    for layout, style in conditions[["layout", "style"]].drop_duplicates().itertuples(index=False, name=None):
        for metric in ["delta_auprc", "rna_log2_fc"]:
            rows.append(dict(layout=layout, style=style, fraction=0, metric=metric, estimate=0.0, ci_lower=0.0,
                             ci_upper=0.0, n=n, n_positive=n_pos, n_genes=n_genes,
                             absolute_auprc=point["score__native"]))
    stats = pd.DataFrame(rows).sort_values(["layout", "style", "metric", "fraction"])
    stats.to_csv(out / "s2f_statistics.tsv", sep="\t", index=False, float_format="%.17g")
    source = pd.read_csv(out / "cohort/source_table.tsv.gz", sep="\t", float_precision="round_trip")
    corr = []
    for item in conditions.loc[conditions.layout.eq("distributed")].itertuples():
        for readout in ["score", "rna"]:
            if readout == "score":
                x, y = source.score__native, source[f"score__{item.condition}"]
            else:
                x = source.native_log2_rna
                y = source.native_log2_rna + source[f"rna__{item.condition}"]
            corr.append(dict(condition=item.condition, layout=item.layout, style=item.style, fraction=item.fraction,
                             readout=readout, n_all=len(source), n_positive=int(source.Regulated.sum()),
                             n_negative=int((~source.Regulated).sum()), spearman_all=float(spearmanr(x, y).statistic)))
    pd.DataFrame(corr).to_csv(out / "s2g_spearman.tsv", sep="\t", index=False, float_format="%.17g")
    provenance.write(out, step="ablations_composition",
                     inputs={"auprc_points": out / "auprc/auprc_points.tsv",
                             "bootstrap_draws": out / "auprc/bootstrap_draws.tsv",
                             "source_table": out / "cohort/source_table.tsv.gz", "config": args.config},
                     outputs={"s2f_statistics": out / "s2f_statistics.tsv", "s2g_spearman": out / "s2g_spearman.tsv"},
                     parameters=cfg, code=[HERE, Path(io.__file__), HERE.parent / "auprc_bootstrap.R"],
                     notes="RNA readout is the mean over pairs of edited minus native log2(exon sum + 1e-8), "
                           "not the linear percent used by Figure 2d.")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    for name in ["scores", "labels", "conditions", "run-metadata", "config", "out"]:
        p.add_argument(f"--{name}", required=True)
    s = sub.add_parser("summarize")
    s.add_argument("--dir", required=True)
    s.add_argument("--config", required=True)
    args = parser.parse_args()
    {"prepare": prepare, "summarize": summarize}[args.command](args)


if __name__ == "__main__":
    main()
