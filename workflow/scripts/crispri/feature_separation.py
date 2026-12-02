#!/usr/bin/env python3
"""Figure 2c and Supplementary Fig. S2a: feature separation between model calls.

For each comparison (fig2c: AlphaGenome permutation vs ENCODE-rE2G DNase;
s2a: AlphaGenome permutation vs ENCODE-rE2G Extended):

1. Cohort. Links of the feature table (K562 links with in-context
   AlphaGenome permutation scores) that are ValidConnection, AlphaGenome
   eligible and have a finite comparator score. fig2c takes the comparator
   from the r8 matrix (`eligible__rE2G-DNase`); s2a joins the ENCODE-rE2G
   Extended LOCOCV CRISPRi prediction table directly. The two cohorts differ
   and are not unified.
2. Calls. For each model, the inclusive threshold is the score of the
   ceil(0.7 * n_positive)-th highest-scoring CRISPRi positive in that
   cohort; calls are score >= threshold and stay fixed thereafter.
3. Cliff's delta per feature: (#(pos > neg) - #(pos < neg)) / (n_pos * n_neg)
   over model-positive vs model-negative links with finite feature values;
   ties count zero. distanceToTSS uses |distance|; inTAD uses raw > 0.
4. Uncertainty. 10,000 paired bootstrap resamples of target genes
   (version-stripped Ensembl ID; every link of a sampled gene retained with
   its multiplicity), identical for both models and all features; numpy
   default_rng(seed) multinomial draws in batches of 32. Pointwise 95%
   percentile intervals (linear quantiles) of delta_AG - delta_comparator.
   P = min(1, 2 * min(mean(D <= 0), mean(D >= 0))); a zero tail is reported
   as P < 2 / R.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import crispri_lib as lib  # noqa: E402

KEYS = ["chrom", "chromStart", "chromEnd", "measuredGeneEnsemblId"]


def weighted_delta(gene_weights, gene_codes, positive, tie_start, tie_end):
    """Cliff's delta with link weights given by sampled gene multiplicities."""
    weights = gene_weights[:, gene_codes]
    pos = weights * positive
    neg = weights * ~positive
    n_pos = pos.sum(axis=1)
    n_neg = neg.sum(axis=1)
    if np.any(n_pos == 0) or np.any(n_neg == 0):
        raise ValueError("Bootstrap resample lacks one call class")
    cumulative = np.pad(np.cumsum(neg, axis=1), ((0, 0), (1, 0)))
    lower = cumulative[:, tie_start]
    higher = n_neg[:, None] - cumulative[:, tie_end]
    return (pos * (lower - higher)).sum(axis=1) / (n_pos * n_neg)


def cliffs_delta(x, positive):
    """Exact Cliff's delta and comparison counts (ties contribute zero)."""
    finite = np.isfinite(x)
    a = x[positive & finite]
    b = np.sort(x[~positive & finite])
    below = np.searchsorted(b, a, side="left")
    at_or_below = np.searchsorted(b, a, side="right")
    higher = int(below.sum())
    lower = int((len(b) - at_or_below).sum())
    ties = int((at_or_below - below).sum())
    total = len(a) * len(b)
    assert higher + lower + ties == total
    return dict(cliffs_delta=(higher - lower) / total, n_positive=len(a), n_negative=len(b),
                missing_positive=int((positive & ~finite).sum()),
                missing_negative=int((~positive & ~finite).sum()),
                n_positive_higher=higher, n_negative_higher=lower, n_tied=ties, n_comparisons=total,
                probability_superiority_ties_half=(higher + 0.5 * ties) / total)


def threshold(scores, regulated, target):
    positives = np.sort(scores[regulated])[::-1]
    value = float(positives[math.ceil(target * len(positives)) - 1])
    return value, scores >= value


def derive(values, rule):
    if rule == "abs":
        return np.abs(values), "abs(raw distance in bp)"
    if rule == "indicator_positive":
        return np.where(np.isfinite(values), (values > 0).astype(float), np.nan), "indicator(raw > 0)"
    return values, "raw feature value"


def build_cohort(name, spec, features_path, obs, comparators, lococv, checks):
    table = lib.read_tsv(features_path, dtype={"measuredGeneEnsemblId": str})
    prefix = spec["feature_prefix"]
    table = table.rename(columns={prefix + f: f for f in spec["features"]})
    table["measuredGeneEnsemblId"] = lib.strip_version(table.measuredGeneEnsemblId)
    frame = obs.assign(measuredGeneEnsemblId=lib.strip_version(obs.measuredGeneEnsemblId))
    universe_expected = frame.ValidConnection & frame.status__ag_permutation_midpoint.eq("eligible")
    joined = lib.left_join(table, frame, KEYS, "K562 cohort observations")
    if not joined.source_row_present.all():
        raise ValueError(f"{name}: feature rows missing from the benchmark")
    extra = [c for c in table.columns if c not in KEYS]
    joined = pd.concat([joined, table[extra].add_prefix("table__").reset_index(drop=True)], axis=1)
    checks[f"{name}_feature_rows"] = len(table)
    checks[f"{name}_feature_rows_equal_valid_ag_eligible_links"] = bool(
        len(table) == int(universe_expected.sum()) and joined.status__ag_permutation_midpoint.eq("eligible").all())
    if not np.array_equal(joined.Regulated.to_numpy(dtype=bool), lib.boolean(joined.table__Regulated).to_numpy()):
        raise ValueError(f"{name}: labels disagree with the benchmark")
    for feature in spec["features"]:
        joined[feature] = joined[f"table__{feature}"]
    ag = joined.score__ag_permutation_midpoint.to_numpy(dtype=float)
    diff = np.nanmax(np.abs(ag - joined.table__score_oriented.to_numpy(dtype=float)))
    checks[f"{name}_ag_score_max_abs_diff_vs_feature_table"] = float(diff)
    if diff > 1e-12:
        raise ValueError(f"{name}: AlphaGenome scores disagree with the feature table")
    if spec["comparator_source"] == "k562_comparators":
        comp = joined[f"score__{spec['comparator']}"].to_numpy(dtype=float)
        keep = joined[f"status__{spec['comparator']}"].eq("eligible").to_numpy() & np.isfinite(comp)
        flag = lib.boolean(joined["table__source_eligible__rE2G-DNase"]).to_numpy()
        checks[f"{name}_comparator_eligibility_equals_source_flag"] = bool(np.array_equal(keep, flag))
        if not checks[f"{name}_comparator_eligibility_equals_source_flag"]:
            raise ValueError(f"{name}: comparator eligibility differs from the feature cohort")
    else:
        ref = lococv.rename(columns={"#chr": "chrom", "start": "chromStart", "end": "chromEnd"})
        ref["measuredGeneEnsemblId"] = lib.strip_version(ref.TargetGeneEnsemblID)
        ref = ref[KEYS + ["Score"]]
        matched = lib.left_join(joined[KEYS], ref, KEYS, "rE2G Extended LOCOCV table")
        comp = pd.to_numeric(matched.Score).to_numpy(dtype=float)
        keep = np.isfinite(comp) & np.isfinite(ag)
        r8 = joined[f"score__{spec['comparator']}"].to_numpy(dtype=float)
        r8_ok = joined[f"status__{spec['comparator']}"].eq("eligible").to_numpy()
        both = keep & r8_ok
        checks[f"{name}_lococv_vs_r8_both_present"] = int(both.sum())
        checks[f"{name}_lococv_only"] = int((keep & ~r8_ok).sum())
        checks[f"{name}_r8_only"] = int((~keep & r8_ok).sum())
        checks[f"{name}_lococv_vs_r8_max_abs_diff"] = float(np.max(np.abs(comp[both] - r8[both])))
        checks[f"{name}_lococv_vs_r8_n_diff_gt_1e-9"] = int((np.abs(comp[both] - r8[both]) > 1e-9).sum())
    excluded = joined.loc[~keep, KEYS + ["Regulated"]].copy()
    excluded["reason"] = f"Missing or ineligible {spec['comparator']} score"
    data = joined.loc[keep, KEYS + ["name", "Regulated"] + spec["features"]].reset_index(drop=True)
    data["score_AG"] = ag[keep]
    data["score_comparator"] = comp[keep]
    return data, excluded


def run(name, spec, cfg, data, iterations, seed, outdir):
    expected = spec.get("expected") or {}
    n_regulated = int(data.Regulated.sum())
    gene_codes, genes = pd.factorize(data.measuredGeneEnsemblId, sort=True)
    observed = dict(n_pairs=len(data), n_positive=n_regulated, n_genes=len(genes))
    for key, value in expected.items():
        if observed[key] != value:
            raise ValueError(f"{name}: expected {key}={value}, observed {observed[key]}")
    regulated = data.Regulated.to_numpy(dtype=bool)
    models = [("AG", "score_AG"), ("comparator", "score_comparator")]
    classification, calls = [], {}
    for model, column in models:
        cut, call = threshold(data[column].to_numpy(dtype=float), regulated, cfg["recall_target"])
        calls[model] = call
        data[f"{model}_positive"] = call
        tp = int((call & regulated).sum())
        classification.append(dict(model=model, model_id="ag_permutation_midpoint" if model == "AG" else spec["comparator"],
                                   threshold=cut, n_pairs=len(data), n_regulated=n_regulated,
                                   n_positive=int(call.sum()), n_negative=int((~call).sum()),
                                   n_true_positive=tp, recall=tp / n_regulated))
    rows, prepared = [], []
    for order, feature in enumerate(spec["features"], 1):
        x, derivation = derive(data[feature].to_numpy(dtype=float), cfg["derivations"].get(feature))
        finite = np.isfinite(x)
        idx = np.flatnonzero(finite)
        idx = idx[np.argsort(x[idx], kind="stable")]
        ordered = x[idx]
        left = np.searchsorted(ordered, ordered, side="left")
        right = np.searchsorted(ordered, ordered, side="right")
        per_model = []
        for model, _ in models:
            row = cliffs_delta(x, calls[model])
            args = (gene_codes[idx], calls[model][idx], left, right)
            check = weighted_delta(np.ones((1, len(genes)), dtype=np.int64), *args)[0]
            assert np.isclose(check, row["cliffs_delta"], atol=1e-14)
            per_model.append(args)
            rows.append(dict(display_order=order, feature=feature, model=model, **row, feature_derivation=derivation))
        prepared.append(per_model)
    observed_rows = []
    for order, feature in enumerate(spec["features"], start=1):
        x, derivation = derive(pd.to_numeric(data[feature], errors="coerce").to_numpy(dtype=float),
                               cfg["derivations"].get(feature))
        observed_rows.append(dict(display_order=order, feature=feature, model="CRISPRi",
                                  **cliffs_delta(x, regulated), feature_derivation=derivation))
    stats = pd.DataFrame(rows)
    observed_stats = pd.DataFrame(observed_rows)

    rng = np.random.default_rng(seed)
    samples = np.empty((iterations, len(spec["features"]), 2))
    probability = np.full(len(genes), 1 / len(genes))
    for start in range(0, iterations, 32):
        stop = min(start + 32, iterations)
        weights = rng.multinomial(len(genes), probability, size=stop - start)
        for j, per_model in enumerate(prepared):
            for k, args in enumerate(per_model):
                samples[start:stop, j, k] = weighted_delta(weights, *args)
    differences = samples[:, :, 0] - samples[:, :, 1]
    low, high = np.quantile(differences, [0.025, 0.975], axis=0, method="linear")
    intervals, pvalues = [], []
    for j, feature in enumerate(spec["features"]):
        block = stats.loc[stats.feature.eq(feature)].set_index("model").cliffs_delta
        significant = bool(low[j] > 0 or high[j] < 0)
        d = differences[:, j]
        n_le, n_ge = int((d <= 0).sum()), int((d >= 0).sum())
        p = min(1.0, 2 * min(n_le, n_ge) / iterations)
        intervals.append(dict(display_order=j + 1, feature=feature, delta_AG=block["AG"],
                              delta_comparator=block["comparator"],
                              difference_AG_minus_comparator=block["AG"] - block["comparator"],
                              difference_ci_low=low[j], difference_ci_high=high[j],
                              significant_95pct=significant, asterisk="*" if significant else "",
                              n_bootstraps=iterations, n_gene_clusters=len(genes), seed=seed))
        pvalues.append(dict(feature=feature, n_bootstraps=iterations, n_le_zero=n_le, n_ge_zero=n_ge,
                            bootstrap_tail_fraction=p, p_value=p if p > 0 else np.nan,
                            p_upper_display_bound=2 / iterations if p == 0 else np.nan,
                            p_label=f"P < {2 / iterations:g}" if p == 0 else f"P = {p:.4f}"))
    outdir.mkdir(parents=True, exist_ok=True)
    files = {}
    for fname, frame in [("classification_statistics.tsv", pd.DataFrame(classification)),
                         ("cliffs_delta_statistics.tsv", stats),
                         ("crispri_cliffs_delta.tsv", observed_stats),
                         ("cliffs_delta_intervals.tsv", pd.DataFrame(intervals)),
                         ("pvalues.tsv", pd.DataFrame(pvalues)),
                         ("observations.tsv.gz", data)]:
        frame.to_csv(outdir / fname, sep="\t", index=False)
        files[fname] = outdir / fname
    np.savez_compressed(outdir / "cliffs_delta_gene_bootstrap.npz", features=np.array(spec["features"]),
                        models=np.array(["AG", spec["comparator"]]), deltas=samples,
                        differences_AG_minus_comparator=differences)
    files["cliffs_delta_gene_bootstrap.npz"] = outdir / "cliffs_delta_gene_bootstrap.npz"
    return files, observed


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--analysis", choices=["fig2c", "s2a"], required=True)
    parser.add_argument("--observations", required=True, type=Path, help="K562 cohort observations.tsv.gz")
    parser.add_argument("--features", required=True, type=Path)
    parser.add_argument("--lococv", type=Path, help="k562_re2g_extended_lococv_crispr.tsv.gz (s2a)")
    parser.add_argument("--iterations", type=int, default=None)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()
    cfg = lib.load_yaml(args.config)["feature_separation"]
    spec = cfg[args.analysis]
    iterations = cfg["iterations"] if args.iterations is None else args.iterations
    obs = lib.read_tsv(args.observations, dtype={"measuredGeneEnsemblId": str})
    for column in ["Regulated", "ValidConnection"]:
        obs[column] = lib.boolean(obs[column])
    lococv = lib.read_tsv(args.lococv, dtype={"TargetGeneEnsemblID": str}) if args.lococv else None
    checks = {}
    data, excluded = build_cohort(args.analysis, spec, args.features, obs, None, lococv, checks)
    files, observed = run(args.analysis, spec, cfg, data, iterations, cfg["seed"], args.outdir)
    excluded.to_csv(args.outdir / "excluded_links.tsv", sep="\t", index=False)
    files["excluded_links.tsv"] = args.outdir / "excluded_links.tsv"
    checks.update(observed)
    (args.outdir / "checks.json").write_text(json.dumps(checks, indent=2) + "\n")
    files["checks.json"] = args.outdir / "checks.json"
    inputs = {"observations": args.observations, "features": args.features, "config": args.config}
    if args.lococv:
        inputs["lococv"] = args.lococv
    provenance.write(args.outdir, step=f"crispri_feature_separation_{args.analysis}", inputs=inputs,
                     outputs=files, parameters={"spec": spec, "iterations": iterations, "seed": cfg["seed"],
                                                "recall_target": cfg["recall_target"],
                                                "resampling_unit": cfg["resampling_unit"]},
                     code=[__file__, HERE / "crispri_lib.py"], data_dir=args.data_dir)
    print(json.dumps(checks, indent=2))
    print(lib.read_tsv(args.outdir / "cliffs_delta_intervals.tsv").to_string(index=False))


if __name__ == "__main__":
    main()
