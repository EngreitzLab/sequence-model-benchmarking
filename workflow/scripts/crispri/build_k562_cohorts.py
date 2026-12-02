#!/usr/bin/env python3
"""Match K562 CRISPRi links to every predictor and build the K562 cohorts.

Writes, under --outdir:
  observations.tsv.gz      all source links with oriented scores, statuses and cohort flags
  coverage.tsv             per-predictor status counts (statuses overlap across predictors)
  exclusions_<cohort>.tsv  excluded links with all reasons
  cohort_counts.tsv        links / positives / negatives per cohort and distance group
  metric_inputs/<cohort>_<group>.tsv   inputs for auprc_metrics.R
  checks.json              numerical consistency checks
  provenance.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import crispri_lib as lib  # noqa: E402


def match_alphagenome(universe, path, spec, keys, checks, name):
    raw = lib.read_tsv(path)
    joined = lib.left_join(universe, raw, keys, path.name)
    score = lib.oriented(joined[spec["column"]].fillna(np.nan), spec["orientation"])
    status = lib.status_from_rules(joined, spec["eligibility"], score, spec.get("n_permutations"))
    within = joined.is_within_context.astype(str).str.upper().eq("TRUE")
    if "expected_settings" in spec:
        for field, value in spec["expected_settings"].items():
            if not joined.loc[within, field].eq(value).all():
                raise ValueError(f"{name}: unexpected {field}")
        if not joined.loc[within, "track_index"].eq(spec["k562_track_index"]).all():
            raise ValueError(f"{name}: unexpected track")
        diff = (joined.loc[within, "score_oriented"] + joined.loc[within, "mean_lfc"]).abs().max()
        checks[f"{name}_score_oriented_equals_minus_mean_lfc_max_abs_diff"] = float(diff)
        if diff > 1e-12:
            raise ValueError(f"{name}: score_oriented != -mean_lfc")
    if "score_window" in joined:
        allowed = joined.loc[within, "score_window"].isin(["left", "right", "both", "center"])
        if not allowed.all():
            raise ValueError(f"{name}: unexpected score_window")
    checks[f"{name}_eligible_zero_scores"] = int(((score == 0) & (status == "eligible")).sum())
    return score, status


def match_cerberus(universe, path, spec, checks, name):
    raw = lib.read_tsv(path)
    raw = raw.loc[raw.cohort.eq("primary_K562")].rename(columns={"start": "chromStart", "end": "chromEnd"})
    raw["gene_id"] = lib.strip_version(raw.gene_id)
    frame = universe.assign(gene_id=lib.strip_version(universe.measuredGeneEnsemblId))
    keys = ["chrom", "chromStart", "chromEnd", "gene_id"]
    joined = lib.left_join(frame, raw.drop(columns=["name"]).join(raw[["name"]].rename(columns={"name": "cerberus_name"})), keys, path.name)
    present = joined.source_row_present
    mismatched = int((present & joined.cerberus_name.ne(frame.name.to_numpy())).sum())
    checks[f"{name}_name_mismatches"] = mismatched
    if mismatched:
        raise ValueError(f"{name}: link names differ from the benchmark")
    score = lib.oriented(joined[spec["column"]], spec["orientation"])
    status = lib.status_from_rules(joined, spec["eligibility"], score,
                                   spec.get("n_permutations"), spec.get("n_checkpoints"))
    if spec["column"] == "mean_lfc":
        scored = status == "eligible"
        diff = (joined.loc[scored, "score_oriented"] + joined.loc[scored, "mean_lfc"]).abs().max()
        checks[f"{name}_score_oriented_equals_minus_mean_lfc_max_abs_diff"] = float(diff)
    return score, status


def match_comparators(universe, path, predictors, keys, checks):
    raw = lib.read_tsv(path)
    joined = lib.left_join(universe, raw, keys, path.name)
    if not joined.source_row_present.all():
        raise ValueError("Comparator matrix does not cover every benchmark link")
    for column in ["Regulated", "ValidConnection"]:
        same = np.array_equal(lib.boolean(joined[column]).to_numpy(), universe[column].to_numpy())
        checks[f"comparator_{column}_agrees"] = bool(same)
        if not same:
            raise ValueError(f"Comparator {column} disagrees with the benchmark")
    out = {}
    for name, spec in predictors.items():
        score = lib.oriented(joined[spec["column"]], spec["orientation"])
        flag = lib.boolean(joined[spec["eligible_column"]].fillna(False))
        status = np.select([~flag.to_numpy(), ~np.isfinite(score.to_numpy())],
                           ["prediction_missing", "nonfinite_score"], default="eligible")
        out[name] = (score, status)
    baseline = pd.to_numeric(joined["score_oriented__baseline-distToTSS"])
    checks["comparator_distance_baseline_equals_minus_abs_distance"] = bool(
        np.array_equal(baseline.to_numpy(), -universe.distanceToTSS.abs().to_numpy())
    )
    return out


def abc_dnase_sum(universe, path):
    raw = lib.read_tsv(path, dtype={"TargetGeneEnsemblID": str})
    raw["gene"] = lib.strip_version(raw.TargetGeneEnsemblID)
    raw = raw.loc[raw.CellType.eq("K562")]
    groups = {key: g for key, g in raw.groupby(["#chr", "gene"], sort=False)}
    genes = lib.strip_version(universe.measuredGeneEnsemblId)
    values, counts = [], []
    for chrom, start, end, gene in zip(universe.chrom, universe.chromStart, universe.chromEnd, genes):
        group = groups.get((chrom, gene))
        if group is None:
            matches = pd.Series(dtype=float)
        else:
            hit = (group.start.to_numpy() < end) & (group.end.to_numpy() > start)
            matches = pd.to_numeric(group.loc[hit, "ABC.Score.Feature"], errors="coerce")
        counts.append(len(matches))
        finite = matches.dropna()
        values.append(float(finite.sum()) if len(finite) else np.nan)
    values = pd.Series(values, dtype=float)
    counts = np.asarray(counts)
    status = np.select([counts == 0, ~np.isfinite(values.to_numpy())],
                       ["prediction_missing", "nonfinite_score"], default="eligible")
    return values, status, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--benchmark", required=True, type=Path)
    parser.add_argument("--ag-gradient", required=True, type=Path)
    parser.add_argument("--ag2-gradient", type=Path)
    parser.add_argument("--ag2-permutation", type=Path)
    parser.add_argument("--ag-permutation", required=True, type=Path)
    parser.add_argument("--cerberus-gradient", required=True, type=Path)
    parser.add_argument("--cerberus-permutation", required=True, type=Path)
    parser.add_argument("--comparators", required=True, type=Path)
    parser.add_argument("--abc-dnase-candidates", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--data-dir", default=None)
    parser.add_argument("--skip-expected", action="store_true",
                        help="Do not enforce the paper cohort sizes (example data)")
    args = parser.parse_args()

    cfg = lib.load_yaml(args.config)
    section = cfg["k562"]
    keys = section["keys"]
    preds = cfg["predictors"]
    checks = {}

    gold = lib.read_tsv(args.benchmark)
    if not gold.CellType.eq("K562").all():
        raise ValueError("K562 benchmark contains other cell types")
    gold["ExperimentCellType"] = gold.CellType
    lib.require_unique(gold, keys, "K562 benchmark")
    lib.require_unique(gold, ["name"], "K562 benchmark names")
    obs = gold[keys + ["name", "measuredGeneEnsemblId", "ExperimentCellType", "Regulated",
                       "ValidConnection", "Significant", "EffectSize", "distanceToTSS",
                       "Dataset"]].copy().reset_index(drop=True)
    for column in ["Regulated", "ValidConnection", "Significant"]:
        obs[column] = lib.boolean(obs[column])
    if not args.skip_expected:
        expected = section["expected"]
        if (len(obs), int(obs.Regulated.sum())) != (expected["source_links"], expected["source_positives"]):
            raise ValueError("Unexpected K562 source cohort")
    definition = obs.Significant & (obs.EffectSize < 0)
    checks["regulated_equals_significant_and_negative_effect"] = int((definition == obs.Regulated).sum())
    checks["regulated_definition_mismatches"] = int((definition != obs.Regulated).sum())
    checks["valid_connection_false"] = int((~obs.ValidConnection).sum())

    scores, statuses = {}, {}
    scores["ag_rna_gradient_dual"], statuses["ag_rna_gradient_dual"] = match_alphagenome(
        obs, args.ag_gradient, preds["ag_rna_gradient_dual"], keys, checks, "ag_rna_gradient_dual")
    scores["ag_permutation_midpoint"], statuses["ag_permutation_midpoint"] = match_alphagenome(
        obs, args.ag_permutation, preds["ag_permutation_midpoint"], keys, checks, "ag_permutation_midpoint")
    for name, path in [("cerberus_rna_gradient", args.cerberus_gradient),
                       ("cerberus_permutation", args.cerberus_permutation)]:
        scores[name], statuses[name] = match_cerberus(obs, path, preds[name], checks, name)
    comparators = match_comparators(
        obs, args.comparators, {k: preds[k] for k in ["re2g_extended", "re2g_dnase", "abc_extended"]},
        keys, checks)
    for name, (score, status) in comparators.items():
        scores[name], statuses[name] = score, status
    scores["abc_dnase"], statuses["abc_dnase"], abc_counts = abc_dnase_sum(obs, args.abc_dnase_candidates)
    distance = lib.oriented(obs.distanceToTSS.abs(), preds["distance_to_tss"]["orientation"])
    scores["distance_to_tss"] = distance
    statuses["distance_to_tss"] = np.where(np.isfinite(distance), "eligible", "nonfinite_score")

    for name, path in [("ag2_rna_gradient", args.ag2_gradient), ("ag2_permutation", args.ag2_permutation)]:
        if name in preds:
            if path is None:
                parser.error(f"{name} is configured; supply --ag2-{'gradient' if 'gradient' in name else 'permutation'}")
            scores[name], statuses[name] = lib.match_ag2(obs, path, preds[name], heldout=False)

    order = list(preds)
    for name in order:
        obs[f"score__{name}"] = scores[name].to_numpy()
        obs[f"status__{name}"] = statuses[name]
        obs[f"eligible__{name}"] = np.asarray(statuses[name]) == "eligible"
        obs[f"imputed__{name}"] = np.asarray(statuses[name]) != "eligible"
    obs["raw_match_count__abc_dnase"] = abc_counts
    obs["distance_abs"] = obs.distanceToTSS.abs()
    groups = lib.distance_groups(obs.distance_abs, cfg["distance_groups"])
    obs["distance_group"] = np.select([groups[g] for g in groups if g != "all"],
                                      [g for g in groups if g != "all"], default="outside_bins")

    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "metric_inputs").mkdir(exist_ok=True)
    count_rows, outputs = [], {}
    for cohort, spec in section["cohorts"].items():
        members = spec["predictors"]
        mask = lib.cohort_mask(obs, spec, section["require_valid_connection"])
        obs[f"cohort__{cohort}"] = mask
        if not args.skip_expected:
            lib.check_expected(cohort, int(mask.sum()), int(obs.Regulated[mask].sum()), spec.get("expected"))
        excluded = obs.loc[~mask, keys + ["name", "Regulated"]].copy()
        excluded["exclusion_reason"] = lib.exclusion_reasons(
            obs.loc[~mask], members, section["require_valid_connection"])
        path = args.outdir / f"exclusions_{cohort}.tsv"
        excluded.to_csv(path, sep="\t", index=False)
        outputs[path.name] = path
        for group, in_group in groups.items():
            selected = obs.loc[mask & in_group]
            count_rows.append(dict(cohort=cohort, group_id=group, n_pairs=len(selected),
                                   n_positive=int(selected.Regulated.sum()),
                                   n_negative=int((~selected.Regulated).sum())))
            frame = lib.metric_frame(selected, spec)
            path = args.outdir / "metric_inputs" / f"{cohort}_{group}.tsv"
            frame.to_csv(path, sep="\t", index=False)
            outputs[f"metric_inputs/{path.name}"] = path
        checks[f"{cohort}_links_outside_distance_bins"] = int((mask & (obs.distance_group == "outside_bins")).sum())

    path = args.outdir / "observations.tsv.gz"
    obs.to_csv(path, sep="\t", index=False)
    outputs[path.name] = path
    path = args.outdir / "coverage.tsv"
    lib.coverage_table(obs, order).to_csv(path, sep="\t", index=False)
    outputs[path.name] = path
    path = args.outdir / "cohort_counts.tsv"
    pd.DataFrame(count_rows).to_csv(path, sep="\t", index=False)
    outputs[path.name] = path
    path = args.outdir / "checks.json"
    path.write_text(json.dumps(checks, indent=2) + "\n")
    outputs[path.name] = path
    inputs = {k: getattr(args, k) for k in ["benchmark", "ag_gradient", "ag_permutation", "cerberus_gradient",
                                            "cerberus_permutation", "comparators", "abc_dnase_candidates"]}
    for key in ["ag2_gradient", "ag2_permutation"]:
        if getattr(args, key) is not None:
            inputs[key] = getattr(args, key)
    inputs["config"] = args.config
    provenance.write(args.outdir, step="crispri_build_k562_cohorts", inputs=inputs, outputs=outputs,
                     parameters={"predictors": {name: preds[name] for name in order},
                                 "cohorts": section["cohorts"], "distance_groups": cfg["distance_groups"],
                                 "skip_expected": args.skip_expected},
                     code=[__file__, HERE / "crispri_lib.py"], data_dir=args.data_dir)
    print(pd.DataFrame(count_rows).to_string(index=False))
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()
