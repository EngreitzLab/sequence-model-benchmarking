#!/usr/bin/env python3
"""Match held-out CRISPRi links (GM12878, HCT116, Jurkat, WTC11) to every predictor.

K562 is excluded by construction (the source benchmark lacks it, and this
script fails if any K562 row appears). Frozen direct-effect case weights
(`direct_vs_indirect_negative`) are carried for every link, positive and
negative. Outputs mirror build_k562_cohorts.py, plus cell_type_counts.tsv and
the summed class weights in cohort_counts.tsv.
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


def track_value(indices: str, means: str, mean_lfc: float, track: int):
    """Mean LFC for one track from the scorer's per-track list."""
    listed = [int(v) for v in str(indices).split(",")]
    if listed.count(track) != 1 or len(set(listed)) != len(listed):
        raise ValueError(f"Missing or ambiguous track {track}: {listed}")
    if len(listed) == 1:
        return float(mean_lfc), "source_scalar"
    values = str(means).split(",")
    if len(values) != len(listed):
        raise ValueError("Track indices and means differ in length")
    return float(values[listed.index(track)]), "six_decimal_places"


def heldout_permutation(universe, path, spec, tracks, keys, checks):
    raw = lib.read_tsv(path, dtype={"track_indices": str, "track_mean_lfcs": str})
    raw = raw.rename(columns={"CellType": "ExperimentCellType"})
    joined = lib.left_join(universe, raw, keys, path.name)
    within = joined.is_within_context.astype(str).str.upper().eq("TRUE")
    for field, value in spec["expected_settings"].items():
        if not joined.loc[joined.source_row_present, field].eq(value).all():
            raise ValueError(f"Held-out permutation: unexpected {field}")
    scored = within & joined.failure_reason.eq("scored") & pd.to_numeric(joined.n_permutations).eq(10)
    values = np.full(len(joined), np.nan)
    precision = np.full(len(joined), "unscored", dtype=object)
    track_of = tracks.set_index("cell_type").track_index.to_dict()
    for i in np.flatnonzero(scored.to_numpy()):
        row = joined.iloc[i]
        values[i], precision[i] = track_value(row.track_indices, row.track_mean_lfcs, row.mean_lfc,
                                              int(track_of[row.ExperimentCellType]))
    score = lib.oriented(pd.Series(values), spec["orientation"])
    status = lib.status_from_rules(joined, spec["eligibility"], score, spec["n_permutations"])
    checks["heldout_permutation_precision_counts"] = pd.Series(precision[status == "eligible"]).value_counts().to_dict()
    return score, status, precision, joined.ExperimentCellType.map(track_of)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--benchmark", required=True, type=Path)
    parser.add_argument("--ag-gradient", required=True, type=Path)
    parser.add_argument("--ag2-gradient", type=Path)
    parser.add_argument("--ag2-permutation", type=Path)
    parser.add_argument("--ag-permutation", required=True, type=Path)
    parser.add_argument("--permutation-tracks", required=True, type=Path)
    parser.add_argument("--cerberus-gradient", required=True, type=Path)
    parser.add_argument("--cerberus-permutation", required=True, type=Path)
    parser.add_argument("--comparators", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()

    cfg = lib.load_yaml(args.config)
    section = cfg["heldout"]
    keys = section["keys"]
    preds = cfg["predictors"]
    checks = {}

    gold = lib.read_tsv(args.benchmark)
    gold["ExperimentCellType"] = gold.CellType
    if gold.ExperimentCellType.eq("K562").any():
        raise ValueError("Held-out benchmark must exclude K562")
    if set(gold.ExperimentCellType) != set(section["cell_types"]):
        raise ValueError("Unexpected held-out cell types")
    lib.require_unique(gold, keys, "held-out benchmark")
    lib.require_unique(gold, ["name"], "held-out benchmark names")
    if len(gold) != section["expected"]["source_links"]:
        raise ValueError("Unexpected held-out source count")
    obs = gold[keys + ["name", "measuredGeneEnsemblId", "Regulated", "ValidConnection", "Significant",
                       "EffectSize", "distanceToTSS", "Dataset", section["weight_column"]]].copy()
    obs = obs.rename(columns={section["weight_column"]: "weight"}).reset_index(drop=True)
    for column in ["Regulated", "ValidConnection", "Significant"]:
        obs[column] = lib.boolean(obs[column])
    obs["weight"] = pd.to_numeric(obs.weight, errors="raise")
    if not (np.isfinite(obs.weight).all() and obs.weight.between(0, 1).all()):
        raise ValueError("Case weights must be finite and within [0, 1]")
    definition = obs.Significant & (obs.EffectSize < 0)
    checks["regulated_definition_mismatches"] = int((definition != obs.Regulated).sum())
    checks["valid_connection_false"] = int((~obs.ValidConnection).sum())
    checks["positive_weights_below_one"] = int((obs.Regulated & (obs.weight < 1)).sum())
    checks["negative_weights_below_one"] = int((~obs.Regulated & (obs.weight < 1)).sum())

    scores, statuses = {}, {}
    # AlphaGenome RNA-gradient (cell-matched tracks, pooled r5 input).
    raw = lib.read_tsv(args.ag_gradient)
    joined = lib.left_join(obs, raw, keys, args.ag_gradient.name)
    spec = preds["ag_rna_gradient_dual"]
    score = lib.oriented(joined[spec["column"]], spec["orientation"])
    scores["ag_rna_gradient_dual"] = score
    statuses["ag_rna_gradient_dual"] = lib.status_from_rules(joined, spec["eligibility"], score)
    # AlphaGenome permutation: one unstranded track per cell type.
    tracks = lib.read_tsv(args.permutation_tracks)
    score, status, precision, track = heldout_permutation(
        obs, args.ag_permutation, preds["ag_permutation_midpoint"], tracks, keys, checks)
    scores["ag_permutation_midpoint"], statuses["ag_permutation_midpoint"] = score, status
    obs["permutation_track_index"] = track.to_numpy()
    obs["permutation_precision"] = precision
    # Cerberus.
    for name, path in [("cerberus_rna_gradient", args.cerberus_gradient),
                       ("cerberus_permutation", args.cerberus_permutation)]:
        raw = lib.read_tsv(path)
        raw = raw.loc[raw.cohort.str.startswith("heldout_") & ~raw.cohort.eq("heldout_K562")]
        raw = raw.rename(columns={"cell": "ExperimentCellType", "start": "chromStart", "end": "chromEnd",
                                  "gene_symbol": "measuredGeneSymbol", "name": "cerberus_name"})
        joined = lib.left_join(obs, raw, keys, path.name)
        mismatch = int((joined.source_row_present & joined.cerberus_name.ne(obs.name)).sum())
        checks[f"{name}_name_mismatches"] = mismatch
        if mismatch:
            raise ValueError(f"{name}: link names differ")
        spec = preds[name]
        score = lib.oriented(joined[spec["column"]], spec["orientation"])
        scores[name] = score
        statuses[name] = lib.status_from_rules(joined, spec["eligibility"], score,
                                               spec.get("n_permutations"), spec.get("n_checkpoints"))
    # Comparators (r5_heldout).
    raw = lib.read_tsv(args.comparators)
    joined = lib.left_join(obs, raw, keys, args.comparators.name)
    if not joined.source_row_present.all():
        raise ValueError("Comparator matrix does not cover every held-out link")
    for column in ["Regulated", "ValidConnection"]:
        if not np.array_equal(lib.boolean(joined[column]).to_numpy(), obs[column].to_numpy()):
            raise ValueError(f"Comparator {column} disagrees with the benchmark")
    if not np.allclose(pd.to_numeric(joined.distanceToTSS), obs.distanceToTSS):
        raise ValueError("Comparator distances disagree with the benchmark")
    for name, column, flag in [("re2g_dnase", "score_oriented__rE2G-DNase", "eligible__rE2G-DNase"),
                               ("abc_dnase", "score_oriented__ABC", "eligible__ABC")]:
        score = lib.oriented(joined[column], preds[name]["orientation"])
        ok = lib.boolean(joined[flag].fillna(False)).to_numpy()
        scores[name] = score
        statuses[name] = np.select([~ok, ~np.isfinite(score.to_numpy())],
                                   ["prediction_missing", "nonfinite_score"], default="eligible")
    distance = lib.oriented(obs.distanceToTSS.abs(), preds["distance_to_tss"]["orientation"])
    checks["comparator_distance_baseline_equals_minus_abs_distance"] = bool(np.array_equal(
        pd.to_numeric(joined["score_oriented__baseline-distToTSS"]).to_numpy(), distance.to_numpy()))
    scores["distance_to_tss"] = distance
    statuses["distance_to_tss"] = np.where(np.isfinite(distance), "eligible", "nonfinite_score")

    for name, path in [("ag2_rna_gradient", args.ag2_gradient), ("ag2_permutation", args.ag2_permutation)]:
        if name in preds:
            if path is None:
                parser.error(f"{name} is configured; supply --ag2-{'gradient' if 'gradient' in name else 'permutation'}")
            scores[name], statuses[name] = lib.match_ag2(obs, path, preds[name], heldout=True)

    obs["source_name"] = obs.name
    obs["name"] = (obs.ExperimentCellType + "|" + obs.measuredGeneSymbol + "|" + obs.chrom + ":"
                   + obs.chromStart.astype(str) + "-" + obs.chromEnd.astype(str))
    lib.require_unique(obs, ["name"], "canonical held-out names")
    order = [p for p in preds if p in scores]
    for name in order:
        obs[f"score__{name}"] = scores[name].to_numpy()
        obs[f"status__{name}"] = statuses[name]
        obs[f"eligible__{name}"] = np.asarray(statuses[name]) == "eligible"
        obs[f"imputed__{name}"] = np.asarray(statuses[name]) != "eligible"
    obs["distance_abs"] = obs.distanceToTSS.abs()
    groups = lib.distance_groups(obs.distance_abs, cfg["distance_groups"])
    obs["distance_group"] = np.select([groups[g] for g in groups if g != "all"],
                                      [g for g in groups if g != "all"], default="outside_bins")

    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "metric_inputs").mkdir(exist_ok=True)
    rows, cell_rows, outputs = [], [], {}
    for cohort, spec in section["cohorts"].items():
        members = spec["predictors"]
        mask = lib.cohort_mask(obs, spec, section["require_valid_connection"])
        obs[f"cohort__{cohort}"] = mask
        lib.check_expected(cohort, int(mask.sum()), int(obs.Regulated[mask].sum()), spec.get("expected"))
        excluded = obs.loc[~mask, keys + ["name", "Regulated"]].copy()
        excluded["exclusion_reason"] = lib.exclusion_reasons(obs.loc[~mask], members, True)
        path = args.outdir / f"exclusions_{cohort}.tsv"
        excluded.to_csv(path, sep="\t", index=False)
        outputs[path.name] = path
        for group, in_group in groups.items():
            sel = obs.loc[mask & in_group]
            rows.append(dict(cohort=cohort, group_id=group, n_pairs=len(sel), n_positive=int(sel.Regulated.sum()),
                             n_negative=int((~sel.Regulated).sum()),
                             positive_weight=float(sel.weight[sel.Regulated].sum()),
                             negative_weight=float(sel.weight[~sel.Regulated].sum())))
            frame = lib.metric_frame(sel, spec, weighted=True)
            path = args.outdir / "metric_inputs" / f"{cohort}_{group}.tsv"
            frame.to_csv(path, sep="\t", index=False)
            outputs[f"metric_inputs/{path.name}"] = path
        sel = obs.loc[mask]
        for cell, frame in sel.groupby("ExperimentCellType"):
            cell_rows.append(dict(cohort=cohort, cell_type=cell, n_pairs=len(frame),
                                  n_positive=int(frame.Regulated.sum()),
                                  n_negative=int((~frame.Regulated).sum())))
        checks[f"{cohort}_links_outside_distance_bins"] = int((mask & (obs.distance_group == "outside_bins")).sum())

    for name, frame in [("observations.tsv.gz", obs), ("coverage.tsv", lib.coverage_table(obs, order)),
                        ("cohort_counts.tsv", pd.DataFrame(rows)),
                        ("cell_type_counts.tsv", pd.DataFrame(cell_rows))]:
        path = args.outdir / name
        frame.to_csv(path, sep="\t", index=False)
        outputs[name] = path
    path = args.outdir / "checks.json"
    path.write_text(json.dumps(checks, indent=2, default=int) + "\n")
    outputs[path.name] = path
    inputs = {k: getattr(args, k) for k in ["benchmark", "ag_gradient", "ag_permutation", "permutation_tracks",
                                            "cerberus_gradient", "cerberus_permutation", "comparators"]}
    for key in ["ag2_gradient", "ag2_permutation"]:
        if getattr(args, key) is not None:
            inputs[key] = getattr(args, key)
    inputs["config"] = args.config
    provenance.write(args.outdir, step="crispri_build_heldout_cohorts", inputs=inputs, outputs=outputs,
                     parameters={"predictors": {name: preds[name] for name in order},
                                 "cohorts": section["cohorts"], "weight_column": section["weight_column"],
                                 "distance_groups": cfg["distance_groups"]},
                     code=[__file__, HERE / "crispri_lib.py"], data_dir=args.data_dir)
    print(pd.DataFrame(rows).to_string(index=False))
    print(pd.DataFrame(cell_rows).to_string(index=False))
    print(json.dumps(checks, indent=2, default=int))


if __name__ == "__main__":
    main()
