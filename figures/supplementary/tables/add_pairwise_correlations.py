#!/usr/bin/env python3
"""Refresh S4/S5 from matched Figure 1 scores and optional paired bootstrap results."""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import subprocess
import struct
import sys
from datetime import date
from itertools import combinations
from pathlib import Path

import scipy
from scipy.stats import false_discovery_control, pearsonr, rankdata, spearmanr


HERE = Path(__file__).resolve().parent
LABELS = {
    "AlphaGenome RNA-gradient": "ag_rna_gradient_dual",
    "AlphaGenome permutation": "ag_permutation_midpoint",
    "Cerberus RNA-gradient": "cerberus_rna_gradient",
    "Cerberus permutation": "cerberus_permutation",
    "ENCODE-rE2G Extended": "re2g_extended",
    "ENCODE-rE2G DNase": "re2g_dnase",
    "ABC Extended": "abc_extended",
    "ABC DNase": "abc_dnase",
    "Distance to TSS": "distance_to_tss",
}
GROUPS = {
    "All distances": "all",
    "0-20 kb": "0_20kb",
    "20-100 kb": "20_100kb",
    "100 kb-1 Mb": "100kb_1mb",
}
COLUMNS = [
    "Pearson r (all links)",
    "Spearman rho (all links)",
    "Pearson r (positive links)",
    "Spearman rho (positive links)",
    "Correlation case weighted",
]
BH_COLUMNS = ["BH-adjusted P value", "BH-adjusted P value display", "Tests in BH family"]
TABLES = [
    ("S4", "Table_S4_K562_pairwise_AUPRC.tsv", "k562", "figure1", 144),
    ("S5", "Table_S5_heldout_pairwise_AUPRC.tsv", "heldout", "figure1d", 21),
]


def read(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def score_digest(fields, rows, ranks=False):
    """Fingerprint the ordered links, labels, weights and scores across TSV formats."""
    numeric = sorted(field for field in fields if field in LABELS.values() or field == "weight")
    values = {field: [float(row[field]) for row in rows] for field in numeric}
    if ranks:
        for field in numeric:
            if field != "weight":
                values[field] = rankdata(values[field], method="min")
    packed = struct.Struct(">" + "d" * len(numeric))
    result = hashlib.sha256(json.dumps(numeric).encode())
    for i, row in enumerate(rows):
        name = row["name"].encode("utf-8")
        result.update(len(name).to_bytes(4, "big"))
        result.update(name)
        result.update(b"1" if row["Regulated"].upper() == "TRUE" else b"0")
        result.update(packed.pack(*(values[field][i] for field in numeric)))
    return result.hexdigest()


def correlate(x, y, function):
    if len(x) < 2 or len(set(x)) < 2 or len(set(y)) < 2:
        return "NA"
    result = float(function(x, y).statistic)
    if not math.isfinite(result):
        raise ValueError("Nonfinite correlation for varying finite scores")
    return format(result, ".17g")


def verified_release_digest(path, observations, rank_digest):
    fields, released = read(path)
    if (any(row["Regulated"].upper() not in {"TRUE", "FALSE"} for row in released)
            or score_digest(fields, released, ranks=True) != rank_digest):
        raise ValueError(f"{path} differs in link order, labels, weights, predictors or ranks")
    for field in fields:
        if field not in LABELS.values():
            continue
        tolerance = 0 if field in {"re2g_dnase", "re2g_extended"} else 1e-13
        for figure_row, release_row in zip(observations, released, strict=True):
            if not math.isclose(float(figure_row[field]), float(release_row[field]), rel_tol=0, abs_tol=tolerance):
                raise ValueError(f"{path} differs in {field} for {release_row['name']}")
    return score_digest(fields, released)


def paired_results(source, models, weighted, output, script, rscript, check, reuse):
    """Calculate all contrasts with the manuscript's AUPRC estimator."""
    common = script.resolve().parents[1] / "common"
    pairs = list(combinations(models, 2))
    run = {
        "input_sha256": digest(source),
        "script_sha256": digest(script),
        "common_sha256": {str(path.relative_to(common)): digest(path)
                          for path in sorted(common.rglob("*.R"))},
        "weighted": weighted, "seed": 42, "draws": 10000,
        "comparisons": [f"{a}:{b}" for a, b in pairs],
    }
    results = output / "pvalues.tsv"
    record = output / "table_input.json"
    saved = ["point_statistics.tsv", "statistics.tsv", "bootstrap_draws.tsv.gz", "pvalues.tsv", "r_versions.tsv"]

    def completed_record():
        return dict(run, output_sha256={name: digest(output / name) for name in saved})

    current = completed_record() if all((output / name).is_file() for name in saved) else None
    matches = record.is_file() and current == json.loads(record.read_text())
    if check and not matches:
        raise ValueError(f"Bootstrap inputs, code or results changed for {source}")
    if not check and not (reuse and matches):
        output.mkdir(parents=True, exist_ok=True)
        command = [rscript, "--vanilla", str(script), "--input", str(source),
                   "--outdir", str(output), "--common-dir", str(common),
                   "--iterations", "10000", "--seed", "42", "--comparisons",
                   ",".join(run["comparisons"])]
        if weighted:
            command.append("--weighted")
        subprocess.run(command, check=True)
        record.write_text(json.dumps(completed_record(), indent=2) + "\n")
    _, rows = read(results)
    paired = {(row["model_id"], row["reference_id"]): row for row in rows}
    if len(rows) != len(pairs) or set(paired) != set(pairs):
        raise ValueError(f"Incomplete paired contrasts for {source}")
    return paired


def auprc_fields(result, count, positives, weighted):
    if (int(result["n_pairs"]), int(result["n_positive"])) != (count, positives):
        raise ValueError("Bootstrap and correlation cohorts differ")
    if (result["weighted"].upper() == "TRUE") != weighted or int(result["n_bootstrap"]) != 10000:
        raise ValueError("Bootstrap settings differ from the table")
    below = result["below_resolution"].upper() == "TRUE"
    p = format(float(result["p_raw"]), ".4f")
    return dict(zip(
        ("AUPRC A", "AUPRC B", "AUPRC difference (A - B)", "95% CI lower",
         "95% CI upper", "P value (unadjusted)", "P value display", "Below P-value resolution"),
        (result["auprc"], result["reference_auprc"], result["delta_auprc"],
         result["ci_lower"], result["ci_upper"], p, "<0.0001" if below else p,
         "Yes" if below else "No"),
    ))


def adjust_pairwise_tests(rows, table_id, check):
    groups = GROUPS if table_id == "S4" else ["All distances"]
    expected_size = 36 if table_id == "S4" else 21
    for group in groups:
        family = [row for row in rows if row["Distance group"] == group]
        pairs = {frozenset((row["Predictor A"], row["Predictor B"])) for row in family}
        models = set.union(set(), *pairs)
        if (len(family) != expected_size or len(pairs) != expected_size
                or pairs != {frozenset(pair) for pair in combinations(models, 2)}):
            raise ValueError(f"Incomplete pairwise comparisons for {table_id}, {group}")
        raw = [float(row["P value (unadjusted)"]) for row in family]
        adjusted = false_discovery_control(raw, method="bh")
        for row, p in zip(family, adjusted):
            display = f"{p:.6g}"
            if row["Below P-value resolution"] == "Yes":
                # Round upper bounds outward for display.
                display = f"<={math.ceil(p * 1e6) / 1e6:.6f}"
            fields = {
                "BH-adjusted P value": format(p, ".15g"),
                "BH-adjusted P value display": display,
                "Tests in BH family": str(len(family)),
                "Multiple-testing correction": "Benjamini-Hochberg within distance group",
            }
            if check:
                if any(row.get(key) != value for key, value in fields.items()):
                    raise ValueError(f"Adjusted P value differs for {table_id}, {group}, "
                                     f"{row['Predictor A']} and {row['Predictor B']}")
            else:
                row.update(fields)


def publish_figure1(args):
    """Build the active pairwise tables from the published Figure 1 draws."""
    analysis = args.figure_analysis.resolve()
    figure_manifest = analysis / "manifest.json"
    metadata = json.loads(figure_manifest.read_text())
    inputs = {}
    for cohort, groups in (("k562", ("all", "0_20kb", "20_100kb", "100kb_plus")),
                           ("heldout", ("all",))):
        for group in groups:
            required = ["metric_input.tsv", "statistics.tsv", "auprc_draws.tsv"]
            if group in {"all", "100kb_plus"}:
                required.append("pvalues.tsv")
            for name in required:
                key = f"{cohort}/{group}/{name}"
                inputs[key] = digest(analysis / key)
                if inputs[key] != metadata["output_sha256"][key]:
                    raise ValueError(f"Changed Figure 1 input: {key}")
    script = HERE / "figure1_pairwise.R"
    output = subprocess.run([args.rscript, "--vanilla", str(script), str(analysis)],
                            stdout=subprocess.PIPE, text=True, check=True).stdout
    reader = csv.DictReader(io.StringIO(output), delimiter="\t")
    fields = [key for key in reader.fieldnames if key != "Cohort"]
    cohorts = {"k562": [], "heldout": []}
    for row in reader:
        cohort = row.pop("Cohort")
        cohorts[cohort].append(row)
    if (len(cohorts["k562"]), len(cohorts["heldout"])) != (220, 36):
        raise ValueError("Expected 55 pairs per K562 group and 36 held-out pairs")
    manifest_path = args.tables_dir / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    lineage = dict(analysis=os.path.relpath(analysis, args.tables_dir),
                   manifest_sha256=digest(figure_manifest), inputs=inputs,
                   script_sha256=digest(script), bootstrap=metadata["bootstrap"],
                   adjustment="Published Figure 1 families; remaining pairs adjusted by BH within cohort and group")
    for table, filename, cohort, _, _ in TABLES:
        target = args.tables_dir / filename
        rows = cohorts[cohort]
        if args.check:
            old_fields, old_rows = read(target)
            if old_fields != fields or len(old_rows) != len(rows):
                raise ValueError(f"{table} differs from its Figure 1 inputs")
            for old_row, new_row in zip(old_rows, rows, strict=True):
                for key in fields:
                    if old_row[key] == new_row[key]:
                        continue
                    try:
                        agrees = math.isclose(float(old_row[key]), float(new_row[key]),
                                              rel_tol=1e-12, abs_tol=1e-12)
                    except ValueError:
                        agrees = False
                    if not agrees:
                        raise ValueError(f"{table} differs in {key}: {old_row[key]} vs {new_row[key]}")
        else:
            with target.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
    if args.check:
        # A portable recomputation can have different text serialization and paths.
        # Its input hashes were verified above; the computed cells must still agree.
        pass
    else:
        for name in ("pairwise_auprc", "pairwise_p_adjustment", "pairwise_correlations"):
            manifest.pop(name, None)
        manifest["figure1_pairwise"] = lineage
        manifest["pairwise_updated"] = date.today().isoformat()
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    command = [sys.executable, "-B", str(HERE / "export_workbooks.py"), "--tables", "S4", "S5"]
    subprocess.run(command + (["--check"] if args.check else []), check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--cohort-root", type=Path, help="Release workflow cohort directory")
    sources.add_argument("--figure-analysis", type=Path, help="Figure 1 analysis directory")
    parser.add_argument("--verify-release-cohorts", type=Path, help="Compare release scores with figure inputs and record their verified hashes")
    parser.add_argument("--auprc-script", type=Path, help="Recompute all contrasts with the manuscript auprc_metrics.R")
    parser.add_argument("--draws-dir", type=Path, help="Directory for paired bootstrap results and input hashes")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--reuse-draws", action="store_true", help="Reuse completed contrasts only when their hashes match")
    parser.add_argument("--tables-dir", type=Path, default=HERE)
    parser.add_argument("--check", action="store_true", help="Check without writing")
    args = parser.parse_args()
    if args.tables_dir.resolve() == HERE:
        if not args.figure_analysis:
            parser.error("The active tables require --figure-analysis with exported Figure 1 inputs and draws.")
        if args.auprc_script or args.draws_dir or args.verify_release_cohorts or args.reuse_draws:
            parser.error("The active tables read the saved Figure 1 draws directly.")
        publish_figure1(args)
        return
    if bool(args.auprc_script) != bool(args.draws_dir):
        parser.error("--auprc-script and --draws-dir must be used together")
    if args.verify_release_cohorts and not (args.figure_analysis and args.auprc_script):
        parser.error("--verify-release-cohorts requires --figure-analysis and --auprc-script")
    inputs = {}
    table_records = {}
    table_updates = []
    undefined = 0
    manifest_path = args.tables_dir / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    prior_inputs = manifest.get("pairwise_auprc", {}).get("score_input_hashes", {})
    prior_ranks = manifest.get("pairwise_auprc", {}).get("rank_input_hashes", {})
    prior_release = manifest.get("pairwise_auprc", {}).get("verified_release_score_hashes", {})
    score_hashes = {}
    rank_hashes = {}
    release_hashes = {}
    for table_id, name, cohort_name, prefix, expected_rows in TABLES:
        path = args.tables_dir / name
        fields, rows = read(path)
        assert len(rows) == expected_rows, path
        original_fields = [field for field in fields if field not in COLUMNS + BH_COLUMNS]
        cohorts = {}
        contrasts = {}
        for group in dict.fromkeys(row["Distance group"] for row in rows):
            release_relative = Path(cohort_name) / "metric_inputs" / f"{prefix}_{GROUPS[group]}.tsv"
            if args.figure_analysis:
                directory = Path("heldout") if cohort_name == "heldout" else Path("primary") / GROUPS[group]
                relative = directory / "metric_input.tsv"
                source = args.figure_analysis / relative
            else:
                relative = release_relative
                source = args.cohort_root / relative
            obs_fields, observations = read(source)
            assert len({row["name"] for row in observations}) == len(observations), source
            assert all(row["Regulated"].upper() in {"TRUE", "FALSE"} for row in observations), source
            positives = [row for row in observations if row["Regulated"].upper() == "TRUE"]
            cohorts[group] = observations, positives
            group_key = f"{table_id}/{GROUPS[group]}"
            score_hashes[group_key] = score_digest(obs_fields, observations)
            rank_hashes[group_key] = score_digest(obs_fields, observations, ranks=True)
            if args.verify_release_cohorts:
                release_hashes[group_key] = verified_release_digest(
                    args.verify_release_cohorts / release_relative, observations, rank_hashes[group_key]
                )
                if args.check and prior_release.get(group_key) != release_hashes[group_key]:
                    raise ValueError(f"Release scores have changed for {group_key}")
            elif prior_inputs.get(group_key) == score_hashes[group_key] and group_key in prior_release:
                release_hashes[group_key] = prior_release[group_key]
            if ((args.check or not args.auprc_script) and group_key in prior_inputs
                    and prior_inputs[group_key] != score_hashes[group_key]):
                if (not args.check or prior_release.get(group_key) != score_hashes[group_key]
                        or prior_ranks.get(group_key) != rank_hashes[group_key]):
                    raise ValueError(f"{source} differs from the input to {table_id} AUPRC. Recompute paired AUPRC and correlations together.")
            inputs[str(relative)] = {
                "sha256": digest(source),
                "links": len(observations),
                "positive_links": len(positives),
            }
            if args.auprc_script:
                models = [field for field in obs_fields if field in LABELS.values()]
                weighted = cohort_name == "heldout"
                contrasts[group] = paired_results(
                    source, models, weighted, args.draws_dir / cohort_name / GROUPS[group],
                    args.auprc_script, args.rscript, args.check, args.reuse_draws,
                )
        for row in rows:
            observations, positives = cohorts[row["Distance group"]]
            assert len(observations) == int(row["Links"]), row
            assert len(positives) == int(row["Positive links"]), row
            a, b = LABELS[row["Predictor A"]], LABELS[row["Predictor B"]]
            if args.auprc_script:
                values = auprc_fields(contrasts[row["Distance group"]][a, b],
                                      len(observations), len(positives), cohort_name == "heldout")
                if args.check:
                    assert all(row[field] == value for field, value in values.items()), (name, a, b)
                else:
                    row.update(values)
            values = []
            for subset in (observations, positives):
                x = [float(observation[a]) for observation in subset]
                y = [float(observation[b]) for observation in subset]
                assert all(math.isfinite(value) for value in x + y), row
                values.extend((correlate(x, y, pearsonr), correlate(x, y, spearmanr)))
            values.append("No")
            undefined += values.count("NA")
            for column, value in zip(COLUMNS, values):
                if args.check:
                    if row[column] != value:
                        if value in {"NA", "No"} or row[column] in {"NA", "No"} or not math.isclose(
                            float(row[column]), float(value), rel_tol=0, abs_tol=1e-12
                        ):
                            raise ValueError(f"{name} {row['Distance group']} {a}/{b}: {column} differs")
                else:
                    row[column] = value
        adjust_pairwise_tests(rows, table_id, args.check)
        insert_at = original_fields.index("Below P-value resolution") + 1
        auprc_columns = original_fields[:insert_at] + BH_COLUMNS + original_fields[insert_at:]
        auprc_rows = [{field: row[field] for field in auprc_columns} for row in rows]
        original_hash = hashlib.sha256(json.dumps(auprc_rows, separators=(",", ":")).encode()).hexdigest()
        table_updates.append((path, auprc_columns + COLUMNS, rows))
        table_records[table_id] = {
            "rows": len(rows),
            "columns": len(auprc_columns) + len(COLUMNS),
            "existing_auprc_columns_sha256": original_hash,
            "distance_groups": list(cohorts),
        }
        print(f"{table_id}: {len(rows)} predictor pairs; all/positive Pearson and Spearman")
    if not args.check:
        for path, fields, rows in table_updates:
            with path.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        manifest["pairwise_correlations"] = {
            "date": date.today().isoformat(),
            "script_sha256": digest(Path(__file__)),
            "scipy_version": scipy.__version__,
            "columns": COLUMNS,
            "positive_definition": "Regulated=TRUE",
            "scores": "Oriented benchmark scores without further transformation",
            "cohort": "Same common-predictor cohort and distance bin as each AUPRC row",
            "case_weighted": False,
            "spearman_ties": "Average ranks",
            "missing_values": "All retained scores must be finite; no pair-specific deletion",
            "undefined": "NA for fewer than two observations or a constant score vector",
            "undefined_values": undefined,
            "inference": "Descriptive correlations; no correlation P values or intervals",
            "tables": table_records,
            "inputs_relative_to_cohort_root": inputs,
            "input_layout": "figure-analysis" if args.figure_analysis else "release-cohort",
        }
        for table in manifest["tables"]:
            if table["table"] in table_records:
                table["columns"] = table_records[table["table"]]["columns"]
        manifest["pairwise_p_adjustment"] = {
            "method": "Benjamini-Hochberg",
            "family": "All unique predictor pairs within table and distance group",
            "tests_per_family": {"S4": 36, "S5": 21},
            "bootstrap_p_floor": 0.0001,
            "confidence_intervals": "Pointwise 95% percentile intervals",
        }
        if args.auprc_script:
            manifest["pairwise_auprc"] = {
                "draws_dir": os.path.relpath(args.draws_dir.resolve(), args.tables_dir.resolve()),
                "estimator": args.auprc_script.name,
                "script_sha256": digest(args.auprc_script),
                "iterations": 10000, "seed": 42, "score_input_hashes": score_hashes,
                "rank_input_hashes": rank_hashes,
                "verified_release_score_hashes": release_hashes,
            }
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
