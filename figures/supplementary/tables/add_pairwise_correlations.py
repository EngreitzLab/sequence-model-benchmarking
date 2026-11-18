#!/usr/bin/env python3
"""Add score correlations to S4/S5 using their existing Figure 1 cohorts."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import scipy
from scipy.stats import pearsonr, spearmanr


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


def correlate(x, y, function):
    if len(x) < 2 or len(set(x)) < 2 or len(set(y)) < 2:
        return "NA"
    result = float(function(x, y).statistic)
    if not math.isfinite(result):
        raise ValueError("Nonfinite correlation for varying finite scores")
    return format(result, ".17g")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort-root", type=Path, required=True)
    parser.add_argument("--tables-dir", type=Path, default=HERE)
    parser.add_argument("--check", action="store_true", help="Check without writing")
    args = parser.parse_args()
    inputs = {}
    table_records = {}
    undefined = 0
    for table_id, name, cohort_name, prefix, expected_rows in TABLES:
        path = args.tables_dir / name
        fields, rows = read(path)
        assert len(rows) == expected_rows, path
        original_fields = [field for field in fields if field not in COLUMNS]
        before = [{field: row[field] for field in original_fields} for row in rows]
        original_hash = hashlib.sha256(
            json.dumps(before, separators=(",", ":")).encode()
        ).hexdigest()
        cohorts = {}
        for group in dict.fromkeys(row["Distance group"] for row in rows):
            relative = Path(cohort_name) / "metric_inputs" / f"{prefix}_{GROUPS[group]}.tsv"
            source = args.cohort_root / relative
            _, observations = read(source)
            assert len({row["name"] for row in observations}) == len(observations), source
            assert all(row["Regulated"] in {"TRUE", "FALSE"} for row in observations), source
            positives = [row for row in observations if row["Regulated"] == "TRUE"]
            cohorts[group] = observations, positives
            inputs[str(relative)] = {
                "sha256": digest(source),
                "links": len(observations),
                "positive_links": len(positives),
            }
        for row in rows:
            observations, positives = cohorts[row["Distance group"]]
            assert len(observations) == int(row["Links"]), row
            assert len(positives) == int(row["Positive links"]), row
            a, b = LABELS[row["Predictor A"]], LABELS[row["Predictor B"]]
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
                    assert row[column] == value, (name, row["Distance group"], column)
                else:
                    row[column] = value
        assert before == [
            {field: row[field] for field in original_fields} for row in rows
        ], path
        if not args.check:
            with path.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=original_fields + COLUMNS,
                    delimiter="\t", lineterminator="\n",
                )
                writer.writeheader()
                writer.writerows(rows)
        table_records[table_id] = {
            "rows": len(rows),
            "columns": len(original_fields) + len(COLUMNS),
            "existing_auprc_columns_sha256": original_hash,
            "distance_groups": list(cohorts),
        }
        print(f"{table_id}: {len(rows)} predictor pairs; all/positive Pearson and Spearman")
    if not args.check:
        path = args.tables_dir / "manifest.json"
        manifest = json.loads(path.read_text())
        manifest["pairwise_correlations"] = {
            "date": "2026-11-18",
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
        }
        for table in manifest["tables"]:
            if table["table"] in table_records:
                table["columns"] = table_records[table["table"]]["columns"]
        change = "Added unweighted Pearson and Spearman score correlations for all and positive links to S4/S5, preserving all existing AUPRC fields."
        if change not in manifest["changes"]:
            manifest["changes"].append(change)
        path.write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
