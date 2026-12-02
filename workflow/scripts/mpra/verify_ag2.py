"""Compare recomputed S5e-q values with frozen publication references."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def compare(new, old, keys, columns):
    a, b = new.set_index(keys).sort_index(), old.set_index(keys).sort_index()
    if not a.index.is_unique or not b.index.is_unique or not a.index.equals(b.index):
        raise ValueError(f"Reference keys differ: {keys}")
    delta = {}
    for column in columns:
        x, y = a[column].to_numpy(float), b[column].to_numpy(float)
        if not np.allclose(x, y, rtol=2e-12, atol=2e-12, equal_nan=True):
            raise ValueError(f"Reference values differ: {column}")
        delta[column] = float(np.nanmax(np.abs(x-y)))
    return dict(rows=len(a), keys=keys, maximum_absolute_difference=delta)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["mpra", "ctcf", "references", "out"]:
        p.add_argument(f"--{name}", type=Path, required=True)
    a = p.parse_args(argv)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    report = {}
    contracts = [
        ("observations", "reporter_parameters/observations.tsv", ["parameter", "library", "sequence_id"], ["mpra_value", "ag_value", "ag_raw_value"]),
        ("expression", "reporter_parameters/expression_records.tsv.gz", ["pair_uid"], ["x", "y"]),
        ("residuals", "residuals/residuals.tsv", ["library", "sequence_id"], ["mpra_residual", "ag_residual"]),
        ("formula_comparisons", "reconstructions/ag_formula_comparisons.tsv.gz", ["model", "pair_uid"], ["x", "y"]),
    ]
    for name, path, keys, columns in contracts:
        report[name] = compare(pd.read_csv(a.mpra / path, sep="\t"),
                               pd.read_parquet(a.references / f"{name}_reference.parquet"), keys, columns)
    for name in ["car2_rna", "car2_contact", "ag2_native", "ag2_hct116_native", "ag2_k562_native"]:
        old = pd.read_parquet(a.references / f"{name}_reference.parquet")
        if name == "car2_contact":
            old = old.rename(columns={"log_mean": "raw_value", "delta_log_enrichment": "log_enrichment_change"})
            columns = ["raw_value", "plot_value", "log_enrichment_change"]
        else:
            columns = ["raw_value", "baseline_value", "plot_value"]
        report[name] = compare(pd.read_csv(a.ctcf / f"{name}.tsv", sep="\t"), old, ["sequence_id"], columns)
    report["native_summary"] = compare(pd.read_csv(a.ctcf / "native_summary.tsv", sep="\t"),
                                      pd.read_parquet(a.references / "native_summary_reference.parquet"),
                                      ["model", "series", "architecture"], ["mean", "sem"])
    a.out.write_text(json.dumps(dict(passed=True, comparisons=report), indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
