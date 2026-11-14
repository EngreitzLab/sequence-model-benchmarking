#!/usr/bin/env python3
"""Compare the CRISPRi example outputs with tests/expected/crispri (fails on mismatch)."""

from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd

NUMERIC = {"statistics": ["auprc", "ci_lower", "ci_upper", "min", "max", "baseline_precision"],
           "pvalues": ["auprc", "reference_auprc", "delta_auprc", "ci_lower", "ci_upper", "p_raw"],
           "counts": ["n_pairs", "n_positive", "n_negative"]}
KEYS = {"statistics": ["group_id", "model_id"], "pvalues": ["group_id", "model_id", "reference_id"],
        "counts": ["cohort", "group_id"]}


def compare(kind, new_path, old_path, tol=1e-10):
    new = pd.read_csv(new_path, sep="\t").set_index(KEYS[kind]).sort_index()
    old = pd.read_csv(old_path, sep="\t").set_index(KEYS[kind]).sort_index()
    if not new.index.equals(old.index):
        raise SystemExit(f"{kind}: rows differ from the expected table")
    actual, expected = new[NUMERIC[kind]].to_numpy(float), old[NUMERIC[kind]].to_numpy(float)
    if not (np.isfinite(actual).all() and np.isfinite(expected).all()):
        raise SystemExit(f"{kind}: comparison contains nonfinite values")
    diff = np.abs(actual - expected).max()
    print(f"{kind}: {len(old)} rows, max abs difference {diff:.3g}")
    if diff > tol:
        raise SystemExit(f"{kind}: difference {diff} exceeds {tol}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["statistics", "pvalues", "counts"]:
        parser.add_argument(f"--{name}", required=True)
        parser.add_argument(f"--expected-{name}", required=True)
    args = parser.parse_args()
    for name in ["statistics", "pvalues", "counts"]:
        compare(name, getattr(args, name), getattr(args, f"expected_{name}"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
