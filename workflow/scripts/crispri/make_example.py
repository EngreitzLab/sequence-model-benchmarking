#!/usr/bin/env python3
"""Write the small CRISPRi example (resources/example/crispri) from the release artifacts.

Selects every K562 link on the configured chromosomes (default chr4, chr10,
chr15, chr21, chr22: 423 real links, 52 Regulated) and the matching rows of
each K562 prediction artifact, keeping file names and columns unchanged so
the production scripts run on the example without modification. Values are
copied as text.
"""

from __future__ import annotations

import argparse
import gzip
import io
from pathlib import Path

import pandas as pd

FILES = [
    ("crispri_k562_benchmark_v1", "k562_crispri_benchmark.tsv.gz", "chrom"),
    ("alphagenome_crispri_k562_scores_v1", "rna_gradient_dual_window_1mb.tsv.gz", "chrom"),
    ("alphagenome_crispri_k562_scores_v1", "permutation_midpoint_10perm.tsv.gz", "chrom"),
    ("cerberus_crispri_scores_v1", "rna_gradient.tsv.gz", "chrom"),
    ("cerberus_crispri_scores_v1", "permutation.tsv.gz", "chrom"),
    ("crispri_comparator_scores_v1", "k562_comparators.tsv.gz", "chrom"),
    ("crispri_comparator_scores_v1", "k562_abc_dnase_candidates.tsv.gz", "#chr"),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data-dir", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--chromosomes", nargs="+", default=["chr4", "chr10", "chr15", "chr21", "chr22"])
    args = parser.parse_args()
    for artifact_id, name, column in FILES:
        frame = pd.read_csv(args.data_dir / artifact_id / name, sep="\t", dtype=str, keep_default_na=False)
        keep = frame[column].isin(args.chromosomes)
        if "cohort" in frame:
            keep &= frame.cohort.eq("primary_K562")
        out = args.outdir / artifact_id / name
        out.parent.mkdir(parents=True, exist_ok=True)
        buffer = io.StringIO()
        frame.loc[keep].to_csv(buffer, sep="\t", index=False, lineterminator="\n")
        with open(out, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as handle:
            handle.write(buffer.getvalue().encode())
        print(f"{artifact_id}/{name}: {int(keep.sum())} rows")


if __name__ == "__main__":
    main()
