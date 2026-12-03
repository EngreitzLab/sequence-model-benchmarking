#!/usr/bin/env python
"""Build scorer inputs from CRISPRi benchmark tables (CPU).

    # K562 training benchmark -> K562_pairs_input.tsv
    python workflow/scripts/scoring/prepare_crispri_pairs.py \
        --benchmark EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz \
        --output K562_pairs_input.tsv

    # Held-out benchmark -> heldout_pairs_<CellType>.tsv
    python workflow/scripts/scoring/prepare_crispri_pairs.py --split-cell-type \
        --benchmark EPCrisprBenchmark_combined_data.heldout_5_cell_types.GRCh38.tsv.gz \
        --output heldout_pairs

    # Fixed-context permutation input (pairs reachable at <= 524,288 bp)
    python workflow/scripts/scoring/prepare_crispri_pairs.py --prefilter-from K562_pairs_input.tsv \
        --annotation gencode.v46.annotation.parquet --output-dir prefilter/

    # Generic mode for user cohorts: any EPCrisprBenchmark-format table (labels
    # optional; gene symbols resolved when measuredGeneEnsemblId is absent) or a
    # table already in scorer format. Writes provenance.json beside the output.
    python workflow/scripts/scoring/prepare_crispri_pairs.py --generic \
        --benchmark my_pairs.tsv.gz --annotation gencode.v46.annotation.parquet \
        --expect-cell-type K562 --output cohorts/my_cohort/inputs/pairs.tsv

The manuscript modes (first three examples) are unchanged by ``--generic``.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import pandas as pd  # noqa: E402

from common import provenance  # noqa: E402
from scoring.annotation import load_genes  # noqa: E402
from scoring.pairs import (  # noqa: E402
    PairsError,
    prefilter_reachable,
    prepare_generic_pairs,
    prepare_pairs,
    split_by_cell_type,
)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--benchmark", type=Path)
    p.add_argument("--output", type=Path, help="Output TSV, or prefix with --split-cell-type")
    p.add_argument("--split-cell-type", action="store_true")
    p.add_argument("--prefilter-from", type=Path, help="Scorer input to prefilter")
    p.add_argument("--annotation", type=Path)
    p.add_argument("--max-tier", type=int, default=524288)
    p.add_argument("--output-dir", type=Path)
    p.add_argument("--generic", action="store_true",
                   help="User-cohort table (EPCrisprBenchmark or scorer format), validated strictly")
    p.add_argument("--expect-cell-type", default=None,
                   help="With --generic: required value of an existing CellType column")
    args = p.parse_args(argv)

    if args.generic:
        if args.prefilter_from or args.split_cell_type:
            p.error("--generic cannot be combined with --prefilter-from or --split-cell-type")
        if not (args.benchmark and args.output):
            p.error("--generic needs --benchmark and --output")
        table = pd.read_csv(args.benchmark, sep="\t")
        try:
            pairs, report = prepare_generic_pairs(table, args.annotation, args.expect_cell_type)
        except PairsError as error:
            raise SystemExit(f"{args.benchmark.name}: {error}") from None
        args.output.parent.mkdir(parents=True, exist_ok=True)
        pairs.to_csv(args.output, sep="\t", index=False)
        print(f"{args.output}: {len(pairs)} rows; {report}")
        provenance.write(
            args.output.parent,
            step="scoring.prepare_crispri_pairs.generic",
            inputs={"pairs": args.benchmark,
                    **({"annotation": args.annotation} if args.annotation else {})},
            outputs={"pairs": args.output},
            parameters={"expect_cell_type": args.expect_cell_type, **report},
            code=[Path(__file__), *(Path(__file__).parent / n for n in ("pairs.py", "annotation.py"))],
            packages=("pandas",),
        )
        return

    if args.prefilter_from:
        if not (args.annotation and args.output_dir):
            p.error("--prefilter-from needs --annotation and --output-dir")
        pairs = pd.read_csv(args.prefilter_from, sep="\t")
        genes = load_genes(args.annotation, pairs["gene_id"].astype(str))
        reachable, excluded, summary = prefilter_reachable(pairs, genes, args.max_tier)
        args.output_dir.mkdir(parents=True, exist_ok=True)
        reachable.to_csv(args.output_dir / "K562_pairs_input_reachable_512kb.tsv", sep="\t", index=False)
        excluded.to_csv(args.output_dir / "permutation_excluded_1mb_only_pairs.tsv", sep="\t", index=False)
        summary.to_csv(args.output_dir / "permutation_prefilter_summary.tsv", sep="\t", index=False)
        print(summary.to_string(index=False))
        return

    if not (args.benchmark and args.output):
        p.error("--benchmark and --output are required")
    pairs = prepare_pairs(args.benchmark)
    if args.split_cell_type:
        for cell, group in split_by_cell_type(pairs).items():
            path = Path(f"{args.output}_{cell}.tsv")
            path.parent.mkdir(parents=True, exist_ok=True)
            group.to_csv(path, sep="\t", index=False)
            print(f"{path}: {len(group)} rows")
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        pairs.to_csv(args.output, sep="\t", index=False)
        print(f"{args.output}: {len(pairs)} rows")


if __name__ == "__main__":
    main()
