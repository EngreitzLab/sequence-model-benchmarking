#!/usr/bin/env python3
"""Pearson r, Spearman rho, Lin's CCC and error summaries per distance group.

For Variant-EFFECTS, SWAP-seq and the pooled cohort, each distance group and
each of the seven model/readout series. The edit is the counting unit.

    python agreement_statistics.py --edit-dir results/sequence_edits/edit_effects \
        --config config/benchmarks/sequence_edits.yaml --out-dir results/sequence_edits/statistics
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import seqedits  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--edit-dir", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    edit_dir, out = Path(args.edit_dir), Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    inputs = {name: edit_dir / f"{name}.tsv" for name in ["variant_effects_edits", "swap_seq_edits", "pooled_edits"]}
    tables = {key: seqedits.read_table(path) for key, path in inputs.items()}
    rows = []
    for study, key in [("ve", "variant_effects_edits"), ("swap", "swap_seq_edits"), ("pooled", "pooled_edits")]:
        frame = tables[key]
        frame = frame[frame.figure_included]
        for group, subset in frame.groupby("distance_group"):
            for series in cfg["series"]:
                rows.append(dict(study=study, cohort=cfg["cohort"], group=group, series=series,
                                 **seqedits.metrics(subset.observed_percent, subset[series])))
    stats = pd.DataFrame(rows)
    path = out / "statistics.tsv"
    stats.to_csv(path, sep="\t", index=False)
    print(stats[stats.study.eq("pooled") & stats.series.isin(cfg["scatter_series"])]
          [["group", "series", "n", "pearson_r", "ccc"]].to_string(index=False))
    provenance.write(out, step="sequence_edits_statistics", inputs={**inputs, "config": args.config},
                     outputs={"statistics": path}, parameters={"series": cfg["series"], "cohort": cfg["cohort"]},
                     code=[__file__, HERE / "seqedits.py"])


if __name__ == "__main__":
    main()
