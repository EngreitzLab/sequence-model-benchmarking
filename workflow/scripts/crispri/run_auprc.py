#!/usr/bin/env python3
"""Run auprc_metrics.R for each distance group of one cohort and collect the tables.

Each group is an independent paired link bootstrap with the configured seed
(as in the source analysis), so the pooled and distance-group intervals are
separate resamples. Outputs under --outdir:
  statistics.tsv   point AUPRC, 95% percentile interval, bootstrap range, counts
  pvalues.tsv      paired AUPRC differences for the configured comparisons
  pr_curves.tsv    curve vertices for the pooled group (ROCR or weighted yardstick)
  <group>/...      per-group R outputs, including bootstrap_draws.tsv.gz
  provenance.json
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import crispri_lib as lib  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--metric-inputs", required=True, type=Path, help="Directory of <cohort>_<group>.tsv")
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--groups", nargs="+", required=True)
    parser.add_argument("--comparison-sets", nargs="*", default=[],
                        help="group=comparison_set pairs from config auprc.comparisons")
    parser.add_argument("--curves", choices=["rocr", "weighted", "none"], default="none")
    parser.add_argument("--weighted", action="store_true")
    parser.add_argument("--iterations", type=int, default=None)
    parser.add_argument("--jobs", type=int, default=1, help="Groups run concurrently")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--r-libs", default="")
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()

    cfg = lib.load_yaml(args.config)["auprc"]
    iterations = cfg["iterations"] if args.iterations is None else args.iterations
    comparison_sets = dict(item.split("=", 1) for item in args.comparison_sets)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", LC_ALL="C")
    if args.r_libs:
        env["R_LIBS_USER"] = args.r_libs
    common = HERE.parent / "common"
    stats, pvalues, inputs, outputs = [], [], {}, {}
    names = ["statistics.tsv", "point_statistics.tsv", "pvalues.tsv", "pr_curves.tsv", "bootstrap_draws.tsv.gz"]
    commands = {}
    for group in args.groups:
        source = args.metric_inputs / f"{args.cohort}_{group}.tsv"
        out = args.outdir / group
        for name in names:  # never collect a stale table from an earlier run
            (out / name).unlink(missing_ok=True)
        command = [args.rscript, "--vanilla", str(HERE / "auprc_metrics.R"), "--input", str(source),
                   "--outdir", str(out), "--common-dir", str(common),
                   "--curves", args.curves if group == "all" else "none",
                   "--iterations", str(iterations), "--seed", str(cfg["seed"]),
                   "--confidence", str(cfg["confidence"])]
        if args.weighted:
            command.append("--weighted")
        if group in comparison_sets:
            pairs = cfg["comparisons"][comparison_sets[group]]
            command += ["--comparisons", ",".join(f"{a}:{b}" for a, b in pairs),
                        "--correction", cfg.get("correction", "none"),
                        "--family", ("heldout" if args.weighted else "k562") + "_" + group + "_AUPRC"]
        commands[group] = command
        inputs[f"{group}_metric_input"] = source

    def run(group):
        print(f"{args.cohort}/{group}: {iterations} bootstraps", flush=True)
        subprocess.run(commands[group], env=env, check=True)
        print(f"{args.cohort}/{group}: finished", flush=True)

    # Groups are independent single-threaded R processes.
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        list(pool.map(run, args.groups))
    for group in args.groups:
        out = args.outdir / group
        table = lib.read_tsv(out / ("statistics.tsv" if iterations else "point_statistics.tsv"))
        table.insert(0, "group_id", group)
        stats.append(table)
        if (out / "pvalues.tsv").exists():
            p = lib.read_tsv(out / "pvalues.tsv")
            p.insert(0, "group_id", group)
            pvalues.append(p)
        for name in names:
            if (out / name).exists():
                outputs[f"{group}/{name}"] = out / name
    args.outdir.mkdir(parents=True, exist_ok=True)
    path = args.outdir / "statistics.tsv"
    pd.concat(stats, ignore_index=True).to_csv(path, sep="\t", index=False)
    outputs["statistics.tsv"] = path
    if pvalues:
        path = args.outdir / "pvalues.tsv"
        pd.concat(pvalues, ignore_index=True).to_csv(path, sep="\t", index=False)
        outputs["pvalues.tsv"] = path
    if (args.outdir / "all" / "pr_curves.tsv").exists():
        path = args.outdir / "pr_curves.tsv"
        lib.read_tsv(args.outdir / "all" / "pr_curves.tsv").to_csv(path, sep="\t", index=False)
        outputs["pr_curves.tsv"] = path
    inputs["config"] = args.config
    provenance.write(
        args.outdir, step=f"crispri_auprc_{args.cohort}", inputs=inputs, outputs=outputs,
        parameters={"cohort": args.cohort, "groups": args.groups, "iterations": iterations,
                    "seed": cfg["seed"], "confidence": cfg["confidence"], "ci_type": cfg["ci_type"],
                    "weighted": args.weighted, "curves": args.curves, "jobs": args.jobs,
                    "correction": cfg.get("correction", "none"),
                    "comparison_sets": comparison_sets, "resampling_unit": cfg["resampling_unit"]},
        code=[__file__, HERE / "auprc_metrics.R", common / "load_crispr_comparison.R",
              common / "vendor/crispr_comparison/crisprComparisonPlotFunctions.R",
              common / "vendor/crispr_comparison/crisprComparisonBootstrapFunctions.R"],
        data_dir=args.data_dir,
    )


if __name__ == "__main__":
    main()
