#!/usr/bin/env python3
"""Supplementary Fig. S1e-h: AlphaGenome scoring centering and context comparisons.

S1e  element-centered vs midpoint permutation (-mean_lfc), K562 benchmark links
S1g  gene-centered vs dual-window RNA-gradient (normalized_score), K562 benchmark links
     Both join on chrom/chromStart/chromEnd/measuredGeneSymbol, require
     ValidConnection, and require each score to be present, in context,
     successful (when a failure field exists), with ten permutations (when a
     permutation count exists) and finite.
S1f  fixed 128/256/512 kb permutation vs fixed 1 Mb permutation
S1h  128/256/512 kb dual-window gradient vs 1 Mb dual-window gradient
     Universe: links in the 1 Mb reference file; each shorter context is
     outer-joined separately on chr/start/end/TargetGeneEnsemblID. No
     ValidConnection filter (matching the source notebook).

Statistics per comparison: n, Spearman rho (average ranks), Pearson r and the
OLS slope/intercept of y on x. No intervals or tests.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import linregress, spearmanr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import crispri_lib as lib  # noqa: E402

KEYS = ["chrom", "chromStart", "chromEnd", "measuredGeneSymbol"]
BARE = ["chr", "start", "end", "TargetGeneEnsemblID"]


def score_join(universe, raw, keys, column, sign, tag):
    lib.require_unique(raw, keys, tag)
    fields = [column, "is_within_context"] + [c for c in ["failure_reason", "n_permutations"] if c in raw]
    joined = universe[keys].merge(raw[keys + fields], on=keys, how="left", validate="one_to_one",
                                  indicator=True)
    present = joined["_merge"].eq("both").to_numpy()
    context = joined.is_within_context.astype(str).str.upper().eq("TRUE").to_numpy()
    values = pd.to_numeric(joined[column], errors="raise").to_numpy(dtype=float)
    ones = np.ones(len(joined), dtype=bool)
    failure_ok = joined.failure_reason.eq("scored").to_numpy() if "failure_reason" in joined else ones
    perm_ok = pd.to_numeric(joined.n_permutations).eq(10).to_numpy() if "n_permutations" in joined else ones
    status = np.select(
        [~present, ~context, ~failure_ok, ~perm_ok, ~np.isfinite(values)],
        ["source_row_missing", "out_of_context", "failed", "incomplete_permutations", "nonfinite_score"],
        default="eligible",
    )
    universe[f"{tag}_raw"] = values
    universe[f"{tag}_score"] = sign * values + 0.0
    universe[f"{tag}_status"] = status


def statistics(frame, **metadata):
    fit = linregress(frame.x_score, frame.y_score)
    return dict(**metadata, n=len(frame), spearman_r=float(spearmanr(frame.x_score, frame.y_score).statistic),
                pearson_r=float(fit.rvalue), slope=float(fit.slope), intercept=float(fit.intercept))


def reasons(frame, tags, valid=None):
    out = []
    for i, row in enumerate(frame.to_dict("records")):
        parts = [] if valid is None or valid[i] else ["invalid_connection"]
        parts += [f"{t}:{row[f'{t}_status']}" for t in tags if row[f"{t}_status"] != "eligible"]
        out.append(";".join(parts))
    return out


def centering(panel, spec, gold, scores_dir):
    selected = gold[KEYS + ["name", "Regulated", "ValidConnection", "distanceToTSS"]].copy()
    for tag in ["x", "y"]:
        raw = lib.read_tsv(scores_dir / spec[tag]["file"])
        score_join(selected, raw, KEYS, spec[tag]["column"], spec[tag]["orientation"], tag)
    valid = selected.ValidConnection.to_numpy() if spec["require_valid_connection"] else np.ones(len(selected), bool)
    selected["included"] = valid & selected.x_status.eq("eligible") & selected.y_status.eq("eligible")
    selected["reason"] = reasons(selected, ["x", "y"], valid)
    chosen = selected.loc[selected.included]
    stats = statistics(chosen, panel=panel, x_file=spec["x"]["file"], y_file=spec["y"]["file"])
    return selected, chosen, [stats]


def windows(panel, spec, scores_dir):
    ref_raw = lib.read_tsv(scores_dir / spec["reference"]["file"])
    if "context_bp" in spec["reference"]:
        ref_raw = ref_raw.loc[ref_raw.context_bp.eq(spec["reference"]["context_bp"])]
    universe = ref_raw[BARE].copy()
    lib.require_unique(universe, BARE, "context reference")
    smaller_all = lib.read_tsv(scores_dir / spec["smaller"]["file"])
    selections, chosen, stats = [], [], []
    for context in spec["contexts"]:
        smaller = smaller_all.loc[smaller_all.context_bp.eq(context)]
        lib.require_unique(smaller, BARE, f"{context} bp")
        data = universe.merge(smaller[BARE], on=BARE, how="outer", validate="one_to_one")
        score_join(data, ref_raw, BARE, spec["reference"]["column"], spec["reference"]["orientation"], "x")
        score_join(data, smaller, BARE, spec["smaller"]["column"], spec["smaller"]["orientation"], "y")
        data.insert(0, "context_bp", context)
        data["included"] = data.x_status.eq("eligible") & data.y_status.eq("eligible")
        data["reason"] = reasons(data, ["x", "y"])
        selections.append(data)
        chosen.append(data.loc[data.included])
        stats.append(statistics(data.loc[data.included], panel=panel, context_bp=context,
                                context_kb=context // 1024))
    return pd.concat(selections, ignore_index=True), pd.concat(chosen, ignore_index=True), stats


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--benchmark", required=True, type=Path)
    parser.add_argument("--scores-dir", required=True, type=Path,
                        help="alphagenome_crispri_k562_scores_v1 artifact directory")
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()
    cfg = lib.load_yaml(args.config)["context_comparisons"]
    gold = lib.read_tsv(args.benchmark)
    lib.require_unique(gold, KEYS, "K562 benchmark")
    gold["ValidConnection"] = lib.boolean(gold.ValidConnection)
    gold["Regulated"] = lib.boolean(gold.Regulated)
    args.outdir.mkdir(parents=True, exist_ok=True)
    all_stats, outputs, inputs = [], {}, {"benchmark": args.benchmark, "config": args.config}
    for panel, spec in cfg.items():
        if "x" in spec:
            selection, chosen, stats = centering(panel, spec, gold, args.scores_dir)
            files = [spec["x"]["file"], spec["y"]["file"]]
            observed = {"n": len(chosen)}
        else:
            selection, chosen, stats = windows(panel, spec, args.scores_dir)
            files = [spec["reference"]["file"], spec["smaller"]["file"]]
            observed = {int(s["context_bp"]): s["n"] for s in stats}
        for key, value in spec["expected"].items():
            if observed[key] != value:
                raise ValueError(f"{panel}: expected {key}={value}, observed {observed[key]}")
        for f in files:
            inputs[f] = args.scores_dir / f
        for name, frame in [("selection", selection), ("exclusions", selection.loc[~selection.included]),
                            ("source_data", chosen)]:
            path = args.outdir / f"{panel}_{name}.tsv.gz"
            frame.to_csv(path, sep="\t", index=False)
            outputs[path.name] = path
        all_stats.extend(stats)
        print(pd.DataFrame(stats).to_string(index=False), flush=True)
    path = args.outdir / "statistics.tsv"
    pd.DataFrame(all_stats).to_csv(path, sep="\t", index=False)
    outputs[path.name] = path
    provenance.write(args.outdir, step="crispri_context_comparisons", inputs=inputs, outputs=outputs,
                     parameters={"comparisons": cfg}, code=[__file__, HERE / "crispri_lib.py"],
                     data_dir=args.data_dir)


if __name__ == "__main__":
    main()
