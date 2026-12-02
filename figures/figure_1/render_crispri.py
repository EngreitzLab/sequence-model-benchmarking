#!/usr/bin/env python3
"""Render Figure 1a-d (CRISPRi benchmark panels) from the CRISPRi analysis outputs.

Rendering only; every number comes from results/crispri. Panels:
  1a   permutation scoring schematic (copied artwork)
  1b1  K562 PR curves, full-feature comparators, P values vs ENCODE-rE2G Extended
  1b2  K562 PR curves, DNase-only comparators, P values vs ENCODE-rE2G DNase
  1c   K562 AUPRC by distance group with 95% bootstrap intervals and counts
  1d   held-out weighted AUPRC with significance stars vs ENCODE-rE2G DNase
  1_key  predictor key for figure assembly

    python figures/figure_1/render_crispri.py --results results --outdir results/figures/figure_1 [--panels 1b1 1c]
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "figures" / "_shared"))
import style  # noqa: E402
from crispri import crispri_lib as lib  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

GROUPS = ["all", "0_20kb", "20_100kb", "100kb_plus"]
GROUP_LABELS = ["All", "0-20 kb", "20-100 kb", "100 kb+"]
REFERENCE_LINE = dict(color="#666666", linewidth=0.3, linestyle=(0, [4, 4]), zorder=0)
FORMAT = FuncFormatter(lambda value, _: f"{value:g}")


def display_config(path=None) -> dict:
    return lib.load_yaml(lib.benchmark_path(path))["display"]


def axes_pt(fig, left, top, width, height):
    """Axes from a top-left anchored rectangle in points."""
    w, h = fig.get_size_inches() * 72
    return fig.add_axes([left / w, 1 - (top + height) / h, width / w, height / h])


def legend_label(display, model):
    return f"({display['numbers'][model]}) {display['labels'][model]}"


def leaders(ax, anchors, display, separation=0.065):
    """Numbered labels joined to each curve at about 70% recall."""
    anchors.sort()
    ys = np.array([p for p, _, _ in anchors])
    for i in range(1, len(ys)):
        ys[i] = max(ys[i], ys[i - 1] + separation)
    ys[-1] = min(ys[-1], 0.95)
    for i in range(len(ys) - 2, -1, -1):
        ys[i] = min(ys[i], ys[i + 1] - separation)
    for (precision, recall, model), y in zip(anchors, ys):
        ax.plot([recall, 0.83, 0.94], [precision, y, y], color=display["colors"][model], lw=0.4, zorder=4)
        ax.text(0.955, y, str(display["numbers"][model]), va="center", fontsize=style.AXIS_PT, zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.15))


def draw_pr(ax, curves, models, display, n_positive, baseline, *, weighted=False, model_col="pred_uid"):
    ax.set(xlim=(0, 1), ylim=(0, 1), xticks=np.linspace(0, 1, 5), yticks=np.linspace(0, 1, 5))
    ax.xaxis.set_major_formatter(FORMAT)
    ax.yaxis.set_major_formatter(FORMAT)
    prefix = "Weighted r" if weighted else "R"
    ax.set_xlabel(f"{prefix}ecall (n = {n_positive:,})", labelpad=3)
    ax.set_ylabel("Weighted precision" if weighted else "Precision", labelpad=3)
    ax.axhline(baseline, **REFERENCE_LINE)
    ax.axvline(0.7, **REFERENCE_LINE)
    anchors = []
    for model in models:
        curve = curves.loc[curves[model_col].eq(model)]
        ax.plot(curve.recall, curve.precision, color=display["colors"][model], lw=0.6)
        valid = curve.dropna(subset=["recall", "precision"])
        row = valid.loc[(valid.recall - 0.7).abs().idxmin()]
        anchors.append((float(row.precision), float(row.recall), model))
    leaders(ax, anchors, display)


def add_legend(fig, rect, models, display, ncol):
    legend = fig.add_axes(rect)
    legend.set_axis_off()
    ordered = [m for column in range(ncol) for m in models[column::ncol]]
    handles = [Line2D([], [], color=display["colors"][m], lw=1) for m in ordered]
    legend.legend(handles, [legend_label(display, m) for m in ordered], loc="upper left", borderaxespad=0,
                  handlelength=2, labelspacing=0.2, ncol=ncol, columnspacing=1, frameon=False,
                  fontsize=style.KEY_PT)


def grouped_bars(ax, count_ax, stats, models, display, ylabel, weighted=False):
    width = min(0.105, 0.89 / len(models))
    for i, model in enumerate(models):
        values = stats.loc[stats.model_id.eq(model)].set_index("group_id").loc[GROUPS]
        x = np.arange(4) + (i - (len(models) - 1) / 2) * width
        ax.bar(x, values.auprc, width=width * 0.93, color=display["colors"][model], linewidth=0)
        ax.errorbar(x, values.auprc, yerr=np.vstack([values.auprc - values.ci_lower, values.ci_upper - values.auprc]),
                    fmt="none", color="black", elinewidth=0.5, capsize=1, capthick=0.5)
    ax.set(xlim=(-0.53, 3.53), ylim=(0, 1), yticks=np.linspace(0, 1, 5), ylabel=ylabel)
    ax.set_yticklabels(["0", "0.25", "0.50", "0.75", "1.00"])
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    count_ax.set_axis_off()
    count_ax.set(xlim=(-0.53, 3.53), ylim=(0, 1))
    for x, group, label in zip(range(4), GROUPS, GROUP_LABELS):
        value = stats.loc[stats.group_id.eq(group)].iloc[0]
        for y, text in [(0.84, label), (0.51, f"{int(value.n_positive):,}"), (0.18, f"{int(value.n_negative):,}")]:
            count_ax.text(x, y, text, ha="center", va="center", fontsize=style.KEY_PT)
    for y, text in [(0.84, "Distance to TSS"), (0.51, "Positives"), (0.18, "Negatives")]:
        count_ax.text(-0.58, y, text, ha="right", va="center", fontsize=style.KEY_PT)


def stars(p, thresholds):
    return next((label for bound, label in thresholds if p < bound), "ns")


def panel_1b(name, results, display, outdir):
    spec = display["panels"][name]
    auprc = results / "crispri/auprc/k562_figure1"
    stats = pd.read_csv(auprc / "statistics.tsv", sep="\t")
    stats = stats.loc[stats.group_id.eq("all")]
    curves = pd.read_csv(auprc / "pr_curves.tsv", sep="\t")
    pvalues = pd.read_csv(auprc / "pvalues.tsv", sep="\t")
    pvalues = pvalues.loc[pvalues.group_id.eq("all") & pvalues.reference_id.eq(spec["reference"])]
    fig = plt.figure(figsize=(82 * style.MM, 82 * style.MM))
    ax = axes_pt(fig, 49.8, 26.1, 132.9, 132.9)
    draw_pr(ax, curves, spec["series"], display, int(stats.n_positive.iloc[0]), stats.baseline_precision.iloc[0])
    ax.set_title(spec["title"], pad=5)
    ax.text(0.035, 0.30, "AUPRC comparisons", transform=ax.transAxes, ha="left", va="center", fontsize=style.KEY_PT)
    for i, row in enumerate(pvalues.itertuples(index=False)):
        better, worse = (row.model_id, row.reference_id) if row.delta_auprc > 0 else (row.reference_id, row.model_id)
        relation = "<=" if row.below_resolution else "="
        p_display = row.p_adj_bh if hasattr(row, "p_adj_bh") else row.p_raw
        p_label = "adj. P" if hasattr(row, "p_adj_bh") else "P"
        ax.text(0.035, 0.24 - i * 0.055,
                f"({display['numbers'][better]}) > ({display['numbers'][worse]}): {p_label} {relation} {p_display:.4f}",
                transform=ax.transAxes, ha="left", va="center", fontsize=style.KEY_PT)
    add_legend(fig, [0.03, 0.005, 0.92, 0.2], spec["series"], display, 2)
    return fig


def panel_1c(results, display, outdir):
    models = display["panels"]["1c"]["series"]
    stats = pd.read_csv(results / "crispri/auprc/k562_figure1/statistics.tsv", sep="\t")
    fig = plt.figure(figsize=(183 * style.MM, 100 * style.MM))
    ax = axes_pt(fig, 69.4, 12.1, 446.3, 170.9)
    count_ax = axes_pt(fig, 69.4, 190, 446.3, 38)
    grouped_bars(ax, count_ax, stats, models, display, "AUPRC")
    ax.set_title("K562 enhancer-gene prediction", pad=4)
    add_legend(fig, [0.1, 0.01, 0.89, 0.14], models, display, 4)
    return fig


def panel_1d(results, display, outdir):
    spec = display["panels"]["1d"]
    models = spec["series"]
    auprc = results / "crispri/auprc/heldout_figure1d"
    stats = pd.read_csv(auprc / "statistics.tsv", sep="\t")
    values = stats.loc[stats.group_id.eq("all")].set_index("model_id").loc[models]
    pvalues = pd.read_csv(auprc / "pvalues.tsv", sep="\t").set_index("model_id")
    fig = plt.figure(figsize=(75 * style.MM, 88 * style.MM))
    ax = axes_pt(fig, 31.2, 20.1, 172.4, 152.1)
    x = np.arange(len(models))
    ax.bar(x, values.auprc, width=0.72, color=[display["colors"][m] for m in models], linewidth=0)
    ax.errorbar(x, values.auprc, yerr=np.vstack([values.auprc - values.ci_lower, values.ci_upper - values.auprc]),
                fmt="none", color="black", elinewidth=0.5, capsize=1.25, capthick=0.5)
    ax.set(xlim=(-0.6, len(models) - 0.4), ylim=(0, 1), xticks=x, yticks=np.linspace(0, 1, 5),
           xlabel="Predictor", ylabel="Weighted AUPRC")
    ax.set_xticklabels([str(display["numbers"][m]) for m in models])
    ax.yaxis.set_major_formatter(FORMAT)
    n_positive = int(values.n_positive.iloc[0])
    ax.set_title(f"Held-out data\n(4 cell types, {n_positive} positives)", pad=4)
    label_y = values.ci_upper.max() + 0.035
    for i, model in enumerate(models):
        if model == spec["reference"]:
            ax.text(i, label_y, "ref.", ha="center", va="baseline", fontsize=style.AXIS_PT, fontweight="bold")
        else:
            ax.text(i, label_y, stars(pvalues.loc[model, "p_adj_bh" if "p_adj_bh" in pvalues else "p_raw"], display["significance_stars"]),
                    ha="center", va="baseline", fontsize=style.KEY_PT)
    add_legend(fig, [0.03, 0.005, 0.92, 0.2], models, display, 2)
    return fig


def copy_schematic(source: Path, stem: Path):
    stem.parent.mkdir(parents=True, exist_ok=True)
    for suffix in [".svg", ".png"]:
        shutil.copyfile(source.with_suffix(suffix), stem.with_suffix(suffix))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", default=str(REPO / "results"), type=Path)
    parser.add_argument("--outdir", default=str(REPO / "results/figures/figure_1"), type=Path)
    parser.add_argument("--benchmark-config", type=Path, help="Benchmark YAML; defaults to configured benchmarks.crispri")
    parser.add_argument("--panels", nargs="+", default=["1a", "1b1", "1b2", "1c", "1d", "1_key"])
    args = parser.parse_args()
    style.apply()
    args.benchmark_config = lib.benchmark_path(args.benchmark_config)
    display = display_config(args.benchmark_config)
    for panel in args.panels:
        stem = args.outdir / panel
        if panel == "1a":
            copy_schematic(REPO / "figures/figure_1/assets/crispri_1a_permutation_schematic.svg", stem)
            continue
        if panel == "1_key":
            fig = plt.figure(figsize=(180 * style.MM, 21 * style.MM))
            models = sorted(display["numbers"], key=lambda m: display["numbers"][m])
            add_legend(fig, [0.02, 0.02, 0.96, 0.96], models, display, 3)
            style.save(fig, stem)
            plt.close(fig)
            print(stem)
            continue
        fig = {"1b1": lambda: panel_1b("1b1", args.results, display, args.outdir),
               "1b2": lambda: panel_1b("1b2", args.results, display, args.outdir),
               "1c": lambda: panel_1c(args.results, display, args.outdir),
               "1d": lambda: panel_1d(args.results, display, args.outdir)}[panel]()
        style.save(fig, stem)
        plt.close(fig)
        print(stem)
    lib.record_render(args.outdir, args.benchmark_config, args.panels, __file__)


if __name__ == "__main__":
    main()
