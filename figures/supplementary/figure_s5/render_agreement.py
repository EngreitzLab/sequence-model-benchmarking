#!/usr/bin/env python3
"""Render S5a-d; correlations are calculated upstream on original scores."""
import argparse
from pathlib import Path
import sys

import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "_shared"))
import style
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

SCORES = {
    "S5a": ("ag_rna_gradient_dual", "ag2_rna_gradient"),
    "S5b": ("ag_permutation_midpoint", "ag2_permutation"),
    "S5c": ("ag_cage", "ag2_cage"),
    "S5d": ("ag_rna", "ag2_rna"),
}


def draw(panel, data, stats):
    fig = plt.figure(figsize=(50 / 25.4, 54 / 25.4))
    ax = fig.add_axes([.23, .30, .58, .53] if panel in ("S5c", "S5d")
                      else [.23, .23, .58, .58])
    x, y = SCORES[panel]
    if panel in ("S5a", "S5b"):
        metric, symbol = "spearman_rho", r"$\rho$"
        if panel == "S5a":
            limits, ticks = (.05, 350), [.1, 1, 10, 100]
            ax.set_xscale("log"); ax.set_yscale("log")
            unit, title = "normalized score", "RNA-gradient"
        else:
            limits, ticks = (-2.5, 16), [-1, -.01, 0, .01, 1, 10]
            ax.set_xscale("symlog", linthresh=.01); ax.set_yscale("symlog", linthresh=.01)
            unit, title = "log$_2$(ref/shuffled)", "Permutation"
        ax.scatter(data[x], data[y], s=2, color="#41596d", alpha=.28, edgecolors="none", rasterized=True)
    else:
        metric, symbol = "pearson_r", "$r$"
        limits, ticks, unit = (-100, 30), [-100, -50, 0, 25], "predicted change (%)"
        title = "CAGE" if panel == "S5c" else "RNA-seq"
        for (study, group), points in data.groupby(["study", "distance_group"]):
            ax.scatter(points[x], points[y], s=8, marker={"ve":"^", "swap":"o"}[study],
                facecolor={"Proximal":"#efc18a", "Distal":"#7c9ebe"}[group],
                edgecolor="black", linewidth=.25, alpha=.7)
        handles = [
            Line2D([], [], marker="^", linestyle="none", color="black", markersize=3,
                   label="Variant-EFFECTS"),
            Patch(facecolor="#efc18a", edgecolor="none", label="Proximal"),
            Line2D([], [], marker="o", linestyle="none", color="black", markersize=3,
                   label="SWAP-seq"),
            Patch(facecolor="#7c9ebe", edgecolor="none", label="Distal"),
        ]
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .005),
                   ncol=2, frameon=False, fontsize=4.5, handlelength=1,
                   handletextpad=.4, columnspacing=1)
    if not data[[x, y]].ge(limits[0]).all().all() or not data[[x, y]].le(limits[1]).all().all():
        raise ValueError(f"{panel}: scores exceed the publication display limits")
    ax.plot(limits, limits, color="gray", linewidth=.4, linestyle="--", zorder=0)
    ax.set(xlim=limits, ylim=limits, xticks=ticks, yticks=ticks, title=title,
           xlabel=f"AlphaGenome 1 {unit}", ylabel=f"AlphaGenome 2 {unit}")
    ax.set_aspect("equal", adjustable="box")
    ax.text(.04, .96, f"{symbol} = {stats[metric].iat[0]:.2f}\nn = {len(data):,}",
            transform=ax.transAxes, va="top", fontsize=style.KEY_PT)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    style.apply()
    plt.rcParams["svg.hashsalt"] = "version_agreement"
    for panel in SCORES:
        frames = [pd.read_csv(Path(args.results) / f"{panel}_{kind}.tsv", sep="\t", float_precision="round_trip")
                  for kind in ("source_data", "statistics")]
        fig = draw(panel, *frames)
        style.save(fig, Path(args.out_dir) / panel)
        plt.close(fig)


if __name__ == "__main__":
    main()
