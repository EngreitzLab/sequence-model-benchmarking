"""Render Figure 2d (regional ablation RNA and AUPRC decreases).

Reads ``fig2d_summary.tsv`` and ``fig2d_replicates.tsv`` written by
``workflow/scripts/ablations/regional.py summarize``; performs no analysis.

    python figures/figure_2/render_ablations.py \
        --regional results/ablations/regional --out results/figures/figure_2
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared"))
import style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

REGIONS = ["enhancer", "enhancer_flanks", "promoter", "promoter_flanks", "internal"]
LABELS = ["Enhancer", "Enhancer\nflanks", "Promoter", "Promoter\nflanks", "Internal"]
COLORS = {"rna": "#BDBDBD", "auprc": "#C55A5A"}


def render(regional: Path, out: Path):
    style.apply()
    summary = pd.read_csv(regional / "fig2d_summary.tsv", sep="\t").set_index("region").loc[REGIONS]
    reps = pd.read_csv(regional / "fig2d_replicates.tsv", sep="\t")
    fig = plt.figure(figsize=(39 * style.MM, 49 * style.MM))
    ax = fig.add_axes([14 / 39, 15 / 49, 23.5 / 39, 30 / 49])
    y0 = np.arange(len(REGIONS))
    for series, offset in [("rna", -0.19), ("auprc", 0.19)]:
        column = f"{series}_decrease_percent"
        ax.barh(y0 + offset, summary[column], height=0.32, color=COLORS[series], edgecolor="black", linewidth=0.5)
        for row, region in enumerate(REGIONS):
            values = reps.loc[reps.region.eq(region)].sort_values("replicate")[column]
            ax.scatter(values, y0[row] + offset + np.array([-0.065, 0, 0.065]), s=3.0, facecolors="white",
                       edgecolors="black", linewidths=0.35, zorder=4)
    ax.set_ylim(4.6, -0.6)
    ax.set_xlim(-1.0, 70)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_yticks(y0, LABELS)
    ax.tick_params(axis="y", length=0, pad=2, labelsize=style.KEY_PT)
    ax.set_xlabel("Decrease relative\nto native (%)", labelpad=2)
    center = (14 + 23.5 / 2) / 39
    fig.text(center, 1 - 0.8 / 49, "Regional ablation", ha="center", va="top")
    fig.text(0.8 / 39, 1 - 0.8 / 49, "d", fontsize=style.PANEL_LETTER_PT, fontweight="bold", va="top")
    fig.legend(handles=[Patch(facecolor=COLORS[k], edgecolor="black", linewidth=0.5, label=v)
                        for k, v in [("rna", "RNA"), ("auprc", "AUPRC")]],
               loc="upper center", bbox_to_anchor=(center, 1 - 45 / 49), ncol=2, frameon=False,
               handlelength=1.2, handletextpad=0.4, columnspacing=1.0, borderaxespad=0)
    paths = style.save(fig, out / "2d")
    plt.close(fig)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--regional", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    print(render(args.regional, args.out))


if __name__ == "__main__":
    main()
