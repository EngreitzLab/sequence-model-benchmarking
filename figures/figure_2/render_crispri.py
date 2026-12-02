#!/usr/bin/env python3
"""Render Figure 2b (model agreement) and 2c (feature separation) from CRISPRi outputs.

  2b  upper-triangle Spearman correlations on the K562 shared_seven cohort
  2c  Cliff's delta for AlphaGenome permutation vs ENCODE-rE2G DNase calls at
      70% recall; stars from two-sided gene-bootstrap tail fractions
      (* P < 0.05, ** P < 0.01, *** P < 0.001)

`cliffs_panel` is also used by figures/supplementary/figure_s2/render_crispri.py.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "figures" / "_shared"))
import style  # noqa: E402
from crispri import crispri_lib as lib  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

AGREEMENT_LABELS = ["(1) AlphaGenome 1\npermutation", "(2) AlphaGenome 1\nRNA-gradient",
                    "(3) ENCODE-rE2G\nfull-feature", "(4) ENCODE-rE2G\nDNase",
                    "(5) ABC" + r"$^{\mathrm{DNase}}$"]


def config(path=None) -> dict:
    return lib.load_yaml(lib.benchmark_path(path))


def agreement(results, cfg):
    values = pd.read_csv(results / "crispri/model_agreement/statistics.tsv", sep="\t")
    models = cfg["model_agreement"]["predictors"]
    width, height = 45, 51
    side, gap, left, top = 6.6, 0.55, 16.2, 5
    fig = plt.figure(figsize=(width * style.MM, height * style.MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, width), ylim=(height, 0))
    ax.axis("off")
    cmap = LinearSegmentedColormap.from_list("agreement", cfg["display"]["agreement_colors"])
    norm = Normalize(-1, 1)
    for i, label in enumerate(AGREEMENT_LABELS):
        ax.text(left - 0.9, top + i * (side + gap) + side / 2, label, ha="right", va="center",
                fontsize=style.KEY_PT, linespacing=1.0)
    for j in range(1, len(models)):
        x = left + (j - 1) * (side + gap)
        ax.text(x + side / 2, top - 1.3, str(j + 1), ha="center", va="bottom", fontsize=style.AXIS_PT)
        for i in range(j):
            y = top + i * (side + gap)
            row = values[(values.model_x == models[i]) & (values.model_y == models[j])]
            assert len(row) == 1
            rho = row.spearman_rho.iloc[0]
            ax.add_patch(Rectangle((x, y), side, side, facecolor=cmap(norm(rho)), edgecolor="black", linewidth=0.5))
            ax.text(x + side / 2, y + side / 2, f"{rho:.2f}", ha="center", va="center", fontsize=style.KEY_PT)
    ax.text(left + 2 * side + 1.5 * gap, 43, r"Spearman $\rho$", ha="center", va="center", fontsize=style.AXIS_PT)
    return fig


def cliffs_panel(analysis_dir, cfg, *, labels, families, comparator_label, width_mm, stars_from, center_mm=None):
    """Model-call and observed-label Cliff's deltas on each panel's cohort."""
    display = cfg["display"]
    stats = pd.read_csv(analysis_dir / "cliffs_delta_statistics.tsv", sep="\t")
    intervals = pd.read_csv(analysis_dir / "cliffs_delta_intervals.tsv", sep="\t", keep_default_na=False)
    pvalues = pd.read_csv(analysis_dir / "pvalues.tsv", sep="\t")
    observed = pd.read_csv(analysis_dir / "crispri_cliffs_delta.tsv", sep="\t").set_index("feature")
    features = intervals.feature.tolist()
    height = 49
    fig = plt.figure(figsize=(width_mm * style.MM, height * style.MM))
    ax = fig.add_axes([25 / width_mm, 1 - (8 + 26.5) / height, 26 / width_mm, 26.5 / height])
    for j, feature in enumerate(features):
        block = stats.loc[stats.feature.eq(feature)].set_index("model").cliffs_delta
        colors = [display["colors"]["ag_permutation_midpoint"],
                  display["colors"]["re2g_dnase" if "DNase" in comparator_label else "re2g_extended"], "#999999"]
        for offset, value, bar_color in zip([-0.26, 0, 0.26],
                                            [block["AG"], block["comparator"], observed.loc[feature, "cliffs_delta"]], colors):
            ax.barh(j + offset, value, height=0.23, color=bar_color, linewidth=0)
        if stars_from == "pvalues":
            row = pvalues.loc[pvalues.feature.eq(feature)].iloc[0]
            p = row.p_value if np.isfinite(row.p_value) else row.p_upper_display_bound
            label = next((s for bound, s in display["cliffs_stars"] if p < bound), "ns")
        else:
            label = intervals.loc[intervals.feature.eq(feature), "asterisk"].iloc[0]
        direction = 1 if block.mean() >= 0 else -1
        ax.text(-direction * 0.12, j, label, fontsize=style.AXIS_PT, va="center",
                ha="right" if direction == 1 else "left")
    ax.set_ylim(len(features) - 0.4, -0.65)
    ax.set_yticks(range(len(features)), [labels[f] for f in features], fontsize=style.AXIS_PT)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.set_xlim(-1.15, 1.15)
    ax.set_xticks([-1, 0, 1])
    ax.set_xlabel("Cliff's delta", labelpad=2)
    ax.axvline(0, color="black", linewidth=0.3, linestyle=(0, (3, 3)), zorder=0)
    center = ax.get_position().x0 + ax.get_position().width / 2 if center_mm is None else center_mm / width_mm
    fig.text(center, 1 - 0.6 / height, "Feature enrichment in positive calls", ha="center", va="top",
             fontsize=style.AXIS_PT)
    fig.legend(handles=[Patch(facecolor=color, label=label) for color, label in zip(
                   colors, ["AlphaGenome 1", comparator_label, "CRISPRi labels"])],
               loc="center", bbox_to_anchor=(center, 1 - 45 / height), ncol=1, fontsize=style.KEY_PT,
               handlelength=0.9, columnspacing=0.8, borderpad=0, frameon=False)
    return fig


def families_table():
    table = pd.read_csv(REPO / "resources/reference/crispri_feature_families.tsv", sep="\t")
    return table


def panel_2c(results, cfg):
    table = families_table()
    table = table.loc[table.analysis.eq("fig2c")]
    return cliffs_panel(results / "crispri/feature_separation/fig2c", cfg,
                        labels=dict(zip(table.feature, table.label)), families=dict(zip(table.feature, table.family)),
                        comparator_label=r"ENCODE-rE2G$^{\mathrm{DNase}}$", width_mm=62, stars_from="pvalues")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", default=str(REPO / "results"), type=Path)
    parser.add_argument("--outdir", default=str(REPO / "results/figures/figure_2"), type=Path)
    parser.add_argument("--benchmark-config", type=Path, help="Benchmark YAML; defaults to configured benchmarks.crispri")
    parser.add_argument("--panels", nargs="+", default=["2b", "2c"])
    args = parser.parse_args()
    style.apply()
    args.benchmark_config = lib.benchmark_path(args.benchmark_config)
    cfg = config(args.benchmark_config)
    for panel in args.panels:
        fig = agreement(args.results, cfg) if panel == "2b" else panel_2c(args.results, cfg)
        style.save(fig, args.outdir / panel)
        plt.close(fig)
        print(args.outdir / panel)
    lib.record_render(args.outdir, args.benchmark_config, args.panels, __file__)


if __name__ == "__main__":
    main()
