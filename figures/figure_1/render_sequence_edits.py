#!/usr/bin/env python3
"""Render Figure 1e-h (sequence-edit benchmark) from analysis outputs.

1e/1f: pooled Variant-EFFECTS and SWAP-seq RNA-seq scatters (AlphaGenome,
Cerberus) with marginal Gaussian densities; 1g/1h: study-specific CCC for
seven model/readout series. Reads ``results/sequence_edits/{edit_effects,
statistics,marginal_densities}`` and writes
``results/figures/figure_1/{1e,1f,1g,1h}.{svg,png}``. No numerical analysis
is done here beyond selecting precomputed values.

Panel sizes follow the published row (180 x 57.125 mm): each panel SVG is a
column of that row, so the figure assembler can place them side by side.

    python figures/figure_1/render_sequence_edits.py \
        --results results/sequence_edits --out-dir results/figures/figure_1
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "_shared"))
import style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

MM = 1 / 25.4
HEIGHT_MM = 57.125
GROUPS = ["Proximal", "Distal"]
DISTANCE_COLORS = {"Proximal": "#efc18a", "Distal": "#7c9ebe"}
DISTANCE_LABELS = {"Proximal": "<=10 kb", "Distal": ">10 kb"}
MARKERS = {"ve": "^", "swap": "o"}
STUDY_LABELS = {"ve": "Variant-EFFECTS", "swap": "SWAP-seq"}
MODEL_LABELS = {"ag": "AlphaGenome", "cerberus": "Cerberus", "borzoi": "Borzoi", "enformer": "Enformer"}
SERIES = ["ag_cage", "ag_rna", "cerberus_cage", "cerberus_rna", "borzoi_cage", "borzoi_rna", "enformer_cage"]
SCATTER_ALPHA, DENSITY_ALPHA, DENSITY_LW = 0.6, 0.5, 0.8
DENSITY_THICKNESS_MM, DENSITY_GAP_MM = 2.8, 0.5
BAR_LIMITS = (-0.2, 1.05)
# Panel width and axes rectangle (left, bottom, width, height) in mm.
# Placed side by side at x = 0, 46, 92, 136 mm the axes sit at 11, 57, 113
# and 157 mm, close to the published row (13, 57, 112, 157 mm).
LAYOUT = {
    "1e": (46.0, (11.0, 20.125, 28.0, 28.0)),
    "1f": (46.0, (11.0, 20.125, 28.0, 28.0)),
    "1g": (44.0, (21.0, 21.125, 22.0, 27.0)),
    "1h": (44.0, (21.0, 21.125, 22.0, 27.0)),
}


def stats_row(stats, study, group, series):
    row = stats[stats.study.eq(study) & stats.group.eq(group) & stats.series.eq(series)]
    if len(row) != 1:
        raise ValueError(f"Missing statistics for {study} {group} {series}")
    return row.iloc[0]


def new_panel(panel):
    width, (x, y, w, h) = LAYOUT[panel]
    fig = plt.figure(figsize=(width * MM, HEIGHT_MM * MM))
    ax = fig.add_axes([x / width, y / HEIGHT_MM, w / width, h / HEIGHT_MM])
    return fig, ax


def underline_title(ax):
    """Draw a rule under the axes title, as in the paper panels."""
    fig = ax.figure
    fig.canvas.draw()
    box = ax.title.get_window_extent(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
    fig.add_artist(Line2D([box.x0, box.x1], [box.y0 - 0.004, box.y0 - 0.004], transform=fig.transFigure,
                          color="black", linewidth=0.5))


def draw_marginals(ax, model, densities, settings):
    fig = ax.figure
    ax.apply_aspect()
    position = ax.get_position()
    width, height = fig.get_size_inches() / MM
    top = fig.add_axes([position.x0, position.y1 + DENSITY_GAP_MM / height,
                        position.width, DENSITY_THICKNESS_MM / height])
    right = fig.add_axes([position.x1 + DENSITY_GAP_MM / width, position.y0,
                          DENSITY_THICKNESS_MM / width, position.height])
    for group in GROUPS:
        color = DISTANCE_COLORS[group]
        base = settings["baseline_offsets"][group]
        obs = densities[densities.series.eq("observed_percent") & densities.distance_group.eq(group)]
        pred = densities[densities.series.eq(model + "_rna") & densities.distance_group.eq(group)]
        top.fill_between(obs.x, base, base + obs.density, color=color, alpha=DENSITY_ALPHA, linewidth=0)
        top.plot(obs.x, base + obs.density, color=color, linewidth=DENSITY_LW, clip_on=False)
        right.fill_betweenx(pred.x, base, base + pred.density, color=color, alpha=DENSITY_ALPHA, linewidth=0)
        right.plot(base + pred.density, pred.x, color=color, linewidth=DENSITY_LW, clip_on=False)
    limits = settings["axis_limits"]
    top.set(xlim=limits, ylim=(0, settings["density_axis_max"]))
    right.set(ylim=limits, xlim=(0, settings["density_axis_max"]))
    top.set_axis_off()
    right.set_axis_off()


def scatter_panel(panel, model, data, stats, densities, settings):
    fig, ax = new_panel(panel)
    limits = settings["axis_limits"]
    ax.set_xlim(limits)
    ax.set_ylim(limits)
    ax.set_aspect("equal", adjustable="box")
    ax.plot(limits, limits, color="#9A9A9A", linewidth=0.3, linestyle=(0, (3, 3)), zorder=0)
    ax.axhline(0, color="#CCCCCC", linewidth=0.3, zorder=0)
    ax.axvline(0, color="#CCCCCC", linewidth=0.3, zorder=0)
    ax.set_xlabel("Observed change (%)", labelpad=2)
    ax.set_ylabel("Predicted RNA-seq change (%)", labelpad=2)
    ax.set_xticks([-100, -50, 0, 50])
    ax.set_yticks([-100, -50, 0, 50])
    ax.tick_params(pad=1)
    for study in ["ve", "swap"]:
        for group in ["Distal", "Proximal"]:
            subset = data[data.study.eq(study) & data.distance_group.eq(group)]
            ax.scatter(subset.observed_percent, subset[model + "_rna"], s=9, marker=MARKERS[study],
                       facecolor=DISTANCE_COLORS[group], edgecolor="black", linewidths=0.3,
                       alpha=SCATTER_ALPHA, zorder=2 if study == "ve" else 3)
    pad = 5 + (DENSITY_THICKNESS_MM + DENSITY_GAP_MM) * 72 / 25.4
    ax.set_title(f"{MODEL_LABELS[model]} RNA-seq", pad=pad)
    draw_marginals(ax, model, densities, settings)
    ax.text(0.04, 0.96, f"n={len(data)}", transform=ax.transAxes, va="top", fontsize=style.KEY_PT)
    handles, labels = [], []
    for group in GROUPS:
        row = stats_row(stats, "pooled", group, model + "_rna")
        handles += [Line2D([], [], marker="o", linestyle="none", color="black",
                           markerfacecolor=DISTANCE_COLORS[group], markeredgewidth=0.3, markersize=3),
                    Line2D([], [], linestyle="none"), Line2D([], [], linestyle="none")]
        labels += [DISTANCE_LABELS[group], f"r={row.pearson_r:.2f}", f"CCC={row.ccc:.2f}"]
    position = ax.get_position()
    ax.legend(handles=handles, labels=labels, loc="upper center",
              bbox_to_anchor=((position.x0 + position.x1) / 2, position.y0 - 7 / HEIGHT_MM),
              bbox_transform=fig.transFigure, ncol=2, fontsize=style.KEY_PT, frameon=False,
              borderpad=0, borderaxespad=0, labelspacing=0.3, handlelength=1, handletextpad=0.4,
              columnspacing=0.8)
    width, (x, _, w, _) = LAYOUT[panel]
    keys = [Line2D([], [], marker=MARKERS[s], linestyle="none", color="black", markerfacecolor="white",
                   markeredgewidth=0.35, markersize=3, label=STUDY_LABELS[s]) for s in ["ve", "swap"]]
    fig.legend(handles=keys, loc="center", bbox_to_anchor=((x + w / 2) / width, 2.5 / HEIGHT_MM), ncol=2,
               fontsize=style.KEY_PT, columnspacing=0.8, handletextpad=0.3, handlelength=1, frameon=False)
    underline_title(ax)
    return fig


def bar_panel(panel, study, stats):
    fig, ax = new_panel(panel)
    y = list(range(len(SERIES)))
    for group, offset in [("Proximal", -0.22), ("Distal", 0.22)]:
        values = [stats_row(stats, study, group, s).ccc for s in SERIES]
        ax.barh([v + offset for v in y], values, height=0.36, color=DISTANCE_COLORS[group],
                edgecolor="black", linewidth=0.5)
    ax.axvline(0, color="black", linewidth=0.3)
    ax.set_xlim(*BAR_LIMITS)
    ax.spines["bottom"].set_bounds(BAR_LIMITS[0], 1)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xlabel("CCC", labelpad=2)
    ax.xaxis.set_label_coords(0.5, -0.18)
    labels = [MODEL_LABELS[s.split("_")[0]] + (" CAGE" if s.endswith("cage") else " RNA-seq") for s in SERIES]
    ax.set_yticks(y, labels, fontsize=style.KEY_PT)
    ax.set_ylim(len(SERIES) - 0.45, -0.65)
    ax.tick_params(pad=1)
    ax.set_title(STUDY_LABELS[study], pad=5)
    handles = [Patch(facecolor=DISTANCE_COLORS[g], edgecolor="black", linewidth=0.5, label=DISTANCE_LABELS[g])
               for g in GROUPS]
    width, (x, _, w, _) = LAYOUT[panel]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=((x + w / 2) / width, 10.9 / HEIGHT_MM), ncol=2,
               fontsize=style.KEY_PT, columnspacing=0.7, handletextpad=0.3, handlelength=1.3, frameon=False)
    underline_title(ax)
    return fig


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", required=True, help="results/sequence_edits")
    parser.add_argument("--out-dir", required=True, help="results/figures/figure_1")
    parser.add_argument("--panels", nargs="*", default=["1e", "1f", "1g", "1h"])
    args = parser.parse_args()
    results, out = Path(args.results), Path(args.out_dir)
    family = style.apply()
    plt.rcParams["svg.hashsalt"] = "sequence_edits"
    data = pd.read_csv(results / "edit_effects/pooled_edits.tsv", sep="\t", float_precision="round_trip")
    stats = pd.read_csv(results / "statistics/statistics.tsv", sep="\t", float_precision="round_trip")
    densities = pd.read_csv(results / "marginal_densities/density_curves.tsv", sep="\t",
                            float_precision="round_trip")
    settings = json.loads((results / "marginal_densities/density_settings.json").read_text())
    if settings["n_edits"] != len(data):
        raise ValueError("Density settings do not match the pooled edit table")
    makers = {
        "1e": lambda: scatter_panel("1e", "ag", data, stats, densities, settings),
        "1f": lambda: scatter_panel("1f", "cerberus", data, stats, densities, settings),
        "1g": lambda: bar_panel("1g", "ve", stats),
        "1h": lambda: bar_panel("1h", "swap", stats),
    }
    written = {}
    for panel in args.panels:
        fig = makers[panel]()
        written[panel] = {k: str(v) for k, v in style.save(fig, out / panel).items()}
        plt.close(fig)
    report = {"font_family": family, "panels": written,
              "panel_size_mm": {p: [LAYOUT[p][0], HEIGHT_MM] for p in args.panels},
              "distance_colors": DISTANCE_COLORS, "study_markers": MARKERS, "series_order": SERIES}
    (out / "sequence_edits_render.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["panels"]))


if __name__ == "__main__":
    main()
