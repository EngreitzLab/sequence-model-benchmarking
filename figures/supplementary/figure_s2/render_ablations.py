"""Render Supplementary Figure S2b-g (sequence ablations).

Reads outputs of ``workflow/scripts/ablations/{regional,feature,composition}.py``
and performs no numerical analysis beyond selecting rows to plot. Panel S2d
and S2f schematics come from ``assets/`` and are placed beside the plots in
the SVG export; the PNG export contains the plot only (no SVG rasterizer is
assumed).

    python figures/supplementary/figure_s2/render_ablations.py \
        --regional results/ablations/regional --feature results/ablations/feature \
        --composition results/ablations/composition --out results/figures/figure_s2
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "_shared"))
import style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colorbar import ColorbarBase  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_hex  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

REGIONS = ["enhancer", "enhancer_flanks", "promoter", "promoter_flanks", "internal"]
REGION_LABELS = ["Enhancer", "Enhancer\nflanks", "Promoter", "Promoter\nflanks", "Internal"]
RED = "#C55A5A"
RHO = LinearSegmentedColormap.from_list("s2_rho", ["#FFF5F0", "#DE776E", "#8E2C36"], N=1024)
RHO_NORM = Normalize(0.5, 1.0, clip=True)
CELL, RIM, STEP = 11.3, 0.5, 12.0
RANGES = ["Eprox20k_each_side", "internal", "Gprox20k_each_side"]
RANGE_LABELS = ["Enhancer-\nproximal", "Full internal\nspan", "Gene-\nproximal"]
RANGE_SHORT = ["E-prox.", "Internal", "G-prox."]
FEATURES = ["cand", "prom", "exon", "ctcf"]
FEATURE_LABELS = ["Enhancers", "Promoters", "Gene exons", "CTCF"]
FEATURE_COLORS = ["#E6A04B", "#4C86B5", "#75A878", "#817AA6"]
STYLES = ["dinucleotide", "permutation", "uniform"]
STYLE_LABELS = ["Dinucleotide", "Shuffle", "Uniform random"]
STYLE_COLORS = ["#8E2C36", "#4FA6A5", "#817AA6"]
LAYOUTS = ["centered", "distributed", "singlebase"]
LAYOUT_LABELS = ["Centered", "Distributed", "Single bp"]
# Direct-label positions (data coordinates) from the S2b record.
LABEL_POSITIONS = {"enhancer": ((23, 7), "left"), "enhancer_flanks": ((1, 8), "left"),
                   "promoter": ((33, 31), "left"), "promoter_flanks": ((0, 29), "left"),
                   "internal": ((26, 39), "center")}
MARKERS = {"centered": "o", "distributed": "s", "singlebase": "^"}


def figure(width, height):
    style.apply()
    return plt.figure(figsize=(width * style.MM, height * style.MM))


def text(fig, x, y, value, **kwargs):
    width, height = fig.get_size_inches() / style.MM
    return fig.text(x / width, 1 - y / height, value, **kwargs)


def letter(fig, value):
    text(fig, 0.8, 0.8, value, fontsize=style.PANEL_LETTER_PT, fontweight="bold", va="top")


def limits(*arrays):
    values = np.concatenate([np.asarray(a, float).ravel() for a in arrays])
    low, high = float(values.min()), float(values.max())
    pad = 0.04 * (high - low)
    return [low - pad, high + pad]


def cell(fig, left, top, x, y, rho, n, lim):
    """One agreement square: rho-colored rim, positives, equality line."""
    width, height = fig.get_size_inches() / style.MM
    fig.add_artist(Rectangle((left / width, 1 - (top + CELL) / height), CELL / width, CELL / height,
                             facecolor=to_hex(RHO(RHO_NORM(rho))), edgecolor="none", transform=fig.transFigure,
                             zorder=0.5))
    inner = CELL - 2 * RIM
    ax = fig.add_axes([(left + RIM) / width, 1 - (top + CELL - RIM) / height, inner / width, inner / height],
                      zorder=1)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ticks = [v for v in MaxNLocator(nbins=3).tick_values(*lim) if lim[0] <= v <= lim[1]]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.tick_params(direction="in", length=2, width=0.5, labelbottom=False, labelleft=False)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.6)
    ax.plot(lim, lim, color=RED, linewidth=0.4, linestyle=(0, (2, 2)), zorder=1)
    ax.scatter(x, y, s=0.75, c="black", alpha=0.55, edgecolors="none", rasterized=True, zorder=2)
    ax.text(0.045, 0.955, rf"$\rho$ = {rho:.2f}" + "\n" + rf"$n$ = {n}", transform=ax.transAxes,
            fontsize=style.KEY_PT, linespacing=1.05, ha="left", va="top", zorder=4,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=0.15))
    return ax


def rho_key(fig, left, top, width=26):
    w, h = fig.get_size_inches() / style.MM
    text(fig, left - 2, top + 0.8, r"Spearman $\rho$ (all pairs)", fontsize=style.KEY_PT, ha="right", va="center")
    ax = fig.add_axes([left / w, 1 - (top + 1.6) / h, width / w, 1.6 / h])
    bar = ColorbarBase(ax, cmap=RHO, norm=RHO_NORM, orientation="horizontal", ticks=[0.5, 0.75, 1.0])
    bar.outline.set_linewidth(0.5)
    ax.tick_params(labelsize=style.KEY_PT, width=0.5, length=1.5, pad=1)
    ax.set_xticklabels(["0.50", "0.75", "1.00"])


def s2b(regional, out):
    data = pd.read_csv(regional / "s2b_plotted.tsv", sep="\t").set_index("region").loc[REGIONS]
    fig = figure(38, 56)
    letter(fig, "b")
    ax = fig.add_axes([10 / 38, 1 - 37 / 56, 26 / 38, 26 / 56])
    lim = [-5, 50]
    ax.plot(lim, lim, color="gray", linewidth=0.5, linestyle=(0, (3, 2)), zorder=1)
    ax.errorbar(data.positive_percent, data.negative_percent,
                xerr=[data.positive_percent - data.positive_ci_lower, data.positive_ci_upper - data.positive_percent],
                yerr=[data.negative_percent - data.negative_ci_lower, data.negative_ci_upper - data.negative_percent],
                fmt="none", ecolor="black", elinewidth=0.5, capsize=1.2, capthick=0.5, zorder=2)
    ax.scatter(data.positive_percent, data.negative_percent, s=11, color=RED, edgecolors="black", linewidths=0.4,
               zorder=3)
    for region, label in zip(REGIONS, REGION_LABELS):
        (x, y), ha = LABEL_POSITIONS[region]
        ax.text(x, y, label, ha=ha, va="center", fontsize=style.KEY_PT, linespacing=1.0)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xticks([0, 25, 50])
    ax.set_yticks([0, 25, 50])
    ax.set_xlabel("Positive links:\nRNA decrease (%)")
    ax.set_ylabel("Negative links:\nRNA decrease (%)")
    text(fig, 23, 1.0, "Regional RNA response", ha="center", va="top")
    return save(fig, out / "s2b")


def s2c(regional, out):
    pairs = pd.read_csv(regional / "cohort/pair_table.tsv.gz", sep="\t")
    stats = pd.read_csv(regional / "s2c_spearman.tsv", sep="\t")
    fig = figure(90, 49)
    letter(fig, "c")
    lefts = [25 + STEP * i for i in range(5)]
    center = (lefts[0] + lefts[-1] + CELL) / 2
    text(fig, center, 1.0, "Regional sequence ablations", ha="center", va="top")
    for left, label in zip(lefts, REGION_LABELS):
        text(fig, left + CELL / 2, 8.0, label, ha="center", va="center", linespacing=1.0)
    positives = pairs.loc[pairs.Regulated]
    for row, (readout, suffix, label) in enumerate([("score", "score", "E-G score"),
                                                    ("rna", "rna_log2_sum", "RNA-seq sum\n(log$_2$)")]):
        lim = limits(positives[f"native_{suffix}"], positives[f"ablated_{suffix}"])
        top = 11 + STEP * row
        text(fig, 22.0, top + CELL / 2, label, ha="right", va="center")
        for col, region in enumerate(REGIONS):
            block = positives.loc[positives.region.eq(region)]
            rho = float(stats.loc[stats.region.eq(region) & stats.readout.eq(readout), "spearman_all"].iloc[0])
            cell(fig, lefts[col], top, block[f"native_{suffix}"], block[f"ablated_{suffix}"], rho, len(block), lim)
    text(fig, 4, 22.65, "Ablated prediction", rotation=90, ha="center", va="center")
    text(fig, center, 37.0, "Native prediction", ha="center", va="center")
    rho_key(fig, 46, 43.0)
    return save(fig, out / "s2c")


def s2d(feature, out):
    contributors = pd.read_csv(feature / "s2d_contributors.tsv", sep="\t")
    means = pd.read_csv(feature / "s2d_means.tsv", sep="\t").set_index("combo")
    fig = figure(58, 47)
    ax = fig.add_axes([15 / 58, 1 - 30 / 47, 41 / 58, 22 / 47])
    ax.axhline(0, color="gray", linewidth=0.5, linestyle=(0, (3, 2)), zorder=1)
    offsets = np.linspace(-0.3, 0.3, len(FEATURES))
    jitter = np.array([-0.06, -0.02, 0.02, 0.06])
    for r, region in enumerate(RANGES):
        for f, (feat, color) in enumerate(zip(FEATURES, FEATURE_COLORS)):
            combo = f"t9_{region}_{feat}"
            values = contributors.loc[contributors.combo.eq(combo)].sort_values("replicate").actual_minus_translated
            x = r + offsets[f]
            ax.scatter(x + jitter, values, s=9, color=color, edgecolors="black", linewidths=0.4, zorder=3)
            ax.plot([x - 0.08, x + 0.08], [means.loc[combo, "mean_adjusted_auprc_change"]] * 2, color="black",
                    linewidth=1.0, zorder=4)
    ax.set_xlim(-0.5, len(RANGES) - 0.5)
    ax.set_ylim(-0.04, 0.03)
    ax.set_yticks([-0.04, 0, 0.03])
    ax.set_yticklabels(["-0.04", "0", "0.03"])
    ax.set_xticks(range(len(RANGES)), RANGE_LABELS)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("AUPRC difference\nfrom translated control")
    text(fig, 34, 1.0, "Feature-specific\nsequence ablations", ha="center", va="top")
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=3.5, markerfacecolor=c, markeredgecolor="black",
                      markeredgewidth=0.4, label=l) for c, l in zip(FEATURE_COLORS, FEATURE_LABELS)]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(34 / 58, 1 - 39 / 47), ncol=2, frameon=False,
               handletextpad=0.2, columnspacing=0.8, borderaxespad=0)
    paths = save(fig, out / "s2d_plot")
    compose(out / "s2d.svg", 90, 47, [(HERE / "assets/s2d_schematic.svg", 2, 5), (paths["svg"], 32, 0)], "d")
    return paths


def agreement_grids(fig, blocks, row_labels, col_labels, x_cols, y_cols, top0, headers):
    """Two side-by-side grids (score, RNA) of agreement squares."""
    for g, (x_col, y_col, header) in enumerate(zip(x_cols, y_cols, headers)):
        values = pd.concat([b["positives"] for b in blocks])
        lim = limits(values[x_col], values[y_col])
        lefts = [11 + 42 * g + STEP * c for c in range(len(col_labels))]
        text(fig, lefts[1] + CELL / 2, top0 - 7.5, header, ha="center", va="center")
        for c, label in enumerate(col_labels):
            text(fig, lefts[c] + CELL / 2, top0 - 3.6, label, ha="center", va="center")
        for b in blocks:
            stat = b["rho"][("score", "rna")[g]]
            cell(fig, lefts[b["col"]], top0 + STEP * b["row"], b["positives"][x_col], b["positives"][y_col],
                 stat, len(b["positives"]), lim)
    for r, label in enumerate(row_labels):
        text(fig, 8.5, top0 + STEP * r + CELL / 2, label, rotation=90, ha="center", va="center")


def s2e(feature, out):
    source = pd.read_csv(feature / "cohort/source_table.tsv.gz", sep="\t")
    stats = pd.read_csv(feature / "s2e_spearman.tsv", sep="\t")
    blocks = []
    for r, feat in enumerate(FEATURES):
        for c, region in enumerate(RANGES):
            combo = f"t9_{region}_{feat}"
            block = source.loc[source.combo.eq(combo) & source.Regulated]
            rho = {k: float(stats.loc[stats.condition.eq(combo) & stats.readout.eq(k), "spearman_all"].iloc[0])
                   for k in ["score", "rna"]}
            blocks.append(dict(row=r, col=c, positives=block, rho=rho))
    fig = figure(90, 77)
    letter(fig, "e")
    text(fig, 45, 1.0, "Feature-specific sequence ablations", ha="center", va="top")
    agreement_grids(fig, blocks, FEATURE_LABELS, RANGE_SHORT, ["native", "native_rna_log2_sum"],
                    ["actual", "actual_rna_log2_sum"], 14, ["E-G score", "RNA-seq sum (log$_2$)"])
    text(fig, 2.5, 38, "Ablated prediction", rotation=90, ha="center", va="center")
    text(fig, 29, 64.5, "Native score", ha="center", va="center")
    text(fig, 71, 64.5, "Native RNA (log$_2$)", ha="center", va="center")
    rho_key(fig, 40, 71.0)
    return save(fig, out / "s2e")


def s2f(composition, out):
    stats = pd.read_csv(composition / "s2f_statistics.tsv", sep="\t")
    fig = figure(62, 47)
    width, height = 62, 47
    axes = {}
    for r, metric in enumerate(["delta_auprc", "rna_log2_fc"]):
        for c, layout in enumerate(LAYOUTS):
            ax = fig.add_axes([(12 + 16.5 * c) / width, 1 - (14 + 12.5 * r + 10) / height, 14 / width, 10 / height],
                              sharey=axes.get((r, 0)))
            axes[(r, c)] = ax
            ax.axhline(0, color="gray", linewidth=0.5, linestyle=(0, (3, 2)), zorder=1)
            for s, color in zip(STYLES, STYLE_COLORS):
                block = stats.loc[stats.layout.eq(layout) & stats["style"].eq(s) & stats.metric.eq(metric)]
                if block.empty:
                    continue
                block = block.sort_values("fraction")
                ax.fill_between(block.fraction, block.ci_lower, block.ci_upper, color=color, alpha=0.18,
                                linewidth=0, zorder=2)
                ax.plot(block.fraction, block.estimate, color=color, linewidth=0.8, marker=MARKERS[layout],
                        markersize=2.1, markeredgecolor="black", markeredgewidth=0.3, zorder=3)
            ax.set_xticks([0, 50, 100])
            ax.set_xlim(-5, 105)
            if c:
                ax.tick_params(labelleft=False)
            if r == 0:
                ax.set_title(LAYOUT_LABELS[c], pad=2)
                ax.tick_params(labelbottom=False)
    axes[(0, 0)].set_ylabel(r"$\Delta$ AUPRC")
    axes[(1, 0)].set_ylabel("Predicted $\\Delta$RNA\n(log$_2$ FC)")
    text(fig, 37, 42, "Internal sequence shuffled (%)", ha="center", va="center")
    handles = [Line2D([], [], color=c, linewidth=1.0, label=l) for c, l in zip(STYLE_COLORS, STYLE_LABELS)]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(37 / width, 1 - 44 / height), ncol=3,
               frameon=False, handlelength=1.2, columnspacing=0.8, borderaxespad=0)
    paths = save(fig, out / "s2f_plot")
    compose(out / "s2f.svg", 90, 47, [(HERE / "assets/s2f_schematic.svg", 0, 5), (paths["svg"], 28, 0)], "f")
    return paths


def s2g(composition, out):
    source = pd.read_csv(composition / "cohort/source_table.tsv.gz", sep="\t")
    stats = pd.read_csv(composition / "s2g_spearman.tsv", sep="\t")
    positives = source.loc[source.Regulated].copy()
    blocks = []
    for r, fraction in enumerate([25, 50, 75, 100]):
        for c, s in enumerate(STYLES):
            condition = f"distributed_{s}_{fraction}"
            block = pd.DataFrame({"native": positives.score__native, "ablated": positives[f"score__{condition}"],
                                  "native_rna": positives.native_log2_rna,
                                  "ablated_rna": positives.native_log2_rna + positives[f"rna__{condition}"]})
            rho = {k: float(stats.loc[stats.condition.eq(condition) & stats.readout.eq(k), "spearman_all"].iloc[0])
                   for k in ["score", "rna"]}
            blocks.append(dict(row=r, col=c, positives=block, rho=rho))
    fig = figure(90, 77)
    letter(fig, "g")
    text(fig, 45, 1.0, "Distributed internal shuffling", ha="center", va="top")
    agreement_grids(fig, blocks, ["25%", "50%", "75%", "100%"], ["Dinucleotide", "Shuffle", "Uniform"],
                    ["native", "native_rna"], ["ablated", "ablated_rna"], 14,
                    ["E-G score", "RNA-seq sum (log$_2$)"])
    text(fig, 2.5, 38, "Ablated prediction", rotation=90, ha="center", va="center")
    text(fig, 29, 64.5, "Native score", ha="center", va="center")
    text(fig, 71, 64.5, "Native RNA (log$_2$)", ha="center", va="center")
    rho_key(fig, 40, 71.0)
    return save(fig, out / "s2g")


def save(fig, stem):
    paths = style.save(fig, stem)
    plt.close(fig)
    return paths


def compose(target: Path, width_mm, height_mm, parts, panel_letter):
    """Nest SVG components (path, x_mm, y_mm) into one editable SVG."""
    body = []
    for path, x, y in parts:
        svg = Path(path).read_text()
        svg = re.sub(r"<\?xml[^>]*\?>", "", svg)
        svg = re.sub(r"<!DOCTYPE[^>]*>", "", svg)
        width = re.search(r'<svg[^>]*\swidth="([0-9.]+)(pt|mm)?"', svg)
        height = re.search(r'<svg[^>]*\sheight="([0-9.]+)(pt|mm)?"', svg)
        scale = {"pt": 25.4 / 72, "mm": 1.0, None: 25.4 / 96}
        w = float(width.group(1)) * scale[width.group(2)]
        h = float(height.group(1)) * scale[height.group(2)]
        svg = re.sub(r"<svg\b", f'<svg x="{x}" y="{y}" width="{w:.3f}" height="{h:.3f}"', svg, count=1)
        svg = re.sub(r'(<svg x="[^"]*" y="[^"]*" width="[^"]*" height="[^"]*")([^>]*?)\swidth="[^"]*"', r"\1\2", svg, count=1)
        svg = re.sub(r'(<svg x="[^"]*" y="[^"]*" width="[^"]*" height="[^"]*")([^>]*?)\sheight="[^"]*"', r"\1\2", svg, count=1)
        body.append(svg)
    target.write_text(
        f'<?xml version="1.0" encoding="utf-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" '
        f'xmlns:xlink="http://www.w3.org/1999/xlink" width="{width_mm}mm" height="{height_mm}mm" '
        f'viewBox="0 0 {width_mm} {height_mm}">\n<rect width="100%" height="100%" fill="white"/>\n'
        f'<text x="0.8" y="3.6" font-family="Arial, Liberation Sans" font-size="3.175" font-weight="bold">'
        f"{panel_letter}</text>\n" + "\n".join(body) + "\n</svg>\n")


PANELS = {"s2b": ("regional", s2b), "s2c": ("regional", s2c), "s2d": ("feature", s2d), "s2e": ("feature", s2e),
          "s2f": ("composition", s2f), "s2g": ("composition", s2g)}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--regional", type=Path)
    parser.add_argument("--feature", type=Path)
    parser.add_argument("--composition", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--panels", nargs="*", default=list(PANELS))
    args = parser.parse_args()
    for panel in args.panels:
        source, function = PANELS[panel]
        print(panel, function(getattr(args, source), args.out))


if __name__ == "__main__":
    main()
