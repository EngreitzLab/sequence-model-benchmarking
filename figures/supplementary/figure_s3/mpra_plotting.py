"""MPRA panel drawing shared by Figure 2e-i and Supplementary Figure S3.

Panels are drawn into millimetre boxes on a matplotlib figure. Drawing reads
analysis tables only; every statistic shown is read from an analysis output.
Encodings follow the current figure records (registry display encodings,
S3 display_config.json and Figure 2 panel configs).
"""

from __future__ import annotations

import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "figures" / "_shared"))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch, Polygon, Rectangle  # noqa: E402
from matplotlib.path import Path as DrawPath  # noqa: E402

GRAY, REF = "#BDBDBD", "#666666"
DASH = (0, (4, 4))
COLORS = dict(TATA="#E6A04B", ETS="#4C86B5", YY1="#4FA6A5", ag="#7570B3", ag_mpra="#C55A5A",
              ag_endogenous="#7570B3", mpra="#4FA6A5", MYC="#4C86B5", RPS9="#C77DA6", BAX="#C55A5A",
              HBG2="#4FA6A5", exon="#75A878")
FORMULA_COLORS = dict(BAX="#C55A5A", FTH1="#b9a642", GTSF1="#56b65f", HBG2="#4FA6A5", MYC="#4C86B5",
                      RPS9="#C77DA6")
SERIES = {  # registry display_encodings
    "mpra_background": ("Other sequences", "#BDBDBD"),
    "mpra_myc_enhancers": ("$\\it{MYC}$ e1-e7", "#4C86B5"),
    "mpra_globin_enhancers": ("Beta-globin LCR", "#4FA6A5"),
    "mpra_myc_negative": ("$\\it{MYC}$ negative control", "#C77DA6"),
    "mpra_negative_enhancers": ("Negative controls", "#817AA6"),
}
CLASS_COLORS = {"housekeeping": "#1b9e77", "non_housekeeping": "#d95f02"}
CLASS_LABELS = {"housekeeping": "Housekeeping", "non_housekeeping": "Non-housekeeping"}
FORMULA_LIMITS, FORMULA_TICKS = (-5.8, 4.4), [-4, -2, 0, 2, 4]
FORMULA_TITLES = {"equal_compatibility": "Equal compatibility", "responsiveness_model": "Responsiveness",
                  "inverse_basal": "Inverse basal"}
FORMULAS = {
    "equal_compatibility": r"$\mathrm{Expr}=P_{\mathrm{basal}}\times E_{\mathrm{act}}$",
    "responsiveness_model": r"$\mathrm{Expr}=P_{\mathrm{basal}}\times E_{\mathrm{act}}^{P_{\mathrm{resp}}}$",
    "inverse_basal": r"$\mathrm{Expr}=P_{\mathrm{basal}}\times E_{\mathrm{act}}^{-\log_2 P_{\mathrm{basal}}}$",
}
BASAL_RESPONSE_GUIDE = (-6 / 13, -2 / 13)  # visual guide through (-9, 4) and (4, -2)


def setup():
    family = style.apply()
    plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": family,
                         "mathtext.it": f"{family}:italic", "mathtext.bf": f"{family}:bold",
                         "mathtext.sf": family, "lines.scale_dashes": False, "svg.hashsalt": "smb_mpra"})
    return family


class Panel:
    """A millimetre box on a figure; y increases downward from the top."""

    def __init__(self, fig, box, letter=""):
        self.fig = fig
        self.x, self.y, self.w, self.h = box
        self.fw, self.fh = fig.get_size_inches() * 25.4
        if letter:
            self.text(1.3, 3, letter, size=style.PANEL_LETTER_PT, weight="bold", ha="left")

    def text(self, x, y, value, size=style.KEY_PT, ha="center", va="center", **kw):
        return self.fig.text((self.x + x) / self.fw, 1 - (self.y + y) / self.fh, value, fontsize=size,
                             ha=ha, va=va, color="black", **kw)

    def axes(self, x, y, w, h):
        return self.fig.add_axes([(self.x + x) / self.fw, 1 - (self.y + y + h) / self.fh, w / self.fw, h / self.fh])

    def key(self, entries, y, x=None, ncol=None, markersize=3):
        handles = [Line2D([], [], marker="o", ls="none", color=c, markersize=markersize, markeredgewidth=0, label=t)
                   for t, c in entries]
        self.fig.legend(handles=handles, loc="center", ncol=ncol or len(entries), frameon=False,
                        bbox_to_anchor=((self.x + (self.w / 2 if x is None else x)) / self.fw, 1 - (self.y + y) / self.fh),
                        fontsize=style.KEY_PT, handletextpad=0.3, columnspacing=0.9, borderpad=0, handlelength=0.8)


def identity(ax):
    lo = max(ax.get_xlim()[0], ax.get_ylim()[0])
    hi = min(ax.get_xlim()[1], ax.get_ylim()[1])
    ax.plot([lo, hi], [lo, hi], color=REF, lw=0.3, linestyle=DASH, zorder=0)


def stats_text(ax, row, show_n=True, digits=2, size=style.KEY_PT):
    label = f"$r$ = {row.pearson_r:.{digits}f}\n$\\rho$ = {row.spearman_rho:.{digits}f}"
    if show_n:
        label += f"\n$n$ = {int(row.n):,}"
    ax.text(0.035, 0.975, label, fontsize=size, transform=ax.transAxes, va="top", ha="left", linespacing=1.05,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.4), zorder=10)


def check_limits(ax, x, y, name):
    if not (pd.Series(x).between(*ax.get_xlim()).all() and pd.Series(y).between(*ax.get_ylim()).all()):
        raise ValueError(f"{name}: axis limits omit observations")


# ---------------------------------------------------------------- cartoons
def s3_cartoon(p):
    """S3a: reporter and in-genome sequence contexts with illustrative profiles."""
    p.text(p.w * 56 / 110, 4, "AlphaGenome predictions in two sequence contexts", size=style.AXIS_PT)
    ax = p.axes(0, 8, p.w, 41)
    ax.set(xlim=(0, 110), ylim=(66, 8))
    ax.axis("off")

    def text(x, y, value, size=style.KEY_PT, **kw):
        ax.text(x, y, value, ha="center", va="center", color="black", fontsize=size, **kw)

    def arrow(x1, y1, x2, y2):
        ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="-|>", color="black", lw=0.5,
                                                            mutation_scale=4, shrinkA=0, shrinkB=0))

    def block(x, y, w, color, open_block=False):
        ax.add_patch(Rectangle((x, y - 0.7), w, 1.4, facecolor="white" if open_block else color,
                               edgecolor=color if open_block else "none", linewidth=0.5, zorder=4))

    def dna(left, right, y):
        ax.plot([left, right], [y, y], color="black", lw=0.5, zorder=2)

    def cross(x, y):
        for d in [-1, 1]:
            ax.plot([x - 1.3, x + 1.3], [y - d * 1.3, y + d * 1.3], color="#9A9A9A", lw=0.35, solid_capstyle="butt")

    text(9, 14.5, "Enhancers")
    text(23, 14.5, "Promoters")
    for i, y in enumerate([19, 22, 25]):
        dna(5, 13, y)
        block(7, y, 4, ["#F1CCA0", "#EAB571", COLORS["TATA"]][i])
        dna(19, 27, y)
        block(21, y, 4, ["#B8D0E4", "#7FAACE", COLORS["ETS"]][i])
    cross(16, 22)
    arrow(29, 22, 33, 22)
    text(46, 14.5, "Fixed MPRA\narchitecture")
    backbone = DrawPath([(35, 22), (57, 22), (61, 22), (60, 34), (47, 34), (33, 34), (32, 22), (35, 22)],
                        [DrawPath.MOVETO, DrawPath.LINETO] + [DrawPath.CURVE4] * 6)
    ax.add_patch(PathPatch(backbone, facecolor="#F7F4F2", edgecolor="black", lw=0.5, zorder=1))
    for x, w, c in [(36, 4, COLORS["TATA"]), (43, 3.5, COLORS["ETS"]), (48, 5.5, COLORS["exon"]), (55, 1.5, "#888888")]:
        block(x, 22, w, c)
    ax.plot([45, 45, 48], [21, 19.5, 19.5], color="black", lw=0.5)
    arrow(47.5, 19.5, 49, 19.5)
    text(47, 30, "Reporter")
    text(9, 38, "Donor\npromoters")
    text(40, 38, "In-genome loci")
    cross(19, 50)
    loci_bg = ["#E0EAF1", "#DFEADD", "#EFE3D3"]
    loci_enh = [[[26, 4, "#E6A04B"]], [[25, 4, "#F1CCA0"], [31, 3, "#EAB571"]], [[26, 3, "#EAB571"], [31, 3, "#E6A04B"]]]
    loci_exons = [[[43, 2], [48, 3], [53, 2]], [[44, 3], [52, 2]], [[43, 11]]]
    for host, y in enumerate([44, 50, 56]):
        dna(5, 13, y)
        block(7, y, 4, ["#B8D0E4", "#7FAACE", COLORS["ETS"]][host])
        ax.add_patch(FancyBboxPatch((23, y - 2.2), 34.5, 4.4, boxstyle="round,pad=0,rounding_size=.8",
                                    facecolor=loci_bg[host], edgecolor="none", zorder=0))
        dna(24, 56, y)
        for pos, w, shade in loci_enh[host]:
            block(pos, y, w, shade)
        block(36, y, 3.5, COLORS["ETS"], open_block=True)
        ax.plot([37.5, 37.5, 39.5], [y - 1, y - 1.6, y - 1.6], color="black", lw=0.5)
        arrow(39, y - 1.6, 40.5, y - 1.6)
        for ex, w in loci_exons[host]:
            block(ex, y, w, COLORS["exon"])
    text(37.75, 62, "Promoter replacement")
    arrow(37.75, 60, 37.75, 57)
    ax.add_patch(Polygon([[59, 22], [63.5, 34], [63.5, 42], [59, 56.5]], closed=True, facecolor="#E8E8E6",
                         edgecolor="none", zorder=0))
    arrow(61, 38, 64, 38)
    ax.add_patch(FancyBboxPatch((64, 34), 21, 8, boxstyle="round,pad=0,rounding_size=.8", facecolor="white",
                                edgecolor="black", lw=0.5))
    text(74.5, 38, "AlphaGenome", size=style.AXIS_PT, weight="bold")
    ax.add_patch(Polygon([[85.5, 34], [89.5, 26], [89.5, 55], [85.5, 42]], closed=True, facecolor="#E8E8E6",
                         edgecolor="none", zorder=0))
    arrow(85.3, 38, 90.3, 38)
    text(99, 22, "AlphaGenome\n(MPRA)")
    text(99, 41, "AlphaGenome\n(in-genome context)")
    x = np.linspace(91, 107, 120)
    for context, base in [("ag_mpra", 28), ("ag_endogenous", 47)]:
        for j in range(3):  # illustrative profiles, not predictions
            peaks = sum(h * np.exp(-0.5 * ((x - c) / w) ** 2)
                        for h, c, w in [(1.7, 94 + j * 0.4, 0.35), (1.1, 98 - j * 0.3, 0.8), (1.5, 102 + j * 0.2, 0.4)])
            if context == "ag_endogenous":
                peaks = peaks * (0.7 + 0.25 * np.sin(x + j) ** 2)
            y = base + 4 * j
            ax.fill_between(x, y, y - peaks, color=COLORS[context], alpha=0.7, lw=0)
            ax.plot([91, 107], [y, y], color=COLORS[context], lw=0.3)
    text(75, 47, "In silico")


def reporter_cartoon(ax, artwork: Path):
    """Figure 2e reporter schematic; the cell and profile shapes come from the retained artwork."""
    ax.set(xlim=(0, 38), ylim=(20, 0))
    ax.axis("off")
    ax.text(11, 1.4, "Reporter assay", fontsize=5.5, ha="center", va="center")
    for x, label, shades in [(5.2, "Enhancers", ["#F1CCA0", "#EAB571", "#E6A04B"]),
                             (17.3, "Promoters", ["#B8D0E4", "#7FAACE", "#4C86B5"])]:
        ax.text(x, 4.4, label, fontsize=4.5, ha="center", va="center")
        for y, color in zip([6.1, 7.6, 9.1], shades):
            ax.plot([x - 3.1, x + 3.1], [y, y], color="black", lw=0.4)
            ax.add_patch(Rectangle((x - 1.5, y - 0.35), 3, 0.7, facecolor=color, edgecolor="none", zorder=3))
    for d in [-1, 1]:
        ax.plot([10.5, 12.1], [7.6 - d * 0.8, 7.6 + d * 0.8], color="#9A9A9A", lw=0.35)
    path = DrawPath([(3, 12), (19.5, 12), (22, 12), (21, 18.4), (11, 18.4), (1, 18.4), (0.5, 12), (3, 12)],
                    [DrawPath.MOVETO, DrawPath.LINETO] + [DrawPath.CURVE4] * 6)
    ax.add_patch(PathPatch(path, facecolor="#F7F4F2", edgecolor="black", lw=0.4))
    for x, w, c in [(4, 2.6, "#E6A04B"), (9.4, 2.4, "#4C86B5"), (13.5, 4, "#75A878"), (18.5, 1, "#888888")]:
        ax.add_patch(Rectangle((x, 11.6), w, 0.8, facecolor=c, edgecolor="none", zorder=3))
    ax.plot([10.5, 10.5, 12.3], [11.3, 10.4, 10.4], color="black", lw=0.4)
    ax.annotate("", (13, 10.4), (12.0, 10.4), arrowprops=dict(arrowstyle="-|>", color="black", lw=0.4, mutation_scale=3))
    ax.text(11, 16.1, "Reporter", fontsize=4.5, ha="center", va="center")
    for end in [(25.5, 7.8), (25.5, 17)]:
        ax.annotate("", end, (21.4, 12.4), arrowprops=dict(arrowstyle="-|>", color="black", lw=0.45, mutation_scale=4))
    for y, value, size in [(2.2, "MPRA", 5), (4.1, "(wet lab)", 4), (11.6, "AlphaGenome", 4.5), (13.6, "(in silico)", 4)]:
        ax.text(31.4, y, value, fontsize=size, ha="center", va="center")
    root = ET.parse(artwork).getroot()
    q = lambda tag: "{http://www.w3.org/2000/svg}" + tag  # noqa: E731
    for c in root.iter(q("circle")):
        x, y = float(c.get("cx")), float(c.get("cy"))
        if x > 220 and 70 <= y <= 120:
            ax.add_patch(Circle((26 + (x - 225) * 11 / 140, 5.2 + (y - 70) * 4 / 50), 0.44, color=c.get("fill"), lw=0))
    for src in root.iter(q("path")):
        if src.get("fill") in [None, "none"]:
            continue
        pts = np.array([float(n) for n in re.findall(r"[-+]?\d*\.?\d+", src.get("d"))]).reshape(-1, 2)
        if pts[:, 0].min() < 220 or pts[:, 1].min() < 190 or pts[:, 1].max() > 270:
            continue
        pts[:, 0] = 26 + (pts[:, 0] - 225) * 11 / 140
        pts[:, 1] = 15.1 + (pts[:, 1] - 200) * 4.4 / 60
        pts = np.vstack([pts, pts[0]])
        codes = [DrawPath.MOVETO] + [DrawPath.LINETO] * (len(pts) - 2) + [DrawPath.CLOSEPOLY]
        ax.add_patch(PathPatch(DrawPath(pts, codes), facecolor=src.get("fill"), lw=0))
    for line in root.iter(q("line")):
        x1, y1, x2, y2 = (float(line.get(k)) for k in ["x1", "y1", "x2", "y2"])
        if x1 > 220 and 190 <= y1 <= 270 and y1 == y2:
            ax.plot([26 + (x1 - 225) * 11 / 140, 26 + (x2 - 225) * 11 / 140], [15.1 + (y1 - 200) * 4.4 / 60] * 2,
                    color=line.get("stroke"), lw=0.25)


# ---------------------------------------------------------------- reconstructions
def expression_scatter(ax, data, scale=1.0):
    ax.scatter(data.x, data.y, s=2 * scale, color=GRAY, alpha=0.62, linewidth=0, zorder=2, rasterized=True)
    for gene, color in FORMULA_COLORS.items():
        g = data.loc[data.highlight.eq(gene)]
        ax.scatter(g.x, g.y, s=5 * scale, color=color, alpha=0.94, linewidth=0, zorder=4)
    ax.set(xlim=FORMULA_LIMITS, ylim=FORMULA_LIMITS, xticks=FORMULA_TICKS, yticks=FORMULA_TICKS)
    identity(ax)


def formula_key(fig, x, y, ncol=6, size=style.KEY_PT, markersize=3):
    handles = [Line2D([], [], marker="o", ls="none", markersize=markersize, markeredgewidth=0, color=c,
                      label=f"$\\it{{{g}}}$") for g, c in FORMULA_COLORS.items()]
    return fig.legend(handles=handles, loc="center", ncol=ncol, bbox_to_anchor=(x, y), fontsize=size, handlelength=0.7,
                      handletextpad=0.3, columnspacing=0.8, borderpad=0, frameon=False)


def formula_panel(p, assay, model, table, stats, ylabel=True, group_title=True):
    left, top, width, height = 7.1, 14.5, 22, 22
    centre = left + width / 2
    if group_title:
        p.text(centre, 2.8, "MPRA" if assay == "mpra" else "AlphaGenome (MPRA)")
    p.text(centre, 7.4, FORMULA_TITLES[model], size=style.AXIS_PT)
    p.text(centre, 11.2, FORMULAS[model])
    ax = p.axes(left, top, width, height)
    expression_scatter(ax, table.loc[table.model.eq(model)])
    ax.set_xlabel("MPRA expression\n(log$_2$)" if assay == "mpra" else "AG MPRA expression\n(log$_2$)",
                  labelpad=2, linespacing=1.1)
    ax.tick_params(pad=1, length=2)
    ax.set_ylabel("Model expression (log$_2$)" if ylabel else "", labelpad=1)
    stats_text(ax, stats.loc[stats.assay.eq(assay) & stats.model.eq(model)].iloc[0], show_n=False)


# ---------------------------------------------------------------- parameter scatters
def annotate(ax, data, annotations, xcol="mpra_value", ycol="ag_value"):
    for a in annotations:
        row = data.loc[data.sequence_id.eq(a["sequence_id"]) & data.library.eq(a.get("library", "203Ex78P"))]
        assert len(row) == 1, a
        label = a["label"]
        if a.get("gene_symbol"):
            label = label.replace(a["gene_symbol"], f"$\\it{{{a['gene_symbol']}}}$")
        ax.annotate(label, xy=row[[xcol, ycol]].to_numpy(float)[0], xytext=a["position_axes"], textcoords="axes fraction",
                    ha=a.get("ha", "left"), va="center", fontsize=style.KEY_PT, color="black",
                    arrowprops=dict(arrowstyle="-", color="black", lw=0.35, shrinkA=1.5, shrinkB=2), zorder=10)


def series_scatter(ax, data, series_order, highlight_area=18):
    for s in ["mpra_background"] + series_order:
        g = data.loc[data.series_id.eq(s)]
        bg = s == "mpra_background"
        ax.scatter(g.mpra_value, g.ag_value, s=7 if bg else highlight_area, color=SERIES[s][1],
                   alpha=0.62 if bg else 0.94, edgecolors="none", zorder=2 if bg else 4)


def host_colors(hosts: pd.DataFrame) -> pd.DataFrame:
    """Deterministic locus colors: hosts ordered by gene then ID, tab20/tab20b/tab20c."""
    from matplotlib.colors import to_hex

    h = hosts[["host_id", "host_gene"]].drop_duplicates().sort_values(["host_gene", "host_id"]).reset_index(drop=True)
    palette = [to_hex(c) for name in ["tab20", "tab20b", "tab20c"] for c in plt.get_cmap(name).colors]
    h["color"] = palette[: len(h)]
    return h


def box_group(ax, values_x, values_y, row, position, color, width):
    ax.scatter(values_x, values_y, s=3, color=color, alpha=0.45, edgecolors="none", zorder=2)
    ax.bxp([dict(q1=row.q1, med=row["median"], q3=row.q3, whislo=row.whislo, whishi=row.whishi, fliers=[])],
           positions=[position], widths=width, showfliers=False, manage_ticks=False, patch_artist=True,
           boxprops=dict(facecolor="none", edgecolor="black", lw=0.5), medianprops=dict(color="black", lw=0.7),
           whiskerprops=dict(color="black", lw=0.5), capprops=dict(color="black", lw=0.5), zorder=3)


def save(fig, stem):
    paths = style.save(fig, stem)
    plt.close(fig)
    return paths
