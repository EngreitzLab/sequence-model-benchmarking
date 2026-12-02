"""Render Figure 2j-n (CTCF insertion architectures) from analysis outputs.

Reads ``results/ctcf/{car2,human,simulation}`` (written by
``workflow/scripts/ctcf/``) and the cartoon asset; performs no analysis.

    python figures/figure_2/render_ctcf.py --ctcf results/ctcf \
        --config config/benchmarks/ctcf.yaml --out results/figures/figure_2

Outputs 2j-2n plus ``2kl_legend`` (the AlphaGenome / Observed / Simulation
key shared by k and l) as SVG and 450 dpi PNG, and ``<panel>_plotted.tsv``
with the values drawn.
"""

from __future__ import annotations

import argparse
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "_shared"))
sys.path.insert(0, str(HERE.parents[1] / "workflow" / "scripts"))
import style  # noqa: E402

import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.artist import Artist  # noqa: E402
from matplotlib.colors import to_rgba  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Polygon  # noqa: E402

from ctcf.ctcf_core import ARCH_ORDER, compress_sixfold, expand_sixfold  # noqa: E402

WIDTHS = {"2j": 36, "2k": 40, "2l": 40, "2m": 31, "2n": 32}
HEIGHT = 43
RED = "#C55A5A"
COLORS = {"AlphaGenome": to_rgba(RED, 0.65), "Observed": to_rgba("#9A9A9A", 0.65), "Simulation": "#6C96AF"}
CARTOON = HERE / "assets/ctcf_architectures_2j.svg"
SVG = "{http://www.w3.org/2000/svg}"
PT_PER_MM = 72 / 25.4


class TitleUnderlines(Artist):
    """Underline artists with gid 'panel_title' at draw time (all exports)."""

    def draw(self, renderer):
        figure = self.get_figure()
        for title in figure.findobj(matplotlib.text.Text):
            if title.get_gid() != "panel_title" or not title.get_text():
                continue
            _, lines, _ = title._get_layout(renderer)
            origin = title.get_transform().transform(title.get_position())
            for _, (width, _), x, y in lines:
                base = origin[1] + y - renderer.points_to_pixels(1.2)
                pts = figure.transFigure.inverted().transform([(origin[0] + x, base), (origin[0] + x + width, base)])
                rule = Line2D(pts[:, 0], pts[:, 1], transform=figure.transFigure, color="black", linewidth=0.3)
                rule.set_figure(figure)
                rule.draw(renderer)


def setup():
    family = style.apply()
    plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": family,
                         "mathtext.it": f"{family}:italic", "mathtext.bf": f"{family}:bold",
                         "lines.scale_dashes": False, "path.simplify": False})
    return family


def letter(fig, width, text):
    fig.text(0.4 / width, 1 - 0.6 / HEIGHT, text, fontsize=style.PANEL_LETTER_PT, fontweight="bold", va="top")


def row_axes(panel):
    width = WIDTHS[panel]
    fig = plt.figure(figsize=(width * style.MM, HEIGHT * style.MM))
    fig.add_artist(TitleUnderlines())
    ax = fig.add_axes([6.9 / width, 0.277, (width - 7.9) / width, 0.553])
    ax.set_ylim(7.6, -0.6)
    ax.set_yticks(np.arange(8), [f"({i})" for i in range(1, 9)], fontsize=style.KEY_PT)
    ax.get_yticklabels()[4].set_fontweight("normal")
    ax.get_yticklabels()[4].set_fontsize(style.KEY_PT)
    ax.tick_params(axis="y", length=2, pad=1.5)
    letter(fig, width, panel[-1])
    return fig, ax


# ----------------------------------------------------------------------------
# 2j: cartoon redrawn from the SVG asset
# ----------------------------------------------------------------------------

def _transform(text):
    matrix = np.eye(3)
    for name, args in re.findall(r"(translate|scale|rotate)\(([^)]*)\)", text or ""):
        values = [float(v) for v in re.split(r"[ ,]+", args.strip()) if v]
        if name == "translate":
            step = np.array([[1, 0, values[0]], [0, 1, values[1] if len(values) > 1 else 0], [0, 0, 1]])
        elif name == "scale":
            sx = values[0]
            sy = values[1] if len(values) > 1 else sx
            step = np.diag([sx, sy, 1.0])
        else:
            t = np.deg2rad(values[0])
            step = np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
        matrix = matrix @ step
    return matrix


def _style(node):
    out = dict(node.attrib)
    for item in (node.get("style") or "").split(";"):
        if ":" in item:
            key, value = item.split(":", 1)
            out[key.strip()] = value.strip()
    return out


def draw_svg(ax, node, matrix):
    matrix = matrix @ _transform(node.get("transform"))
    tag = node.tag.replace(SVG, "")
    scale = float(np.sqrt(abs(np.linalg.det(matrix[:2, :2]))))
    attrs = _style(node)
    apply = lambda pts: (matrix @ np.column_stack([pts, np.ones(len(pts))]).T).T[:, :2]
    if tag == "path":
        pts = np.array([float(v) for v in re.findall(r"[-+]?\d*\.?\d+", attrs["d"])]).reshape(-1, 2)
        xy = apply(pts)
        width_mm = float(attrs.get("stroke-width", 1)) * abs(matrix[1, 1])
        ax.plot(xy[:, 0], xy[:, 1], color=attrs.get("stroke", "black"), lw=width_mm * PT_PER_MM,
                solid_capstyle="round" if attrs.get("stroke-linecap") == "round" else "butt")
    elif tag == "polygon":
        pts = np.array([float(v) for v in re.findall(r"[-+]?\d*\.?\d+", attrs["points"])]).reshape(-1, 2)
        ax.add_patch(Polygon(apply(pts), closed=True, facecolor=attrs.get("fill", "black"), linewidth=0))
    elif tag == "rect":
        x,y,w,h = [float(attrs.get(k,0)) for k in ["x","y","width","height"]]
        patch = Polygon(apply(np.array([[x,y],[x+w,y],[x+w,y+h],[x,y+h]])),
                        closed=True,facecolor=attrs.get("fill","none"),
                        edgecolor=attrs.get("stroke","black"),
                        linewidth=float(attrs.get("stroke-width",.2))*scale*PT_PER_MM,
                        linestyle="--" if attrs.get("stroke-dasharray") else "-")
        ax.add_patch(patch)
    elif tag == "line":
        pts = np.array([[float(attrs["x1"]), float(attrs["y1"])], [float(attrs["x2"]), float(attrs["y2"])]])
        xy = apply(pts)
        ax.plot(xy[:, 0], xy[:, 1], color=attrs.get("stroke", "black"),
                lw=float(attrs.get("stroke-width", 0.2)) * scale * PT_PER_MM, solid_capstyle="butt")
    elif tag == "text":
        size = float(re.sub(r"px$", "", str(attrs.get("font-size", "5"))))
        x, y = apply(np.array([[float(attrs.get("x", 0)), float(attrs.get("y", 0))]]))[0]
        rotation = -np.rad2deg(np.arctan2(matrix[1, 0], matrix[0, 0]))
        anchor = {"middle": "center", "end": "right", "start": "left"}[attrs.get("text-anchor", "start")]
        weight = "bold" if str(attrs.get("font-weight", "normal")) in ("700", "bold") else "normal"
        va = "center" if attrs.get("dominant-baseline") == "central" else "baseline"
        ax.text(x, y, "".join(node.itertext()).strip(), fontsize=size * scale * PT_PER_MM,
                ha=anchor, va=va, rotation=rotation, rotation_mode="anchor", fontweight=weight,
                color=attrs.get("fill", "black"))
    for child in node:
        draw_svg(ax, child, matrix)


def render_2j(out: Path):
    width = WIDTHS["2j"]
    fig = plt.figure(figsize=(width * style.MM, HEIGHT * style.MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(HEIGHT, 0)
    ax.set_axis_off()
    root = ET.parse(CARTOON).getroot()
    for child in root:
        draw_svg(ax, child, np.eye(3))
    letter(fig, width, "j")
    paths = style.save(fig, out / "2j")
    plt.close(fig)
    return paths


# ----------------------------------------------------------------------------
# 2k/2l: Car2 expression and contact
# ----------------------------------------------------------------------------

def car2_panel(panel, data, out):
    fig, ax = row_axes(panel)
    if panel == "2k":
        series = [("AlphaGenome", -0.24), ("Observed", 0.0), ("Simulation", 0.24)]
        title, xlabel, height = r"$\it{Car2}$ expression", r"$\it{Car2}$ expression FC", 0.21
    else:
        series = [("AlphaGenome", -0.14), ("Simulation", 0.14)]
        title, xlabel, height = r"$\it{Car2}$ contact", "Contact FC", 0.24
    for name, offset in series:
        group = data.loc[data.series.eq(name)].set_index("architecture").loc[ARCH_ORDER]
        y = np.arange(8) + offset
        ax.barh(y, group.plot_value, height=height, color=COLORS[name], edgecolor="black", linewidth=0.45)
        if name == "Simulation":
            ax.hlines(y, group.low, group.high, color="black", lw=0.6)
            ax.vlines(group.low, y - 0.045, y + 0.045, color="black", lw=0.6)
            ax.vlines(group.high, y - 0.045, y + 0.045, color="black", lw=0.6)
    ax.set_xscale("function", functions=(compress_sixfold, expand_sixfold))
    xmax = max(11.5, data.loc[data.series.eq("Simulation"), "high"].max() * 1.08)
    ticks = [t for t in [0, 0.5, 1, 5, 10, 15] if t <= xmax]
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.set_xlim(-0.07, xmax)
    ax.axvline(1, color="black", linewidth=0.45, ls=(0, (4, 4)), zorder=0)
    ax.set_xlabel(xlabel, labelpad=2)
    ax.set_title(title, fontsize=style.AXIS_PT, pad=11.45).set_gid("panel_title")
    data.to_csv(out / f"{panel}_plotted.tsv", sep="\t", index=False)
    paths = style.save(fig, out / panel)
    plt.close(fig)
    return paths


def car2_tables(ctcf: Path):
    expression = pd.read_csv(ctcf / "car2/expression.tsv", sep="\t")
    contact = pd.read_csv(ctcf / "car2/contact.tsv", sep="\t")
    sim = pd.read_csv(ctcf / "simulation/car2_selected.tsv", sep="\t").set_index("architecture").loc[ARCH_ORDER]
    k = expression[["series", "architecture", "condition", "plot_value"]].assign(low=np.nan, high=np.nan,
                                                                                 quantity=expression.quantity)
    k = pd.concat([k, pd.DataFrame({"series": "Simulation", "architecture": ARCH_ORDER,
                                    "condition": expression.condition.iloc[:8].values,
                                    "plot_value": sim.Q_fc.values, "low": sim.Q_low.values,
                                    "high": sim.Q_high.values,
                                    "quantity": "Simulated Q / no-cassette Q (expression proxy)"})],
                  ignore_index=True)
    l_ag = contact[["architecture", "condition", "enrichment_ratio"]].rename(columns={"enrichment_ratio": "plot_value"})
    l_ag = l_ag.assign(series="AlphaGenome", low=np.nan, high=np.nan,
                       quantity="exp(mean log enrichment - deltaCE1 mean); natural log inferred")
    l_sim = pd.DataFrame({"series": "Simulation", "architecture": ARCH_ORDER, "condition": l_ag.condition.values,
                          "plot_value": sim.B_fc.values, "low": sim.B_low.values, "high": sim.B_high.values,
                          "quantity": "Simulated unweighted bridged time B / no-cassette B"})
    return k, pd.concat([l_ag, l_sim], ignore_index=True)


# ----------------------------------------------------------------------------
# 2m/2n: ten-locus native means with SEM
# ----------------------------------------------------------------------------

def native_panel(panel, summary, display, out):
    fig, ax = row_axes(panel)
    data = summary.loc[summary.series.eq("Native")].set_index("architecture").loc[ARCH_ORDER]
    if not data.n.eq(10).all():
        raise ValueError("Expected ten loci per bar")
    rna = panel == "2m"
    origin = 1
    y = np.arange(8)
    ax.barh(y, data["mean"] - origin, left=origin, height=0.52, color=to_rgba(RED, 0.9),
            edgecolor="black", linewidth=0.5)
    ax.errorbar(data["mean"], y, xerr=data["sem"], fmt="none", ecolor="black", elinewidth=0.65,
                capsize=1.5, capthick=0.65, zorder=5)
    limits = display["figure_2m_xlim" if rna else "figure_2n_xlim"]
    if (data["mean"] - data["sem"]).min() < limits[0] or (data["mean"] + data["sem"]).max() > limits[1]:
        raise ValueError("Means and SEM exceed the configured axis")
    ax.set_xlim(limits)
    ax.set_xticks(display["figure_2m_ticks" if rna else "figure_2n_ticks"])
    ax.axvline(origin, color="black", linewidth=0.45, ls=(0, (4, 4)), zorder=0)
    if rna:
        ax.axvline(0, color="black", linewidth=0.3, ls=(0, (4, 4)), zorder=0)
    ax.set_xlabel("Predicted RNA FC" if rna else "Contact fold change\nvs. baseline", labelpad=2 if rna else 4)
    ax.set_title("RNA predictions\n(10 loci)" if rna else "Contact predictions\n(10 loci)",
                 fontsize=style.AXIS_PT, pad=7.5).set_gid("panel_title")
    data.reset_index().assign(bar_origin=origin).to_csv(out / f"{panel}_plotted.tsv", sep="\t", index=False)
    paths = style.save(fig, out / panel)
    plt.close(fig)
    return paths


def legend(out):
    fig = plt.figure(figsize=(80 * style.MM, 5 * style.MM))
    handles = [Patch(facecolor=COLORS[name], edgecolor="black", linewidth=0.45, label=name)
               for name in ["AlphaGenome", "Observed", "Simulation"]]
    fig.legend(handles=handles, loc="center", ncol=3, fontsize=style.KEY_PT, handlelength=1,
               handletextpad=0.35, columnspacing=1, frameon=False)
    paths = style.save(fig, out / "2kl_legend")
    plt.close(fig)
    return paths


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ctcf", type=Path, required=True, help="results/ctcf")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--panels", nargs="+", default=["2j", "2k", "2l", "2m", "2n"])
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    family = setup()
    display = yaml.safe_load(args.config.read_text())["display"]
    k, l_table = car2_tables(args.ctcf)
    for panel in args.panels:
        if panel == "2j":
            render_2j(args.out)
        elif panel == "2k":
            car2_panel("2k", k, args.out)
        elif panel == "2l":
            car2_panel("2l", l_table, args.out)
        elif panel == "2m":
            native_panel("2m", pd.read_csv(args.ctcf / "human/rna_summary.tsv", sep="\t"), display, args.out)
        elif panel == "2n":
            native_panel("2n", pd.read_csv(args.ctcf / "human/contact_summary.tsv", sep="\t"), display, args.out)
    legend(args.out)
    print(f"Rendered {', '.join(args.panels)} with {family}")


if __name__ == "__main__":
    main()
