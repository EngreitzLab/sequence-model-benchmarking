#!/usr/bin/env python3
"""Render Supplementary Figure 1 panels and assemble the full figure.

  s1a, s1b  scoring schematics (copied artwork)
  s1c       weighted held-out PR curves (yardstick vertices, case weights)
  s1d       weighted held-out AUPRC by distance group with 95% intervals
  s1_key    predictor key shared by c and d
  s1e-s1h   AlphaGenome centering and context comparisons

Reads results/crispri/auprc/heldout_figure1d and results/crispri/context_comparisons;
writes results/figures/figure_s1/<panel>.{svg,png} and figure_s1.{svg,png}.
"""

from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "figures" / "_shared"))
sys.path.insert(0, str(REPO / "figures" / "figure_1"))
import style  # noqa: E402
import render_crispri as fig1  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from PIL import Image  # noqa: E402

MODELS = ["ag_rna_gradient_dual", "ag_permutation_midpoint", "cerberus_rna_gradient", "cerberus_permutation",
          "re2g_dnase", "abc_dnase", "distance_to_tss"]


def panel_s1c(results, display, cfg):
    auprc = results / "crispri/auprc/heldout_figure1d"
    stats = pd.read_csv(auprc / "statistics.tsv", sep="\t")
    stats = stats.loc[stats.group_id.eq("all")]
    curves = pd.read_csv(auprc / "pr_curves.tsv", sep="\t")
    fig = plt.figure(figsize=(64 * style.MM, 66 * style.MM))
    ax = fig.add_axes([11 / 64, 1 - (11 + 43) / 66, 43 / 64, 43 / 66])
    fig1.draw_pr(ax, curves, MODELS, display, int(stats.n_positive.iloc[0]), stats.baseline_precision.iloc[0],
                 weighted=True, model_col="model_id")
    ax.set_title(cfg["titles"]["s1c"], pad=5)
    return fig


def panel_s1d(results, display, cfg):
    stats = pd.read_csv(results / "crispri/auprc/heldout_figure1d/statistics.tsv", sep="\t")
    fig = plt.figure(figsize=(116 * style.MM, 66 * style.MM))
    w, h = 116, 66
    ax = fig.add_axes([24 / w, 1 - 46 / h, 90 / w, 36 / h])
    count_ax = fig.add_axes([24 / w, 1 - 63 / h, 90 / w, 13 / h])
    fig1.grouped_bars(ax, count_ax, stats, MODELS, display, "Weighted AUPRC", weighted=True)
    ax.set_title(cfg["titles"]["s1d"], pad=4)
    return fig


def panel_key(display):
    fig = plt.figure(figsize=(180 * style.MM, 11 * style.MM))
    fig1.add_legend(fig, [0.04, 0.05, 0.92, 0.9], MODELS, display, 3)
    return fig


def scatter(panel, results, display, cfg):
    data = pd.read_csv(results / f"crispri/context_comparisons/{panel}_source_data.tsv.gz", sep="\t")
    stats = pd.read_csv(results / "crispri/context_comparisons/statistics.tsv", sep="\t")
    stats = stats.loc[stats.panel.eq(panel)]
    sc = cfg["scatter"]
    fig = plt.figure(figsize=(43 * style.MM, 59 * style.MM))
    left, top, width, height = sc["axes_mm"]
    ax = fig.add_axes([left / 43, 1 - (top + height) / 59, width / 43, height / 59])
    values = np.r_[data.x_score, data.y_score]
    lo, hi = values.min(), values.max()
    pad = 0.03 * (hi - lo)
    lo = 0 if lo >= 0 else lo - pad
    limits = (lo, hi + pad)
    contexts = "context_bp" in data
    if contexts:
        for context in sorted(data.context_bp.unique(), reverse=True):
            sel = data.loc[data.context_bp.eq(context)]
            ax.scatter(sel.x_score, sel.y_score, s=sc["point_area_pt2"], marker=display["context_markers"][context],
                       color=display["context_colors"][context], alpha=sc["alpha_context"], linewidths=0,
                       rasterized=True)
        for row in stats.itertuples(index=False):
            sel = data.loc[data.context_bp.eq(row.context_bp)]
            xs = np.array([sel.x_score.min(), sel.x_score.max()])
            ax.plot(xs, row.intercept + row.slope * xs, color=display["context_colors"][row.context_bp], lw=0.6)
    else:
        ax.scatter(data.x_score, data.y_score, s=sc["point_area_pt2"], color=sc["point_color"],
                   alpha=sc["alpha_single"], linewidths=0, rasterized=True)
        row = stats.iloc[0]
        ax.text(0.05, 0.95, rf"$\rho$ = {row.spearman_r:.2f}" + "\n" + rf"$n$ = {int(row.n):,}",
                transform=ax.transAxes, ha="left", va="top", fontsize=style.KEY_PT)
    ax.plot(limits, limits, color="#666666", lw=0.4, linestyle=(0, (4, 4)), zorder=0)
    ax.set(xlim=limits, ylim=limits)
    ax.set_aspect("equal")
    xlabel, ylabel, note = cfg["axis_labels"][panel]
    ax.set_xlabel(xlabel, labelpad=2)
    ax.set_ylabel(ylabel, labelpad=2)
    ax.set_title(cfg["titles"][panel], pad=6)
    if contexts:
        key = fig.add_axes([0.05, 0.015, 0.95, 0.2])
        key.set_axis_off()
        key.set(xlim=(0, 1), ylim=(0, 4))
        for x, text in [(0.2, "Context"), (0.55, r"$\rho$"), (0.95, "Links")]:
            key.text(x, 3.4, text, ha="center" if x != 0.95 else "right", va="center", fontsize=style.KEY_PT)
        for i, row in enumerate(stats.itertuples(index=False)):
            y = 2.4 - i
            key.scatter([0.05], [y], s=6, marker=display["context_markers"][row.context_bp],
                        color=display["context_colors"][row.context_bp], linewidths=0)
            key.text(0.2, y, f"{int(row.context_kb)} kb", ha="center", va="center", fontsize=style.KEY_PT)
            key.text(0.55, y, f"{row.spearman_r:.2f}", ha="center", va="center", fontsize=style.KEY_PT)
            key.text(0.95, y, f"{int(row.n):,}", ha="right", va="center", fontsize=style.KEY_PT)
    elif note:
        fig.text(0.55, 0.08, note, ha="center", va="center", fontsize=style.KEY_PT)
    return fig


_ID = re.compile(r'id="([^"]+)"')


def nested_svg(path: Path, prefix: str, box: dict) -> str:
    """Panel SVG as a nested <svg> placed in the figure's mm coordinates."""
    text = path.read_text()
    text = re.sub(r"<\?xml[^>]*\?>", "", text)
    text = re.sub(r"<!DOCTYPE[^>]*>", "", text, flags=re.S)
    ids = set(_ID.findall(text))
    for identifier in sorted(ids, key=len, reverse=True):
        text = text.replace(f'id="{identifier}"', f'id="{prefix}{identifier}"')
        text = text.replace(f"#{identifier})", f"#{prefix}{identifier})")
        text = text.replace(f'href="#{identifier}"', f'href="#{prefix}{identifier}"')
    head = re.search(r"<svg\b[^>]*>", text)
    tag = head.group(0)
    if "viewBox" not in tag:
        w = re.search(r'width="([\d.]+)', tag).group(1)
        h = re.search(r'height="([\d.]+)', tag).group(1)
        tag = tag.replace("<svg", f'<svg viewBox="0 0 {w} {h}"', 1)
    tag = re.sub(r'\s(width|height|x|y)="[^"]*"', "", tag)
    tag = tag.replace("<svg", f'<svg x="{box["x"]}" y="{box["y"]}" width="{box["width"]}" height="{box["height"]}"', 1)
    return text[: head.start()] + tag + text[head.end():]


def assemble(outdir: Path, cfg: dict):
    width_mm, height_mm = cfg["canvas_mm"]
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
             f'width="{width_mm}mm" height="{height_mm}mm" viewBox="0 0 {width_mm} {height_mm}">',
             f'<rect x="0" y="0" width="{width_mm}" height="{height_mm}" fill="white"/>']
    px = lambda mm: int(round(mm / 25.4 * style.DPI))  # noqa: E731
    canvas = Image.new("RGB", (px(width_mm), px(height_mm)), "white")
    letter_mm = cfg["letter_pt"] * 25.4 / 72
    family = style.font_family()
    for name, box in cfg["placements"].items():
        parts.append(nested_svg(outdir / f"{name}.svg", f"{name}_", box))
        with Image.open(outdir / f"{name}.png") as image:
            image = image.convert("RGB").resize((px(box["width"]), px(box["height"])), Image.LANCZOS)
            canvas.paste(image, (px(box["x"]), px(box["y"])))
        if "letter" in box:
            parts.append(f'<text x="{box["x"] + 0.5}" y="{box["y"] + letter_mm}" font-family="{family}" '
                         f'font-weight="bold" font-size="{letter_mm:.4f}">{box["letter"]}</text>')
    parts.append("</svg>")
    (outdir / "figure_s1.svg").write_text("\n".join(parts) + "\n")
    # Letters on the raster copy.
    fig = plt.figure(figsize=(width_mm * style.MM, height_mm * style.MM))
    fig.figimage(np.asarray(canvas), 0, 0, origin="upper")
    for box in cfg["placements"].values():
        if "letter" in box:
            fig.text((box["x"] + 0.5) / width_mm, 1 - (box["y"] + letter_mm) / height_mm, box["letter"],
                     fontsize=cfg["letter_pt"], fontweight="bold", ha="left", va="baseline")
    fig.savefig(outdir / "figure_s1.png", dpi=style.DPI)
    plt.close(fig)
    with Image.open(outdir / "figure_s1.png") as image:
        image.convert("RGB").save(outdir / "figure_s1.png", dpi=(style.DPI, style.DPI))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", default=str(REPO / "results"), type=Path)
    parser.add_argument("--outdir", default=str(REPO / "results/figures/figure_s1"), type=Path)
    parser.add_argument("--benchmark-config", type=Path, help="Benchmark YAML; defaults to configured benchmarks.crispri")
    parser.add_argument("--panels", nargs="+",
                        default=["s1a", "s1b", "s1c", "s1d", "s1_key", "s1e", "s1f", "s1g", "s1h"])
    parser.add_argument("--no-assembly", action="store_true")
    args = parser.parse_args()
    style.apply()
    args.benchmark_config = fig1.lib.benchmark_path(args.benchmark_config)
    display = fig1.display_config(args.benchmark_config)
    cfg = yaml.safe_load((HERE / "config.yaml").read_text())
    args.outdir.mkdir(parents=True, exist_ok=True)
    assets = {"s1a": "s1a_permutation_schematic", "s1b": "s1b_rna_gradient_schematic"}
    for panel in args.panels:
        stem = args.outdir / panel
        if panel in assets:
            for suffix in [".svg", ".png"]:
                shutil.copyfile(HERE / "assets" / f"{assets[panel]}{suffix}", stem.with_suffix(suffix))
            continue
        if panel == "s1c":
            fig = panel_s1c(args.results, display, cfg)
        elif panel == "s1d":
            fig = panel_s1d(args.results, display, cfg)
        elif panel == "s1_key":
            fig = panel_key(display)
        else:
            fig = scatter(panel, args.results, display, cfg)
        style.save(fig, stem)
        plt.close(fig)
        print(stem)
    if not args.no_assembly:
        assemble(args.outdir, cfg)
        print(args.outdir / "figure_s1")
    panels = args.panels if args.no_assembly else [*args.panels, "figure_s1"]
    fig1.lib.record_render(args.outdir, args.benchmark_config, panels, __file__)


if __name__ == "__main__":
    main()
