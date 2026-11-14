#!/usr/bin/env python3
"""Render Figure 2e-i (MPRA panels) without panel letters; the figure assembly adds them.

    python figures/figure_2/render_mpra.py --mpra-results results/mpra --outdir results/figures/figure_2

Reads analysis outputs under ``results/mpra``; performs no numerical analysis.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "supplementary" / "figure_s3"))
import mpra_plotting as mp  # noqa: E402

ARTWORK = HERE / "assets" / "mpra_reporter_profiles_source.svg"
W, H = 34, 51
AXES = (13.4, 7.2, 18.6, 22)  # left, top, width, height in mm

# Leader-line labels from the current 2f/2g/2h panel configurations.
LABELS = {
    "2f": [dict(label="5'HS4", sequence_id="chr11:5309362-5309626-enhancer", position_axes=(0.69, 0.56)),
           dict(label="MYC-e4", gene_symbol="MYC", sequence_id="chr8:129060711-129060975-enhancer", position_axes=(0.67, 0.3)),
           dict(label="5'HS5", sequence_id="chr11:5312584-5312848-enhancer", position_axes=(0.46, 0.405)),
           dict(label="MYC-neg ctrl", gene_symbol="MYC", sequence_id="chr8:129189014-129189278-enhancer", position_axes=(0.35, 0.15)),
           dict(label="noTFBS", sequence_id="noTFBS", position_axes=(0.06, 0.045))],
    "2g": [dict(label="MYC", gene_symbol="MYC", sequence_id="chr8:128748255-128748519-promoter", position_axes=(0.025, 0.55)),
           dict(label="RPS9", gene_symbol="RPS9", sequence_id="chr19:54704497-54704761-promoter", position_axes=(0.95, 0.96), ha="right"),
           dict(label="BAX", gene_symbol="BAX", sequence_id="chr19:49457907-49458171-promoter", position_axes=(0.68, 0.65)),
           dict(label="HBG2", gene_symbol="HBG2", sequence_id="chr11:5275990-5276254-promoter", position_axes=(0.4, 0.56), ha="center")],
    "2h": [dict(label="MYC", gene_symbol="MYC", sequence_id="chr8:128748255-128748519-promoter", position_axes=(0.72, 0.72)),
           dict(label="RPS9", gene_symbol="RPS9", sequence_id="chr19:54704497-54704761-promoter", position_axes=(0.12, 0.66)),
           dict(label="BAX", gene_symbol="BAX", sequence_id="chr19:49457907-49458171-promoter", position_axes=(0.08, 0.27)),
           dict(label="HBG2", gene_symbol="HBG2", sequence_id="chr11:5275990-5276254-promoter", position_axes=(0.66, 0.25))],
}


def canvas(width=W):
    fig = plt.figure(figsize=(width * mp.style.MM, H * mp.style.MM))
    return fig, mp.Panel(fig, (0, 0, width, H))


def stats_box(ax, row, n):
    ax.text(0.035, 0.97, f"$r$ = {row.pearson_r:.2f}\n$\\rho$ = {row.spearman_rho:.2f}\n$n$ = {n}",
            transform=ax.transAxes, va="top", fontsize=mp.style.KEY_PT)


def parameter_panel(name, obs, stats, parameter, title, xlabel, ylabel, series, lims, ticks, out):
    data = obs.loc[obs.eligible & obs.parameter.eq(parameter)].copy()
    if name == "2g":  # highlight only the labeled 203Ex78P promoters
        keep = data.library.eq("203Ex78P") & data.sequence_id.isin([a["sequence_id"] for a in LABELS[name]])
        data.loc[~keep, "series_id"] = "mpra_background"
        mp.SERIES.update({f"mpra_{g.lower()}": (g, mp.COLORS[g]) for g in ["MYC", "RPS9", "BAX", "HBG2"]})
    fig, p = canvas()
    ax = p.axes(*AXES)
    ax.set_title(title, fontsize=6, pad=6)
    mp.series_scatter(ax, data, series)
    ax.set(xlim=lims[0], ylim=lims[1], xticks=ticks[0], yticks=ticks[1])
    mp.identity(ax)
    ax.set_xlabel(xlabel, labelpad=2)
    ax.set_ylabel(ylabel, labelpad=1, linespacing=1.1)
    row = stats.loc[stats.parameter.eq(parameter) & stats.library.eq("pooled") & stats.ag_scale.eq("aligned")].iloc[0]
    stats_box(ax, row, len(data))
    mp.annotate(ax, data, LABELS[name])
    if name == "2f":
        handles = [plt.Line2D([], [], marker="o", ls="none", color=mp.SERIES[s][1], markersize=3, label=mp.SERIES[s][0])
                   for s in series]
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=((AXES[0] + AXES[2] / 2) / W, 0.005), ncol=1,
                   frameon=False, fontsize=5, labelspacing=0.15, handlelength=0.6, handletextpad=0.3)
    mp.check_limits(ax, data.mpra_value, data.ag_value, name)
    mp.save(fig, out / name)


def residual_panel(res, stats, out):
    fig, p = canvas()
    ax = p.axes(13.4, H - 21.8 - 22, 18.6, 22)
    ax.plot([-2.8, 2.8], [-2.8, 2.8], color=mp.REF, lw=0.3, linestyle=mp.DASH, zorder=0)
    bg = res.loc[res.highlight.isna() | res.highlight.eq("")]
    ax.scatter(bg.mpra_residual, bg.ag_residual, s=7, c=mp.GRAY, alpha=0.62, edgecolors="none", zorder=2)
    for gene in ["MYC", "RPS9", "BAX", "HBG2"]:
        g = res.loc[res.highlight.eq(gene)]
        ax.scatter(g.mpra_residual, g.ag_residual, s=18, c=mp.COLORS[gene], alpha=0.94, edgecolors="none", zorder=4)
    ax.set(xlim=(-2.8, 2.8), ylim=(-2.8, 2.8), xticks=[-2, 0, 2], yticks=[-2, 0, 2])
    ax.set_title("Residualized\nresponsiveness", fontsize=6, pad=6)
    ax.set_xlabel("MPRA responsiveness\n(basal-residualized)", labelpad=2)
    ax.set_ylabel("AlphaGenome responsiveness\n(basal-residualized)", labelpad=1, linespacing=1.1)
    stats_box(ax, stats.loc[stats.library.eq("pooled")].iloc[0], len(res))
    mp.annotate(ax, res, LABELS["2h"], xcol="mpra_residual", ycol="ag_residual")
    mp.check_limits(ax, res.mpra_residual, res.ag_residual, "2h")
    mp.save(fig, out / "2h")


def equal_compatibility(panel, table, stats, out):
    data = table.loc[table.model.eq("equal_compatibility")]
    row = stats.loc[stats.assay.eq("mpra" if panel == "2e" else "ag") & stats.model.eq("equal_compatibility")].iloc[0]
    if panel == "2e":
        fig, p = canvas(38)
        mp.reporter_cartoon(p.axes(0, 0, 38, 20), ARTWORK)
        p.text(20.75, 21.8, "Equal compatibility")
        p.text(20.75, 25.0, mp.FORMULAS["equal_compatibility"])
        ax = p.axes(8.0, 27.4, 25.5, 17.8)
        mp.expression_scatter(ax, data, scale=0.35)
        ax.set(xticks=[-4, 0, 4], yticks=[-4, 0, 4])
        ax.tick_params(labelsize=4.5, length=1.8, pad=1)
        ax.set_xlabel("MPRA expression (log$_2$)", fontsize=4.5, labelpad=1.5)
        ax.set_ylabel("Model expression\n(log$_2$)", fontsize=4.5, labelpad=1.5)
        ax.text(0.025, 0.97, f"$r$ = {row.pearson_r:.2f}; $\\rho$ = {row.spearman_rho:.2f}", transform=ax.transAxes,
                va="top", fontsize=4)
    else:
        fig, p = canvas()
        p.text(22.7, 3.5, "Equal compatibility", size=6)
        p.text(22.7, 7.5, mp.FORMULAS["equal_compatibility"])
        ax = p.axes(13.4, 11.2, 18.6, 22)
        mp.expression_scatter(ax, data)
        ax.set_xlabel("AG expression\n(log$_2$)", labelpad=2)
        ax.set_ylabel("Model expression\n(log$_2$)", labelpad=2)
        mp.stats_text(ax, row)
        mp.formula_key(fig, (13.4 + 9.3) / W, 1 - 44.8 / H, ncol=3, size=4.5, markersize=2)
    mp.save(fig, out / panel)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mpra-results", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    mp.setup()
    root, out = Path(args.mpra_results), Path(args.outdir)
    read = lambda p, **kw: pd.read_csv(root / p, sep="\t", dtype={"sequence_id": str, "promoter_id": str}, **kw)  # noqa: E731
    obs, stats = read("reporter_parameters/observations.tsv"), read("reporter_parameters/statistics.tsv")
    parameter_panel("2f", obs, stats, "enhancer_activity", "Enhancer activity", "MPRA enhancer\nactivity (log$_2$ FC)",
                    "AlphaGenome\nenhancer activity\n($\\log_2$ FC)",
                    ["mpra_myc_enhancers", "mpra_globin_enhancers", "mpra_myc_negative", "mpra_negative_enhancers"],
                    ((-1, 4), (-1, 4)), ([0, 1, 2, 3, 4], [0, 1, 2, 3, 4]), out)
    parameter_panel("2g", obs, stats, "basal_strength", "Basal promoter\nstrength", "MPRA basal promoter\nstrength (log$_2$)",
                    "AlphaGenome\nbasal promoter strength\n($\\log_2$)", ["mpra_myc", "mpra_rps9", "mpra_bax", "mpra_hbg2"],
                    ((-6.868932065754665, 4.467072936195348), (-9.40709952078795, 2.0181794258495325)),
                    ([-6, -4, -2, 0, 2], [-8, -6, -4, -2, 0]), out)
    residual_panel(read("residuals/residuals.tsv", keep_default_na=False, na_values=[""]),
                   read("residuals/statistics.tsv"), out)
    stats_f = read("reconstructions/statistics.tsv")
    for panel, assay in [("2e", "mpra"), ("2i", "ag")]:
        table = read(f"reconstructions/{assay}_formula_comparisons.tsv.gz", keep_default_na=False, na_values=[""])
        table["highlight"] = table.highlight.fillna("")
        equal_compatibility(panel, table, stats_f, out)
    print(f"Figure 2e-i rendered into {out}")


if __name__ == "__main__":
    main()
