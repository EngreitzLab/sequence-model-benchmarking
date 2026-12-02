#!/usr/bin/env python3
"""Render Supplementary Figure S3 panels a-q and the 180 x 200 mm assembly.

    python figures/supplementary/figure_s3/render.py --mpra-results results/mpra \
        --outdir results/figures/figure_s3

Reads analysis outputs under ``results/mpra``; performs no numerical analysis.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mpra_plotting as mp  # noqa: E402

CANVAS = (180, 200)
PLACEMENTS = yaml.safe_load((HERE / "config.yaml").read_text())["placements_mm"]
PARAM_AXES = (13.4, 7.2, 28.6, 22)
BOX_AXES = (12.2, 7.2, 31, 22)
PROMOTERS = {"chr8:128748255-128748519-promoter": "MYC", "chr19:54704497-54704761-promoter": "RPS9",
             "chr19:49457907-49458171-promoter": "BAX", "chr11:5275990-5276254-promoter": "HBG2"}
GENE_KEY = [(f"$\\it{{{g}}}$", mp.COLORS[g]) for g in ["MYC", "RPS9", "BAX", "HBG2"]]
FORMULA_PANELS = dict(zip("defghi", [("mpra", m) for m in mp.FORMULA_TITLES] + [("ag", m) for m in mp.FORMULA_TITLES]))


def read(path, **kw):
    return pd.read_csv(path, sep="\t", low_memory=False, dtype={"promoter_id": str, "sequence_id": str}, **kw)


def load(root: Path) -> dict:
    rp, ig, cl, rm = root / "reporter_parameters", root / "ingenome_parameters", root / "promoter_classes", root
    d = dict(
        reporter_expression=read(rp / "expression_records.tsv.gz"), reporter_expression_stats=read(rp / "expression_statistics.tsv"),
        ingenome_expression=read(ig / "expression_records.tsv.gz"), ig_corr=read(ig / "correlations.tsv"),
        basal_response=read(rm / "basal_response/basal_response.tsv"), basal_response_stats=read(rm / "basal_response/statistics.tsv"),
        formula_stats=read(rm / "reconstructions/statistics.tsv"),
        enhancers=read(ig / "enhancer_parameters.tsv"), hosts=read(ig / "host_basal.tsv"),
        residuals=read(ig / "residual_responsiveness.tsv"), ig_basal_response=read(ig / "basal_response.tsv"),
        mean_basal=read(ig / "mean_basal.tsv"),
        gene_obs=read(cl / "gene_class_observations.tsv"), gene_stats=read(cl / "gene_class_statistics.tsv"),
        motif_obs=read(cl / "motif_observations.tsv"), motif_stats=read(cl / "motif_statistics.tsv"))
    d["formulas"] = pd.concat([read(rm / f"reconstructions/{a}_formula_comparisons.tsv.gz", keep_default_na=False,
                                    na_values=[""]).assign(highlight=lambda f: f.highlight.fillna(""))
                               for a in ["mpra", "ag"]], ignore_index=True)
    return d


def corr(d, panel, subgroup="pooled"):
    c = d["ig_corr"]
    return c.loc[c.panel.eq(panel) & c.subgroup.eq(subgroup)].iloc[0]


def panel_b(p, d):
    p.text(24, 4, "Expression", size=6)
    ax = p.axes(12, 8, 26.6, 22)
    rep, ig = d["reporter_expression"], d["ingenome_expression"]
    ig = ig.loc[ig.included]
    for frame, context, alpha in [(rep, "ag_mpra", 0.24), (ig, "ag_endogenous", 0.16)]:
        ax.scatter(frame.x, frame.y, s=1.5, c=mp.COLORS[context], alpha=alpha, edgecolors="none", rasterized=True)
    ax.set(xlim=(-8, 6), ylim=(-13, 10), xticks=[-5, 0, 5], yticks=[-10, 0, 10])
    ax.set_xlabel("MPRA (log$_2$)", labelpad=2)
    ax.set_ylabel("AG expression\n(aligned log$_2$)", labelpad=2)
    ax.plot([-8, 6], [-8, 6], color=mp.REF, lw=0.3, ls=mp.DASH, zorder=0)
    for x, context, label, row in [(13, "ag_mpra", "AG (MPRA)", d["reporter_expression_stats"].iloc[0]),
                                   (31, "ag_endogenous", "AG (in-genome)", corr(d, "expression"))]:
        p.key([(label, mp.COLORS[context])], 39.5, x=x)
        for y, text in [(42.5, f"$r$ = {row.pearson_r:.2f}"), (45.5, f"$\\rho$ = {row.spearman_rho:.2f}"),
                        (48.5, f"$n$ = {int(row.n):,}")]:
            p.text(x, y, text)
    mp.check_limits(ax, pd.concat([rep.x, ig.x]), pd.concat([rep.y, ig.y]).clip(upper=10), "S3b")


def panel_c(p, d):
    p.text(24, 4, "Basal strength vs.\nresponsiveness", size=6)
    ax = p.axes(11.4, 9, 26.6, 22)
    data, stats = d["basal_response"], d["basal_response_stats"]
    for x, assay, label, color in [(14, "mpra", "MPRA", "#4FA6A5"), (31, "ag", "AG MPRA", "#C55A5A")]:
        g = data.loc[data.assay.eq(assay)]
        ax.scatter(g.x_value, g.y_value, s=7, color=color, alpha=0.62, edgecolors="none")
        row = stats.loc[stats.assay.eq(assay)].iloc[0]
        p.key([(label, color)], 40.5, x=x)
        p.text(x, 44.5, f"$r$ = {row.pearson_r:.2f}")
        p.text(x, 47.5, f"$\\rho$ = {row.spearman_rho:.2f}")
    xs = np.array([-9, 4])
    ax.plot(xs, mp.BASAL_RESPONSE_GUIDE[0] * xs + mp.BASAL_RESPONSE_GUIDE[1], color=mp.REF, lw=0.3, ls=mp.DASH, zorder=0)
    ax.set(xlim=(-9, 4), ylim=(-2, 4.8), xticks=[-8, -4, 0, 4], yticks=[-2, 0, 2, 4])
    ax.set_xlabel("Basal strength (log$_2$)", labelpad=2)
    ax.set_ylabel("Promoter\nresponsiveness", labelpad=2)
    ax.text(0.97, 0.97, f"$n$ = {len(data) // 2}", transform=ax.transAxes, ha="right", va="top", fontsize=5)
    mp.check_limits(ax, data.x_value, data.y_value, "S3c")


def panel_j(p, d):
    data = d["enhancers"].loc[d["enhancers"].included]
    ax = p.axes(*PARAM_AXES)
    ax.set_title("Enhancer activity", fontsize=6, pad=5)
    series = {e: s for s, ids in BENCH["highlights"]["enhancer_series"].items() for e in ids}
    hl = data.enhancer_id.map(series)
    ax.scatter(data.mpra_enhancer_log2, data.ag_enhancer_log2, s=7, c=mp.GRAY, alpha=0.62, edgecolors="none", zorder=2)
    for name, g in data.loc[hl.notna()].groupby(hl[hl.notna()]):
        ax.scatter(g.mpra_enhancer_log2, g.ag_enhancer_log2, s=18, c=mp.SERIES[name][1], alpha=0.94,
                   edgecolors="white", linewidth=0.25, zorder=4)
    ax.set(xlim=(-0.3, 3.2), ylim=(-0.1, 1.0), xticks=[0, 1, 2, 3], yticks=[0, 0.5, 1])
    ax.set_yticklabels(["0", "0.5", "1"])
    ax.set_xlabel("MPRA enhancer activity\n(log$_2$ FC)", labelpad=2, linespacing=1.1)
    ax.set_ylabel("AlphaGenome\nenhancer activity\n(aligned log$_2$ FC)", labelpad=2, linespacing=1.1)
    mp.identity(ax)
    mp.stats_text(ax, corr(d, "enhancer_activity"))
    p.key([("$\\it{MYC}$ e1-e7", mp.COLORS["MYC"]), ("Beta-globin LCR", mp.SERIES["mpra_globin_enhancers"][1])], 41.2, x=27.7, ncol=1)
    p.key([("$\\it{MYC}$ negative control", "#C77DA6")], 45.2, x=27.7)
    mp.check_limits(ax, data.mpra_enhancer_log2, data.ag_enhancer_log2, "S3j")


def host_axes(p, title):
    ax = p.axes(*PARAM_AXES)
    ax.set_title(title, fontsize=6, pad=5)
    ax.set(xlim=(-6.5, 4), ylim=(-9, 4), xticks=[-6, -4, -2, 0, 2, 4], yticks=[-8, -4, 0, 4])
    ax.set_xlabel("MPRA basal promoter\nstrength (log$_2$)", labelpad=2)
    ax.set_ylabel("AlphaGenome in-genome\nbasal promoter strength\n(log$_2$)", labelpad=2, linespacing=1.1)
    mp.identity(ax)
    return ax


def panel_k(p, d):
    data = d["hosts"].loc[d["hosts"].included]
    ax = host_axes(p, "Basal promoter\nstrength")
    ax.scatter(data.mpra_basal_log2, data.ag_basal_log2, s=2, c=mp.GRAY, alpha=0.25, edgecolors="none", zorder=2,
               rasterized=True)
    for promoter, gene in PROMOTERS.items():
        g = data.loc[data.promoter_id.eq(promoter)]
        ax.scatter(g.mpra_basal_log2, g.ag_basal_log2, s=7, c=mp.COLORS[gene], alpha=0.9, edgecolors="none", zorder=4)
    row = corr(d, "host_basal")
    p.text(27.7, 40.0, f"$r$ = {row.pearson_r:.2f}; $\\rho$ = {row.spearman_rho:.2f}; $n$ = {int(row.n):,}")
    p.key(GENE_KEY, 44.0, x=27.7, ncol=2)
    mp.check_limits(ax, data.mpra_basal_log2, data.ag_basal_log2, "S3k")


def panel_o(p, d):
    data = d["hosts"].loc[d["hosts"].included]
    ax = host_axes(p, "Basal strength\nby locus")
    for h in mp.host_colors(data).itertuples():
        g = data.loc[data.host_id.eq(h.host_id)]
        ax.scatter(g.mpra_basal_log2, g.ag_basal_log2, s=2, color=h.color, alpha=0.65, edgecolors="none", rasterized=True)
    row = corr(d, "host_basal")
    p.text(27.7, 40.8, f"$r$ = {row.pearson_r:.2f}; $\\rho$ = {row.spearman_rho:.2f}; $n$ = {int(row.n):,}")
    p.text(27.7, 44.0, "* Loci distinguished by color")


def panel_l(p, d):
    data = d["residuals"]
    ax = p.axes(*PARAM_AXES)
    ax.scatter(data.mpra_residual, data.endogenous_residual, s=7, color=mp.GRAY, alpha=0.62, edgecolors="none", zorder=2)
    for promoter, gene in PROMOTERS.items():
        g = data.loc[data.promoter_id.eq(promoter) & data.library.eq("203Ex78P")]
        ax.scatter(g.mpra_residual, g.endogenous_residual, s=18, color=mp.COLORS[gene], alpha=0.94, edgecolors="none", zorder=4)
    ax.set(xlim=(-2.8, 2.8), ylim=(-2.8, 2.8), xticks=[-2, 0, 2], yticks=[-2, 0, 2])
    ax.set_xlabel("MPRA responsiveness\n(basal-residualized)", labelpad=2, linespacing=1.1)
    ax.set_ylabel("AlphaGenome in-genome\nresponsiveness\n(basal-residualized)", labelpad=2, linespacing=1.1)
    ax.set_title("Residualized\nresponsiveness", fontsize=6, pad=6)
    mp.identity(ax)
    mp.stats_text(ax, corr(d, "residual_responsiveness"), digits=3)
    p.key(GENE_KEY, 41.5, x=27.7, ncol=2)
    mp.check_limits(ax, data.mpra_residual, data.endogenous_residual, "S3l")


def panel_m(p, d):
    data = d["ig_basal_response"]
    ax = p.axes(*PARAM_AXES)
    ax.set_title("Basal strength vs.\nresponsiveness", fontsize=6, pad=5)
    for assay in ["mpra", "ag"]:
        g = data.loc[data.assay.eq(assay)]
        ax.scatter(g.x, g.y, s=7, color=mp.COLORS[assay], alpha=0.62, edgecolors="none")
    ax.set(xlim=(-10, 4), ylim=(-1.3, 4.2), xticks=[-8, -4, 0, 4], yticks=[-1, 0, 1, 2, 3, 4])
    xs = np.array(ax.get_xlim())
    ax.plot(xs, mp.BASAL_RESPONSE_GUIDE[0] * xs + mp.BASAL_RESPONSE_GUIDE[1], color=mp.REF, lw=0.3, ls=mp.DASH, zorder=0)
    ax.set_xlabel("Basal promoter\nstrength (log$_2$)", labelpad=2)
    ax.set_ylabel("Promoter\nresponsiveness\n($P_{resp}$)", labelpad=2, linespacing=1.1)
    for x, assay in [(16, "mpra"), (34, "ag")]:
        row = corr(d, "basal_response", assay)
        p.key([("MPRA" if assay == "mpra" else "AG\n(in-genome)", mp.COLORS[assay])], 40.1, x=x)
        p.text(x, 43, f"$n$ = {int(row.n)}")
        p.text(x, 45.6, f"$r$ = {row.pearson_r:.2f}; $\\rho$ = {row.spearman_rho:.2f}", size=4.5)
    mp.check_limits(ax, data.x, data.y, "S3m")


def panel_n(p, d):
    data = d["mean_basal"].loc[d["mean_basal"].included]
    p.text(27.7, 4, "Mean basal\npromoter strength", size=6)
    ax = p.axes(*PARAM_AXES)
    ax.scatter(data.mpra_basal_log2, data.ag_basal_log2, s=7, color=mp.GRAY, alpha=0.62, edgecolors="none", zorder=2)
    for promoter, gene in PROMOTERS.items():
        g = data.loc[data.promoter_id.eq(promoter)]
        ax.scatter(g.mpra_basal_log2, g.ag_basal_log2, s=18, color=mp.COLORS[gene], alpha=0.94, edgecolors="none", zorder=4)
    ax.set(xlim=(-6.5, 4), ylim=(-6.5, 4), xticks=[-6, -4, -2, 0, 2, 4], yticks=[-6, -4, -2, 0, 2, 4])
    mp.identity(ax)
    ax.set_xlabel("MPRA basal promoter\nstrength (log$_2$)", labelpad=2)
    ax.set_ylabel("AlphaGenome in-genome\nmean basal strength\n(log$_2$)", labelpad=2, linespacing=1.1)
    mp.stats_text(ax, corr(d, "mean_basal"))
    p.key(GENE_KEY, 41.5, x=27.7, ncol=2)
    mp.check_limits(ax, data.mpra_basal_log2, data.ag_basal_log2, "S3n")


def boxes(p, data, stats, title, groups, group_col, stat_col, colors, labels, width, ylim, ylabel):
    p.text(27.7, 4, title, size=6)
    ax = p.axes(*BOX_AXES)
    for assay in ["mpra", "ag_mpra", "ag_endogenous"]:
        for group in groups:
            g = data.loc[data.assay.eq(assay) & data[group_col].eq(group)]
            row = stats.loc[stats.assay.eq(assay) & stats[stat_col].eq(group)].iloc[0]
            mp.box_group(ax, g.x, g.y, row, float(g.box_position.iloc[0]), colors[group], width)
    ax.set_xticks([0, 1.15, 2.3], ["MPRA", "AG\n(MPRA)", "AG\n(in-genome)"])
    ax.tick_params(axis="x", length=0, pad=3)
    ax.set(xlim=(-0.52, 2.82), ylim=ylim)
    ax.set_ylabel(ylabel, labelpad=3)
    mp.check_limits(ax, data.x, data.y, title)
    return ax


def panel_p(p, d):
    ax = boxes(p, d["gene_obs"], d["gene_stats"], "Promoter responsiveness\nby gene class",
               ["housekeeping", "non_housekeeping"], "gene_class", "gene_class", mp.CLASS_COLORS, mp.CLASS_LABELS,
               0.24, (-0.4, 4.8), "Promoter\nresponsiveness")
    ax.set_yticks([0, 1, 2, 3, 4])
    p.key([(mp.CLASS_LABELS[k], mp.CLASS_COLORS[k]) for k in mp.CLASS_COLORS], 40.8, x=27.7, ncol=1)


def panel_q(p, d):
    data = d["motif_obs"].loc[d["motif_obs"].included]
    ax = boxes(p, data, d["motif_stats"], "Promoter responsiveness\nby motif", ["TATA", "ETS", "YY1"],
               "motif_families", "motif", mp.COLORS, None, 0.2, (-1.3, 4.2), "Promoter responsiveness\n($P_{resp}$)")
    ax.set_yticks([-1, 0, 1, 2, 3, 4])
    p.key([(m, mp.COLORS[m]) for m in ["TATA", "ETS", "YY1"]], 40.8, x=27.7, ncol=3)


def draw(fig, box, letter, d, assembled=False):
    p = mp.Panel(fig, box, letter)
    if letter == "a":
        mp.s3_cartoon(p)
    elif letter in FORMULA_PANELS:
        assay, model = FORMULA_PANELS[letter]
        mp.formula_panel(p, assay, model, d["formulas"].loc[d["formulas"].assay.eq(assay)], d["formula_stats"],
                         ylabel=not assembled or letter == "d", group_title=not assembled)
    else:
        globals()[f"panel_{letter}"](p, d)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mpra-results", required=True)
    parser.add_argument("--benchmark-config", default=str(mp.REPO / "config/benchmarks/mpra.yaml"))
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    global BENCH
    BENCH = yaml.safe_load(Path(args.benchmark_config).read_text())
    family = mp.setup()
    d = load(Path(args.mpra_results))
    out = Path(args.outdir)
    for letter, (_, _, w, h) in PLACEMENTS.items():
        fig = plt.figure(figsize=(w * mp.style.MM, h * mp.style.MM))
        draw(fig, (0, 0, w, h), letter, d)
        if letter in FORMULA_PANELS:
            mp.formula_key(fig, 0.5, 2.0 / h, ncol=3, size=4)
        mp.save(fig, out / f"S3{letter}")
    fig = plt.figure(figsize=(CANVAS[0] * mp.style.MM, CANVAS[1] * mp.style.MM))
    for letter, box in PLACEMENTS.items():
        draw(fig, box, letter, d, assembled=True)
    for center,left,right,label in [(45,3,87,"MPRA"),(135,93,177,"AlphaGenome (MPRA)")]:
        fig.text(center/CANVAS[0],1-53.8/CANVAS[1],label,ha="center",fontsize=6)
        fig.add_artist(plt.Line2D([left/CANVAS[0],right/CANVAS[0]],
                                 [1-55.7/CANVAS[1]]*2,transform=fig.transFigure,
                                 color="black",linewidth=.3))
    mp.formula_key(fig, 0.5, 1 - 100.2 / CANVAS[1])
    mp.save(fig, out / "figure_s3")
    print(f"S3 rendered with {family} into {out}")


if __name__ == "__main__":
    main()
