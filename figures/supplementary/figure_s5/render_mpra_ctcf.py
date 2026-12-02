"""Render S5e-q from recomputed AG2 reporter and cassette tables."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path[:0] = [str(REPO / "figures/_shared"), str(HERE.parent / "figure_s3"),
                str(REPO / "workflow/scripts")]
import style
import mpra_plotting as mp
from ctcf.ctcf_core import ARCH_ORDER, compress_sixfold, expand_sixfold
from common import provenance

PROMOTERS = {
    "MYC": "chr8:128748255-128748519-promoter",
    "RPS9": "chr19:54704497-54704761-promoter",
    "BAX": "chr19:49457907-49458171-promoter",
    "HBG2": "chr11:5275990-5276254-promoter",
}


def read(root, name):
    return pd.read_csv(root / name, sep="\t", dtype={"sequence_id": str, "promoter_id": str})


def canvas(width=45, height=48, bounds=(.25, .35, .69, .45)):
    fig = plt.figure(figsize=(width * style.MM, height * style.MM))
    return fig, fig.add_axes(bounds)


def promoter_labels(ax, data, x, y):
    positions = dict(MYC=(.06, .48), RPS9=(.72, .9), BAX=(.7, .65), HBG2=(.4, .30))
    if x == "mpra_residual":
        positions = dict(MYC=(.7, .74), RPS9=(.04, .67), BAX=(.08, .25), HBG2=(.72, .17))
    for gene, position in positions.items():
        selected = data.loc[data.library.eq("203Ex78P") & data.sequence_id.eq(PROMOTERS[gene])]
        if len(selected) != 1:
            raise ValueError(f"Expected one highlighted promoter for {gene}")
        row = selected.iloc[0]
        ax.annotate(rf"$\it{{{gene}}}$", xy=(row[x], row[y]), xytext=position,
                    textcoords="axes fraction", fontsize=5, ha="left",
                    arrowprops=dict(arrowstyle="-", color="black", lw=.35), color="black")


def scatter_stats(ax, row):
    mp.stats_text(ax, row, show_n=True)


def export(fig, out, panel, data):
    outputs = style.save(fig, out / panel)
    data.to_csv(out / f"{panel}_plotted.tsv", sep="\t", index=False)
    plt.close(fig)
    return outputs


def reporter(root, out):
    obs = read(root, "reporter_parameters/observations.tsv")
    stats = read(root, "reporter_parameters/statistics.tsv")
    for panel, parameter, title in [("S5e", "enhancer_activity", "Enhancer activity"),
                                     ("S5f", "basal_strength", "Basal promoter\nstrength")]:
        data = obs.loc[obs.eligible & obs.parameter.eq(parameter)].copy()
        fig, ax = canvas()
        if parameter == "enhancer_activity":
            data.loc[~data.series_id.isin(["mpra_globin_enhancers", "mpra_negative_enhancers"]), "series_id"] = "mpra_background"
            series = ["mpra_background", "mpra_globin_enhancers", "mpra_negative_enhancers"]
            mp.SERIES.update(mpra_globin_enhancers=("Beta-globin LCR", "#4FA6A5"),
                             mpra_negative_enhancers=("Negative controls", "#817AA6"))
        else:
            keep = data.library.eq("203Ex78P") & data.sequence_id.isin(PROMOTERS.values())
            data.loc[~keep, "series_id"] = "mpra_background"
            series = ["mpra_background"] + [f"mpra_{g.lower()}" for g in ["MYC", "RPS9", "BAX", "HBG2"]]
            mp.SERIES.update({f"mpra_{g.lower()}": (g, mp.COLORS[g]) for g in ["MYC", "RPS9", "BAX", "HBG2"]})
        mp.series_scatter(ax, data, series)
        ax.set_title(title)
        ax.set_xlabel("MPRA (log$_2$)")
        ax.set_ylabel("AlphaGenome 2 (aligned log$_2$)")
        if panel == "S5e":
            ax.set(xlim=(-1, 4), ylim=(-1, 4), xticks=[0, 1, 2, 3, 4], yticks=[0, 1, 2, 3, 4])
        else:
            ax.set(xlim=(-7, 4), ylim=(-10, 2), xticks=[-6, -4, -2, 0, 2], yticks=[-8, -4, 0])
            promoter_labels(ax, data.loc[keep], "mpra_value", "ag_value")
        mp.identity(ax)
        scatter_stats(ax, stats.loc[stats.parameter.eq(parameter) & stats.library.eq("pooled") & stats.ag_scale.eq("aligned")].iloc[0])
        if panel == "S5e":
            handles = [plt.Line2D([], [], marker="o", ls="none", color=mp.SERIES[s][1], markersize=3, label=mp.SERIES[s][0]) for s in series if s != "mpra_background"]
            fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.61, .025), ncol=1, frameon=False, fontsize=5)
        export(fig, out, panel, data)
    d = read(root, "residuals/residuals.tsv")
    fig, ax = canvas(bounds=(.30, .35, .64, .45))
    ax.scatter(d.mpra_residual, d.ag_residual, s=4, color=mp.GRAY, alpha=.6, edgecolors="none", rasterized=True)
    for gene in ["MYC", "RPS9", "BAX", "HBG2"]:
        sub = d.loc[d.highlight.eq(gene)]
        ax.scatter(sub.mpra_residual, sub.ag_residual, s=14, color=mp.COLORS[gene], edgecolors="none", label=gene)
    ax.set(xlim=(-2.8, 2.8), ylim=(-2.8, 2.8), xlabel="MPRA responsiveness\n(basal-residualized)",
           ylabel="AlphaGenome 2\nresponsiveness\n(basal-residualized)", title="Promoter responsiveness\n(basal-residualized)")
    mp.identity(ax)
    scatter_stats(ax, read(root, "residuals/statistics.tsv").query("library == 'pooled'").iloc[0])
    promoter_labels(ax, d, "mpra_residual", "ag_residual")
    export(fig, out, "S5g", d)
    d = read(root, "basal_response/basal_response.tsv")
    stats = read(root, "basal_response/statistics.tsv")
    fig, ax = canvas(bounds=(.25, .40, .69, .40))
    for assay, color, label in [("mpra", mp.COLORS["mpra"], "MPRA"), ("ag", mp.COLORS["ag_mpra"], "AlphaGenome 2")]:
        sub = d.loc[d.assay.eq(assay)]
        ax.scatter(sub.x_value, sub.y_value, s=3, color=color, alpha=.62, edgecolors="none", label=label, rasterized=True)
    ax.set(xlabel="Basal strength (log$_2$)", ylabel="Responsiveness", title="Basal strength vs.\nresponsiveness")
    ax.set(xlim=(-9, 4), ylim=(-2, 4.8), xticks=[-8, -4, 0, 4], yticks=[-2, 0, 2, 4])
    xs = np.array([-9, 4])
    ax.plot(xs, mp.BASAL_RESPONSE_GUIDE[0]*xs + mp.BASAL_RESPONSE_GUIDE[1], color=mp.REF, lw=.3, ls=mp.DASH)
    ax.text(.97, .97, "$n$ = 325", transform=ax.transAxes, ha="right", va="top", fontsize=5)
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(.61, .14),
               ncol=2, frameon=False, fontsize=5, handletextpad=.4, columnspacing=1)
    for i, row in enumerate(stats.itertuples()):
        fig.text(.35 + .40*i, .035, f"$r$ = {row.pearson_r:.2f}\n$\\rho$ = {row.spearman_rho:.2f}",
                 fontsize=5, ha="center", va="bottom")
    export(fig, out, "S5h", d)
    d = read(root, "reporter_parameters/expression_records.tsv.gz")
    fig, ax = canvas(bounds=(.30, .35, .64, .45))
    ax.scatter(d.x, d.y, s=1.5, color=mp.COLORS["ag_mpra"], alpha=.24, edgecolors="none", rasterized=True)
    ax.set(xlim=(-8, 6), ylim=(-8, 6), xlabel="MPRA expression (log$_2$)",
           ylabel="AlphaGenome 2\nexpression\n(aligned log$_2$)", title="Reporter expression")
    mp.identity(ax)
    scatter_stats(ax, read(root, "reporter_parameters/expression_statistics.tsv").iloc[0])
    export(fig, out, "S5i", d)
    d = read(root, "reconstructions/ag_formula_comparisons.tsv.gz")
    stats = read(root, "reconstructions/statistics.tsv")
    for panel, model in zip(["S5j", "S5k", "S5l"], ["equal_compatibility", "responsiveness_model", "inverse_basal"]):
        sub = d.loc[d.model.eq(model)]
        fig, ax = canvas()
        mp.expression_scatter(ax, sub, scale=.5)
        fig.text(.60, .95, mp.FORMULA_TITLES[model], ha="center", fontsize=6)
        fig.text(.60, .86, mp.FORMULAS[model], ha="center", fontsize=5)
        ax.set_xlabel("AlphaGenome 2 expression (log$_2$)")
        ax.set_ylabel("Reconstruction (log$_2$)")
        row = stats.loc[stats.assay.eq("ag") & stats.model.eq(model)].iloc[0]
        scatter_stats(ax, row)
        if panel == "S5k":
            handles = [plt.Line2D([], [], marker="o", ls="none", color=color,
                                 markersize=3, label=rf"$\it{{{gene}}}$")
                       for gene, color in mp.FORMULA_COLORS.items()]
            fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.60, .02),
                       ncol=3, frameon=False, fontsize=4.5, handletextpad=.25,
                       columnspacing=.65, handlelength=.7)
        export(fig, out, panel, sub)


def cassette(root, out, observed, simulation):
    sim = pd.read_csv(simulation, sep="\t").set_index("architecture").loc[ARCH_ORDER]
    obs = pd.read_csv(observed, sep="\t").set_index("condition")
    obs["plot_value"] = obs.normalized_car2_expression / obs.loc["deltaCE1", "normalized_car2_expression"]
    architecture_labels = ["(1) I", "(2) P+I", "(3) E+I", "(4) P+E+I",
                           "(5) No cassette", "(6) P", "(7) E", "(8) P+E"]
    ag2_color = "#C9972B"
    for panel, filename, metric, title in [
        ("S5m", "car2_rna.tsv", "Q", "$\\it{Car2}$ expression"),
        ("S5n", "car2_contact.tsv", "B", "$\\it{Car2}$ contact\nES-E14 (imputed)")]:
        d = read(root, filename).set_index("architecture").loc[ARCH_ORDER].reset_index()
        fig, ax = canvas(width=41, height=44, bounds=(.39, .40, .57, .41))
        y = np.arange(8)
        offset = -.24 if panel == "S5m" else -.14
        ax.barh(y+offset, d.plot_value, height=.20, color=ag2_color,
                edgecolor="black", linewidth=.4, label="AlphaGenome 2")
        if panel == "S5m":
            ax.barh(y, obs.loc[d.condition, "plot_value"], height=.20, color="#999999",
                    edgecolor="black", linewidth=.4, label="Observed")
        offset = .24 if panel == "S5m" else .14
        ax.barh(y+offset, sim[f"{metric}_fc"], height=.20, color="#6C96AF",
                edgecolor="black", linewidth=.4, label="Simulation")
        ax.errorbar(sim[f"{metric}_fc"], y+offset,
                    xerr=[sim[f"{metric}_fc"]-sim[f"{metric}_low"],
                          sim[f"{metric}_high"]-sim[f"{metric}_fc"]],
                    fmt="none", ecolor="black", lw=.5, capsize=1)
        ax.set(yticks=y, yticklabels=architecture_labels, ylim=(7.65,-.65),
               xlabel="Fold change vs. baseline", title=title)
        ax.tick_params(axis="y", labelsize=5, pad=1)
        ax.set_xscale("function", functions=(compress_sixfold, expand_sixfold))
        ax.set_xticks([0, .5, 1, 5, 10], ["0", "0.5", "1", "5", "10"])
        ax.set_xlim(left=0)
        ax.axvline(1, color="black", ls="--", lw=.4)
        fig.legend(*ax.get_legend_handles_labels(), loc="lower center",
                   bbox_to_anchor=(.64, .01), ncol=1, frameon=False, fontsize=5,
                   labelspacing=.20, handletextpad=.4, handlelength=1)
        export(fig, out, panel, d)
    summary = read(root, "native_summary.tsv")
    for panel, model, title, width in [
        ("S5o", "ag2", "Predicted RNA\n(10 loci)", 32),
        ("S5p", "ag2_hct116", "HCT116 contact\n(10 loci)", 33),
        ("S5q", "ag2_k562", "K562 contact\n(10 loci)", 33)]:
        d = summary.loc[summary.model.eq(model)].set_index("architecture").loc[ARCH_ORDER].reset_index()
        fig, ax = canvas(width=width, height=44, bounds=(.22, .23, .73, .57))
        y = np.arange(8)
        ax.barh(y, d['mean'] - 1, left=1, height=.52, color=ag2_color,
                edgecolor="black", linewidth=.4)
        ax.errorbar(d['mean'], y, xerr=d['sem'], fmt="none", color="black", lw=.6, capsize=1.5)
        ax.set(yticks=y, yticklabels=[f"({i})" for i in range(1,9)], ylim=(7.65,-.65),
               xlabel="Fold change\nvs. baseline", title=title)
        ax.axvline(1, color="black", ls="--", lw=.4)
        export(fig, out, panel, d)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["mpra", "ctcf", "observed", "simulation", "out"]:
        p.add_argument(f"--{name}", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    mp.setup()
    reporter(a.mpra, a.out)
    cassette(a.ctcf, a.out, a.observed, a.simulation)
    inputs = {"reporter_parameters": a.mpra / "reporter_parameters/observations.tsv",
              "cassette_summary": a.ctcf / "native_summary.tsv", "observed": a.observed, "simulation": a.simulation}
    (a.out / "mechanistic_provenance").mkdir(exist_ok=True)
    provenance.write(a.out / "mechanistic_provenance", step="render_ag2_mechanistic", inputs=inputs,
                     outputs={f"S5{letter}": a.out / f"S5{letter}.svg" for letter in "efghijklmnopq"},
                     parameters={"calibration_pairs":10405, "expression_pairs":17067, "reconstruction_pairs":5592,
                                 "calibration": "in sample", "car2_contact": "imputed ES-E14; AG1 mESC is a different track"},
                     code=[__file__, mp.__file__])


if __name__ == "__main__":
    main()
