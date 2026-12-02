"""Render S4: Car2 CTCF profiles, human contact and human expression.

Display geometry follows supplementary/S_4/figure_s4.svg in the research
workspace. Inputs are repository analysis outputs; no inference or numerical
aggregation occurs here. Arithmetic linear-enrichment contact ratios are precomputed.
"""
from __future__ import annotations
import argparse
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd
HERE = Path(__file__).resolve().parent
FIGURES = HERE.parents[1]
sys.path.insert(0, str(FIGURES / "_shared"))
sys.path.insert(0, str(FIGURES.parent / "workflow/scripts"))
import style as shared_style
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon, Rectangle
from ctcf.ctcf_core import ARCH_ORDER, LOCI, compress_s4 as human_compress, expand_s4 as human_expand
from common import provenance
CFG = {"architectures": ARCH_ORDER, "loci": LOCI}
DISPLAY = {"car2": {"xlim_kb": [-50,200], "ymin": -1000, "ymax": 4000,
                   "xticks_kb": [-50,0,50,100,150,200]}}
W, H = 180, 188
LEFT, STEP, WIDTH, HEIGHT = 25, 30.3, 27, 19
Y_LIM = (7.65, -0.65)
RED, BLUE, PURPLE = "#C55A5A", "#6C96AF", "#817AA6"
SVG_NS = "http://www.w3.org/2000/svg"
CARTOON = HERE / "assets/architectures_source.svg"

def text(fig, x, y, label, size=5, **kwargs):
    return fig.text(x / W, 1 - y / H, label, fontsize=size, va="center", **kwargs)


def axes(fig, x, top, width=WIDTH, height=HEIGHT):
    return fig.add_axes([x / W, 1 - (top + height) / H, width / W, height / H])


def condition_numbers(fig, top):
    for index in range(8):
        fraction = (index - Y_LIM[1]) / (Y_LIM[0] - Y_LIM[1])
        text(fig, 19, top + fraction * HEIGHT, f"({index + 1})", 5,
             ha="right", fontweight="normal")


def schematic_geometry(profiles):
    complete = next(p for p in profiles if p["condition"] == "P_E_I58")
    sites = {site["slot"]: site for site in complete["sites"]}
    enhancer = complete["features"]["enhancer_kb"]
    left_i = sites["I"]["start_kb"] + .119 / 2
    right_i = sites["I"]["end_kb"] - .189 / 2
    genomic = np.array([
        DISPLAY["car2"]["xlim_kb"][0], sites["P"]["center_kb"], 0.,
        left_i, sites["I"]["center_kb"], right_i,
        np.mean(enhancer), sites["E"]["center_kb"], DISPLAY["car2"]["xlim_kb"][1],
    ])
    schematic = np.array([
        40., (75.951925 + 91.98) / 2, 126.,
        (218.971925 + 235.) / 2, 240., (245. + 261.028075) / 2,
        462.5, (499.02 + 515.048075) / 2, 556.,
    ])
    assert (np.diff(genomic) > 0).all() and (np.diff(schematic) > 0).all()
    return genomic, schematic


def track_position(genomic, anchors):
    return np.interp(genomic, anchors[0], anchors[1])


def cartoon_card(fig, group, profile, left, top, width):
    """Retain the Figure 2 cartoon artwork and its original proportions."""
    ax = axes(fig, left, top, width=width, height=3.8)
    ax.set_gid(f"car2_cartoon_{profile['number']}")
    ax.set_xlim(30, 566)
    ax.set_ylim(-35, 35)
    ax.set_axis_off()
    index = profile["number"] - 1
    origin = 600 + index * 100 if index < 4 else 140 + (index - 4) * 100
    scale = width / 536
    for child in group:
        tag = child.tag.rsplit("}", 1)[-1]
        points = np.array([float(value) for value in re.findall(
            r"[-+]?\d*\.?\d+", child.get("d", child.get("points", ""))
        )]).reshape(-1, 2)
        points[:, 1] -= origin
        if tag == "path":
            if child.get("stroke") == "#4C86B5":
                points[-1, 0] = 172
            elif child.get("stroke") == "#E6A04B":
                points[0, 0] = 410
            ax.plot(points[:, 0], points[:, 1], color=child.get("stroke"),
                    lw=max(.25, float(child.get("stroke-width")) * scale * 72 / 25.4),
                    solid_capstyle=child.get("stroke-linecap", "butt"))
        elif tag == "polygon":
            ax.add_patch(Polygon(points, facecolor=child.get("fill"), linewidth=0))
        else:
            raise ValueError(f"Unexpected cartoon shape: {tag}")
    for position, label in [(139., "Promoter"), (447.5, "Enhancer")]:
        ax.text(position, 60, label, fontsize=5, ha="center", va="center",
                color="black", clip_on=False)


def car2_panel(fig, profiles):
    text(fig, 1.8, 3.5, "a", 9, fontweight="bold")
    title = text(fig, 95, 3.5, r"Predicted CTCF change at $\mathbfit{Car2}$", 6, ha="center")
    text(fig, 7, 28.5,
         "Predicted CTCF ChIP-seq\n" + r"signal change ($\times 10^3$)",
         6, rotation=90, ha="center")
    anchors = schematic_geometry(profiles)
    groups = ET.parse(CARTOON).getroot().find(
        f"{{{SVG_NS}}}g"
    ).findall(f"{{{SVG_NS}}}g")
    assert len(groups) == 8
    for index, profile in enumerate(profiles):
        row, col = divmod(index, 4)
        left = 14 + col * 42
        width = 35.5
        offset = row * 19
        text(fig, left, 8 + offset, f"({index+1})", 5,
             fontweight="normal")
        cartoon_card(fig, groups[index], profile, left, 10 + offset, width)
        ax = axes(fig, left, 15.5 + offset, width=width, height=7)
        ax.set_gid(f"car2_ctcf_{index+1}")
        lo, hi = DISPLAY["car2"]["xlim_kb"]
        edges = profile["edges"]
        visible = np.flatnonzero((edges[:-1] < hi) & (edges[1:] > lo))
        first, stop = int(visible[0]), int(visible[-1]) + 1
        view_edges = edges[first:stop+1].copy()
        view_edges[0], view_edges[-1] = lo, hi
        view_values = profile["values"][first:stop] / 1000
        assert (np.diff(track_position(view_edges, anchors)) > 0).all()
        ax.stairs(view_values, track_position(view_edges, anchors),
                  baseline=0, fill=True, facecolor=to_rgba(PURPLE, .65),
                  edgecolor=PURPLE, linewidth=.4)
        ax.set_xlim(30, 566)
        ax.axhline(0, color="black", linewidth=.3, zorder=0)
        ax.set_ylim(DISPLAY["car2"]["ymin"] / 1000, DISPLAY["car2"]["ymax"] / 1000)
        ax.set_yticks([-1, 0, 2, 4])
        ax.tick_params(axis="both", labelsize=5, pad=1)
        ticks = DISPLAY["car2"]["xticks_kb"]
        ax.set_xticks(track_position(ticks, anchors), [str(x) for x in ticks])
        for site in profile["sites"]:
            guide_points = [site["center_kb"]]
            if site["slot"] == "I":
                guide_points = [site["start_kb"] + .119 / 2,
                                site["end_kb"] - .189 / 2]
            for point in guide_points:
                ax.axvline(track_position(point, anchors), color="#B0B0B0",
                           linewidth=.3, linestyle=(0, (1, 2)), zorder=0)
            ax.text(track_position(site["center_kb"], anchors), 1.035, site["slot"],
                    transform=ax.get_xaxis_transform(), fontsize=4,
                    ha="center", va="bottom", color="black", clip_on=False)
        if col > 0:
            ax.tick_params(axis="y", labelleft=False)
    baseline_box = Rectangle(
        (10 / W, 1 - 45.9 / H), 41.8 / W, 20.2 / H,
        transform=fig.transFigure, facecolor="none", edgecolor=RED,
        linewidth=.6, linestyle=(0, (3, 2)), zorder=900,
    )
    baseline_box.set_gid("car2_baseline_box")
    fig.add_artist(baseline_box)
    text(fig, 95, 48.5, r"Distance from $\mathbfit{Car2}$ TSS (kb)", 6, ha="center")
    text(fig, 95, 51.1, "Nonlinear spacing to match cartoons", 4, ha="center")
    return title


def function_axis(ax):
    ax.set_xscale("function", functions=(human_compress, human_expand))
    ax.set_xlim(-.03, 35)
    ticks = [0, 1, 2, 10, 30]
    ax.set_xticks(ticks, [str(x) for x in ticks])
    ax.tick_params(axis="x", labelsize=5, pad=1)
    for label in ax.get_xticklabels():
        if label.get_text() == "10":
            label.set_ha("right")
        elif label.get_text() == "30":
            label.set_ha("left")


def bar_panel(fig, gene, top, col, kind, data, simulation):
    ax = axes(fig, LEFT + col * STEP, top)
    ax.set_gid(f"human_{kind}_{gene}")
    selected = data.loc[data.gene.str.lower().eq(gene)]
    assert len(selected) == 16
    for background, alpha, offset in [("Native", .9, -.26), ("Scrubbed", .12, 0)]:
        part = selected.loc[selected.background.eq(background)].sort_values("condition_order")
        values = part.plot_value.to_numpy()
        assert np.isfinite(values).all() and (values > 0).all()
        ax.barh(part.condition_order + offset, values - 1, left=1, height=.21,
                facecolor=to_rgba(RED, alpha), edgecolor="black", linewidth=.5)
    ax.set_ylim(Y_LIM)
    ax.set_yticks([])
    function_axis(ax)
    ax.axvline(1, color="black", linewidth=.3, linestyle=(0, (4, 4)), zorder=0)
    sim = simulation.loc[
        simulation.locus_id.eq(f"k562_lr_{gene}")
    ].set_index("architecture").loc[CFG["architectures"]]
    metric = "B" if kind == "contact" else "Q"
    values, lower, upper = [
        sim[f"{metric}_{field}"].to_numpy() for field in ["fc", "low", "high"]
    ]
    y = np.arange(8) + .26
    ax.barh(y, values - 1, left=1, height=.21, color=BLUE, edgecolor="black", linewidth=.5)
    ax.hlines(y, lower, upper, color="black", lw=.6)
    ax.vlines(lower, y-.045, y+.045, color="black", lw=.6)
    ax.vlines(upper, y-.045, y+.045, color="black", lw=.6)
    limits = ax.get_xlim()
    assert lower.min() >= limits[0] and upper.max() <= limits[1]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ctcf", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    family = shared_style.apply()
    plt.rcParams.update({"mathtext.fontset":"custom", "mathtext.rm":family,
                        "mathtext.it":f"{family}:italic", "mathtext.bf":f"{family}:bold",
                        "mathtext.bfit":f"{family}:bold:italic", "path.simplify":False})
    chip = args.ctcf / "car2_chip"
    summary = pd.read_csv(chip / "summary.tsv", sep="\t")
    sites = pd.read_csv(chip / "sites.tsv", sep="\t")
    features = json.loads((chip / "features.json").read_text())
    profiles=[]
    with np.load(chip / "difference_profiles.npz") as payload:
        for i, row in enumerate(summary.itertuples(index=False)):
            profiles.append(dict(number=row.number, condition=row.condition,
                                 edges=payload["edges_kb"], values=payload["values"][i],
                                 features=features, sites=sites.loc[sites.number.eq(row.number)]
                                 .to_dict("records")))
    rna=pd.read_csv(args.ctcf / "human/rna_per_locus.tsv",sep="\t")
    contact=pd.read_csv(args.ctcf / "human/contact_per_locus.tsv",sep="\t")
    simulation=pd.read_csv(args.ctcf / "simulation/human_selected.tsv",sep="\t")
    order={a:i for i,a in enumerate(ARCH_ORDER)}
    for frame in [rna,contact]:
        frame["condition_order"]=frame.architecture.map(order)
    fig=plt.figure(figsize=(W/25.4,H/25.4),dpi=450)
    title=car2_panel(fig,profiles)
    center=LEFT+(4*STEP+WIDTH)/2
    for panel,kind,gene_tops,xlabel_y in [
        ("b","contact",[57,86],115), ("c","rna",[123,152],181)]:
        text(fig,1.8,gene_tops[0],panel,9,fontweight="bold")
        label = ("Enhancer-promoter contact fold change vs. baseline" if kind == "contact"
                 else "Expression fold change vs. baseline")
        text(fig,center,xlabel_y,label,6,ha="center")
        text(fig,14,(gene_tops[0]+gene_tops[1]+HEIGHT)/2,
             "Contact" if kind == "contact" else "Expression",6,rotation=90,ha="center")
        for batch,gene_top in enumerate(gene_tops):
            top=gene_top+4
            condition_numbers(fig,top)
            for col,gene in enumerate(LOCI[batch*5:batch*5+5]):
                text(fig,LEFT+col*STEP+WIDTH/2,gene_top,gene.upper(),6,ha="center",
                     fontstyle="italic",fontweight="bold")
                bar_panel(fig,gene,top,col,kind,contact if kind == "contact" else rna,simulation)
    handles=[Patch(facecolor=to_rgba(RED,a),edgecolor="black",lw=.5,label=l)
             for l,a in [("AlphaGenome native",.9),("AlphaGenome scrubbed",.12)]]
    handles.append(Patch(facecolor=BLUE,edgecolor="black",lw=.5,label="Simulation"))
    fig.legend(handles=handles,loc="center",bbox_to_anchor=(center/W,1-185.5/H),ncol=3,
               handlelength=1.3,columnspacing=2,handletextpad=.7,frameon=False)
    fig.canvas.draw()
    box=title.get_window_extent(fig.canvas.get_renderer())
    points=fig.transFigure.inverted().transform([(box.x0,box.y0-1),(box.x1,box.y0-1)])
    fig.add_artist(Line2D(points[:,0],points[:,1],transform=fig.transFigure,color="black",linewidth=.3))
    if len(fig.axes)!=36:
        raise ValueError("Expected 16 Car2 axes and 20 human axes")
    outputs=shared_style.save(fig,args.out/"figure_s4")
    plt.close(fig)
    for name,frame in [("s4c_rna_plotted",rna),("s4b_contact_plotted",contact),("s4b_simulation_plotted",simulation)]:
        outputs[name]=args.out/f"{name}.tsv"
        frame.to_csv(outputs[name],sep="\t",index=False)
    inputs={name:args.ctcf/path for name,path in {
        "chip":"car2_chip/difference_profiles.npz", "chip_sites":"car2_chip/sites.tsv",
        "chip_summary":"car2_chip/summary.tsv", "chip_features":"car2_chip/features.json",
        "rna":"human/rna_per_locus.tsv", "contact":"human/contact_per_locus.tsv",
        "simulation":"simulation/human_selected.tsv"}.items()}
    provenance.write(args.out,step="render_ctcf_s4",inputs=inputs,outputs=outputs,
                     parameters={"selected_source":"supplementary/S_4/figure_s4.svg",
                                 "canvas_mm":[W,H],"bar_origin":1},code=[__file__,CARTOON])

if __name__ == "__main__":
    main()
