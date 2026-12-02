# Assembly depends only on rendered panels and tracked schematics.
import yaml

FIGURE_ANALYSES = {
    "figure_1": {"crispri", "sequence_edits"},
    "figure_2": {"crispri", "ablations", "mpra", "ctcf"},
    "figure_s2": {"crispri", "ablations"},
    "figure_s5": {"crispri", "sequence_edits", "mpra", "ctcf"},
}
ASSEMBLED_FIGURES = [name for name, areas in FIGURE_ANALYSES.items()
                     if areas <= ENABLED_ANALYSES]


def layout_file(name):
    folder = FIGURES / name if name in ("figure_1", "figure_2") else FIGURES / "supplementary" / name
    return folder / "config.yaml"


def layout_inputs(wildcards):
    cfg = yaml.safe_load(layout_file(wildcards.figure).read_text())
    paths = []
    for panel in cfg["panels"]:
        path = Path(panel["svg"])
        paths.append(str(RESULTS.joinpath(*path.parts[1:]) if path.parts[0] == "results" else REPO / path))
    return paths


rule assemble_figure:
    wildcard_constraints:
        figure="figure_1|figure_2|figure_s2|figure_s5",
    input:
        panels=layout_inputs,
        layout=lambda w: str(layout_file(w.figure)),
        script=FIGURES / "_shared/assemble.py",
    output:
        svg=str(RESULTS / "figures/{figure}/{figure}.svg"),
        png=str(RESULTS / "figures/{figure}/{figure}.png"),
    shell:
        "{PY:q} {input.script:q} {input.layout:q} --results-dir {RESULTS:q} "
        "--out {RESULTS:q}/figures/{wildcards.figure}/{wildcards.figure}"


PAPER_FIGURES += [str(RESULTS / "figures" / name / (name + ext))
                  for name in ASSEMBLED_FIGURES for ext in (".svg", ".png")]
