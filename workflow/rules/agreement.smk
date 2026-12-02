# S5a-d use complete shared eligibility, separately from Figure 1 imputation.
AGREE_OUT = RESULTS / "agreement"
AGREE_FIG = RESULTS / "figures" / "figure_s5"
AGREE_PANELS = ["S5a", "S5b", "S5c", "S5d"]

rule version_agreement:
    input:
        links=RESULTS / "crispri/cohorts/k562/observations.tsv.gz",
        edits=RESULTS / "sequence_edits/edit_effects/pooled_edits.tsv",
        script=SCRIPTS / "sequence_edits/version_agreement.py",
    output:
        [AGREE_OUT / f"{p}_{kind}.tsv" for p in AGREE_PANELS for kind in ["source_data", "statistics"]],
        AGREE_OUT / "provenance.json",
    shell:
        "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 {PY:q} {input.script:q} "
        "--links {input.links:q} --edits {input.edits:q} --out-dir {AGREE_OUT:q}"

rule version_agreement_render:
    input:
        tables=[AGREE_OUT / f"{p}_{kind}.tsv" for p in AGREE_PANELS for kind in ["source_data", "statistics"]],
        script=FIGURES / "supplementary/figure_s5/render_agreement.py",
        style=FIGURES / "_shared/style.py",
    output:
        [AGREE_FIG / f"{p}.{ext}" for p in AGREE_PANELS for ext in ["svg", "png"]],
    shell:
        "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 {PY:q} {input.script:q} "
        "--results {AGREE_OUT:q} --out-dir {AGREE_FIG:q}"

PAPER_STATISTICS += [AGREE_OUT / f"{p}_statistics.tsv" for p in AGREE_PANELS]
PAPER_FIGURES += [AGREE_FIG / f"{p}.{ext}" for p in AGREE_PANELS for ext in ["svg", "png"]]
