# CRISPRi enhancer-gene benchmark: Figure 1a-d, Supplementary Fig. S1,
# Figure 2b/2c and Supplementary Fig. S2a.
#
# Inputs are the CRISPRi release artifacts (resources/manifest_fragments/crispri.tsv).
# No rule here runs model inference. Bootstraps are single-threaded R processes;
# set crispri_auprc_iterations in config/local.yaml (or --config) to override the
# 10,000-iteration default for a quick check.

import shlex
import yaml

CRISPRI_CFG = smb_config.resolve(CFG.get("benchmarks", {}).get("crispri", "config/benchmarks/crispri.yaml"))
CRISPRI = smb_config.benchmark_config(CFG, "crispri")
CRISPRI_EX_CFG = (REPO / "config/benchmarks/crispri_example.yaml"
                  if CRISPRI_CFG.resolve() == (REPO / "config/benchmarks/crispri.yaml").resolve()
                  else CRISPRI_CFG)
CRISPRI_OUT = RESULTS / "crispri"
CRISPRI_ITER = int(config.get("crispri_auprc_iterations", CRISPRI["auprc"]["iterations"]))
CRISPRI_FS_ITER = int(config.get("crispri_feature_iterations", CRISPRI["feature_separation"]["iterations"]))
CRISPRI_R_ENV = (f"R_LIBS_USER={shlex.quote(R_LIBS)} " if R_LIBS else "") + "OMP_NUM_THREADS=1"
CRISPRI_R_LIBS_ARG = shlex.quote(R_LIBS)
CRISPRI_GROUPS = list(CRISPRI["distance_groups"])
CRISPRI_EXAMPLE = REPO / "resources" / "example" / "crispri"
CRISPRI_COMMON_CODE = [SCRIPTS / "common/__init__.py", SCRIPTS / "common/config.py",
                      SCRIPTS / "common/provenance.py"]


def crispri_analysis_code(*scripts, r_metrics=False):
    """Declare the code executed by an analysis, including its shared helpers."""
    paths = [SCRIPTS / "crispri" / name for name in scripts]
    paths += [SCRIPTS / "crispri/crispri_lib.py", *CRISPRI_COMMON_CODE]
    if r_metrics:
        paths += [SCRIPTS / "crispri/auprc_metrics.R", SCRIPTS / "common/load_crispr_comparison.R",
                  SCRIPTS / "common/vendor/crispr_comparison/crisprComparisonPlotFunctions.R",
                  SCRIPTS / "common/vendor/crispr_comparison/crisprComparisonBootstrapFunctions.R"]
    return paths


def crispri_ag2_inputs(cohort):
    return {"ag2_" + method: artifact("alphagenome2_crispri_scores_v1", f"{cohort}_{filename}.tsv.gz")
            for method, model, filename in [("gradient", "ag2_rna_gradient", "rna_gradient"),
                                             ("permutation", "ag2_permutation", "permutation")]
            if model in CRISPRI["predictors"]}


def crispri_ag2_args():
    return " ".join("--ag2-" + method + " {input.ag2_" + method + ":q}"
                    for method, model in [("gradient", "ag2_rna_gradient"), ("permutation", "ag2_permutation")]
                    if model in CRISPRI["predictors"])


def crispri_k562_inputs(root=None):
    """K562 cohort inputs: release artifacts, or example files with the same names."""
    def path(artifact_id, filename):
        return str(root / artifact_id / filename) if root else artifact(artifact_id, filename)

    return dict(
        benchmark=path("crispri_k562_benchmark_v1", "k562_crispri_benchmark.tsv.gz"),
        ag_gradient=path("alphagenome_crispri_k562_scores_v1", "rna_gradient_dual_window_1mb.tsv.gz"),
        ag_permutation=path("alphagenome_crispri_k562_scores_v1", "permutation_midpoint_10perm.tsv.gz"),
        cerberus_gradient=path("cerberus_crispri_scores_v1", "rna_gradient.tsv.gz"),
        cerberus_permutation=path("cerberus_crispri_scores_v1", "permutation.tsv.gz"),
        comparators=path("crispri_comparator_scores_v1", "k562_comparators.tsv.gz"),
        abc=path("crispri_comparator_scores_v1", "k562_abc_dnase_candidates.tsv.gz"),
        **({} if root else crispri_ag2_inputs("k562")),
    )


def crispri_cohort_command(extra=""):
    return (
        "{PY:q} {SCRIPTS:q}/crispri/build_k562_cohorts.py --config {input.config:q}"
        " --benchmark {input.benchmark:q} --ag-gradient {input.ag_gradient:q}"
        " --ag-permutation {input.ag_permutation:q} --cerberus-gradient {input.cerberus_gradient:q}"
        " --cerberus-permutation {input.cerberus_permutation:q} --comparators {input.comparators:q}"
        " --abc-dnase-candidates {input.abc:q} --outdir {params.outdir:q} --data-dir {DATA:q} " + extra
    )


rule crispri_k562_cohorts:
    input:
        **crispri_k562_inputs(),
        config=CRISPRI_CFG,
        code=crispri_analysis_code("build_k562_cohorts.py"),
    output:
        observations=CRISPRI_OUT / "cohorts/k562/observations.tsv.gz",
        counts=CRISPRI_OUT / "cohorts/k562/cohort_counts.tsv",
        metric_inputs=expand(str(CRISPRI_OUT / "cohorts/k562/metric_inputs/figure1_{group}.tsv"), group=CRISPRI_GROUPS),
    params:
        outdir=CRISPRI_OUT / "cohorts/k562",
    shell:
        crispri_cohort_command(crispri_ag2_args())


rule crispri_heldout_cohorts:
    input:
        benchmark=artifact("crispri_heldout_benchmark_v1", "heldout_crispri_benchmark.tsv.gz"),
        ag_gradient=artifact("alphagenome_crispri_heldout_scores_v1", "rna_gradient_dual_window_1mb.tsv.gz"),
        ag_permutation=artifact("alphagenome_crispri_heldout_scores_v1", "permutation_midpoint_10perm_tracks.tsv.gz"),
        tracks="resources/reference/crispri_heldout_permutation_tracks.tsv",
        **crispri_ag2_inputs("heldout"),
        cerberus_gradient=artifact("cerberus_crispri_scores_v1", "rna_gradient.tsv.gz"),
        cerberus_permutation=artifact("cerberus_crispri_scores_v1", "permutation.tsv.gz"),
        comparators=artifact("crispri_comparator_scores_v1", "heldout_comparators.tsv.gz"),
        config=CRISPRI_CFG,
        code=crispri_analysis_code("build_heldout_cohorts.py"),
    output:
        observations=CRISPRI_OUT / "cohorts/heldout/observations.tsv.gz",
        metric_inputs=expand(str(CRISPRI_OUT / "cohorts/heldout/metric_inputs/figure1d_{group}.tsv"), group=CRISPRI_GROUPS),
    params:
        outdir=CRISPRI_OUT / "cohorts/heldout",
    shell:
        ("{PY:q} {SCRIPTS:q}/crispri/build_heldout_cohorts.py --config {input.config:q} --benchmark {input.benchmark:q}"
        " --ag-gradient {input.ag_gradient:q} --ag-permutation {input.ag_permutation:q}"
        " " + crispri_ag2_args() +
        " --permutation-tracks {input.tracks:q} --cerberus-gradient {input.cerberus_gradient:q}"
        " --cerberus-permutation {input.cerberus_permutation:q} --comparators {input.comparators:q}"
        " --outdir {params.outdir:q} --data-dir {DATA:q}")


rule crispri_auprc_k562:
    input:
        rules.crispri_k562_cohorts.output.metric_inputs,
        config=CRISPRI_CFG,
        code=crispri_analysis_code("run_auprc.py", r_metrics=True),
    output:
        statistics=CRISPRI_OUT / "auprc/k562_figure1/statistics.tsv",
        pvalues=CRISPRI_OUT / "auprc/k562_figure1/pvalues.tsv",
        curves=CRISPRI_OUT / "auprc/k562_figure1/pr_curves.tsv",
    params:
        inputs=CRISPRI_OUT / "cohorts/k562/metric_inputs",
        outdir=CRISPRI_OUT / "auprc/k562_figure1",
    shell:
        "{CRISPRI_R_ENV} {PY:q} {SCRIPTS:q}/crispri/run_auprc.py --config {input.config:q}"
        " --metric-inputs {params.inputs:q} --cohort figure1 --groups {CRISPRI_GROUPS:q}"
        " --comparison-sets all=k562_all 100kb_plus=k562_100kb_plus --curves rocr"
        " --iterations {CRISPRI_ITER} --rscript {RSCRIPT:q} --r-libs {CRISPRI_R_LIBS_ARG}"
        " --outdir {params.outdir:q} --data-dir {DATA:q}"


rule crispri_auprc_heldout:
    input:
        rules.crispri_heldout_cohorts.output.metric_inputs,
        config=CRISPRI_CFG,
        code=crispri_analysis_code("run_auprc.py", r_metrics=True),
    output:
        statistics=CRISPRI_OUT / "auprc/heldout_figure1d/statistics.tsv",
        pvalues=CRISPRI_OUT / "auprc/heldout_figure1d/pvalues.tsv",
        curves=CRISPRI_OUT / "auprc/heldout_figure1d/pr_curves.tsv",
    params:
        inputs=CRISPRI_OUT / "cohorts/heldout/metric_inputs",
        outdir=CRISPRI_OUT / "auprc/heldout_figure1d",
    shell:
        "{CRISPRI_R_ENV} {PY:q} {SCRIPTS:q}/crispri/run_auprc.py --config {input.config:q}"
        " --metric-inputs {params.inputs:q} --cohort figure1d --groups {CRISPRI_GROUPS:q}"
        " --comparison-sets all=heldout_all --curves weighted --weighted"
        " --iterations {CRISPRI_ITER} --rscript {RSCRIPT:q} --r-libs {CRISPRI_R_LIBS_ARG}"
        " --outdir {params.outdir:q} --data-dir {DATA:q}"


rule crispri_context_comparisons:
    input:
        benchmark=artifact("crispri_k562_benchmark_v1", "k562_crispri_benchmark.tsv.gz"),
        scores=[artifact("alphagenome_crispri_k562_scores_v1", f) for f in [
            "permutation_midpoint_10perm.tsv.gz", "permutation_element_centered_10perm.tsv.gz",
            "rna_gradient_dual_window_1mb.tsv.gz", "rna_gradient_gene_centered_1mb.tsv.gz",
            "permutation_fixed_context.tsv.gz", "rna_gradient_dual_window_short_context.tsv.gz"]],
        config=CRISPRI_CFG,
        code=crispri_analysis_code("context_comparisons.py"),
    output:
        statistics=CRISPRI_OUT / "context_comparisons/statistics.tsv",
        points=expand(str(CRISPRI_OUT / "context_comparisons/{panel}_source_data.tsv.gz"), panel=["s1e", "s1f", "s1g", "s1h"]),
    params:
        scores=lambda wildcards, input: Path(input.scores[0]).parent,
        outdir=CRISPRI_OUT / "context_comparisons",
    shell:
        "{PY:q} {SCRIPTS:q}/crispri/context_comparisons.py --config {input.config:q} --benchmark {input.benchmark:q}"
        " --scores-dir {params.scores:q} --outdir {params.outdir:q} --data-dir {DATA:q}"


rule crispri_model_agreement:
    input:
        observations=rules.crispri_k562_cohorts.output.observations,
        config=CRISPRI_CFG,
        code=crispri_analysis_code("model_agreement.py"),
    output:
        CRISPRI_OUT / "model_agreement/statistics.tsv",
    params:
        outdir=CRISPRI_OUT / "model_agreement",
    shell:
        "{PY:q} {SCRIPTS:q}/crispri/model_agreement.py --config {input.config:q} --observations {input.observations:q}"
        " --outdir {params.outdir:q} --data-dir {DATA:q}"


rule crispri_feature_separation:
    input:
        observations=rules.crispri_k562_cohorts.output.observations,
        features=lambda w: artifact("crispri_k562_feature_table_v1",
                                    "dnase_features.tsv.gz" if w.analysis == "fig2c" else "extended_features.tsv.gz"),
        lococv=artifact("crispri_comparator_scores_v1", "k562_re2g_extended_lococv_crispr.tsv.gz"),
        config=CRISPRI_CFG,
        code=crispri_analysis_code("feature_separation.py"),
    output:
        stats=CRISPRI_OUT / "feature_separation/{analysis}/cliffs_delta_statistics.tsv",
        intervals=CRISPRI_OUT / "feature_separation/{analysis}/cliffs_delta_intervals.tsv",
        pvalues=CRISPRI_OUT / "feature_separation/{analysis}/pvalues.tsv",
        classification=CRISPRI_OUT / "feature_separation/{analysis}/classification_statistics.tsv",
        observed=CRISPRI_OUT / "feature_separation/{analysis}/crispri_cliffs_delta.tsv",
    wildcard_constraints:
        analysis="fig2c|s2a",
    params:
        outdir=lambda w: CRISPRI_OUT / f"feature_separation/{w.analysis}",
        lococv=lambda w, input: "--lococv " + shlex.quote(str(input.lococv)) if w.analysis == "s2a" else "",
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {SCRIPTS:q}/crispri/feature_separation.py --config {input.config:q}"
        " --analysis {wildcards.analysis} --observations {input.observations:q} --features {input.features:q}"
        " {params.lococv} --iterations {CRISPRI_FS_ITER} --outdir {params.outdir:q} --data-dir {DATA:q}"


CRISPRI_STATISTICS = [
    rules.crispri_auprc_k562.output.statistics,
    rules.crispri_auprc_heldout.output.statistics,
    rules.crispri_context_comparisons.output.statistics,
    rules.crispri_model_agreement.output[0],
    *expand(str(CRISPRI_OUT / "feature_separation/{analysis}/cliffs_delta_intervals.tsv"), analysis=["fig2c", "s2a"]),
]


rule crispri_verify:
    input:
        CRISPRI_STATISTICS,
        rules.crispri_k562_cohorts.output.observations,
        rules.crispri_heldout_cohorts.output.observations,
        rules.crispri_auprc_k562.output.pvalues,
        rules.crispri_auprc_k562.output.curves,
        rules.crispri_auprc_heldout.output.pvalues,
        rules.crispri_context_comparisons.output.points,
        expand(str(CRISPRI_OUT / "feature_separation/{analysis}/{table}.tsv"), analysis=["fig2c", "s2a"],
               table=["classification_statistics", "cliffs_delta_statistics"]),
        CRISPRI_OUT / "feature_separation/fig2c/pvalues.tsv",
        CRISPRI_OUT / "feature_separation/fig2c/crispri_cliffs_delta.tsv",
        reference_map=REPO / "config/release/crispri.yaml",
        references=lambda w: list(yaml.safe_load((REPO / "config/release/crispri.yaml").read_text())["source_data"]),
        code=crispri_analysis_code("verify_frozen.py"),
    output:
        CRISPRI_OUT / "verification/comparison.tsv",
    params:
        outdir=CRISPRI_OUT / "verification",
    shell:
        "{PY:q} {SCRIPTS:q}/crispri/verify_frozen.py --results {RESULTS:q} --outdir {params.outdir:q}"
        " --iterations {CRISPRI_ITER}"


rule crispri_render_figure_1:
    input:
        CRISPRI_STATISTICS[:2],
        rules.crispri_auprc_k562.output.curves,
        rules.crispri_auprc_k562.output.pvalues,
        rules.crispri_auprc_heldout.output.pvalues,
        "figures/figure_1/assets/crispri_1a_permutation_schematic.svg",
        script="figures/figure_1/render_crispri.py",
        style="figures/_shared/style.py",
        common=crispri_analysis_code(),
        config=CRISPRI_CFG,
    output:
        expand(str(RESULTS / "figures/figure_1/{panel}.{ext}"), panel=["1a", "1b1", "1b2", "1c", "1d", "1_key"], ext=["svg", "png"]),
    shell:
        "{PY:q} {FIGURES:q}/figure_1/render_crispri.py --results {RESULTS:q} --outdir {RESULTS:q}/figures/figure_1"
        " --benchmark-config {input.config:q}"


rule crispri_render_figure_s1:
    input:
        rules.crispri_auprc_heldout.output.statistics,
        rules.crispri_auprc_heldout.output.curves,
        rules.crispri_context_comparisons.output.statistics,
        rules.crispri_context_comparisons.output.points,
        "figures/supplementary/figure_s1/config.yaml",
        script="figures/supplementary/figure_s1/render.py",
        shared="figures/figure_1/render_crispri.py",
        style="figures/_shared/style.py",
        common=crispri_analysis_code(),
        benchmark_config=CRISPRI_CFG,
    output:
        expand(str(RESULTS / "figures/figure_s1/{panel}.{ext}"),
               panel=["s1a", "s1b", "s1c", "s1d", "s1_key", "s1e", "s1f", "s1g", "s1h", "figure_s1"], ext=["svg", "png"]),
    shell:
        "{PY:q} {FIGURES:q}/supplementary/figure_s1/render.py --results {RESULTS:q} --outdir {RESULTS:q}/figures/figure_s1"
        " --benchmark-config {input.benchmark_config:q}"


rule crispri_render_figure_2:
    input:
        rules.crispri_model_agreement.output[0],
        CRISPRI_OUT / "feature_separation/fig2c/pvalues.tsv",
        CRISPRI_OUT / "feature_separation/fig2c/crispri_cliffs_delta.tsv",
        CRISPRI_OUT / "feature_separation/fig2c/cliffs_delta_statistics.tsv",
        "resources/reference/crispri_feature_families.tsv",
        CRISPRI_OUT / "feature_separation/fig2c/cliffs_delta_intervals.tsv",
        CRISPRI_OUT / "feature_separation/fig2c/classification_statistics.tsv",
        script="figures/figure_2/render_crispri.py",
        style="figures/_shared/style.py",
        common=crispri_analysis_code(),
        config=CRISPRI_CFG,
    output:
        expand(str(RESULTS / "figures/figure_2/{panel}.{ext}"), panel=["2b", "2c"], ext=["svg", "png"]),
    shell:
        "{PY:q} {FIGURES:q}/figure_2/render_crispri.py --results {RESULTS:q} --outdir {RESULTS:q}/figures/figure_2"
        " --benchmark-config {input.config:q}"


rule crispri_render_figure_s2:
    input:
        CRISPRI_OUT / "feature_separation/s2a/cliffs_delta_intervals.tsv",
        CRISPRI_OUT / "feature_separation/s2a/crispri_cliffs_delta.tsv",
        "resources/reference/crispri_feature_families.tsv",
        CRISPRI_OUT / "feature_separation/s2a/classification_statistics.tsv",
        script="figures/supplementary/figure_s2/render_crispri.py",
        shared="figures/figure_2/render_crispri.py",
        style="figures/_shared/style.py",
        common=crispri_analysis_code(),
        config=CRISPRI_CFG,
    output:
        expand(str(RESULTS / "figures/figure_s2/s2a.{ext}"), ext=["svg", "png"]),
    shell:
        "{PY:q} {FIGURES:q}/supplementary/figure_s2/render_crispri.py --results {RESULTS:q} --outdir {RESULTS:q}/figures/figure_s2"
        " --benchmark-config {input.config:q}"


# Small runnable example: real K562 links from resources/example/crispri, all
# nine predictors, cohort selection, AUPRC with a 200-iteration bootstrap and
# one rendered PR panel. Expected outputs: tests/expected/crispri/.
CRISPRI_EX_OUT = RESULTS / "example" / "crispri"


rule crispri_example_cohorts:
    input:
        **crispri_k562_inputs(CRISPRI_EXAMPLE),
        config=CRISPRI_EX_CFG,
        code=crispri_analysis_code("build_k562_cohorts.py"),
    output:
        observations=CRISPRI_EX_OUT / "cohorts/k562/observations.tsv.gz",
        counts=CRISPRI_EX_OUT / "cohorts/k562/cohort_counts.tsv",
        metric_inputs=CRISPRI_EX_OUT / "cohorts/k562/metric_inputs/figure1_all.tsv",
    params:
        outdir=CRISPRI_EX_OUT / "cohorts/k562",
    shell:
        crispri_cohort_command("--skip-expected")


rule crispri_example_auprc:
    input:
        rules.crispri_example_cohorts.output.metric_inputs,
        config=CRISPRI_EX_CFG,
        code=crispri_analysis_code("run_auprc.py", r_metrics=True),
    output:
        statistics=CRISPRI_EX_OUT / "auprc/k562_figure1/statistics.tsv",
        pvalues=CRISPRI_EX_OUT / "auprc/k562_figure1/pvalues.tsv",
        curves=CRISPRI_EX_OUT / "auprc/k562_figure1/pr_curves.tsv",
    params:
        inputs=CRISPRI_EX_OUT / "cohorts/k562/metric_inputs",
        outdir=CRISPRI_EX_OUT / "auprc/k562_figure1",
        iterations=CRISPRI["example"]["iterations"],
    shell:
        "{CRISPRI_R_ENV} {PY:q} {SCRIPTS:q}/crispri/run_auprc.py --config {input.config:q}"
        " --metric-inputs {params.inputs:q} --cohort figure1 --groups all --comparison-sets all=k562_all"
        " --curves rocr --iterations {params.iterations} --rscript {RSCRIPT:q} --r-libs {CRISPRI_R_LIBS_ARG}"
        " --outdir {params.outdir:q}"


rule crispri_example_render:
    input:
        rules.crispri_example_auprc.output,
        script="figures/figure_1/render_crispri.py",
        style="figures/_shared/style.py",
        common=crispri_analysis_code(),
        config=CRISPRI_EX_CFG,
    output:
        expand(str(RESULTS / "example/figures/figure_1/1b2.{ext}"), ext=["svg", "png"]),
    shell:
        "{PY:q} {FIGURES:q}/figure_1/render_crispri.py --results {RESULTS:q}/example --panels 1b2"
        " --outdir {RESULTS:q}/example/figures/figure_1"
        " --benchmark-config {input.config:q}"


rule crispri_example_check:
    input:
        statistics=rules.crispri_example_auprc.output.statistics,
        pvalues=rules.crispri_example_auprc.output.pvalues,
        counts=rules.crispri_example_cohorts.output.counts,
        expected_statistics="tests/expected/crispri/example_statistics.tsv",
        expected_pvalues="tests/expected/crispri/example_pvalues.tsv",
        expected_counts="tests/expected/crispri/example_cohort_counts.tsv",
        script=SCRIPTS / "crispri/check_example.py",
    output:
        touch(CRISPRI_EX_OUT / "example_check.ok"),
    shell:
        "{PY:q} {SCRIPTS:q}/crispri/check_example.py --statistics {input.statistics:q} --pvalues {input.pvalues:q}"
        " --counts {input.counts:q} --expected-statistics {input.expected_statistics:q}"
        " --expected-pvalues {input.expected_pvalues:q} --expected-counts {input.expected_counts:q}"


EXAMPLE += [
    *rules.crispri_example_render.output,
    rules.crispri_example_check.output[0],
]
PAPER_STATISTICS += [*CRISPRI_STATISTICS, rules.crispri_verify.output[0]]
PAPER_FIGURES += [
    *rules.crispri_render_figure_1.output,
    *rules.crispri_render_figure_s1.output,
    *rules.crispri_render_figure_2.output,
    *rules.crispri_render_figure_s2.output,
]
