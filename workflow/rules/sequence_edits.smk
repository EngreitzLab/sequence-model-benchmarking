# Sequence-edit benchmark (Figure 1e-i). See docs/benchmarks/sequence_edits.md.
# Inputs are the released artifacts sequence_edits_observations_v1 and
# sequence_edits_predictions_v1; no rule here runs model inference.

import shlex

SE_CFG = smb_config.resolve(CFG.get("benchmarks", {}).get("sequence_edits", "config/benchmarks/sequence_edits.yaml"))
SE_SPEC = smb_config.benchmark_config(CFG, "sequence_edits")
SE_ANNOTATION = "resources/reference/sequence_edits_ppif_annotation.json"
SE_OBS = SE_SPEC["artifacts"]["observations"]
SE_PRED = SE_SPEC["artifacts"]["predictions"]
SE_AG2 = SE_SPEC["artifacts"]["ag2_predictions"]
SE_CROPS = SE_SPEC["artifacts"]["profile_crops"]
SE_OUT = RESULTS / "sequence_edits"
SE_SCRIPTS = SCRIPTS / "sequence_edits"
SE_FIG = RESULTS / "figures" / "figure_1"
SE_R_ENV = (f"R_LIBS_USER={shlex.quote(R_LIBS)} " if R_LIBS else "") + "OMP_NUM_THREADS=1"
SE_OBS_FILES = ["variant_effects_table_s3.tsv", "variant_effects_igvf_measurements.tsv",
                "variant_effects_alleles.tsv", "swap_seq_edit_effects.tsv",
                "swap_seq_barcode_measurements.tsv.gz", "swap_seq_model_table.tsv",
                "swap_seq_constructs.tsv"]


rule sequence_edits_construct_effects:
    input:
        members=[artifact(SE_PRED, "member_sums.tsv.gz"),
                 artifact(SE_AG2, "ve_member_sums.parquet"),
                 artifact(SE_AG2, "swap_member_sums.parquet")],
        config=SE_CFG,
        code=[SE_SCRIPTS / "construct_effects.py", SE_SCRIPTS / "seqedits.py"],
    output:
        SE_OUT / "construct_effects" / "construct_effects.tsv",
        SE_OUT / "construct_effects" / "provenance.json",
    params:
        out=SE_OUT / "construct_effects",
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {SE_SCRIPTS:q}/construct_effects.py --member-sums {input.members:q} "
        "--config {input.config:q} --out-dir {params.out:q} --data-dir {DATA:q}"


rule sequence_edits_swap_weights:
    input:
        measurements=artifact(SE_OBS, "swap_seq_barcode_measurements.tsv.gz"),
        effects=artifact(SE_OBS, "swap_seq_edit_effects.tsv"),
        model_table=artifact(SE_OBS, "swap_seq_model_table.tsv"),
        config=SE_CFG,
        code=[SE_SCRIPTS / "swap_weights.py", SE_SCRIPTS / "seqedits.py"],
    output:
        SE_OUT / "swap_weights" / "construct_weights.tsv",
        SE_OUT / "swap_weights" / "measurement_weights.tsv",
        SE_OUT / "swap_weights" / "endpoint_verification.tsv",
        SE_OUT / "swap_weights" / "provenance.json",
    params:
        out=SE_OUT / "swap_weights",
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {SE_SCRIPTS:q}/swap_weights.py --measurements {input.measurements:q} "
        "--edit-effects {input.effects:q} --model-table {input.model_table:q} --config {input.config:q} "
        "--out-dir {params.out:q} --data-dir {DATA:q}"


rule sequence_edits_edit_effects:
    input:
        obs=[artifact(SE_OBS, f) for f in SE_OBS_FILES],
        constructs=SE_OUT / "construct_effects" / "construct_effects.tsv",
        weights=SE_OUT / "swap_weights" / "construct_weights.tsv",
        annotation=SE_ANNOTATION,
        config=SE_CFG,
        code=[SE_SCRIPTS / "edit_effects.py", SE_SCRIPTS / "seqedits.py"],
    output:
        **{name: SE_OUT / "edit_effects" / f"{name}.tsv" for name in [
            "variant_effects_edits", "swap_seq_edits", "pooled_edits", "edit_scores",
            "excluded_construct_predictions", "construct_mask_overlap"]},
        provenance=SE_OUT / "edit_effects" / "provenance.json",
    params:
        obs=artifact(SE_OBS, ""),
        out=SE_OUT / "edit_effects",
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {SE_SCRIPTS:q}/edit_effects.py --observations {params.obs:q} "
        "--construct-effects {input.constructs:q} --construct-weights {input.weights:q} "
        "--annotation {input.annotation:q} --config {input.config:q} --out-dir {params.out:q} --data-dir {DATA:q}"


rule sequence_edits_statistics:
    input:
        SE_OUT / "edit_effects" / "variant_effects_edits.tsv",
        SE_OUT / "edit_effects" / "swap_seq_edits.tsv",
        SE_OUT / "edit_effects" / "pooled_edits.tsv",
        config=SE_CFG,
        code=[SE_SCRIPTS / "agreement_statistics.py", SE_SCRIPTS / "seqedits.py"],
    output:
        SE_OUT / "statistics" / "statistics.tsv",
        SE_OUT / "statistics" / "provenance.json",
    params:
        edits=SE_OUT / "edit_effects",
        out=SE_OUT / "statistics",
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {SE_SCRIPTS:q}/agreement_statistics.py --edit-dir {params.edits:q} "
        "--config {input.config:q} --out-dir {params.out:q}"


rule sequence_edits_distance_contrasts:
    input:
        pooled=SE_OUT / "edit_effects" / "pooled_edits.tsv",
        stats=SE_OUT / "statistics" / "statistics.tsv",
        script=SE_SCRIPTS / "distance_contrasts.R",
        config=SE_CFG,
    output:
        pvalues=SE_OUT / "distance_contrasts" / "pvalues.tsv",
        draws=SE_OUT / "distance_contrasts" / "delta_draws.tsv",
        versions=SE_OUT / "distance_contrasts" / "versions.tsv",
        provenance=SE_OUT / "distance_contrasts" / "provenance.json",
    params:
        out=SE_OUT / "distance_contrasts",
        iterations=SE_SPEC["contrasts"]["bootstrap_iterations"],
        seed=SE_SPEC["contrasts"]["seed"],
        series=",".join(SE_SPEC["contrasts"]["series"]),
        panels=",".join(SE_SPEC["contrasts"]["panels"]),
    shell:
        "{SE_R_ENV} {RSCRIPT:q} {input.script:q} --pooled {input.pooled:q} --statistics {input.stats:q} "
        "--out-dir {params.out:q} --iterations {params.iterations} --seed {params.seed} "
        "--series {params.series} --panels {params.panels} && "
        "{PY:q} {SE_SCRIPTS:q}/record_provenance.py --out-dir {params.out:q} --step sequence_edits_distance_contrasts "
        "--input pooled={input.pooled:q} --input statistics={input.stats:q} --input config={input.config:q} "
        "--output pvalues={output.pvalues:q} --output delta_draws={output.draws:q} --output versions={output.versions:q} "
        "--code {input.script:q} --param iterations={params.iterations} --param seed={params.seed} "
        "--param series={params.series} --param correction=BH --param strata=distance_group --param unit=edit"


rule sequence_edits_marginal_densities:
    input:
        pooled=SE_OUT / "edit_effects" / "pooled_edits.tsv",
        config=SE_CFG,
        code=[SE_SCRIPTS / "marginal_densities.py", SE_SCRIPTS / "seqedits.py"],
    output:
        SE_OUT / "marginal_densities" / "density_curves.tsv",
        SE_OUT / "marginal_densities" / "density_settings.json",
        SE_OUT / "marginal_densities" / "provenance.json",
    params:
        out=SE_OUT / "marginal_densities",
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {SE_SCRIPTS:q}/marginal_densities.py --pooled {input.pooled:q} "
        "--config {input.config:q} --out-dir {params.out:q}"


# Optional: re-run the profile reduction on the released crops. Requires the
# sequence_edits_profile_crops_v1 artifact; not part of paper_statistics.
rule sequence_edits_verify_reduction:
    input:
        crops=artifact(SE_CROPS, "profile_crops.npz"),
        index=artifact(SE_CROPS, "profile_crops_index.tsv"),
        members=artifact(SE_PRED, "member_sums.tsv.gz"),
        runs=artifact(SE_PRED, "inference_runs.json"),
        assoc=artifact(SE_PRED, "associations.tsv.gz"),
        obs=[artifact(SE_OBS, f) for f in ["variant_effects_alleles.tsv", "swap_seq_constructs.tsv"]],
        annotation=SE_ANNOTATION,
        config=SE_CFG,
    output:
        SE_OUT / "reduction_check" / "reduction_check.tsv",
    params:
        crops=artifact(SE_CROPS, ""),
        pred=artifact(SE_PRED, ""),
        obs=artifact(SE_OBS, ""),
        out=SE_OUT / "reduction_check",
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {SE_SCRIPTS:q}/verify_reduction.py --crops {params.crops:q} --predictions {params.pred:q} "
        "--observations {params.obs:q} --annotation {input.annotation:q} --config {input.config:q} --out-dir {params.out:q}"


rule sequence_edits_render:
    input:
        SE_OUT / "edit_effects" / "pooled_edits.tsv",
        SE_OUT / "statistics" / "statistics.tsv",
        SE_OUT / "marginal_densities" / "density_curves.tsv",
        SE_OUT / "marginal_densities" / "density_settings.json",
        script=FIGURES / "figure_1" / "render_sequence_edits.py",
        style=FIGURES / "_shared" / "style.py",
    output:
        [SE_FIG / f"{panel}.{ext}" for panel in ["1e", "1f", "1g", "1h", "1i"] for ext in ["svg", "png"]],
        SE_FIG / "sequence_edits_render.json",
    params:
        results=SE_OUT,
        out=SE_FIG,
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {input.script:q} --results {params.results:q} --out-dir {params.out:q}"


PAPER_STATISTICS += [
    SE_OUT / "statistics" / "statistics.tsv",
    SE_OUT / "distance_contrasts" / "pvalues.tsv",
    SE_OUT / "swap_weights" / "endpoint_verification.tsv",
]
PAPER_FIGURES += [SE_FIG / f"{panel}.{ext}" for panel in ["1e", "1f", "1g", "1h", "1i"] for ext in ["svg", "png"]]


# These targets are opt-in and have no dependency edge into publication targets.
SE_INFERENCE = RESULTS / "inference" / "sequence_edits"


def sequence_edits_model_arguments(wildcards):
    settings = CFG.get("sequence_edit_inference", {}).get(wildcards.model, {})
    arguments = []
    for checkpoint in settings.get("checkpoints", []):
        arguments += ["--checkpoint", str(checkpoint)]
    if settings.get("params"):
        arguments += ["--params", str(settings["params"])]
    return " ".join(shlex.quote(v) for v in arguments)


rule inference_sequence_edits_prepare:
    input:
        obs=[artifact(SE_OBS, f) for f in ["variant_effects_alleles.tsv", "swap_seq_constructs.tsv"]],
        runs=artifact(SE_PRED, "inference_runs.json"),
        fasta=lambda w: CFG.get("reference", {}).get("hg38_fasta", "UNRESOLVED"),
        annotation=SE_ANNOTATION,
    output:
        manifest=SE_INFERENCE / "prepared/{study}_{model}/manifest.json",
        associations=SE_INFERENCE / "prepared/{study}_{model}/associations.json",
    wildcard_constraints:
        study="ve|swap", model="ag|cerberus|borzoi|enformer",
    params:
        obs=artifact(SE_OBS, ""),
        out=lambda w: SE_INFERENCE / f"prepared/{w.study}_{w.model}",
        models=sequence_edits_model_arguments,
    shell:
        "{PY:q} {SE_SCRIPTS:q}/prepare_inference.py --observations {params.obs:q} --runs {input.runs:q} "
        "--annotation {input.annotation:q} --fasta {input.fasta:q} --dataset {wildcards.study}_{wildcards.model} "
        "--out-dir {params.out:q} {params.models}"


rule inference_sequence_edits_profiles:
    input:
        manifest=rules.inference_sequence_edits_prepare.output.manifest,
    output:
        complete=SE_INFERENCE / "profiles/{study}_{model}/complete.json",
    resources:
        gpu=1,
    params:
        out=lambda w: SE_INFERENCE / f"profiles/{w.study}_{w.model}",
        python=lambda w: CFG.get("sequence_edit_inference", {}).get(w.model, {}).get("python", PY),
    shell:
        "OMP_NUM_THREADS=1 {params.python:q} {SE_SCRIPTS:q}/score_profiles.py --manifest {input.manifest:q} --output {params.out:q}"


rule inference_sequence_edits_reduce:
    input:
        manifest=rules.inference_sequence_edits_prepare.output.manifest,
        associations=rules.inference_sequence_edits_prepare.output.associations,
        complete=rules.inference_sequence_edits_profiles.output.complete,
        obs=[artifact(SE_OBS, f) for f in ["variant_effects_alleles.tsv", "swap_seq_constructs.tsv"]],
        annotation=SE_ANNOTATION,
        config=SE_CFG,
    output:
        SE_INFERENCE / "reduced/{study}_{model}/member_sums.tsv.gz",
    params:
        profiles=lambda w: SE_INFERENCE / f"profiles/{w.study}_{w.model}",
        obs=artifact(SE_OBS, ""),
        out=lambda w: SE_INFERENCE / f"reduced/{w.study}_{w.model}",
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {SE_SCRIPTS:q}/reduce_profiles.py --manifest {input.manifest:q} "
        "--associations {input.associations:q} --profiles {params.profiles:q} --observations {params.obs:q} "
        "--annotation {input.annotation:q} --config {input.config:q} --out-dir {params.out:q}"
