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


# --- AlphaGenome 2 manuscript preset -------------------------------------------
# Opt-in hosted-API route that reproduces ag2_prime_editing_v1 (research Task 15,
# docs/benchmarks/sequence_edits.md#ag2-and-version-agreement): the AG1 inputs,
# THP-1 CAGE (thp1) and CD14 RNA (cd14) calls with the deposited request tracks,
# and the Task 15 reduction. Keys come from alphagenome2.api_key_files or
# SMB_ALPHAGENOME2_API_KEYS (scoring.smk); never an input of a publication target.
SE_AG2_LABELS = ["thp1", "cd14"]


rule inference_sequence_edits_ag2_prepare:
    input:
        obs=[artifact(SE_OBS, f) for f in ["variant_effects_alleles.tsv", "swap_seq_constructs.tsv"]],
        runs=artifact(SE_PRED, "inference_runs.json"),
        tracks=lambda w: artifact(SE_AG2, f"{w.study}_selected_tracks.tsv"),
        fasta=lambda w: CFG.get("reference", {}).get("hg38_fasta", "UNRESOLVED"),
        annotation=SE_ANNOTATION,
        code=[SE_SCRIPTS / "prepare_inference.py", SE_SCRIPTS / "native_sequence.py"],
    output:
        manifest=SE_INFERENCE / "prepared/{study}_ag2/manifest.json",
        associations=SE_INFERENCE / "prepared/{study}_ag2/associations.json",
    wildcard_constraints:
        study="ve|swap",
    params:
        obs=artifact(SE_OBS, ""),
        out=lambda w: SE_INFERENCE / f"prepared/{w.study}_ag2",
    shell:
        "{PY:q} {SE_SCRIPTS:q}/prepare_inference.py --observations {params.obs:q} --runs {input.runs:q} "
        "--annotation {input.annotation:q} --fasta {input.fasta:q} --dataset {wildcards.study}_ag2 "
        "--ag2-tracks {input.tracks:q} --out-dir {params.out:q}"


rule inference_sequence_edits_ag2_calls:
    input:
        manifest=rules.inference_sequence_edits_ag2_prepare.output.manifest,
        script=SE_SCRIPTS / "ag2_profiles.py",
    output:
        SE_INFERENCE / "profiles/{study}_ag2/complete_{label}.json",
    wildcard_constraints:
        study="ve|swap", label="|".join(SE_AG2_LABELS),
    params:
        out=lambda w: SE_INFERENCE / f"profiles/{w.study}_ag2",
        key_files=AG2_KEY_FLAGS,
    resources:
        mem_mb=16384, runtime=240,
    shell:
        "{SCORE_ENV} {AG2_PY} {input.script:q} --manifest {input.manifest:q} --label {wildcards.label} "
        "{params.key_files} --output-dir {params.out:q}"


rule inference_sequence_edits_ag2_reduce:
    input:
        manifest=rules.inference_sequence_edits_ag2_prepare.output.manifest,
        associations=rules.inference_sequence_edits_ag2_prepare.output.associations,
        calls=lambda w: [str(SE_INFERENCE / f"profiles/{w.study}_ag2/complete_{l}.json") for l in SE_AG2_LABELS],
        obs=[artifact(SE_OBS, f) for f in ["variant_effects_alleles.tsv", "swap_seq_constructs.tsv"]],
        tracks=lambda w: artifact(SE_AG2, f"{w.study}_selected_tracks.tsv"),
        annotation=SE_ANNOTATION,
        config=SE_CFG,
        code=[SE_SCRIPTS / "reduce_profiles.py", SE_SCRIPTS / "seqedits.py"],
    output:
        SE_INFERENCE / "reduced/{study}_ag2/member_sums.parquet",
    wildcard_constraints:
        study="ve|swap",
    params:
        profiles=lambda w: SE_INFERENCE / f"profiles/{w.study}_ag2",
        obs=artifact(SE_OBS, ""),
        out=lambda w: SE_INFERENCE / f"reduced/{w.study}_ag2",
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {SE_SCRIPTS:q}/reduce_profiles.py --manifest {input.manifest:q} "
        "--associations {input.associations:q} --profiles {params.profiles:q} --observations {params.obs:q} "
        "--annotation {input.annotation:q} --config {input.config:q} --selected-tracks {input.tracks:q} "
        "--out-dir {params.out:q}"


# --- User sequence-edit sets ------------------------------------------------------
# Opt-in scoring of new sequence edits with the manuscript's AG1, Cerberus and AG2
# methods and the RNA readout (docs/scoring_new_edits.md). Edit sets are the
# edit_cohorts section of the cohort file named by scoring.cohorts; outputs stay
# under results/predictions/sequence_edits/cohorts/<name>/ and never feed
# paper_statistics, paper_figures, deposited_statistics or example.
import json
from sequence_edits import edit_cohorts as se_cohorts

EDIT_COHORTS = se_cohorts.load(smb_config.resolve(COHORT_FILE)) if COHORT_FILE else {}
EDIT_SCORE = RESULTS / "predictions/sequence_edits/cohorts"
EDIT_DIR_MODEL = {d: m for m, d in se_cohorts.MODEL_DIRS.items()}
EDIT_CERBERUS_TABLE = REPO / "resources/reference/scoring/cerberus_rna_tracks.tsv"
EDIT_CODE = [SE_SCRIPTS / "edit_cohorts.py", SE_SCRIPTS / "native_sequence.py", SE_SCRIPTS / "seqedits.py"]


def edit_pattern(*models, conditioned=False):
    """Wildcard regex of edit sets with any of ``models`` (all if none)."""
    names = [n for n, c in EDIT_COHORTS.items() if (not models or set(models) & set(c.models))
             and (not conditioned or (c.ag2 is not None and c.ag2.conditioned))]
    return "|".join(re.escape(n) for n in names) or "(?!)"


def edit_model(wildcards):
    """The model section of the ``modeldir`` wildcard; an error if the set lacks it."""
    model = EDIT_DIR_MODEL[wildcards.modeldir]
    if model not in EDIT_COHORTS[wildcards.cohort].models:
        raise ValueError(f"Edit set {wildcards.cohort} does not request {model}_rna")
    return model


def edit_track_flags(wildcards):
    cohort, model = EDIT_COHORTS[wildcards.cohort], edit_model(wildcards)
    if model == "ag2":
        settings = json.dumps(cohort.ag2.as_dict(), sort_keys=True)
        return f"--model ag2 --ag2-settings {shlex.quote(settings)}"
    section = getattr(cohort, model)
    rule_text = section.tracks if isinstance(section.tracks, str) else ",".join(map(str, section.tracks))
    if model == "ag1":
        return (f"--model ag1 --metadata {shlex.quote(AG_METADATA_HUMAN)} "
                f"--ontology-curie {shlex.quote(section.ontology_curie)} --edit-tracks {rule_text}")
    flags = f"--model cerberus --metadata {shlex.quote(str(EDIT_CERBERUS_TABLE))}"
    if section.description:
        flags += f" --description {shlex.quote(section.description)}"
    if section.experiments:
        flags += f" --experiments {','.join(section.experiments)}"
    return flags + f" --edit-tracks {rule_text}"


def edit_track_inputs(wildcards):
    model = edit_model(wildcards)
    return {"ag1": [AG_METADATA_HUMAN], "cerberus": [str(EDIT_CERBERUS_TABLE)]}.get(model, [])


def edit_model_arguments(wildcards):
    model = se_cohorts.MANIFEST_MODELS[edit_model(wildcards)]
    if model == "ag2":
        return ""
    settings = CFG.get("sequence_edit_inference", {}).get(model, {})
    arguments = []
    for checkpoint in settings.get("checkpoints", []):
        arguments += ["--checkpoint", str(checkpoint)]
    if settings.get("params"):
        arguments += ["--params", str(settings["params"])]
    return " ".join(shlex.quote(v) for v in arguments)


def edit_ag2_arm(wildcards):
    cohort = EDIT_COHORTS[wildcards.cohort]
    if cohort.ag2 is None or wildcards.arm not in cohort.ag2.arms:
        raise ValueError(f"Edit set {wildcards.cohort} does not request the AG2 arm {wildcards.arm}")
    return wildcards.arm


def edit_ag2_conditioning(wildcards):
    root = EDIT_SCORE / wildcards.cohort / "alphagenome2/conditioning/cells.h5ad"
    return [str(root)] if wildcards.arm.startswith("cond_") else []


def edit_cohort_outputs(prepare_only):
    if not EDIT_COHORTS:
        raise ValueError("No user edit sets: add edit_cohorts to the cohort file named by "
                         "scoring.cohorts (template config/scoring/cohorts.example.yaml)")
    paths = []
    for name, cohort in EDIT_COHORTS.items():
        root = EDIT_SCORE / name
        paths.append(root / "inputs/edits.tsv")
        for model in cohort.models:
            directory = root / se_cohorts.MODEL_DIRS[model]
            paths += [directory / "tracks.json", directory / "prepared/manifest.json"]
            if model == "ag2" and cohort.ag2.conditioned:
                paths.append(directory / "conditioning/cells.h5ad")
            if prepare_only:
                continue
            if model == "ag2":
                paths += [directory / "reduced" / arm / "effects.tsv" for arm in cohort.ag2.arms]
            else:
                paths.append(directory / "reduced/effects.tsv")
    return [str(p) for p in paths]


rule prepare_edit_cohort_edits:
    input:
        edits=lambda w: str(smb_config.resolve(EDIT_COHORTS[w.cohort].edits)),
        fasta=scoring_reference("hg38_fasta"),
        annotation=scoring_reference("gencode_v46_annotation"),
        script=SE_SCRIPTS / "prepare_edits.py",
        code=[SCRIPTS / "scoring/pairs.py", SCRIPTS / "scoring/annotation.py"],
    output:
        edits=EDIT_SCORE / "{cohort}/inputs/edits.tsv",
        genes=EDIT_SCORE / "{cohort}/inputs/genes.json",
    wildcard_constraints:
        cohort=edit_pattern(),
    params:
        anchor=lambda w: EDIT_COHORTS[w.cohort].anchor,
    shell:
        "{SCORE_ENV} {PY} {input.script:q} --edits {input.edits:q} --fasta {input.fasta:q} "
        "--annotation {input.annotation:q} --anchor {params.anchor} --output {output.edits:q} "
        "--genes {output.genes:q}"


rule prepare_edit_cohort_tracks:
    input:
        metadata=edit_track_inputs,
        script=SCRIPTS / "scoring/select_tracks.py",
        code=[SE_SCRIPTS / "edit_cohorts.py", SCRIPTS / "scoring/alphagenome2/arms.py"],
    output:
        tracks=EDIT_SCORE / "{cohort}/{modeldir}/tracks.tsv",
        record=EDIT_SCORE / "{cohort}/{modeldir}/tracks.json",
    wildcard_constraints:
        cohort=edit_pattern(), modeldir="alphagenome|cerberus|alphagenome2",
    params:
        flags=edit_track_flags,
    shell:
        "{SCORE_ENV} {PY} {input.script:q} {params.flags} --output {output.tracks:q} "
        "--edit-output {output.record:q}"


rule prepare_edit_cohort_inputs:
    input:
        edits=EDIT_SCORE / "{cohort}/inputs/edits.tsv",
        genes=EDIT_SCORE / "{cohort}/inputs/genes.json",
        tracks=EDIT_SCORE / "{cohort}/{modeldir}/tracks.json",
        fasta=scoring_reference("hg38_fasta"),
        script=SE_SCRIPTS / "prepare_inference.py",
        code=EDIT_CODE,
    output:
        manifest=EDIT_SCORE / "{cohort}/{modeldir}/prepared/manifest.json",
        associations=EDIT_SCORE / "{cohort}/{modeldir}/prepared/associations.json",
    wildcard_constraints:
        cohort=edit_pattern(), modeldir="alphagenome|cerberus|alphagenome2",
    params:
        model=lambda w: se_cohorts.MANIFEST_MODELS[edit_model(w)],
        anchor=lambda w: EDIT_COHORTS[w.cohort].anchor,
        out=lambda w: EDIT_SCORE / w.cohort / w.modeldir / "prepared",
        models=edit_model_arguments,
    shell:
        "{SCORE_ENV} {PY} {input.script:q} --edits {input.edits:q} --genes {input.genes:q} "
        "--model {params.model} --edit-tracks {input.tracks:q} --cohort {wildcards.cohort} "
        "--anchor {params.anchor} --fasta {input.fasta:q} --out-dir {params.out:q} {params.models}"


rule inference_edit_cohort_profiles:
    input:
        manifest=EDIT_SCORE / "{cohort}/{modeldir}/prepared/manifest.json",
        script=SE_SCRIPTS / "score_profiles.py",
        code=[SE_SCRIPTS / "native_sequence.py", SE_SCRIPTS / "cerberus_backend.py"],
    output:
        EDIT_SCORE / "{cohort}/{modeldir}/profiles/complete.json",
    wildcard_constraints:
        cohort=edit_pattern("ag1", "cerberus"), modeldir="alphagenome|cerberus",
    resources:
        gpu=1,
    params:
        out=lambda w: EDIT_SCORE / w.cohort / w.modeldir / "profiles",
        python=lambda w: CFG.get("sequence_edit_inference", {}).get(
            se_cohorts.MANIFEST_MODELS[edit_model(w)], {}).get("python", PY),
    shell:
        "OMP_NUM_THREADS=1 {params.python:q} {input.script:q} --manifest {input.manifest:q} "
        "--output {params.out:q}"


rule inference_edit_cohort_reduce:
    input:
        manifest=EDIT_SCORE / "{cohort}/{modeldir}/prepared/manifest.json",
        associations=EDIT_SCORE / "{cohort}/{modeldir}/prepared/associations.json",
        complete=EDIT_SCORE / "{cohort}/{modeldir}/profiles/complete.json",
        edits=EDIT_SCORE / "{cohort}/inputs/edits.tsv",
        script=SE_SCRIPTS / "reduce_profiles.py",
        code=[SE_SCRIPTS / "seqedits.py", SE_SCRIPTS / "verify_reduction.py"],
    output:
        EDIT_SCORE / "{cohort}/{modeldir}/reduced/effects.tsv",
    wildcard_constraints:
        cohort=edit_pattern("ag1", "cerberus"), modeldir="alphagenome|cerberus",
    params:
        profiles=lambda w: EDIT_SCORE / w.cohort / w.modeldir / "profiles",
        out=lambda w: EDIT_SCORE / w.cohort / w.modeldir / "reduced",
        model=edit_model,
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {input.script:q} --manifest {input.manifest:q} "
        "--associations {input.associations:q} --profiles {params.profiles:q} --edits {input.edits:q} "
        "--out-dir {params.out:q}"


rule prepare_edit_cohort_ag2_conditioning:
    input:
        anndata=lambda w: str(smb_config.resolve(EDIT_COHORTS[w.cohort].ag2.conditioning.anndata)),
        barcodes=lambda w: ([str(smb_config.resolve(EDIT_COHORTS[w.cohort].ag2.conditioning.cells[1]))]
                            if EDIT_COHORTS[w.cohort].ag2.conditioning.cells != "all"
                            and EDIT_COHORTS[w.cohort].ag2.conditioning.cells[0] == "barcodes" else []),
        annotation=scoring_reference("gencode_v46_annotation"),
        script=SCRIPTS / "scoring/alphagenome2_conditioning.py",
        code=AG2_SCRIPTS / "conditioning.py",
    output:
        EDIT_SCORE / "{cohort}/alphagenome2/conditioning/cells.h5ad",
    wildcard_constraints:
        cohort=edit_pattern("ag2", conditioned=True),
    params:
        cells=lambda w: shlex.quote(json.dumps({"barcodes": str(smb_config.resolve(
            EDIT_COHORTS[w.cohort].ag2.conditioning.cells[1]))})
            if EDIT_COHORTS[w.cohort].ag2.conditioning.cells != "all"
            and EDIT_COHORTS[w.cohort].ag2.conditioning.cells[0] == "barcodes"
            else EDIT_COHORTS[w.cohort].ag2.conditioning.cells_json()),
        options=lambda w: " ".join(
            [f"--name {shlex.quote(EDIT_COHORTS[w.cohort].ag2.conditioning.name)}"]
            + ([f"--layer {shlex.quote(EDIT_COHORTS[w.cohort].ag2.conditioning.layer)}"]
               if EDIT_COHORTS[w.cohort].ag2.conditioning.layer else [])
            + ([f"--gene-ids {shlex.quote(EDIT_COHORTS[w.cohort].ag2.conditioning.gene_ids)}"]
               if EDIT_COHORTS[w.cohort].ag2.conditioning.gene_ids else [])),
    shell:
        "{SCORE_ENV} {AG2_PY} {input.script:q} --anndata {input.anndata:q} --cells {params.cells} "
        "{params.options} --annotation {input.annotation:q} --output {output:q}"


rule inference_edit_cohort_ag2_calls:
    input:
        manifest=EDIT_SCORE / "{cohort}/alphagenome2/prepared/manifest.json",
        conditioning=edit_ag2_conditioning,
        script=SE_SCRIPTS / "ag2_profiles.py",
    output:
        EDIT_SCORE / "{cohort}/alphagenome2/profiles/complete_{arm}.json",
    wildcard_constraints:
        cohort=edit_pattern("ag2"), arm="|".join(se_cohorts.AG2_ARMS),
    params:
        arm=edit_ag2_arm,
        out=lambda w: EDIT_SCORE / w.cohort / "alphagenome2/profiles",
        conditioning=lambda w, input: ("--conditioning " + shlex.quote(input.conditioning[0])
                                       if input.conditioning else ""),
        key_files=AG2_KEY_FLAGS,
    resources:
        mem_mb=16384, runtime=240,
    shell:
        "{SCORE_ENV} {AG2_PY} {input.script:q} --manifest {input.manifest:q} --label {params.arm} "
        "{params.conditioning} {params.key_files} --output-dir {params.out:q}"


rule inference_edit_cohort_ag2_reduce:
    input:
        manifest=EDIT_SCORE / "{cohort}/alphagenome2/prepared/manifest.json",
        associations=EDIT_SCORE / "{cohort}/alphagenome2/prepared/associations.json",
        complete=EDIT_SCORE / "{cohort}/alphagenome2/profiles/complete_{arm}.json",
        edits=EDIT_SCORE / "{cohort}/inputs/edits.tsv",
        script=SE_SCRIPTS / "reduce_profiles.py",
        code=[SE_SCRIPTS / "seqedits.py"],
    output:
        EDIT_SCORE / "{cohort}/alphagenome2/reduced/{arm}/effects.tsv",
    wildcard_constraints:
        cohort=edit_pattern("ag2"), arm="|".join(se_cohorts.AG2_ARMS),
    params:
        arm=edit_ag2_arm,
        profiles=lambda w: EDIT_SCORE / w.cohort / "alphagenome2/profiles",
        out=lambda w: EDIT_SCORE / w.cohort / "alphagenome2/reduced" / w.arm,
    shell:
        "OMP_NUM_THREADS=1 {PY:q} {input.script:q} --manifest {input.manifest:q} "
        "--associations {input.associations:q} --profiles {params.profiles:q} --edits {input.edits:q} "
        "--label {params.arm} --out-dir {params.out:q}"


rule prepare_edit_cohorts:
    input:
        lambda w: edit_cohort_outputs(prepare_only=True),


rule inference_edit_cohorts:
    input:
        lambda w: edit_cohort_outputs(prepare_only=False),
