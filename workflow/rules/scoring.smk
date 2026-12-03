# Opt-in CRISPRi model inference; never a dependency of a paper target.
import yaml
import shlex
SCORE = RESULTS / "predictions/scoring"
SCORING_CONFIG = str(REPO / "config/scoring/runs.yaml")
SCORING_ROUTES = yaml.safe_load(Path(SCORING_CONFIG).read_text())
SCORING_REF = CFG.get("reference", {})
SCORING_WEIGHTS = CFG.get("checkpoints", {})
SCORING_PY = CFG.get("software", {}).get("inference_python", PY)
# Cerberus GPU command prefix (interpreter, or e.g. an Apptainer exec of the
# validated runtime; workflow/envs/cerberus.md). Unset: the inference interpreter.
CERBERUS_COMMAND = CFG.get("software", {}).get("cerberus_command") or SCORING_PY
SCORE_ENV = "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1"
# Pinned scorer settings shared by the manuscript routes and user cohorts.
AG_PERMUTATION_PINNED = "--n-permutations 10 --permute-width 2000 --seed 42 --permute-batch-size 2"
AG_GRADIENT_PINNED = "--dual-window-padding 5000 --gradient-checkpointing"
AG_COHORT_CONTEXT = 1048576


def scoring_reference(key):
    return str(smb_config.resolve(SCORING_REF.get(key, f"UNRESOLVED_{key}")))


def scoring_pairs(cohort):
    return str(SCORE / "inputs" / f"{cohort}.tsv")


rule scoring_prepare_primary_pairs:
    input:
        artifact("crispri_k562_benchmark_v1", "k562_crispri_benchmark.tsv.gz"),
    output:
        SCORE / "inputs/primary_K562.tsv",
    shell:
        "{SCORE_ENV} {PY} {SCRIPTS}/scoring/prepare_crispri_pairs.py --benchmark {input:q} --output {output:q}"


rule scoring_prepare_heldout_pairs:
    input:
        artifact("crispri_heldout_benchmark_v1", "heldout_crispri_benchmark.tsv.gz"),
    output:
        [str(SCORE / "inputs" / f"heldout_{cell}.tsv") for cell in ["GM12878", "HCT116", "Jurkat", "WTC11"]],
    shell:
        "{SCORE_ENV} {PY} {SCRIPTS}/scoring/prepare_crispri_pairs.py --benchmark {input:q} --split-cell-type --output {SCORE}/inputs/heldout"


rule scoring_prepare_reachable_pairs:
    input:
        pairs=SCORE / "inputs/primary_K562.tsv",
        annotation=scoring_reference("gencode_v46_annotation"),
    output:
        SCORE / "inputs/prefilter/K562_pairs_input_reachable_512kb.tsv",
    shell:
        "{SCORE_ENV} {PY} {SCRIPTS}/scoring/prepare_crispri_pairs.py --prefilter-from {input.pairs:q} "
        "--annotation {input.annotation:q} --output-dir {SCORE}/inputs/prefilter"


def scoring_route_pairs(wildcards, method):
    cohort = SCORING_ROUTES[method][wildcards.route]["cohort"]
    if cohort == "reachable_512kb":
        return str(SCORE / "inputs/prefilter/K562_pairs_input_reachable_512kb.tsv")
    return scoring_pairs(cohort)


def scoring_flags(wildcards, method):
    run = SCORING_ROUTES[method][wildcards.route]
    cell = SCORING_ROUTES["cell_types"][run["cell"]]
    flags = f"--ontology-curie {cell['ontology']} --cell-type {run['cell']}"
    if method == "permutation":
        flags += f" --center {run['center']} --track-indices " + ",".join(map(str,cell["permutation_tracks"]))
        flags += " " + AG_PERMUTATION_PINNED
        if run["fixed_context"]: flags += f" --fixed-context {run['fixed_context']}"
    else:
        flags += f" --context {run['context']} {AG_GRADIENT_PINNED}"
        if run["dual"]: flags += " --dual-window"
        if run["nan_out_of_context"]: flags += " --nan-out-of-context"
    return flags


rule inference_alphagenome_permutation:
    input:
        pairs=lambda w:scoring_route_pairs(w,"permutation"),
        fasta=scoring_reference("hg38_fasta"),
        annotation=scoring_reference("gencode_v46_annotation"),
        metadata=scoring_reference("alphagenome_track_metadata_human"),
        model=str(smb_config.resolve(SCORING_WEIGHTS.get("alphagenome_all_folds","UNRESOLVED_alphagenome_checkpoint"))),
        config=SCORING_CONFIG,
    output:
        SCORE / "alphagenome/permutation/{route}/scores.tsv",
    wildcard_constraints:
        route="|".join(SCORING_ROUTES["permutation"]),
    params:
        flags=lambda w:scoring_flags(w,"permutation"),
        checksum=SCORING_ROUTES["alphagenome_checkpoint_sha256"],
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{SCORE_ENV} {SCORING_PY} {SCRIPTS}/scoring/alphagenome_permutation.py --pairs {input.pairs:q} "
        "--fasta {input.fasta:q} --annotation {input.annotation:q} --metadata {input.metadata:q} "
        "--checkpoint {input.model:q} --checkpoint-sha256 {params.checksum} {params.flags} --output {output:q}"


rule inference_alphagenome_gradient:
    input:
        pairs=lambda w:scoring_route_pairs(w,"gradient"),
        fasta=scoring_reference("hg38_fasta"),
        annotation=scoring_reference("gencode_v46_annotation"),
        metadata=scoring_reference("alphagenome_track_metadata_human"),
        model=str(smb_config.resolve(SCORING_WEIGHTS.get("alphagenome_all_folds","UNRESOLVED_alphagenome_checkpoint"))),
        config=SCORING_CONFIG,
    output:
        SCORE / "alphagenome/gradient/{route}/scores.tsv",
    wildcard_constraints:
        route="|".join(SCORING_ROUTES["gradient"]),
    params:
        flags=lambda w:scoring_flags(w,"gradient"),
        checksum=SCORING_ROUTES["alphagenome_checkpoint_sha256"],
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{SCORE_ENV} {SCORING_PY} {SCRIPTS}/scoring/alphagenome_gradient.py --pairs {input.pairs:q} "
        "--fasta {input.fasta:q} --annotation {input.annotation:q} --metadata {input.metadata:q} "
        "--checkpoint {input.model:q} --checkpoint-sha256 {params.checksum} {params.flags} --output {output:q}"

CERB_PREP = SCORE / "cerberus/prepared"
CERB_MODEL_DIR = str(smb_config.resolve(SCORING_WEIGHTS.get("cerberus_dir","UNRESOLVED_cerberus_dir")))
CERB_SOURCE_DIR = str(smb_config.resolve(CFG.get("software",{}).get("baskerville_src","UNRESOLVED_baskerville_src")))
CERB_REF = REPO / "resources/reference/scoring"
CERB_DOWNLOAD = __import__("json").loads((CERB_REF / "cerberus_download_manifest.json").read_text())
CERB_CHECKSUMS = {row["path"]:row["sha256"] for row in CERB_DOWNLOAD["files"] if row["path"].endswith("model_best.pth")}
CERB_COHORTS = ["primary_K562", "heldout_GM12878", "heldout_HCT116", "heldout_Jurkat", "heldout_WTC11"]
CERB_OUT = SCORE / "cerberus/inference"

rule scoring_prepare_cerberus:
    input:
        code=[SCRIPTS / "scoring/cerberus_prepare.py", SCRIPTS / "scoring/cerberus/prepare.py"],
        pairs=[scoring_pairs(c) for c in CERB_COHORTS],
        fasta=scoring_reference("hg38_fasta"),
        annotation=scoring_reference("gencode_v46_annotation"),
        candidates=str(CERB_REF / "cerberus_candidate_tracks.tsv"),
        experiments=str(CERB_REF / "cerberus_experiments.json"),
        params=str(CERB_REF / "cerberus_params.json"),
        models=[str(Path(CERB_MODEL_DIR) / name) for name in CERB_CHECKSUMS],
        source=[str(Path(CERB_SOURCE_DIR) / name) for name in ["seqnn.py","dataset.py","blocks.py","layers.py"]],
    output:
        CERB_PREP / "run_config.json",
    params:
        cohorts=" ".join("--cohort " + shlex.quote(c+"="+scoring_pairs(c)) for c in CERB_COHORTS),
        models=" ".join("--checkpoint " + shlex.quote(str(Path(CERB_MODEL_DIR)/name)) + " --checkpoint-sha256 " + shlex.quote(str(Path(CERB_MODEL_DIR)/name)+"="+sha) for name,sha in CERB_CHECKSUMS.items()),
    shell:
        "{SCORE_ENV} {PY} {SCRIPTS}/scoring/cerberus_prepare.py {params.cohorts} "
        "--fasta {input.fasta:q} --annotation {input.annotation:q} --candidate-tracks {input.candidates:q} "
        "--experiments {input.experiments:q} --params {input.params:q} {params.models} "
        "--baskerville-src {CERB_SOURCE_DIR:q} --output-dir {CERB_PREP:q}"

rule inference_cerberus_pilot:
    input:
        config=CERB_PREP / "run_config.json",
    output:
        CERB_OUT / "jobs/pilot/complete.json",
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{SCORE_ENV} {CERBERUS_COMMAND} {SCRIPTS}/scoring/cerberus_score.py --config {input.config:q} --mode pilot --output {CERB_OUT:q}"

rule inference_cerberus_scores:
    input:
        config=CERB_PREP / "run_config.json",
        pilot=CERB_OUT / "jobs/pilot/complete.json",
    output:
        CERB_OUT / "production/{cohort}/{method}/scores.tsv",
    wildcard_constraints:
        cohort="|".join(CERB_COHORTS),method="gradient|permutation",
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{SCORE_ENV} {CERBERUS_COMMAND} {SCRIPTS}/scoring/cerberus_score.py --config {input.config:q} "
        "--mode {wildcards.method} --cohort {wildcards.cohort} --output {CERB_OUT:q}"

rule scoring_prepare_inputs:
    input:
        SCORE / "inputs/primary_K562.tsv",
        [scoring_pairs(c) for c in CERB_COHORTS if c.startswith("heldout_")],
        SCORE / "inputs/prefilter/K562_pairs_input_reachable_512kb.tsv",

rule inference_scoring_primary:
    input:
        SCORE / "alphagenome/permutation/primary_K562/scores.tsv",
        SCORE / "alphagenome/gradient/primary_K562/scores.tsv",


# --- User cohorts --------------------------------------------------------------
# Opt-in scoring of new enhancer-gene tables with the manuscript's pinned AG1
# and Cerberus settings (docs/scoring_new_data.md). Cohorts come from the file
# named by scoring.cohorts in config/local.yaml; outputs stay under
# SCORE/cohorts and are never inputs of paper_statistics, paper_figures,
# deposited_statistics or example. AlphaGenome 2 (hosted API) cohort rules
# follow the Cerberus rules below (see scoring/cohorts.py for the extension points).
import re
from scoring import cohorts as scoring_cohorts

SCORING_USER = CFG.get("scoring") or {}
if not isinstance(SCORING_USER, dict) or set(SCORING_USER) - {"cohorts"}:
    raise ValueError("config key 'scoring' accepts only 'cohorts' (path to a cohort file)")
COHORT_FILE = SCORING_USER.get("cohorts")
COHORTS = scoring_cohorts.load(smb_config.resolve(COHORT_FILE)) if COHORT_FILE else {}
COHORT_SCORE = SCORE / "cohorts"
AG_METADATA_HUMAN = scoring_reference("alphagenome_track_metadata_human")
AG_MODEL = str(smb_config.resolve(SCORING_WEIGHTS.get("alphagenome_all_folds","UNRESOLVED_alphagenome_checkpoint")))


def cohort_pattern(*methods):
    """Wildcard regex of cohorts requesting any of ``methods`` (all if none)."""
    names = [n for n, c in COHORTS.items() if not methods or set(methods) & set(c.methods)]
    return "|".join(re.escape(n) for n in names) or "(?!)"


def cohort_outputs(prepare_only):
    if not COHORTS:
        raise ValueError("No user cohorts: set scoring.cohorts in config/local.yaml "
                         "(template config/scoring/cohorts.example.yaml)")
    paths = []
    for name, cohort in COHORTS.items():
        root = COHORT_SCORE / name
        paths.append(root / "inputs/pairs.tsv")
        if cohort.ag1:
            paths.append(root / "alphagenome/tracks.tsv")
            if not prepare_only:
                paths += [root / "alphagenome" / run / "scores.tsv" for run in cohort.runs("ag1")]
        if cohort.cerberus:
            paths += [root / "cerberus/tracks.tsv", root / "cerberus/prepared/run_config.json"]
            if not prepare_only:
                paths.append(root / "cerberus/inference/jobs/pilot/complete.json")
                paths += [cohort_cerberus_scores(name, run) for run in cohort.runs("cerberus")]
        if cohort.ag2:
            ag2 = root / "alphagenome2"
            paths.append(ag2 / "tracks.tsv")
            if cohort.ag2.conditioned:
                paths.append(ag2 / "conditioning/cells.h5ad")
            if "permutation" in cohort.runs("ag2"):
                paths.append(ag2 / "permutation/plan/plan.json")
            if not prepare_only:
                paths += [ag2 / run / arm / "scores.tsv"
                          for run in cohort.runs("ag2") for arm in cohort.ag2.arms]
    return [str(p) for p in paths]


def cohort_cerberus_scores(name, method):
    return COHORT_SCORE / name / "cerberus/inference/production" / name / method / "scores.tsv"


def cohort_ag1_flags(wildcards, method):
    cohort = COHORTS[wildcards.cohort]
    flags = f"--ontology-curie {cohort.ag1.ontology_curie} --cell-type {shlex.quote(cohort.cell_type)}"
    if method == "gradient":
        flags += f" --context {AG_COHORT_CONTEXT} {AG_GRADIENT_PINNED} --dual-window"
        if cohort.ag1.gradient_nan_out_of_context: flags += " --nan-out-of-context"
    return flags


def cohort_track_flags(wildcards):
    cohort = COHORTS[wildcards.cohort]
    flags = f"--ontology-curie {cohort.ag1.ontology_curie} --methods {','.join(cohort.runs('ag1'))}"
    if cohort.ag1.permutation_tracks:
        flags += " --permutation-tracks " + ",".join(map(str, cohort.ag1.permutation_tracks))
    return flags


rule scoring_prepare_cohort_pairs:
    input:
        pairs=lambda w: str(smb_config.resolve(COHORTS[w.cohort].pairs)),
        annotation=scoring_reference("gencode_v46_annotation"),
        script=SCRIPTS / "scoring/prepare_crispri_pairs.py",
        code=[SCRIPTS / "scoring/pairs.py", SCRIPTS / "scoring/annotation.py"],
    output:
        COHORT_SCORE / "{cohort}/inputs/pairs.tsv",
    wildcard_constraints:
        cohort=cohort_pattern(),
    params:
        cell=lambda w: shlex.quote(COHORTS[w.cohort].cell_type),
    shell:
        "{SCORE_ENV} {PY} {input.script:q} --generic --benchmark {input.pairs:q} "
        "--annotation {input.annotation:q} --expect-cell-type {params.cell} --output {output:q}"


rule scoring_prepare_cohort_tracks:
    input:
        metadata=AG_METADATA_HUMAN,
        script=SCRIPTS / "scoring/select_tracks.py",
        code=SCRIPTS / "scoring/tracks.py",
    output:
        tracks=COHORT_SCORE / "{cohort}/alphagenome/tracks.tsv",
        permutation=COHORT_SCORE / "{cohort}/alphagenome/permutation_tracks.txt",
    wildcard_constraints:
        cohort=cohort_pattern("ag1_permutation", "ag1_gradient"),
    params:
        flags=cohort_track_flags,
    shell:
        "{SCORE_ENV} {PY} {input.script:q} --model ag1 --metadata {input.metadata:q} {params.flags} "
        "--output {output.tracks:q} --permutation-output {output.permutation:q}"


rule inference_cohort_alphagenome_permutation:
    input:
        pairs=COHORT_SCORE / "{cohort}/inputs/pairs.tsv",
        tracks=COHORT_SCORE / "{cohort}/alphagenome/permutation_tracks.txt",
        fasta=scoring_reference("hg38_fasta"),
        annotation=scoring_reference("gencode_v46_annotation"),
        metadata=AG_METADATA_HUMAN,
        model=AG_MODEL,
        script=SCRIPTS / "scoring/alphagenome_permutation.py",
    output:
        COHORT_SCORE / "{cohort}/alphagenome/permutation/scores.tsv",
    wildcard_constraints:
        cohort=cohort_pattern("ag1_permutation"),
    params:
        flags=lambda w: cohort_ag1_flags(w, "permutation"),
        checksum=SCORING_ROUTES["alphagenome_checkpoint_sha256"],
        pinned=AG_PERMUTATION_PINNED,
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{SCORE_ENV} {SCORING_PY} {input.script:q} --pairs {input.pairs:q} "
        "--fasta {input.fasta:q} --annotation {input.annotation:q} --metadata {input.metadata:q} "
        "--checkpoint {input.model:q} --checkpoint-sha256 {params.checksum} {params.flags} "
        "--center midpoint --track-indices \"$(cat {input.tracks:q})\" {params.pinned} --output {output:q}"


rule inference_cohort_alphagenome_gradient:
    input:
        pairs=COHORT_SCORE / "{cohort}/inputs/pairs.tsv",
        tracks=COHORT_SCORE / "{cohort}/alphagenome/tracks.tsv",
        fasta=scoring_reference("hg38_fasta"),
        annotation=scoring_reference("gencode_v46_annotation"),
        metadata=AG_METADATA_HUMAN,
        model=AG_MODEL,
        script=SCRIPTS / "scoring/alphagenome_gradient.py",
    output:
        COHORT_SCORE / "{cohort}/alphagenome/gradient/scores.tsv",
    wildcard_constraints:
        cohort=cohort_pattern("ag1_gradient"),
    params:
        flags=lambda w: cohort_ag1_flags(w, "gradient"),
        checksum=SCORING_ROUTES["alphagenome_checkpoint_sha256"],
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{SCORE_ENV} {SCORING_PY} {input.script:q} --pairs {input.pairs:q} "
        "--fasta {input.fasta:q} --annotation {input.annotation:q} --metadata {input.metadata:q} "
        "--checkpoint {input.model:q} --checkpoint-sha256 {params.checksum} {params.flags} --output {output:q}"


CERB_TRACK_TABLE = str(CERB_REF / "cerberus_rna_tracks.tsv")


def cohort_cerberus_settings(wildcards):
    settings = COHORTS[wildcards.cohort].cerberus.as_dict()
    return shlex.quote(__import__("json").dumps(settings, sort_keys=True))


rule scoring_prepare_cohort_cerberus_tracks:
    input:
        metadata=CERB_TRACK_TABLE,
        script=SCRIPTS / "scoring/select_tracks.py",
        code=[SCRIPTS / "scoring/tracks.py", SCRIPTS / "scoring/cerberus/prepare.py"],
    output:
        tracks=COHORT_SCORE / "{cohort}/cerberus/tracks.tsv",
        cell=COHORT_SCORE / "{cohort}/cerberus/cell.json",
    wildcard_constraints:
        cohort=cohort_pattern("cerberus_permutation", "cerberus_gradient"),
    params:
        settings=cohort_cerberus_settings,
        cell=lambda w: shlex.quote(COHORTS[w.cohort].cell_type),
    shell:
        "{SCORE_ENV} {PY} {input.script:q} --model cerberus --metadata {input.metadata:q} "
        "--cerberus-settings {params.settings} --cell-type {params.cell} --methods permutation,gradient "
        "--output {output.tracks:q} --cell-output {output.cell:q}"


# Pinned manuscript settings (eight checkpoints, 786,432 bp, forward only,
# sum_sqrt inverse, 32 bp exon weights, ten frozen 2 kb shuffles at seed 42,
# scales from the track table) are fixed in cerberus_prepare.py and
# cerberus_score.py; each cohort has its own prepared directory, pilot and
# production stores.
rule scoring_prepare_cohort_cerberus:
    input:
        code=[SCRIPTS / "scoring/cerberus_prepare.py", SCRIPTS / "scoring/cerberus/prepare.py"],
        pairs=COHORT_SCORE / "{cohort}/inputs/pairs.tsv",
        cell=COHORT_SCORE / "{cohort}/cerberus/cell.json",
        tracks=CERB_TRACK_TABLE,
        fasta=scoring_reference("hg38_fasta"),
        annotation=scoring_reference("gencode_v46_annotation"),
        params=str(CERB_REF / "cerberus_params.json"),
        models=[str(Path(CERB_MODEL_DIR) / name) for name in CERB_CHECKSUMS],
        source=[str(Path(CERB_SOURCE_DIR) / name) for name in ["seqnn.py","dataset.py","blocks.py","layers.py"]],
    output:
        COHORT_SCORE / "{cohort}/cerberus/prepared/run_config.json",
    wildcard_constraints:
        cohort=cohort_pattern("cerberus_permutation", "cerberus_gradient"),
    params:
        cohort=lambda w, input: shlex.quote(f"{w.cohort}={input.pairs}"),
        models=lambda w: " ".join("--checkpoint " + shlex.quote(str(Path(CERB_MODEL_DIR)/name)) + " --checkpoint-sha256 " + shlex.quote(str(Path(CERB_MODEL_DIR)/name)+"="+sha) for name,sha in CERB_CHECKSUMS.items()),
        prepared=lambda w: shlex.quote(str(COHORT_SCORE / w.cohort / "cerberus/prepared")),
    shell:
        "{SCORE_ENV} {PY} {SCRIPTS}/scoring/cerberus_prepare.py --cohort {params.cohort} "
        "--cell-config {input.cell:q} --track-table {input.tracks:q} "
        "--fasta {input.fasta:q} --annotation {input.annotation:q} --params {input.params:q} {params.models} "
        "--baskerville-src {CERB_SOURCE_DIR:q} --output-dir {params.prepared}"


def cohort_cerberus_out(wildcards):
    return shlex.quote(str(COHORT_SCORE / wildcards.cohort / "cerberus/inference"))


rule inference_cohort_cerberus_pilot:
    input:
        config=COHORT_SCORE / "{cohort}/cerberus/prepared/run_config.json",
        script=SCRIPTS / "scoring/cerberus_score.py",
    output:
        COHORT_SCORE / "{cohort}/cerberus/inference/jobs/pilot/complete.json",
    wildcard_constraints:
        cohort=cohort_pattern("cerberus_permutation", "cerberus_gradient"),
    params:
        out=cohort_cerberus_out,
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{SCORE_ENV} {CERBERUS_COMMAND} {input.script:q} --config {input.config:q} --mode pilot "
        "--output {params.out}"


rule inference_cohort_cerberus_scores:
    input:
        config=COHORT_SCORE / "{cohort}/cerberus/prepared/run_config.json",
        pilot=COHORT_SCORE / "{cohort}/cerberus/inference/jobs/pilot/complete.json",
        script=SCRIPTS / "scoring/cerberus_score.py",
    output:
        COHORT_SCORE / "{cohort}/cerberus/inference/production/{cohort}/{method}/scores.tsv",
    wildcard_constraints:
        cohort=cohort_pattern("cerberus_permutation", "cerberus_gradient"),
        method="gradient|permutation",
    params:
        out=cohort_cerberus_out,
        method=lambda w: cohort_cerberus_method(w),
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{SCORE_ENV} {CERBERUS_COMMAND} {input.script:q} --config {input.config:q} "
        "--mode {params.method} --cohort {wildcards.cohort} --output {params.out}"


def cohort_cerberus_method(wildcards):
    if f"cerberus_{wildcards.method}" not in COHORTS[wildcards.cohort].methods:
        raise ValueError(f"Cohort {wildcards.cohort} does not request cerberus_{wildcards.method}")
    return wildcards.method


# AlphaGenome 2 (hosted API; docs/scoring_new_data.md#alphagenome-2). Call rules
# run software.alphagenome2_python (workflow/envs/alphagenome2.yaml) with the
# user's own keys: alphagenome2.api_key_files in config/local.yaml (paths only
# appear here) or SMB_ALPHAGENOME2_API_KEYS in the environment. Plans and
# reductions run on CPU without the client. Cohort settings pass as JSON.
AG2_PY = CFG.get("software", {}).get("alphagenome2_python") or PY
AG2_LOCAL = CFG.get("alphagenome2") or {}
if not isinstance(AG2_LOCAL, dict) or set(AG2_LOCAL) - {"api_key_files"}:
    raise ValueError("config key 'alphagenome2' accepts only 'api_key_files' (a list of key files)")
AG2_KEY_FILES = AG2_LOCAL.get("api_key_files") or []
if not isinstance(AG2_KEY_FILES, list) or not all(isinstance(k, str) and k for k in AG2_KEY_FILES):
    raise ValueError("alphagenome2.api_key_files must be a list of paths to key files")
AG2_KEY_FLAGS = " ".join("--api-key-file " + shlex.quote(str(smb_config.resolve(k))) for k in AG2_KEY_FILES)
AG2_SCRIPTS = SCRIPTS / "scoring/alphagenome2"
AG2_ARMS = "|".join(scoring_cohorts.AG2_ARMS)
AG2_CALLSETS = "proxy_rna|cond_rna|proxy_sc|cond_sc"


def ag2_pattern(method=None, conditioned=False):
    """Wildcard regex of cohorts with an ag2 section (optionally a method or cond_* arms)."""
    names = [n for n, c in COHORTS.items() if c.ag2
             and (method is None or f"ag2_{method}" in c.methods)
             and (not conditioned or c.ag2.conditioned)]
    return "|".join(re.escape(n) for n in names) or "(?!)"


def cohort_ag2_root(wildcards):
    return COHORT_SCORE / wildcards.cohort / "alphagenome2"


def cohort_ag2_settings(wildcards):
    return shlex.quote(__import__("json").dumps(COHORTS[wildcards.cohort].ag2.as_dict(), sort_keys=True))


def cohort_ag2_arm(wildcards, method):
    cohort = COHORTS[wildcards.cohort]
    if f"ag2_{method}" not in cohort.methods or wildcards.arm not in cohort.ag2.arms:
        raise ValueError(f"Cohort {wildcards.cohort} does not request ag2_{method} for {wildcards.arm}")
    return wildcards.arm


def cohort_ag2_conditioning(wildcards):
    """The prepared cells.h5ad when the wildcard arm or call set is conditioned."""
    arm = getattr(wildcards, "arm", None) or getattr(wildcards, "callset")
    return [str(cohort_ag2_root(wildcards) / "conditioning/cells.h5ad")] if arm.startswith("cond_") else []


def cohort_ag2_conditioning_flag(wildcards, input):
    return "--conditioning " + shlex.quote(input.conditioning[0]) if input.conditioning else ""


def cohort_ag2_cells(wildcards):
    conditioning = COHORTS[wildcards.cohort].ag2.conditioning
    if conditioning.cells != "all" and conditioning.cells[0] == "barcodes":
        path = str(smb_config.resolve(conditioning.cells[1]))
        return shlex.quote(__import__("json").dumps({"barcodes": path}))
    return shlex.quote(conditioning.cells_json())


def cohort_ag2_barcodes(wildcards):
    cells = COHORTS[wildcards.cohort].ag2.conditioning.cells
    return [str(smb_config.resolve(cells[1]))] if cells != "all" and cells[0] == "barcodes" else []


def cohort_ag2_conditioning_options(wildcards):
    conditioning = COHORTS[wildcards.cohort].ag2.conditioning
    flags = f"--name {shlex.quote(conditioning.name)}"
    if conditioning.layer:
        flags += f" --layer {shlex.quote(conditioning.layer)}"
    if conditioning.gene_ids:
        flags += f" --gene-ids {shlex.quote(conditioning.gene_ids)}"
    return flags


def cohort_ag2_shards(wildcards):
    """Every shard marker of the arm's permutation call set."""
    cohort = COHORTS[wildcards.cohort]
    callset = {"cond_den": "cond_sc"}.get(wildcards.arm, wildcards.arm)
    calls = cohort_ag2_root(wildcards) / "permutation/calls" / callset
    return [str(calls / f"shard_{k}/complete.json") for k in range(cohort.ag2.shards)]


def cohort_ag2_callset(wildcards):
    cohort = COHORTS[wildcards.cohort]
    arms = [a for a in cohort.ag2.arms if {"cond_den": "cond_sc"}.get(a, a) == wildcards.callset]
    if "ag2_permutation" not in cohort.methods or not arms or int(wildcards.shard) >= cohort.ag2.shards:
        raise ValueError(f"Cohort {wildcards.cohort} has no permutation call set "
                         f"{wildcards.callset} shard {wildcards.shard}")
    return wildcards.callset


rule scoring_prepare_cohort_alphagenome2_tracks:
    input:
        script=SCRIPTS / "scoring/select_tracks.py",
        code=AG2_SCRIPTS / "arms.py",
    output:
        COHORT_SCORE / "{cohort}/alphagenome2/tracks.tsv",
    wildcard_constraints:
        cohort=ag2_pattern(),
    params:
        settings=cohort_ag2_settings,
        methods=lambda w: ",".join(COHORTS[w.cohort].runs("ag2")),
    shell:
        "{SCORE_ENV} {PY} {input.script:q} --model ag2 --ag2-settings {params.settings} "
        "--methods {params.methods} --output {output:q}"


rule scoring_prepare_cohort_alphagenome2_conditioning:
    input:
        anndata=lambda w: str(smb_config.resolve(COHORTS[w.cohort].ag2.conditioning.anndata)),
        barcodes=cohort_ag2_barcodes,
        annotation=scoring_reference("gencode_v46_annotation"),
        script=SCRIPTS / "scoring/alphagenome2_conditioning.py",
        code=AG2_SCRIPTS / "conditioning.py",
    output:
        COHORT_SCORE / "{cohort}/alphagenome2/conditioning/cells.h5ad",
    wildcard_constraints:
        cohort=ag2_pattern(conditioned=True),
    params:
        cells=cohort_ag2_cells,
        options=cohort_ag2_conditioning_options,
    shell:
        "{SCORE_ENV} {AG2_PY} {input.script:q} --anndata {input.anndata:q} --cells {params.cells} "
        "{params.options} --annotation {input.annotation:q} --output {output:q}"


rule scoring_prepare_cohort_alphagenome2_permutation_plan:
    input:
        pairs=COHORT_SCORE / "{cohort}/inputs/pairs.tsv",
        fasta=scoring_reference("hg38_fasta"),
        annotation=scoring_reference("gencode_v46_annotation"),
        script=SCRIPTS / "scoring/alphagenome2_permutation.py",
        code=[AG2_SCRIPTS / "permutation.py", AG2_SCRIPTS / "arms.py",
              SCRIPTS / "scoring/permutation_groups.py", SCRIPTS / "scoring/shuffle.py"],
    output:
        COHORT_SCORE / "{cohort}/alphagenome2/permutation/plan/plan.json",
    wildcard_constraints:
        cohort=ag2_pattern("permutation"),
    params:
        settings=cohort_ag2_settings,
        out=lambda w: shlex.quote(str(cohort_ag2_root(w) / "permutation/plan")),
    shell:
        "{SCORE_ENV} {PY} {input.script:q} plan --pairs {input.pairs:q} --fasta {input.fasta:q} "
        "--annotation {input.annotation:q} --settings {params.settings} --output-dir {params.out}"


rule inference_cohort_alphagenome2_permutation_calls:
    input:
        plan=COHORT_SCORE / "{cohort}/alphagenome2/permutation/plan/plan.json",
        fasta=scoring_reference("hg38_fasta"),
        conditioning=cohort_ag2_conditioning,
        script=SCRIPTS / "scoring/alphagenome2_permutation.py",
    output:
        COHORT_SCORE / "{cohort}/alphagenome2/permutation/calls/{callset}/shard_{shard}/complete.json",
    wildcard_constraints:
        cohort=ag2_pattern("permutation"),
        callset=AG2_CALLSETS,
        shard=r"\d+",
    params:
        callset=cohort_ag2_callset,
        plan=lambda w: shlex.quote(str(cohort_ag2_root(w) / "permutation/plan")),
        out=lambda w: shlex.quote(str(cohort_ag2_root(w) / f"permutation/calls/{w.callset}/shard_{w.shard}")),
        conditioning=cohort_ag2_conditioning_flag,
        key_files=AG2_KEY_FLAGS,
    resources:
        mem_mb=6144,runtime=240,
    shell:
        "{SCORE_ENV} {AG2_PY} {input.script:q} call --plan-dir {params.plan} --callset {params.callset} "
        "--shard {wildcards.shard} --fasta {input.fasta:q} {params.conditioning} {params.key_files} "
        "--output-dir {params.out}"


rule inference_cohort_alphagenome2_permutation_reduce:
    input:
        plan=COHORT_SCORE / "{cohort}/alphagenome2/permutation/plan/plan.json",
        pairs=COHORT_SCORE / "{cohort}/inputs/pairs.tsv",
        calls=cohort_ag2_shards,
        script=SCRIPTS / "scoring/alphagenome2_permutation.py",
    output:
        COHORT_SCORE / "{cohort}/alphagenome2/permutation/{arm}/scores.tsv",
    wildcard_constraints:
        cohort=ag2_pattern("permutation"),
        arm=AG2_ARMS,
    params:
        arm=lambda w: cohort_ag2_arm(w, "permutation"),
        plan=lambda w: shlex.quote(str(cohort_ag2_root(w) / "permutation/plan")),
        calls=lambda w: shlex.quote(str(cohort_ag2_root(w) / "permutation/calls")),
        cell=lambda w: shlex.quote(COHORTS[w.cohort].cell_type),
    shell:
        "{SCORE_ENV} {PY} {input.script:q} reduce --plan-dir {params.plan} --pairs {input.pairs:q} "
        "--calls-dir {params.calls} --arm {params.arm} --cell-type {params.cell} --output {output:q}"


rule inference_cohort_alphagenome2_gradient_calls:
    input:
        pairs=COHORT_SCORE / "{cohort}/inputs/pairs.tsv",
        fasta=scoring_reference("hg38_fasta"),
        conditioning=cohort_ag2_conditioning,
        script=SCRIPTS / "scoring/alphagenome2_gradient.py",
    output:
        COHORT_SCORE / "{cohort}/alphagenome2/gradient/calls/{arm}/complete.json",
    wildcard_constraints:
        cohort=ag2_pattern("gradient"),
        arm=AG2_ARMS,
    params:
        arm=lambda w: cohort_ag2_arm(w, "gradient"),
        settings=cohort_ag2_settings,
        out=lambda w: shlex.quote(str(cohort_ag2_root(w) / f"gradient/calls/{w.arm}")),
        conditioning=cohort_ag2_conditioning_flag,
        key_files=AG2_KEY_FLAGS,
    resources:
        mem_mb=12288,runtime=240,
    shell:
        "{SCORE_ENV} {AG2_PY} {input.script:q} call --pairs {input.pairs:q} --fasta {input.fasta:q} "
        "--arm {params.arm} --settings {params.settings} {params.conditioning} {params.key_files} "
        "--output-dir {params.out}"


rule inference_cohort_alphagenome2_gradient_reduce:
    input:
        pairs=COHORT_SCORE / "{cohort}/inputs/pairs.tsv",
        fasta=scoring_reference("hg38_fasta"),
        calls=COHORT_SCORE / "{cohort}/alphagenome2/gradient/calls/{arm}/complete.json",
        script=SCRIPTS / "scoring/alphagenome2_gradient.py",
    output:
        COHORT_SCORE / "{cohort}/alphagenome2/gradient/{arm}/scores.tsv",
    wildcard_constraints:
        cohort=ag2_pattern("gradient"),
        arm=AG2_ARMS,
    params:
        arm=lambda w: cohort_ag2_arm(w, "gradient"),
        settings=cohort_ag2_settings,
        calls=lambda w: shlex.quote(str(cohort_ag2_root(w) / f"gradient/calls/{w.arm}")),
        cell=lambda w: shlex.quote(COHORTS[w.cohort].cell_type),
    shell:
        "{SCORE_ENV} {PY} {input.script:q} reduce --pairs {input.pairs:q} --fasta {input.fasta:q} "
        "--arm {params.arm} --settings {params.settings} --calls-dir {params.calls} "
        "--cell-type {params.cell} --output {output:q}"


rule scoring_prepare_cohorts:
    input:
        lambda w: cohort_outputs(prepare_only=True),


rule inference_cohorts:
    input:
        lambda w: cohort_outputs(prepare_only=False),
