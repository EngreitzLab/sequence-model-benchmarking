# Opt-in CRISPRi model inference; never a dependency of a paper target.
import yaml
import shlex
SCORE = RESULTS / "predictions/scoring"
SCORING_CONFIG = str(REPO / "config/scoring/runs.yaml")
SCORING_ROUTES = yaml.safe_load(Path(SCORING_CONFIG).read_text())
SCORING_REF = CFG.get("reference", {})
SCORING_WEIGHTS = CFG.get("checkpoints", {})
SCORING_PY = CFG.get("software", {}).get("inference_python", PY)
SCORE_ENV = "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1"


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
        flags += " --n-permutations 10 --permute-width 2000 --seed 42 --permute-batch-size 2"
        if run["fixed_context"]: flags += f" --fixed-context {run['fixed_context']}"
    else:
        flags += f" --context {run['context']} --dual-window-padding 5000 --gradient-checkpointing"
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
        "{SCORE_ENV} {SCORING_PY} {SCRIPTS}/scoring/cerberus_score.py --config {input.config:q} --mode pilot --output {CERB_OUT:q}"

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
        "{SCORE_ENV} {SCORING_PY} {SCRIPTS}/scoring/cerberus_score.py --config {input.config:q} "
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
