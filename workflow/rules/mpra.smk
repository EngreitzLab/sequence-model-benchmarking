# MPRA promoter responsiveness: Figure 2e-i and Supplementary Figure S3.
# Inputs are the mpra_* release artifacts (resources/manifest_fragments/mpra.tsv).
# Paper rules use released predictions; optional inference_* rules are separate.

import shlex

MPRA_CFG = str(smb_config.resolve(CFG["benchmarks"]["mpra"]))
MPRA = RESULTS / "mpra"
MPRA_ENV = f"OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR={shlex.quote(str(RESULTS / '.cache/matplotlib'))}"
MPRA_F2 = ["2e", "2f", "2g", "2h", "2i"]
MPRA_S3 = list("abcdefghijklmnopq")


rule mpra_reporter_parameters:
    input:
        pairs=artifact("mpra_reporter_observations_v1", "pairs.tsv.gz"),
        scores=artifact("mpra_reporter_alphagenome_v1", "rna_track571_scores.parquet"),
        config=MPRA_CFG,
        code=[SCRIPTS / "mpra/reporter_parameters.py", SCRIPTS / "mpra/estimators.py"],
    output:
        observations=MPRA / "reporter_parameters/observations.tsv",
        statistics=MPRA / "reporter_parameters/statistics.tsv",
        pairs=MPRA / "reporter_parameters/pair_metrics.parquet",
        expression=MPRA / "reporter_parameters/expression_records.tsv.gz",
        expression_stats=MPRA / "reporter_parameters/expression_statistics.tsv",
    params:
        outdir=MPRA / "reporter_parameters",
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/mpra/reporter_parameters.py --pairs {input.pairs:q} "
        "--scores {input.scores:q} --benchmark-config {input.config:q} --outdir {params.outdir:q}"


rule mpra_reporter_models:
    input:
        observations=rules.mpra_reporter_parameters.output.observations,
        pairs=rules.mpra_reporter_parameters.output.pairs,
        config=MPRA_CFG,
        code=[SCRIPTS / "mpra/reporter_models.py", SCRIPTS / "mpra/estimators.py"],
    output:
        residuals=MPRA / "residuals/residuals.tsv",
        residual_stats=MPRA / "residuals/statistics.tsv",
        basal_response=MPRA / "basal_response/basal_response.tsv",
        basal_response_stats=MPRA / "basal_response/statistics.tsv",
        mpra_formulas=MPRA / "reconstructions/mpra_formula_comparisons.tsv.gz",
        ag_formulas=MPRA / "reconstructions/ag_formula_comparisons.tsv.gz",
        formula_stats=MPRA / "reconstructions/statistics.tsv",
    params:
        indir=MPRA / "reporter_parameters",
        outdir=MPRA,
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/mpra/reporter_models.py --parameters-dir {params.indir:q} "
        "--benchmark-config {input.config:q} --outdir {params.outdir:q}"


rule mpra_ingenome_parameters:
    input:
        scores=artifact("mpra_ingenome_alphagenome_v1", "sequence_scores.tsv.gz"),
        replicates=artifact("mpra_ingenome_alphagenome_v1", "pair_replicates.tsv.gz"),
        inventory=artifact("mpra_ingenome_alphagenome_v1", "pair_inventory.tsv.gz"),
        observations=rules.mpra_reporter_parameters.output.observations,
        config=MPRA_CFG,
        code=[SCRIPTS / "mpra/ingenome_parameters.py", SCRIPTS / "mpra/estimators.py"],
    output:
        promoters=MPRA / "ingenome_parameters/promoter_parameters.tsv",
        enhancers=MPRA / "ingenome_parameters/enhancer_parameters.tsv",
        hosts=MPRA / "ingenome_parameters/host_basal.tsv",
        mean_basal=MPRA / "ingenome_parameters/mean_basal.tsv",
        residuals=MPRA / "ingenome_parameters/residual_responsiveness.tsv",
        basal_response=MPRA / "ingenome_parameters/basal_response.tsv",
        expression=MPRA / "ingenome_parameters/expression_records.tsv.gz",
        correlations=MPRA / "ingenome_parameters/correlations.tsv",
    params:
        artifact_dir=lambda w, input: Path(input.scores).parent,
        outdir=MPRA / "ingenome_parameters",
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/mpra/ingenome_parameters.py --ingenome-dir {params.artifact_dir:q} "
        "--reporter-observations {input.observations:q} --benchmark-config {input.config:q} "
        "--outdir {params.outdir:q}"


rule mpra_promoter_classes:
    input:
        observations=rules.mpra_reporter_parameters.output.observations,
        promoters=rules.mpra_ingenome_parameters.output.promoters,
        labels=artifact("mpra_promoter_annotations_v1", "gene_class_labels.tsv"),
        motifs=artifact("mpra_promoter_annotations_v1", "promoter_motif_annotations.tsv"),
        config=MPRA_CFG,
        code=[SCRIPTS / "mpra/promoter_classes.py", SCRIPTS / "mpra/estimators.py"],
    output:
        gene_obs=MPRA / "promoter_classes/gene_class_observations.tsv",
        gene_stats=MPRA / "promoter_classes/gene_class_statistics.tsv",
        motif_obs=MPRA / "promoter_classes/motif_observations.tsv",
        motif_stats=MPRA / "promoter_classes/motif_statistics.tsv",
    params:
        artifact_dir=lambda w, input: Path(input.labels).parent,
        outdir=MPRA / "promoter_classes",
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/mpra/promoter_classes.py --reporter-observations {input.observations:q} "
        "--ingenome-promoters {input.promoters:q} --annotations-dir {params.artifact_dir:q} "
        "--benchmark-config {input.config:q} --outdir {params.outdir:q}"


MPRA_STATISTICS = (
    list(rules.mpra_reporter_parameters.output)
    + list(rules.mpra_reporter_models.output)
    + list(rules.mpra_ingenome_parameters.output)
    + list(rules.mpra_promoter_classes.output)
)


rule mpra_figure_2:
    input:
        MPRA_STATISTICS,
        code=[FIGURES / "figure_2/render_mpra.py", FIGURES / "supplementary/figure_s3/mpra_plotting.py"],
        artwork=FIGURES / "figure_2/assets/mpra_reporter_profiles_source.svg",
    output:
        expand(str(RESULTS / "figures/figure_2/{panel}.{ext}"), panel=MPRA_F2, ext=["svg", "png"]),
    params:
        outdir=RESULTS / "figures/figure_2",
    shell:
        "{MPRA_ENV} {PY:q} {FIGURES:q}/figure_2/render_mpra.py --mpra-results {MPRA:q} --outdir {params.outdir:q}"


rule mpra_figure_s3:
    input:
        MPRA_STATISTICS,
        code=[FIGURES / "supplementary/figure_s3/render.py", FIGURES / "supplementary/figure_s3/mpra_plotting.py"],
        layout=FIGURES / "supplementary/figure_s3/config.yaml",
        config=MPRA_CFG,
    output:
        expand(str(RESULTS / "figures/figure_s3/S3{panel}.{ext}"), panel=MPRA_S3, ext=["svg", "png"]),
        RESULTS / "figures/figure_s3/figure_s3.svg",
        RESULTS / "figures/figure_s3/figure_s3.png",
    params:
        outdir=RESULTS / "figures/figure_s3",
    shell:
        "{MPRA_ENV} {PY:q} {FIGURES:q}/supplementary/figure_s3/render.py --mpra-results {MPRA:q} "
        "--benchmark-config {input.config:q} --outdir {params.outdir:q}"


PAPER_STATISTICS.extend(MPRA_STATISTICS)
PAPER_FIGURES.extend(rules.mpra_figure_2.output)
PAPER_FIGURES.extend(rules.mpra_figure_s3.output)


# Optional inference starts from the released design and is outside paper targets.
import yaml
MPRA_SCORE_CONFIG = REPO / "config/scoring/mpra.yaml"
MPRA_SCORE = yaml.safe_load(MPRA_SCORE_CONFIG.read_text())
MPRA_INFERENCE = RESULTS / "inference/mpra"
MPRA_SHARDS = [f"{i:02d}" for i in range(MPRA_SCORE["shards"])]
MPRA_REF = CFG.get("reference", {})
MPRA_FASTA = smb_config.resolve(MPRA_REF.get("hg38_fasta", "resources/reference/hg38.fa"))
MPRA_METADATA = smb_config.resolve(MPRA_REF.get("alphagenome_track_metadata_human", "resources/reference/track_metadata_human.parquet"))
MPRA_MODEL = smb_config.resolve(CFG.get("checkpoints", {}).get("alphagenome_all_folds", "resources/models/alphagenome_all_folds.safetensors"))
MPRA_FORWARD_FLAGS = (f"--track-config {MPRA_SCORE['head']}:{MPRA_SCORE['track_index']} "
    f"--resolution {MPRA_SCORE['resolution']} --expected-organism {MPRA_SCORE['organism']} "
    f"--expected-biosample {MPRA_SCORE['biosample']} --expected-ontology {MPRA_SCORE['ontology']} "
    f"--expected-strand {MPRA_SCORE['strand']} --batch-size {MPRA_SCORE['batch_size']} "
    f"--checkpoint-every {MPRA_SCORE['checkpoint_every']} "
    f"--checkpoint-sha256 {MPRA_SCORE['archived_checkpoint_sha256']}")


rule inference_mpra_reporter_prepare:
    input:
        pairs=artifact("mpra_reporter_observations_v1", "pairs.tsv.gz"),
        design=[artifact("mpra_reporter_constructs_v1", name) for name in
                ["inserts.tsv.gz", "geometry.json", "construct_template.gb", "construct_manifest.parquet", "flanks.fa"]],
        code=[SCRIPTS / "mpra/prepare_sequences.py", SCRIPTS / "mpra/constructs.py"],
        config=MPRA_SCORE_CONFIG,
    output:
        directory(MPRA_INFERENCE / "prepared_reporter"),
    params:
        design=lambda w, input: str(Path(input.design[0]).parent),
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/mpra/prepare_sequences.py reporter --pairs {input.pairs:q} "
        "--constructs-dir {params.design:q} --shards 1 --out {output:q}"


rule inference_mpra_reporter:
    input:
        prepared=rules.inference_mpra_reporter_prepare.output,
        model=MPRA_MODEL, metadata=MPRA_METADATA,
        code=[SCRIPTS / "scoring/explicit_forward.py", SCRIPTS / "scoring/explicit_sequences.py"],
        config=MPRA_SCORE_CONFIG,
    output:
        MPRA_INFERENCE / "reporter/rna_track571_scores.parquet",
    resources:
        mem_mb=64000,
        gpu=1,
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/scoring/explicit_forward.py "
        "--manifest {input.prepared:q}/sequence_manifest.tsv --regions {input.prepared:q}/region_manifest.tsv "
        "--model {input.model:q} --metadata {input.metadata:q} {MPRA_FORWARD_FLAGS} --output {output:q}"


rule inference_mpra_endogenous_prepare:
    input:
        design=[artifact("mpra_ingenome_alphagenome_v1", name) for name in
                ["pair_inventory.tsv.gz", "pair_replicates.tsv.gz", "hosts.tsv", "shuffle_blocks.tsv.gz", "sequence_scores.tsv.gz"]],
        inserts=artifact("mpra_reporter_constructs_v1", "inserts.tsv.gz"),
        fasta=MPRA_FASTA, index=str(MPRA_FASTA) + ".fai",
        config=MPRA_SCORE_CONFIG,
        code=[SCRIPTS / "mpra/prepare_sequences.py", SCRIPTS / "mpra/constructs.py", SCRIPTS / "scoring/explicit_sequences.py"],
    output:
        directory(MPRA_INFERENCE / "prepared_endogenous"),
    params:
        design=lambda w, input: str(Path(input.design[0]).parent),
        inserts=lambda w, input: str(Path(input.inserts).parent),
        shards=MPRA_SCORE["shards"],
    resources:
        mem_mb=4000,
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/mpra/prepare_sequences.py endogenous --constructs-dir {params.inserts:q} "
        "--ingenome-dir {params.design:q} --fasta {input.fasta:q} --shards {params.shards:q} --out {output:q}"


rule inference_mpra_endogenous_shard:
    input:
        prepared=rules.inference_mpra_endogenous_prepare.output,
        model=MPRA_MODEL, metadata=MPRA_METADATA,
        code=[SCRIPTS / "scoring/explicit_forward.py", SCRIPTS / "scoring/explicit_sequences.py"],
        config=MPRA_SCORE_CONFIG,
    output:
        MPRA_INFERENCE / "endogenous_shards/{shard}/scores.parquet",
    wildcard_constraints:
        shard="[0-9]{2}",
    resources:
        mem_mb=64000,
        gpu=1,
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/scoring/explicit_forward.py "
        "--manifest {input.prepared:q}/sequence_manifest_{wildcards.shard:q}.tsv "
        "--regions {input.prepared:q}/region_manifest_{wildcards.shard:q}.tsv "
        "--model {input.model:q} --metadata {input.metadata:q} {MPRA_FORWARD_FLAGS} --output {output:q}"


rule inference_mpra_endogenous:
    input:
        scores=expand(str(MPRA_INFERENCE / "endogenous_shards/{shard}/scores.parquet"), shard=MPRA_SHARDS),
        design=[artifact("mpra_ingenome_alphagenome_v1", name) for name in
                ["pair_inventory.tsv.gz", "pair_replicates.tsv.gz", "hosts.tsv", "shuffle_blocks.tsv.gz", "build_report.json"]],
        code=SCRIPTS / "mpra/collect_predictions.py",
    output:
        MPRA_INFERENCE / "endogenous/sequence_scores.tsv.gz",
    params:
        design=lambda w, input: str(Path(input.design[0]).parent),
        outdir=MPRA_INFERENCE / "endogenous",
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/mpra/collect_predictions.py --scores {input.scores:q} "
        "--design {params.design:q} --out {params.outdir:q}"

# AG2 shares the corrected reporter observations and estimator definitions.
MPRA_AG2 = RESULTS / "mpra_ag2"
MPRA_AG2_CONFIG = str(smb_config.resolve(CFG["benchmarks"].get("mpra_ag2", "config/benchmarks/mpra_ag2.yaml")))

rule mpra_ag2_reporter_parameters:
    input:
        pairs=artifact("mpra_reporter_observations_v1", "pairs.tsv.gz"),
        scores=artifact("mpra_reporter_alphagenome2_v1", "reporter_exon_sums.parquet"),
        tracks=artifact("mpra_reporter_alphagenome2_v1", "selected_tracks.tsv"),
        config=MPRA_AG2_CONFIG,
        code=[SCRIPTS / "mpra/reporter_parameters.py", SCRIPTS / "mpra/estimators.py"],
    output:
        observations=MPRA_AG2 / "reporter_parameters/observations.tsv",
        statistics=MPRA_AG2 / "reporter_parameters/statistics.tsv",
        pairs=MPRA_AG2 / "reporter_parameters/pair_metrics.parquet",
        expression=MPRA_AG2 / "reporter_parameters/expression_records.tsv.gz",
        expression_stats=MPRA_AG2 / "reporter_parameters/expression_statistics.tsv",
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/mpra/reporter_parameters.py --pairs {input.pairs:q} "
        "--scores {input.scores:q} --benchmark-config {input.config:q} --outdir {MPRA_AG2:q}/reporter_parameters"

rule mpra_ag2_reporter_models:
    input:
        observations=rules.mpra_ag2_reporter_parameters.output.observations,
        pairs=rules.mpra_ag2_reporter_parameters.output.pairs,
        config=MPRA_AG2_CONFIG,
        code=[SCRIPTS / "mpra/reporter_models.py", SCRIPTS / "mpra/estimators.py"],
    output:
        residuals=MPRA_AG2 / "residuals/residuals.tsv",
        residual_stats=MPRA_AG2 / "residuals/statistics.tsv",
        basal_response=MPRA_AG2 / "basal_response/basal_response.tsv",
        basal_response_stats=MPRA_AG2 / "basal_response/statistics.tsv",
        mpra_formulas=MPRA_AG2 / "reconstructions/mpra_formula_comparisons.tsv.gz",
        ag_formulas=MPRA_AG2 / "reconstructions/ag_formula_comparisons.tsv.gz",
        formula_stats=MPRA_AG2 / "reconstructions/statistics.tsv",
    shell:
        "{MPRA_ENV} {PY:q} {SCRIPTS:q}/mpra/reporter_models.py --parameters-dir {MPRA_AG2:q}/reporter_parameters "
        "--benchmark-config {input.config:q} --outdir {MPRA_AG2:q}"

PAPER_STATISTICS.extend([str(MPRA_AG2 / p) for p in ["reporter_parameters/statistics.tsv", "residuals/statistics.tsv", "reconstructions/statistics.tsv"]])
