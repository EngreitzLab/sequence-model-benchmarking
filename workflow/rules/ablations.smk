# Sequence ablations: Figure 2d and S2b-g. See docs/benchmarks/ablations.md.
# Paper inputs are release artifacts; optional inference_* rules are separate.

ABL = RESULTS / "ablations"
ABL_CONFIG = str(smb_config.resolve(CFG["benchmarks"]["ablations"]))
ABL_SCRIPTS = SCRIPTS / "ablations"
ABL_R_ENV = (f"R_LIBS_USER={R_LIBS} " if R_LIBS else "") + "OMP_NUM_THREADS=1"
ABL_BOOT = 1000  # feature and composition gene-bootstrap draws (config: bootstrap.iterations)


def _abl(name):
    return {
        "regional": "ablations_regional_k562_v1",
        "feature": "ablations_feature_k562_v1",
        "composition": "ablations_composition_k562_v1",
    }[name]


rule ablations_regional_prepare:
    input:
        scores=artifact(_abl("regional"), "scores.tsv.gz"),
        labels=artifact(_abl("regional"), "labels.tsv.gz"),
        geometry=artifact(_abl("regional"), "mask_geometry.tsv.gz"),
        config=ABL_CONFIG,
    output:
        pairs=ABL / "regional/cohort/pair_table.tsv.gz",
        metric=ABL / "regional/cohort/auprc_input.tsv",
        checks=ABL / "regional/cohort/checks.json",
    shell:
        "OMP_NUM_THREADS=1 {PY} {ABL_SCRIPTS}/regional.py prepare --scores {input.scores} "
        "--labels {input.labels} --geometry {input.geometry} --config {input.config} "
        "--out {ABL}/regional/cohort"


rule ablations_regional_auprc:
    input:
        ABL / "regional/cohort/auprc_input.tsv",
    output:
        ABL / "regional/auprc/auprc_points.tsv",
    shell:
        "{ABL_R_ENV} {RSCRIPT} --vanilla {ABL_SCRIPTS}/auprc_bootstrap.R {input} {ABL}/regional/auprc 0 42"


rule ablations_regional_summarize:
    input:
        ABL / "regional/cohort/pair_table.tsv.gz",
        ABL / "regional/auprc/auprc_points.tsv",
        config=ABL_CONFIG,
    output:
        ABL / "regional/fig2d_replicates.tsv",
        ABL / "regional/fig2d_summary.tsv",
        ABL / "regional/s2c_spearman.tsv",
        ABL / "regional/s2b_statistics.tsv",
        ABL / "regional/s2b_plotted.tsv",
    shell:
        "OMP_NUM_THREADS=1 {PY} {ABL_SCRIPTS}/regional.py summarize --dir {ABL}/regional --config {input.config}"


rule ablations_feature_prepare:
    input:
        scores=artifact(_abl("feature"), "scores.tsv.gz"),
        labels=artifact(_abl("feature"), "labels.tsv.gz"),
        conditions=artifact(_abl("feature"), "conditions.tsv"),
        config=ABL_CONFIG,
    output:
        ABL / "feature/cohort/source_table.tsv.gz",
        ABL / "feature/cohort/auprc_input.tsv",
        ABL / "feature/cohort/cohort_counts.tsv",
    shell:
        "OMP_NUM_THREADS=1 {PY} {ABL_SCRIPTS}/feature.py prepare --scores {input.scores} "
        "--labels {input.labels} --conditions {input.conditions} --config {input.config} --out {ABL}/feature/cohort"


rule ablations_feature_auprc:
    # About 25 min single-threaded (12 conditions x 1,000 draws x 7 AUPRCs).
    input:
        ABL / "feature/cohort/auprc_input.tsv",
    output:
        ABL / "feature/auprc/auprc_points.tsv",
        ABL / "feature/auprc/bootstrap_draws.tsv",
    shell:
        "{ABL_R_ENV} {RSCRIPT} --vanilla {ABL_SCRIPTS}/auprc_bootstrap.R {input} {ABL}/feature/auprc "
        "{ABL_BOOT} 42 combo"


rule ablations_feature_summarize:
    input:
        ABL / "feature/cohort/source_table.tsv.gz",
        ABL / "feature/auprc/auprc_points.tsv",
        ABL / "feature/auprc/bootstrap_draws.tsv",
        config=ABL_CONFIG,
    output:
        ABL / "feature/s2d_contributors.tsv",
        ABL / "feature/s2d_means.tsv",
        ABL / "feature/s2d_bootstrap_statistics.tsv",
        ABL / "feature/s2e_spearman.tsv",
    shell:
        "OMP_NUM_THREADS=1 {PY} {ABL_SCRIPTS}/feature.py summarize --dir {ABL}/feature --config {input.config}"


rule ablations_composition_prepare:
    input:
        scores=artifact(_abl("composition"), "scores.tsv.gz"),
        labels=artifact(_abl("composition"), "labels.tsv.gz"),
        conditions=artifact(_abl("composition"), "conditions.tsv"),
        runs=artifact(_abl("composition"), "run_metadata.json"),
        config=ABL_CONFIG,
    output:
        ABL / "composition/cohort/source_table.tsv.gz",
        ABL / "composition/cohort/auprc_input.tsv",
        ABL / "composition/cohort/conditions.tsv",
    shell:
        "OMP_NUM_THREADS=1 {PY} {ABL_SCRIPTS}/composition.py prepare --scores {input.scores} "
        "--labels {input.labels} --conditions {input.conditions} --run-metadata {input.runs} "
        "--config {input.config} --out {ABL}/composition/cohort"


rule ablations_composition_auprc:
    # About 10 min single-threaded (33 series x 1,000 draws).
    input:
        ABL / "composition/cohort/auprc_input.tsv",
    output:
        ABL / "composition/auprc/auprc_points.tsv",
        ABL / "composition/auprc/bootstrap_draws.tsv",
    shell:
        "{ABL_R_ENV} {RSCRIPT} --vanilla {ABL_SCRIPTS}/auprc_bootstrap.R {input} {ABL}/composition/auprc "
        "{ABL_BOOT} 42"


rule ablations_composition_summarize:
    input:
        ABL / "composition/cohort/source_table.tsv.gz",
        ABL / "composition/auprc/auprc_points.tsv",
        ABL / "composition/auprc/bootstrap_draws.tsv",
        config=ABL_CONFIG,
    output:
        ABL / "composition/s2f_statistics.tsv",
        ABL / "composition/s2g_spearman.tsv",
    shell:
        "OMP_NUM_THREADS=1 {PY} {ABL_SCRIPTS}/composition.py summarize --dir {ABL}/composition "
        "--config {input.config}"


rule ablations_render_2d:
    input:
        ABL / "regional/fig2d_summary.tsv",
        ABL / "regional/fig2d_replicates.tsv",
    output:
        RESULTS / "figures/figure_2/2d.svg",
        RESULTS / "figures/figure_2/2d.png",
    shell:
        "{PY} {FIGURES}/figure_2/render_ablations.py --regional {ABL}/regional --out {RESULTS}/figures/figure_2"


rule ablations_render_s2:
    input:
        ABL / "regional/s2b_plotted.tsv",
        ABL / "regional/s2c_spearman.tsv",
        ABL / "feature/s2d_means.tsv",
        ABL / "feature/s2e_spearman.tsv",
        ABL / "composition/s2f_statistics.tsv",
        ABL / "composition/s2g_spearman.tsv",
        FIGURES / "supplementary/figure_s2/assets/s2d_schematic.svg",
        FIGURES / "supplementary/figure_s2/assets/s2f_schematic.svg",
    output:
        [RESULTS / f"figures/figure_s2/{p}.{ext}" for p in ["s2b", "s2c", "s2e", "s2g"] for ext in ["svg", "png"]],
        [RESULTS / f"figures/figure_s2/{p}_plot.{ext}" for p in ["s2d", "s2f"] for ext in ["svg", "png"]],
        RESULTS / "figures/figure_s2/s2d.svg",
        RESULTS / "figures/figure_s2/s2f.svg",
    shell:
        "{PY} {FIGURES}/supplementary/figure_s2/render_ablations.py --regional {ABL}/regional "
        "--feature {ABL}/feature --composition {ABL}/composition --out {RESULTS}/figures/figure_s2"


PAPER_STATISTICS += [
    ABL / "regional/fig2d_summary.tsv",
    ABL / "regional/s2b_statistics.tsv",
    ABL / "regional/s2c_spearman.tsv",
    ABL / "feature/s2d_bootstrap_statistics.tsv",
    ABL / "feature/s2e_spearman.tsv",
    ABL / "composition/s2f_statistics.tsv",
    ABL / "composition/s2g_spearman.tsv",
]
PAPER_FIGURES += [
    RESULTS / "figures/figure_2/2d.svg",
    RESULTS / "figures/figure_s2/s2b.svg",
    RESULTS / "figures/figure_s2/s2c.svg",
    RESULTS / "figures/figure_s2/s2d.svg",
    RESULTS / "figures/figure_s2/s2e.svg",
    RESULTS / "figures/figure_s2/s2f.svg",
    RESULTS / "figures/figure_s2/s2g.svg",
]


# Optional rescoring of the exact released mask designs, outside paper targets.
import pandas as pd
ABL_INFERENCE = RESULTS / "inference/ablations"
ABL_DESIGNS = Path(artifact("ablations_inference_designs_v1", "conditions.json")).parent
ABL_REF = CFG.get("reference", {})
ABL_FASTA = smb_config.resolve(ABL_REF.get("hg38_fasta", "resources/reference/hg38.fa"))
ABL_ANNOTATION = smb_config.resolve(ABL_REF.get("gencode_v46_annotation", "resources/reference/gencode.v46.annotation.parquet"))
ABL_METADATA = smb_config.resolve(ABL_REF.get("alphagenome_track_metadata_human", "resources/reference/track_metadata_human.parquet"))
ABL_CHECKPOINT = smb_config.resolve(CFG.get("checkpoints", {}).get("alphagenome_all_folds", "resources/models/alphagenome_all_folds.safetensors"))
ABL_CONDITION_FILE = REPO / "config/scoring/ablations_conditions.tsv"
ABL_CONDITIONS = pd.read_csv(ABL_CONDITION_FILE, sep="\t")
ABL_INFER_CODE = [ABL_SCRIPTS / "infer.py", *sorted((ABL_SCRIPTS / "legacy").rglob("*.py"))]
ABL_INFER_PY = CFG.get("software", {}).get("inference_python", PY)
ABL_CHECKPOINT_SHA256 = "8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595"
ABL_COLLECTED_FILES = {
    family: ["scores.tsv.gz", "labels.tsv.gz", "run_metadata.json", "provenance.json",
             "mask_geometry.tsv.gz" if family == "regional" else "conditions.tsv"]
    for family in ["regional", "feature", "composition"]
}


def _abl_raw(family, suffix):
    return [ABL_INFERENCE / f"{r.family}/{r.condition}/scores.tsv{suffix}"
            for r in ABL_CONDITIONS.loc[ABL_CONDITIONS.family.eq(family)].itertuples()]


def _abl_design_files(wildcards):
    import json
    package = ABL_DESIGNS / "conditions.json"
    if not package.exists():
        return []  # The explicit conditions.json input reports the missing release.
    recipes = json.loads(package.read_text())["conditions"]
    selected = [row for row in recipes if row["family"] == wildcards.family and row["condition"] == wildcards.condition]
    if len(selected) != 1:
        raise ValueError("Ablation condition is absent or duplicated in the release")
    return [str(ABL_DESIGNS / selected[0][key]) for key in
            ["pairs", "perturbation_intervals_path", "compact_perturbation_spec_path"] if selected[0].get(key)]


rule inference_ablations_prepare:
    input:
        designs=ABL_DESIGNS / "conditions.json",
        design_files=_abl_design_files,
        fasta=ABL_FASTA, annotation=ABL_ANNOTATION, metadata=ABL_METADATA,
        fasta_index=str(ABL_FASTA) + ".fai",
        code=ABL_INFER_CODE,
    output:
        checks=ABL_INFERENCE / "{family}/{condition}/checks.json",
        provenance=ABL_INFERENCE / "{family}/{condition}/preparation/provenance.json",
    wildcard_constraints:
        family="regional|feature|composition",
    resources:
        mem_mb=8000,
    shell:
        "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 {ABL_INFER_PY} {ABL_SCRIPTS}/infer.py "
        "--designs {ABL_DESIGNS:q} --family {wildcards.family} --condition {wildcards.condition:q} "
        "--fasta {input.fasta:q} --annotation {input.annotation:q} --metadata {input.metadata:q} "
        "--output {output.checks:q} --prepare-only"


rule inference_ablations_bind:
    input:
        designs=ABL_DESIGNS / "conditions.json",
        design_files=_abl_design_files,
        fasta=ABL_FASTA, annotation=ABL_ANNOTATION, metadata=ABL_METADATA,
        fasta_index=str(ABL_FASTA) + ".fai",
        checkpoint=ABL_CHECKPOINT,
        code=ABL_INFER_CODE,
    output:
        identity=ABL_INFERENCE / "{family}/{condition}/scores.tsv.resume.json",
        provenance=ABL_INFERENCE / "{family}/{condition}/resume_binding/provenance.json",
    wildcard_constraints:
        family="regional|feature|composition",
    params:
        scores=lambda w: str(ABL_INFERENCE / w.family / w.condition / "scores.tsv"),
    resources:
        mem_mb=4000,
    shell:
        "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 {ABL_INFER_PY} {ABL_SCRIPTS}/infer.py "
        "--designs {ABL_DESIGNS:q} --family {wildcards.family} --condition {wildcards.condition:q} "
        "--fasta {input.fasta:q} --annotation {input.annotation:q} --metadata {input.metadata:q} "
        "--checkpoint {input.checkpoint:q} --checkpoint-sha256 {ABL_CHECKPOINT_SHA256} "
        "--output {params.scores:q} --identity-only"


rule inference_ablations_condition:
    input:
        check=ABL_INFERENCE / "{family}/{condition}/checks.json",
        designs=ABL_DESIGNS / "conditions.json",
        design_files=_abl_design_files,
        fasta=ABL_FASTA, annotation=ABL_ANNOTATION, metadata=ABL_METADATA,
        fasta_index=str(ABL_FASTA) + ".fai",
        checkpoint=ABL_CHECKPOINT,
        identity=ABL_INFERENCE / "{family}/{condition}/scores.tsv.resume.json",
        code=ABL_INFER_CODE,
    output:
        scores=ABL_INFERENCE / "{family}/{condition}/scores.tsv",
        run=ABL_INFERENCE / "{family}/{condition}/scores.tsv.run.json",
        provenance=ABL_INFERENCE / "{family}/{condition}/provenance.json",
    wildcard_constraints:
        family="regional|feature|composition",
    resources:
        mem_mb=64000,
        gpu=1,
    shell:
        "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 {ABL_INFER_PY} {ABL_SCRIPTS}/infer.py "
        "--designs {ABL_DESIGNS:q} --family {wildcards.family} --condition {wildcards.condition:q} "
        "--fasta {input.fasta:q} --annotation {input.annotation:q} --metadata {input.metadata:q} "
        "--checkpoint {input.checkpoint:q} --checkpoint-sha256 {ABL_CHECKPOINT_SHA256} --output {output.scores:q}"


rule inference_ablations:
    input:
        [ABL_INFERENCE / "collected" / family / name
         for family, names in ABL_COLLECTED_FILES.items() for name in names],


rule inference_ablations_collect:
    input:
        scores=lambda w: _abl_raw(w.family, ""),
        runs=lambda w: _abl_raw(w.family, ".run.json"),
        identities=lambda w: _abl_raw(w.family, ".resume.json"),
        designs=ABL_DESIGNS / "conditions.json",
        reference=lambda w: [artifact(_abl(w.family), name) for name in
                            ["labels.tsv.gz", "mask_geometry.tsv.gz" if w.family == "regional" else "conditions.tsv"]],
        code=[ABL_SCRIPTS / "collect_scores.py", SCRIPTS / "release/stage_ablations.py"],
    output:
        scores=ABL_INFERENCE / "collected/{family}/scores.tsv.gz",
        labels=ABL_INFERENCE / "collected/{family}/labels.tsv.gz",
        conditions=ABL_INFERENCE / "collected/{family}/conditions.tsv",
        metadata=ABL_INFERENCE / "collected/{family}/run_metadata.json",
        provenance=ABL_INFERENCE / "collected/{family}/provenance.json",
    wildcard_constraints:
        family="feature|composition",
    params:
        reference=lambda w, input: str(Path(input.reference[0]).parent),
        out=lambda w: str(ABL_INFERENCE / "collected" / w.family),
    shell:
        "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 {PY} {ABL_SCRIPTS}/collect_scores.py "
        "--family {wildcards.family} --designs {ABL_DESIGNS:q} --predictions {ABL_INFERENCE:q} "
        "--reference {params.reference:q} --out {params.out:q}"


rule inference_ablations_collect_regional:
    input:
        scores=_abl_raw("regional", ""),
        runs=_abl_raw("regional", ".run.json"),
        identities=_abl_raw("regional", ".resume.json"),
        designs=ABL_DESIGNS / "conditions.json",
        reference=[artifact(_abl("regional"), name) for name in ["labels.tsv.gz", "mask_geometry.tsv.gz"]],
        code=[ABL_SCRIPTS / "collect_scores.py", SCRIPTS / "release/stage_ablations.py"],
    output:
        scores=ABL_INFERENCE / "collected/regional/scores.tsv.gz",
        labels=ABL_INFERENCE / "collected/regional/labels.tsv.gz",
        geometry=ABL_INFERENCE / "collected/regional/mask_geometry.tsv.gz",
        metadata=ABL_INFERENCE / "collected/regional/run_metadata.json",
        provenance=ABL_INFERENCE / "collected/regional/provenance.json",
    params:
        reference=lambda w, input: str(Path(input.reference[0]).parent),
        out=ABL_INFERENCE / "collected/regional",
    shell:
        "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 {PY} {ABL_SCRIPTS}/collect_scores.py "
        "--family regional --designs {ABL_DESIGNS:q} --predictions {ABL_INFERENCE:q} "
        "--reference {params.reference:q} --out {params.out:q}"
