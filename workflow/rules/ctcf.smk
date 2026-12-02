# CTCF downstream steps consume released condition-level predictions and counts.
CTCF = RESULTS / "ctcf"
CTCF_CONFIG = str(smb_config.resolve(CFG["benchmarks"]["ctcf"]))
CTCF_SCRIPTS = SCRIPTS / "ctcf"
CTCF_CAR2 = Path(artifact("ctcf_car2_alphagenome_v1", "sequences.tsv")).parent
CTCF_HUMAN = Path(artifact("ctcf_human_alphagenome_v1", "sequences.tsv")).parent
CTCF_SIM = Path(artifact("ctcf_cohesin_simulation_v1", "car2_geometries.json")).parent
CTCF_ENV = "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1"

rule ctcf_car2_readouts:
    input:
        observed=artifact("ctcf_car2_observed_v1", "foldes_fig5b_observed.tsv"),
        data=[str(CTCF_CAR2 / f) for f in ["rna_scores.tsv", "regions.tsv", "contact_scores.tsv", "contact_pixels.tsv"]],
        code=[str(CTCF_SCRIPTS / f) for f in ["car2_readouts.py", "ctcf_core.py"]],
    output:
        expression=CTCF / "car2/expression.tsv",
        contact=CTCF / "car2/contact.tsv",
        check=CTCF / "car2/exon_sum_check.tsv",
    shell:
        "{CTCF_ENV} {PY:q} {CTCF_SCRIPTS:q}/car2_readouts.py --observed {input.observed:q} "
        "--car2-dir {CTCF_CAR2:q} --out-dir {CTCF:q}/car2 --data-dir {DATA:q}"

rule ctcf_human_readouts:
    input:
        data=[str(CTCF_HUMAN / f) for f in ["sequences.tsv", "gencode_v46_target_genes.tsv", "rna_scores.tsv", "promoter_exon_masks.tsv", "regions.tsv", "contact_pixels.tsv"]],
        code=[str(CTCF_SCRIPTS / f) for f in ["human_readouts.py", "ctcf_core.py"]],
    output:
        rna=CTCF / "human/rna_per_locus.tsv",
        contact=CTCF / "human/contact_per_locus.tsv",
        rna_summary=CTCF / "human/rna_summary.tsv",
        contact_summary=CTCF / "human/contact_summary.tsv",
    shell:
        "{CTCF_ENV} {PY:q} {CTCF_SCRIPTS:q}/human_readouts.py --human-dir {CTCF_HUMAN:q} "
        "--out-dir {CTCF:q}/human --data-dir {DATA:q}"

rule ctcf_simulation_summary:
    input:
        counts=[str(CTCF_SIM / f"{p}_replicate_readouts.tsv") for p in ["car2", "human"]],
        config=CTCF_CONFIG,
        code=[str(CTCF_SCRIPTS / f) for f in ["simulation_summary.py", "ctcf_core.py"]],
    output:
        all=CTCF / "simulation/normalized_readouts_all_parameters.tsv",
        car2=CTCF / "simulation/car2_selected.tsv",
        human=CTCF / "simulation/human_selected.tsv",
    shell:
        "{CTCF_ENV} {PY:q} {CTCF_SCRIPTS:q}/simulation_summary.py --simulation-dir {CTCF_SIM:q} "
        "--config {input.config:q} --out-dir {CTCF:q}/simulation --data-dir {DATA:q}"

rule ctcf_chip_profiles:
    input:
        data=[str(CTCF_CAR2 / f) for f in ["sequences.tsv", "regions.tsv", "edits.tsv", "chip_profiles.npz"]],
        code=[str(CTCF_SCRIPTS / f) for f in ["chip_profiles.py", "ctcf_core.py"]],
    output:
        profiles=CTCF / "car2_chip/difference_profiles.npz",
        summary=CTCF / "car2_chip/summary.tsv",
        sites=CTCF / "car2_chip/sites.tsv",
        features=CTCF / "car2_chip/features.json",
    shell:
        "{CTCF_ENV} {PY:q} {CTCF_SCRIPTS:q}/chip_profiles.py --car2-dir {CTCF_CAR2:q} "
        "--out-dir {CTCF:q}/car2_chip --data-dir {DATA:q}"

rule ctcf_verify_constructs:
    input:
        car2=[str(CTCF_CAR2 / f) for f in ["sequences.tsv", "regions.tsv", "edits.tsv", "cassettes.tsv", "run_metadata.json"]],
        human=[str(CTCF_HUMAN / f) for f in ["sequences.tsv", "regions.tsv", "edits.tsv", "cassettes.tsv", "promoter_exon_masks.tsv", "promoter_transcripts.tsv", "gencode_v46_target_genes.tsv"]],
        simulation=[str(CTCF_SIM / f"{p}_{f}") for p in ["car2", "human"] for f in ["geometries.json", "source_aliases.tsv"]],
        code=[str(CTCF_SCRIPTS / f) for f in ["verify_constructs.py", "ctcf_core.py"]],
    output:
        CTCF / "verification/verification.json",
    shell:
        "{CTCF_ENV} {PY:q} {CTCF_SCRIPTS:q}/verify_constructs.py --car2-dir {CTCF_CAR2:q} "
        "--human-dir {CTCF_HUMAN:q} --simulation-dir {CTCF_SIM:q} "
        "--out-dir {CTCF:q}/verification --data-dir {DATA:q}"

rule ctcf_figure_2:
    input:
        data=[str(CTCF / f) for f in ["car2/expression.tsv", "car2/contact.tsv", "simulation/car2_selected.tsv", "human/rna_summary.tsv", "human/contact_summary.tsv", "verification/verification.json"]],
        config=CTCF_CONFIG,
        renderer=str(FIGURES / "figure_2/render_ctcf.py"),
        artwork=str(FIGURES / "figure_2/assets/ctcf_architectures_2j.svg"),
    output:
        [str(RESULTS / "figures/figure_2" / f"{p}.{ext}") for p in ["2j", "2k", "2l", "2m", "2n", "2kl_legend"] for ext in ["svg", "png"]],
    shell:
        "{CTCF_ENV} {PY:q} {input.renderer:q} --ctcf {CTCF:q} --config {input.config:q} --out {RESULTS:q}/figures/figure_2"

rule ctcf_figure_s4:
    input:
        data=[str(CTCF / f) for f in ["car2_chip/difference_profiles.npz", "car2_chip/summary.tsv", "car2_chip/sites.tsv", "car2_chip/features.json", "human/rna_per_locus.tsv", "human/contact_per_locus.tsv", "simulation/human_selected.tsv", "verification/verification.json"]],
        renderer=str(FIGURES / "supplementary/figure_s4/render_ctcf.py"),
        artwork=str(FIGURES / "supplementary/figure_s4/assets/architectures_source.svg"),
    output:
        svg=RESULTS / "figures/figure_s4/figure_s4.svg",
        png=RESULTS / "figures/figure_s4/figure_s4.png",
    shell:
        "{CTCF_ENV} {PY:q} {input.renderer:q} --ctcf {CTCF:q} --out {RESULTS:q}/figures/figure_s4"

# A short deterministic simulation is explicit and never required by paper targets.
rule ctcf_simulator_smoke:
    input:
        engine=CTCF / "simulator/engine/engine.json",
        reference=[str(CTCF_SIM / f"{p}_{f}") for p in ["car2", "human"] for f in ["parameters.json", "geometries.json", "physical_runs.tsv", "block_summaries.parquet"]],
    output:
        CTCF / "simulator/smoke/smoke.json",
    shell:
        "{CTCF_ENV} {PY:q} {CTCF_SCRIPTS:q}/simulator/smoke_check.py --engine-dir {CTCF:q}/simulator/engine "
        "--simulation-dir {CTCF_SIM:q} --out-dir {CTCF:q}/simulator/smoke"

PAPER_STATISTICS.extend([str(CTCF / p) for p in ["car2/expression.tsv", "car2/contact.tsv", "human/rna_summary.tsv", "human/contact_summary.tsv", "simulation/car2_selected.tsv", "simulation/human_selected.tsv", "car2_chip/summary.tsv", "verification/verification.json"]])
PAPER_FIGURES.extend([str(RESULTS / "figures/figure_2" / f"{p}.{ext}") for p in ["2j", "2k", "2l", "2m", "2n", "2kl_legend"] for ext in ["svg", "png"]])
PAPER_FIGURES.extend([str(RESULTS / "figures/figure_s4" / f"figure_s4.{ext}") for ext in ["svg", "png"]])

CTCF_PREP = CTCF / "prepared"
CTCF_REFERENCE = CFG.get("reference", {})
CTCF_WEIGHT = str(smb_config.resolve(CFG.get("checkpoints",{}).get("alphagenome_all_folds","UNRESOLVED_alphagenome_checkpoint")))
CTCF_INFER_PY = CFG.get("software",{}).get("inference_python",PY)


def ctcf_reference(wildcards, human, mouse):
    key = human if wildcards.organism == "human" else mouse
    return str(smb_config.resolve(CTCF_REFERENCE.get(key,"UNRESOLVED_"+key)))

rule ctcf_prepare_sequences:
    input:
        data=lambda w:[str((CTCF_HUMAN if w.organism=="human" else CTCF_CAR2)/f) for f in ["sequences.tsv","edits.tsv","alternate_sequences.tsv","regions.tsv"]] + ([str(CTCF_HUMAN/"promoter_exon_masks.tsv")] if w.organism=="human" else []),
        fasta=lambda w:ctcf_reference(w,"hg38_fasta","mm10_fasta"),
    output:
        manifest=CTCF_PREP / "{organism}/sequence_manifest.tsv",
        regions=CTCF_PREP / "{organism}/region_manifest.tsv",
        fasta=CTCF_PREP / "{organism}/sequences.fa",
    wildcard_constraints:
        organism="human|car2",
    params:
        directory=lambda w:str(CTCF_HUMAN if w.organism=="human" else CTCF_CAR2),
    shell:
        "{CTCF_ENV} {PY:q} {CTCF_SCRIPTS:q}/prepare_sequences.py --construct-dir {params.directory:q} "
        "--fasta {input.fasta:q} --out-dir {CTCF_PREP:q}/{wildcards.organism:q}"

rule inference_ctcf_rna:
    input:
        manifest=CTCF_PREP / "{organism}/sequence_manifest.tsv",
        regions=CTCF_PREP / "{organism}/region_manifest.tsv",
        metadata=lambda w:ctcf_reference(w,"alphagenome_track_metadata_human","alphagenome_track_metadata_mouse"),
        model=CTCF_WEIGHT,
    output:
        CTCF / "predictions/{organism}/rna/scores.parquet",
    wildcard_constraints:
        organism="human|car2",
    params:
        tracks=lambda w:"rna_seq:119,390" if w.organism=="human" else "rna_seq:26",
        species=lambda w:"human" if w.organism=="human" else "mouse",
        directory=lambda w:str(CTCF / "predictions" / w.organism / "rna"),
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{CTCF_ENV} {CTCF_INFER_PY:q} {SCRIPTS:q}/scoring/explicit_forward.py --manifest {input.manifest:q} "
        "--regions {input.regions:q} --metadata {input.metadata:q} --track-config {params.tracks:q} "
        "--resolution 1 --model {input.model:q} --checkpoint-sha256 8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595 --expected-organism {params.species:q} "
        "--profile-dir {params.directory:q}/profiles --output {output:q}"

rule inference_ctcf_contact:
    input:
        manifest=CTCF_PREP / "{organism}/sequence_manifest.tsv",
        regions=CTCF_PREP / "{organism}/region_manifest.tsv",
        metadata=lambda w:ctcf_reference(w,"alphagenome_track_metadata_human","alphagenome_track_metadata_mouse"),
        model=CTCF_WEIGHT,
    output:
        CTCF / "predictions/{organism}/contact/scores.parquet",
    wildcard_constraints:
        organism="human|car2",
    params:
        tracks=lambda w:"contact_maps:2" if w.organism=="human" else "contact_maps:3",
        species=lambda w:"human" if w.organism=="human" else "mouse",
        selectors=lambda w:"target_promoter_1kb,target_enhancer_domain,target_enhancer_E*" if w.organism=="human" else "Car2_TSS_1kb,CE2",
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{CTCF_ENV} {CTCF_INFER_PY:q} {CTCF_SCRIPTS:q}/score_contact.py --manifest {input.manifest:q} "
        "--regions {input.regions:q} --metadata {input.metadata:q} --track-config {params.tracks:q} "
        "--model {input.model:q} --checkpoint-sha256 8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595 --expected-organism {params.species:q} --region-selectors {params.selectors:q} --output {output:q}"

rule inference_ctcf_chip:
    input:
        manifest=CTCF_PREP / "car2/sequence_manifest.tsv",
        regions=CTCF_PREP / "car2/region_manifest.tsv",
        metadata=str(smb_config.resolve(CTCF_REFERENCE.get("alphagenome_track_metadata_mouse","UNRESOLVED_alphagenome_track_metadata_mouse"))),
        model=CTCF_WEIGHT,
    output:
        CTCF / "predictions/car2/chip/scores.parquet",
    resources:
        gpu=1,mem_mb=65536,runtime=240,
    shell:
        "{CTCF_ENV} {CTCF_INFER_PY:q} {SCRIPTS:q}/scoring/explicit_forward.py --manifest {input.manifest:q} "
        "--regions {input.regions:q} --metadata {input.metadata:q} --track-config chip_tf:96 --resolution 128 "
        "--model {input.model:q} --checkpoint-sha256 8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595 --expected-organism mouse --profile-dir {CTCF:q}/predictions/car2/chip/profiles --output {output:q}"

rule ctcf_compare_reference:
    input:
        data=[str(CTCF / f) for f in ["car2/expression.tsv","car2/contact.tsv","human/rna_per_locus.tsv","human/contact_per_locus.tsv","human/rna_summary.tsv","human/contact_summary.tsv","simulation/human_selected.tsv","simulation/car2_selected.tsv","car2_chip/difference_profiles.npz"]],
        references=[str(FIGURES / f) for f in ["figure_2/source_data/2k_reference.tsv","figure_2/source_data/2l_reference.tsv","figure_2/source_data/2m_reference.tsv","figure_2/source_data/2n_reference.tsv","supplementary/figure_s4/source_data/s4a_profiles_reference.npz","supplementary/figure_s4/source_data/s4b_rna_reference.tsv","supplementary/figure_s4/source_data/s4b_contact_reference.tsv","supplementary/figure_s4/source_data/s4b_simulation_reference.tsv"]],
    output:
        CTCF / "reference_comparison/reference_comparison.json",
    shell:
        "{CTCF_ENV} {PY:q} {CTCF_SCRIPTS:q}/compare_reference.py --ctcf {CTCF:q} --figures {FIGURES:q} --out-dir {CTCF:q}/reference_comparison"

rule ctcf_prepare_inputs:
    input:
        CTCF_PREP / "human/sequence_manifest.tsv",
        CTCF_PREP / "car2/sequence_manifest.tsv",

rule inference_ctcf:
    input:
        [str(CTCF / f"predictions/{organism}/{head}/scores.parquet") for organism in ["human","car2"] for head in ["rna","contact"]],
        CTCF / "predictions/car2/chip/scores.parquet",

MPRA_AG2 = RESULTS / "mpra_ag2"
CTCF_AG2 = RESULTS / "ctcf_ag2"
CTCF_AG2_INPUT = Path(artifact("ctcf_alphagenome2_v1", "contact_pixels.parquet")).parent

rule ctcf_ag2_readouts:
    input:
        config=CTCF_CONFIG,
        data=[str(CTCF_AG2_INPUT / f"{n}.parquet") for n in ["car2_rna_exon_sums", "human_rna_exon_sums", "contact_pixels", "car2_region_manifest", "car2_sequence_manifest", "ten_loci_region_manifest", "ten_loci_sequence_manifest"]],
        code=[str(CTCF_SCRIPTS / f) for f in ["ag2_readouts.py", "ctcf_core.py"]],
    output:
        [str(CTCF_AG2 / f"{n}.tsv") for n in ["car2_rna", "car2_contact", "ag2_native", "ag2_hct116_native", "ag2_k562_native", "native_summary"]],
    shell:
        "{CTCF_ENV} {PY:q} {CTCF_SCRIPTS:q}/ag2_readouts.py --input-dir {CTCF_AG2_INPUT:q} --config {input.config:q} --out-dir {CTCF_AG2:q}"

rule mechanistic_figure_s5:
    input:
        mpra=[str(MPRA_AG2 / p) for p in ["reporter_parameters/observations.tsv", "reporter_parameters/statistics.tsv", "reporter_parameters/expression_records.tsv.gz", "reporter_parameters/expression_statistics.tsv", "residuals/residuals.tsv", "residuals/statistics.tsv", "basal_response/basal_response.tsv", "basal_response/statistics.tsv", "reconstructions/ag_formula_comparisons.tsv.gz", "reconstructions/statistics.tsv"]],
        ctcf=rules.ctcf_ag2_readouts.output,
        observed=artifact("ctcf_car2_observed_v1", "foldes_fig5b_observed.tsv"),
        simulation=CTCF / "simulation/car2_selected.tsv",
        renderer=FIGURES / "supplementary/figure_s5/render_mpra_ctcf.py",
    output:
        [str(RESULTS / "figures/figure_s5" / f"S5{p}.{ext}") for p in "efghijklmnopq" for ext in ["svg", "png"]],
    shell:
        "{CTCF_ENV} {PY:q} {input.renderer:q} --mpra {MPRA_AG2:q} --ctcf {CTCF_AG2:q} "
        "--observed {input.observed:q} --simulation {input.simulation:q} --out {RESULTS:q}/figures/figure_s5"

PAPER_STATISTICS.extend([str(CTCF_AG2 / "native_summary.tsv"), str(CTCF_AG2 / "car2_rna.tsv"), str(CTCF_AG2 / "car2_contact.tsv")])
PAPER_FIGURES.extend([str(RESULTS / "figures/figure_s5" / f"S5{p}.{ext}") for p in "efghijklmnopq" for ext in ["svg", "png"]])

rule mechanistic_ag2_compare_reference:
    input:
        mpra=[str(MPRA_AG2 / p) for p in ["reporter_parameters/observations.tsv", "reporter_parameters/expression_records.tsv.gz", "residuals/residuals.tsv", "reconstructions/ag_formula_comparisons.tsv.gz"]],
        ctcf=rules.ctcf_ag2_readouts.output,
        references=[str(FIGURES / "supplementary/figure_s5/source_data" / f"{n}_reference.parquet") for n in ["observations", "expression", "residuals", "formula_comparisons", "native_summary", "car2_rna", "car2_contact", "ag2_native", "ag2_hct116_native", "ag2_k562_native"]],
        script=SCRIPTS / "mpra/verify_ag2.py",
    output:
        RESULTS / "mechanistic_ag2/reference_comparison.json",
    shell:
        "{CTCF_ENV} {PY:q} {input.script:q} --mpra {MPRA_AG2:q} --ctcf {CTCF_AG2:q} "
        "--references {FIGURES:q}/supplementary/figure_s5/source_data --out {output:q}"
