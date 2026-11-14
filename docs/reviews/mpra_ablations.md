# MPRA and ablations migration review

The downstream calculations reproduce the frozen Figure 2d-i, S2b-g and
S3b-q numerical tables. S3a is a schematic. The missing composition
summarization was completed from the finished 1,000-draw bootstrap.
`pytest tests/mpra tests/ablations -q` initially passed all 42 existing tests.
The full CPU batch later passed all 46 tests including the new preparation checks.
GPU inference has not been run in this repository.

## Scientific comparison

| Analysis | Independently checked definition | Reference comparison |
|---|---|---|
| Reporter parameters | Pooled sample-SD/mean alignment of log2(RNA + 1e-6); separate library fits; mean negative-control log expression for basal; mean basal-subtracted expression for activity; fixed-basal, no-intercept responsiveness slope | Original `compute_mpra_parameters.py`, current Task 6 methods and v16 M8; 10,405 eligible pairs, 186 enhancer and 325 promoter/library estimates |
| Figure 2h | Regress responsiveness on an intercept and each assay's own log2 basal, separately per library; compare residuals without standardizing | Frozen residuals, coefficients and correlations agree at 1e-9; pooled Pearson r=0.530336, rho=0.472588, CCC=0.445109 |
| Figure 2e/i, S3d/g | Equal compatibility: log2 expression = b + a, with each assay's own b, a and expression | 5,592 203Ex78P pairs per assay; MPRA RMSE=0.855605, AG RMSE=0.755906 |
| S3e/h | Individual responsiveness: b + R*a | Same pairs; MPRA RMSE=0.422937, AG RMSE=0.426692 |
| S3f/i | Prescribed inverse-basal exponent: b - b*a; no new fit | Same pairs; MPRA RMSE=1.750835, AG RMSE=1.370464 |
| In-genome parameters | Average logged focal and background RNA separately over three replicates, apply one fitted alignment to both, subtract each pair's matched host background, fit the same activity/responsiveness estimators | Original `compute_matched_background.py`, `compute_responsiveness_revision.py` and v16 M9; 7,151 calibration pairs, 145 enhancer and 321 residualized responsiveness estimates |
| In-genome basal | Host-specific backgrounds for effects; equal-host basal means within the fit cohort only for S3l/m; all scored hosts for S3k/n/o | 3,419 promoter-host/library values at 42 hosts; S3n retains 325 estimates; original host/readout tables preserved |
| Regional ablations | Exon-protected reference masks; ten subsequent unrestricted focal shuffles; signed linear RNA percent decrease; AUPRC loss divided by native AUPRC | All frozen 2d/S2b/c statistics agree at 1e-10; fixed 9,512 pairs and 387 positives; native AUPRC=0.6866487416036849 |
| S2b | Average each pair's three linear percent decreases, then class mean; paired target-gene bootstrap, 10,000 PCG64 draws, seed 42 | Frozen class estimates and percentile intervals agree; all target-gene pairs retained with sampled multiplicity |
| Feature ablations | Same nonempty-mask cohort for actual, native and four translated controls; plot each actual-minus-control AUPRC difference and their mean | Frozen S2d/e tables agree at 1e-10; 5,447-9,321 pairs per condition; three focal shuffles |
| Composition controls | Shared 9,514-pair cohort; edited-minus-native AUPRC; mean change in logged pre-focal RNA; paired 1,000-draw target-gene bootstrap | Frozen S2f/g tables agree at 1e-10; 351 positives; ten focal shuffles |

Barcode counts determine reporter eligibility and do not weight fits.
Observed responsiveness is the supplied source fit. Experimental basal and
enhancer activity are recomputed from measured expression. Correlations are
descriptive: repeated sequences and hosts are dependent. The alignments and
expression reconstructions are fitted and evaluated in sample.

The original design sources were read without modification: the Task 6
`upstream_mpra/AG_promoter_responsiveness_methods.md` and
`end_cont_presp2/end_cont_presp2_planning.md`; Task 5 internal-scramble
planning/execution, including round 6; the current Figure 2 and S3 source
scripts/README; and `results/coordination/v16.txt` M7-M9 and legends.
The current S3 source README resolves panel remapping that was incomplete
in v16's methods citations.

The v16 Results R4 sentence conflates host-specific basal comparisons with
the equal-host mean: S3k/o have Pearson r=0.071252 across 3,419
promoter-host/library values; S3n has r=0.377688 across 325 promoter/library
means. A statement that the *mean across loci* has r=0.07 is inconsistent
with the selected tables. Numerical outputs remain unchanged; the manuscript
wording requires coordinator/user reconciliation.

## Permutation-count evidence

Regional reference backgrounds have three realizations. Each realization
receives ten focal-enhancer permutations. All 16 regional run sidecars
(native plus 15 edits) record `n_permutations: 10`. The migrated preparation
also checks every score row against ten. The original Task 5 execution doc,
round 6, says: "The ten focal 2 kb enhancer shuffles remain unrestricted".
The original planning doc, round 6, independently specifies ten focal
shuffles and three reference realizations. Feature-specific sidecars and
rows record three focal permutations; composition records ten.

The v16 M7 regional paragraph specifies three *reference* shuffles and does
not explicitly specify the focal count. Any regional wording that describes
three focal permutations conflicts with the saved experiment. No scores
were recalculated with a different permutation count. References to three
shuffles in the regional legend describe reference-background averaging.

## Reproduction

Run from the repository root with the configured AlphaGenome analysis
environment and R library. The default paper targets use released predictions
and do not depend on inference.

```bash
python workflow/scripts/release/stage_mpra.py
python workflow/scripts/release/stage_mpra.py --freeze-source-data
python workflow/scripts/release/stage_ablations.py
python workflow/scripts/release/stage_ablations.py --frozen-only
snakemake -s workflow/Snakefile --cores 1 mpra_figure_2 mpra_figure_s3 ablations_render_2d ablations_render_s2
python -m pytest tests/mpra tests/ablations -q
```

The direct commands, seed settings and outputs are in
[MPRA](../benchmarks/mpra.md) and [ablations](../benchmarks/ablations.md).
Both areas write provenance beside calculations. Source-data comparisons
start with raw construct predictions or pair/condition scores, rather than
the final plotted tables.

## Sequence preparation and inference

`workflow/scripts/mpra/prepare_sequences.py` reconstructs the released design
without importing the research checkout. Reporter preparation uses exact
assayed insert sequences, annotated template geometry and the complete
released shuffled flanks. Only `full_construct` and the reporter exon union
including barcode are needed for the selected parameter analyses.

Endogenous preparation uses the supplied hg38 FASTA, frozen host assignments,
donor TSS offsets and host exon unions. It inserts the donor in the correct
orientation, regenerates the original seed-20261013 Eulerian shuffles, checks
the saved block strings, restores each focal enhancer in its matched
background, and checks complete sequence SHA-256 values. The 401 historically
reused sequences are reconstructed and included for rescoring. Their released
score rows lack explicit exon intervals; their readout is rebuilt from the
same frozen host-exon manifest. No historical score is reused by the new
inference route. Host selection and annotation transfer are frozen inputs,
not rerun decisions.

```bash
python workflow/scripts/mpra/prepare_sequences.py reporter \
  --constructs-dir results/release/mpra_reporter_constructs_v1 \
  --pairs results/release/mpra_reporter_observations_v1/pairs.tsv.gz \
  --out results/inference/mpra/prepared_reporter --shards 1
python workflow/scripts/mpra/prepare_sequences.py endogenous \
  --constructs-dir results/release/mpra_reporter_constructs_v1 \
  --ingenome-dir results/release/mpra_ingenome_alphagenome_v1 \
  --fasta "$HG38_FASTA" --out results/inference/mpra/prepared_endogenous --shards 32
```

`--check-only` checks full hashes without writing FASTAs; `--max-pairs 8`
limits a CPU smoke check. Check-only manifests must not be used for inference.
The endogenous full FASTAs require about 48 GB. The 32 shards bound scorer
RAM use; the archived run used three larger shards. Each scorer invocation
requires one organism and a fixed sequence length.

`scoring/explicit_forward.py` retains the original explicit-sequence
inference and aggregation loops, supports human and mouse, and adds relative
FASTA paths, input hash checks, optional exact track metadata checks and
repository provenance. It requires an explicit checkpoint path. The model
is loaded only after the `--prepare-only` exit. Vendored source hashes and
the changes to the source implementation are recorded in
`config/scoring/mpra_implementation_sources.json`.

```bash
python workflow/scripts/scoring/explicit_forward.py \
  --manifest results/inference/mpra/prepared_reporter/sequence_manifest.tsv \
  --regions results/inference/mpra/prepared_reporter/region_manifest.tsv \
  --metadata "$HUMAN_TRACK_METADATA" --model "$AG_CHECKPOINT" \
  --track-config rna_seq:571 --resolution 1 --expected-organism human \
  --expected-biosample K562 --expected-ontology EFO:0002067 --expected-strand . \
  --output results/inference/mpra/reporter/rna_track571_scores.parquet --prepare-only
snakemake -s workflow/Snakefile --cores 1 --dry-run inference_mpra_reporter inference_mpra_endogenous
```

Actual `inference_mpra_reporter` and `inference_mpra_endogenous` execution
requires GPU allocations and explicit invocation. The latter scores all
shards and uses `collect_predictions.py` to emit the schema accepted by
`ingenome_parameters.py`. The paper targets continue using the released
scores; new predictions require an explicit artifact override or explicit
analysis input path. Prediction equivalence has not been tested on a GPU.

## Execution record

Job `52255301`, `engreitz`, one CPU, 4 GB, one hour, was submitted after
`sh_part` using the authorized wrapper:

```bash
bash results/coordination/smb_sbatch.sh --name mpra_review --cpus 1 --mem 4G \
  --time 1:00:00 -- bash results/coordination/mpra_review_cpu.sh
```

The retained script records exact full hash checks, feature bootstrap
`1000 42 combo`, summarization, rendering and tests. The inherited feature
bootstrap log ended with an R syntax error after writing its numerical
outputs. Those tables passed the frozen comparisons, but the bootstrap was
rerun with the corrected script to establish clean completion. The inherited
composition bootstrap completed normally.

Job 52255301 completed cleanly in 835 seconds. Full preparation checks
matched all 17,067 reporter constructs and 45,695 distinct endogenous
sequences across 12,122 pairs and 42 hosts. There were 50,019 successful
hash comparisons because shared backgrounds were checked more than once.
The feature bootstrap and all area renders completed, and the final test
run reported 46 passed.

## Outstanding source-reference corrections

The coordinator owns manuscript and shared caption edits. The punch list in
`docs/fragments/ablations_proposals.md` identifies shifted S2 citations and
positive-only scatter references. `docs/fragments/mpra_proposals.md` identifies
the Figure 2e equal-compatibility caption correction. Additional references
are left for coordinator confirmation.

## Ablation upstream reproduction

The ablation upstream route stages the exact reference-mask designs and pair
order into `ablations_inference_designs_v1`. It includes 111 conditions and
113 files totaling 194,978,302 bytes, with the largest file 11,545,816 bytes.
Frozen round-6 and round-4 scoring engines are vendored with import-only
adaptations and their required helper closure. The independent source review
is `docs/reviews/cross_review_ablations.md`.
`inference_ablations` runs CPU preparation, optional GPU scoring, and
`collect_scores.py` to emit downstream artifact schemas. Paper targets keep
their released predictions. New feature-catalog selection or new translated
masks remain outside the frozen-design reproduction route.

CPU staging/preparation job 52257081 requests one CPU, 8 GB and one hour on
`engreitz` through `smb_sbatch.sh`, running the retained
`results/coordination/ablations_prep_cpu.py`. It streams the large source
mask files and checks prefixes of 15 representative conditions using the
original sequence-construction code with a constant CPU forward substitute.
Only sequence hashes, seeds and statuses are exported. Conditions lacking
archived DNA hashes are labeled sequence smoke checks. No model is loaded.

Job 52257081 completed with exit 0 in 9 min 25 s. All 15 prefixes passed;
33 pairs across 12 conditions matched archived reference/focal DNA hashes
and seed lists. Historical centered/distributed/single-base composition
conditions lacked archived DNA hashes and passed sequence smoke checks.
Summary: `results/ablations/preparation_checks/summary.tsv`. Maximum reported
RSS was 8,387,744 KB; the MPRA/feature-bootstrap job reported 830,800 KB.
The first focused suite passed all 50 MPRA/ablation tests. Optional inference
dry-runs passed for MPRA and ablations. GPU prediction equivalence remains untested.

The final path scan found no active research-checkout paths in area analysis,
inference, rule, test or figure-map code. Research paths retained in staging
maps and source provenance identify original inputs. Outstanding manuscript
citations and the mean-basal wording remain in the coordinator punch lists.

## Final inference-contract review

Independent release review found undeclared raw run sidecars and collected
companions, plus insufficient checkpoint-content binding for interrupted
inference. The rules now declare those files, every referenced pair/mask/spec
input and the FASTA index. Deleting a collected companion reruns collection.
A separate identity rule binds weights, adapter/engine/helper code, design,
scientific inputs and FASTA identity before scorer entry; its output survives
cleanup of a failed scorer job. Changed identities or unbound partial outputs
are rejected. The collector preserves guards and rejects mixed model/reference
identities within each comparison.

All partial legacy-sequential resumes are explicitly refused. The frozen
interval-reference scorer does not replay its extra reference-shuffle RNG
draw when skipping completed groups. Historical round-2 logs contain partial
resumes, but their source revision and DNA/RNG hashes are unavailable. These
facts do not establish which saved values changed. On 2026-11-14 the author
chose to preserve the frozen scores and document this limitation. Dinucleotide
shuffling remains the perturbation method; exact shuffle realizations after
resume are uncertain. The [clean-rescoring proposal](round2_clean_rescoring.md)
is inactive.

The recorded 15 CPU checks were revalidated without rebuilding: 39 scored
rows and six expected `no_perturbation_intervals` exclusions match archived
statuses and exact input pair coverage. New CPU checks reject empty, missing,
unexpectedly failed or wholly unscoreable prefixes. Thirteen focused CPU
regressions passed, including interrupted mocked inference and actual
Snakemake companion deletion/regeneration. No torch/model import is needed
for these guard tests, and no model was loaded.
