# PPIF sequence-edit scripts

These scripts generate Figure 1e-i from Variant-EFFECTS and SWAP-seq PPIF
perturbations. Definitions, tracks and aggregation are in
[the benchmark](../../../docs/benchmarks/sequence_edits.md) and
[sequence_edits.yaml](../../../config/benchmarks/sequence_edits.yaml).
[The review](../../../docs/reviews/crispri_sequence.md) records exact tested
commands, source mappings and unresolved manuscript wording.

## Inputs and outputs

Released observations retain edit effects, barcode-by-replicate measurements,
alleles and cassette designs. Predictions start at per-member reference and
alternate masked sums, before ensemble ratios and edit aggregation.
`construct_effects.py` averages reference/alternate members separately;
`swap_weights.py` derives experimental design weights; `edit_effects.py`
forms the shared cohort. `agreement_statistics.py`, `distance_contrasts.R`
and `marginal_densities.py` write statistics and display inputs under
`results/sequence_edits/`. Each step records `provenance.json`.

SWAP-seq aggregates in percent space across barcodes, design groups and
retained replicates; BioRep 1 FlowFISH 4/5 are excluded. Of 464 designs,
452 constructs contribute. Primary cohorts contain 222 Variant-EFFECTS and
102 SWAP-seq edits. Frozen figure tables only verify the calculations.

## Commands

Run from the repository root with staged observations/predictions and the
configured interpreters. The reduction check additionally requires profile crops.

```bash
snakemake -s workflow/Snakefile -c1 sequence_edits_statistics sequence_edits_distance_contrasts
snakemake -s workflow/Snakefile -c1 sequence_edits_verify_reduction
snakemake -s workflow/Snakefile -c1 sequence_edits_render
python workflow/scripts/sequence_edits/prepare_inference.py --help
python workflow/scripts/sequence_edits/score_profiles.py --help
python workflow/scripts/sequence_edits/reduce_profiles.py --help
```

`verify_reduction.py` checks native-bin integration, strand restoration, inverse
transforms and indel alignment against released member sums. Tests also check
hand-valued weights/CCC, all 109 observed SWAP endpoints, frozen tables and
10,000-bootstrap distance contrasts when `SMB_FULL_BOOTSTRAP=1`.

## Opt-in inference and limits

`prepare_inference.py` reconstructs zero-shift hg38 sequences from released
alleles plus an indexed FASTA. `verify_inference_inputs.py` checks representative
saved sequence hashes. `score_profiles.py` retains native AG/Cerberus/Borzoi/
Enformer profiles with checkpoint-content binding and identity controls;
`reduce_profiles.py` validates manifest identity and records profile SHA audits.
`construct_effects.py --member-sums FILE...` accepts the resulting member tables.

Optional rules start `inference_sequence_edits_` and never feed publication
targets. Configure references and per-model checkpoints, params and interpreters
in `config/local.yaml` as described in the benchmark. The AG1 and Cerberus
profile routes reproduced the released member sums on GPU for six constructs
([GPU parity](../../../docs/reviews/gpu_parity_20261202.md)); Borzoi and
Enformer are untested on GPU. CPU mock tests establish runner/reduction
contracts, not network predictions.
Matching sequence/source hashes does not prove an unrecorded historical runtime
version. PPIF-only results and the CD14 RNA proxy limit generalization claims.

## User edit sets

`prepare_edits.py` checks a user edit table against the FASTA and resolves
target genes, TSS and exon unions. `prepare_inference.py --edits`,
`score_profiles.py`, `ag2_profiles.py` and `reduce_profiles.py --edits` then run
the manuscript assembly, profiles and reduction with the RNA readout over each
edit's GENCODE v46 exon union. `edit_cohorts.py` validates the `edit_cohorts`
section of the user cohort file and holds the track rules listed by
`select_tracks.py --edit-tracks`. Opt-in rules contain `edit_cohort`
(`prepare_edit_cohorts`, `inference_edit_cohorts`); see
[scoring new sequence edits](../../../docs/scoring_new_edits.md).

## AG2 and version agreement

`ag2_prime_editing_v1` adds the native `ve_member_sums.parquet` and
`swap_member_sums.parquet` plus each study's original manifest, completion,
provenance and selected-track records. AG2 used hosted `ALL_FOLDS` with client
2.0.0; the saved member field `checkpoint=0` indexes orientations' shared
model selection and does not identify released weights. No immutable hosted
weights hash is available. The existing AG1 artifacts remain inputs without
rescoring. Package import copies AG2 records byte for byte.

`ag2_profiles.py` is the AG2 call stage (research Task 15 driver on
`scoring/alphagenome2`); `prepare_inference.py --dataset <study>_ag2` and
`reduce_profiles.py --selected-tracks` give the opt-in manuscript preset
`inference_sequence_edits_ag2_*`, which reproduces the deposited member sums.

S5a/b use all predictors' shared eligible K562 intersection (6,182 links,
418 positives), separately from Figure 1's zero-imputed cohort. S5c/d use the
same 324 edits as Figure 1. `version_agreement.py` calculates Spearman for
links and Pearson for edit effects on original scores. Log gradient axes and
permutation symmetric-log axes (linear threshold 0.01) affect display only.

```bash
python workflow/scripts/release/stage_sequence_edits.py --package PACKAGE --only ag2_prime_editing_v1
snakemake -s workflow/Snakefile -c1 version_agreement version_agreement_render
SMB_FULL_BOOTSTRAP=1 python -m pytest tests/sequence_edits/test_release_reproduction.py -q
```
