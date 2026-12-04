# PPIF sequence-edit benchmarks

This analysis compares sequence-model predictions for proximal PPIF
perturbations with predictions for distal or minimal edits. Figure 1e-g pools
THP-1 CAGE predictions across studies for Cerberus, AG1 and AG2; 1h/i retain
study-specific CCC summaries for nine model/readout series.
The comparison is confined to one gene in THP-1 cells. CD14 monocyte RNA is a
proxy readout. Edits sharing a locus are not independent evidence of transfer
to new genes or cell types.
[Scoring new sequence edits](../scoring_new_edits.md) applies the AG1,
Cerberus and AG2 methods to edits at other loci with the RNA readout.

## Sources and release contracts

`config/release/sequence_edits.yaml` maps every source under research_root.
`stage_sequence_edits.py` copies text cells and round-trip numerical values
without changing scientific values. Output hashes, sizes and source mappings
are in `resources/manifest_fragments/sequence_edits.tsv`. The published archive
contains the observations and member sums used for the paper statistics.
[Data release](https://doi.org/10.5281/zenodo.24738764)

| Source | Destination | Required resolution |
|---|---|---|
| Variant-EFFECTS mmc4.xlsx Table S3, IGVF records and prepared alleles | `sequence_edits_observations_v1` | 222 distinct edits: 83 promoter substitutions, 41 promoter insertions, 98 enhancer substitutions; 219 Table S3 effects + 3 IGVF effects |
| SWAP-seq media-3/4/8 source extracts and verified alleles | `sequence_edits_observations_v1` | 109 edit effects, barcode-by-replicate measurements, distances/categories, 464 designed cassette constructs and junction checks |
| Task12 option_b and unified_thp1 member sums | `sequence_edits_predictions_v1/member_sums.tsv.gz` | Ref/alt masked sums per construct, checkpoint, orientation and readout; hg38 zero shift |
| Frozen preparation/inference manifests and association records | `sequence_edits_predictions_v1` | Geometry, transforms, tracks, sequence hashes and eligibility |
| Selected saved native profiles | `sequence_edits_profile_crops_v1` | Small native-bin crops with all checkpoint/orientation members for representative constructs |
| Corrected 2026-11-10 edit-level analysis | Frozen `figures/figure_1/source_data/1e*-1i*` | Comparison references; never starting numerical inputs |

The two insertion alleles appearing in both promoter screens contribute once,
using Table S3 insertion-screen effects. Nonsignificant edits remain included.
SWAP-seq observed effects use the full-precision edit-effect table rather than
the rounded model-table values.

## Sequence and readout calculations

Released allele definitions retain hg38 reference sequence, replacement,
actual cut boundaries and source junction checks. SWAP-seq replaces the
cut-to-cut interval with the exact 71 bp cassette. Preparation verifies the
reference allele and identity-edit reconstruction. Promoter Variant-EFFECTS
inputs use the original editing-site anchor; enhancer and SWAP-seq inputs use
the PPIF TSS. Length changes retain the left input boundary and extend/trim
native sequence at the right. Out-of-wrapper edits retain reference-only
predictions as diagnostics and are ineligible for the shared cohort.

| Model | Wrapper / effective context | Checkpoints x orientations | Native bins |
|---|---|---|---|
| AlphaGenome | 1,048,576 / 1,048,576 bp | 1 x 2 | 1 bp |
| Cerberus | 786,432 / 786,432 bp | 8 x 2 | 32 bp |
| Borzoi | 524,288 / 524,288 bp | 4 x 2 | 32 bp; 512 bp output crop |
| Enformer | 393,216 / 196,608 bp | 1 x 2 | 128 bp; central 114,688 bp output |

All primary inputs are hg38 at zero shift. Native reverse-complement profiles
are reversed and paired strand tracks exchanged before inverse transforms
and mask integration. CAGE sums the 768 bp reference window
chr10:79347084-79347852. RNA sums the 2,671 bp GENCODE v46 PPIF exon union.
Selected tracks are explicit in `config/benchmarks/sequence_edits.yaml` and
`config/fragments/sequence_edits_tracks.tsv`; full native output track sets
include the partners required for reverse-complement restoration.

Borzoi divides by track scale, reverses soft clipping above 384, then applies
power 1/0.75 for RNA (CAGE power one). Cerberus reverses its recorded
sum_stat transform and divides by scale; hard clips are not inverted.
AlphaGenome and Enformer need no inverse transform. Fractional edge bins
contribute in proportion to overlap with the reference mask. Alternate
profiles align to reference coordinates: shared replacement bases remain
left-aligned, deleted reference bases contribute zero, and excess inserted
bases are max-pooled at the anchor. This alignment is retained when a readout
mask overlaps an edit; simply moving the mask would change the calculation.

Reference and alternate sums are averaged separately across model members.
RNA adds 0.001 per reference exon base to each sum; CAGE adds no pseudocount.
Each construct effect is `100 * expm1(log((alt+eps)/(ref+eps)))`. Zero alternate
CAGE signal is -100%. Model members are technical predictions, not replicates.

## SWAP-seq experimental aggregation

Primary construct predictions follow the experimental averaging hierarchy in
percent space: equal barcode means within a design group, equal design-group
means within a retained (BioRep,FFRep), then equal retained replicate means.
`newOverlap` designs remain separate groups and are exempt from the minimum
of two barcode measurements per group/replicate. BioRep 1 FlowFISH 4 and 5 are
excluded. Each measurement weight is
`1/(barcodes_in_group * groups_in_replicate * replicates_in_edit)`; summing
weights over retained measurements gives the construct weight. This uses
experimental design/missingness rather than model predictions to choose weights.

Of 464 designed cassettes, 453 occur in raw measurements and 452 have retained
weights. `chr10:81107490-81108294_PPIF_intron_1_116_Barcode-1_461` occurs only in
an excluded replicate and contributes no primary prediction. Its edit remains
with three other constructs. Weights reconstruct all 109 experimental edit
means within 1.3e-13 percentage points. All-construct unweighted percent means
are diagnostic only. Duplicate construct/replicate measurements fail rather
than receiving accidental extra weight.

## Cohorts and statistics

Every included edit requires finite eligible predictions for all nine series
(AG1/AG2/Cerberus/Borzoi CAGE and RNA; Enformer CAGE). No significance filter is
applied. The ZCCHC24 promoter edit is biologically excluded because its effect
may be trans; it already lies outside shared model context.

| Study | Proximal <=10 kb | Distal >10 kb | Total |
|---|---|---|---|
| Variant-EFFECTS | 124 | 98 | 222 |
| SWAP-seq | 33 | 69 | 102 |
| Pooled scatter | 157 | 167 | 324 |

Variant-EFFECTS distance uses reference-allele midpoint; SWAP-seq uses absolute
source-annotated distance. Lin's CCC uses population moments. Pearson/Spearman,
CCC and error/bias summaries use uncalibrated observed and predicted percent
effects. Distance contrasts use 10,000 edit resamples within distance strata,
R boot seed 42, and two-sided percentile-interval inversion. The six pooled
CAGE contrasts (three models, Pearson and CCC) receive Benjamini-Hochberg
adjustment as one family. Raw P values retain the 1/10,000 resolution floor. These intervals
condition on this locus and its edit library; they do not estimate uncertainty
across genes. Density curves are computed upstream of rendering.

## Commands and tests

```bash
python workflow/scripts/release/stage_sequence_edits.py --profile-crops
snakemake --snakefile workflow/Snakefile --cores 1 "$PWD/results/sequence_edits/statistics/statistics.tsv"
snakemake --snakefile workflow/Snakefile --cores 1 "$PWD/results/sequence_edits/reduction_check/reduction_check.tsv"
python -m pytest tests/sequence_edits -q
```

Tests include hand-valued CCC, percent-space hierarchy/weights, excluded
replicates, native-bin edge fractions, indel alignment, inverse transforms,
member averaging and corrupt-input failures. Staged-data tests reproduce
construct weights exactly, every selected table/statistic within 1e-12,
10,000-bootstrap distance results when `SMB_FULL_BOOTSTRAP=1`, and profile-crop sums within 1e-9 relative.

## Opt-in preparation and inference

`prepare_inference.py` rebuilds sequences from released alleles and an indexed
hg38 FASTA; `--compare-associations` verifies exact saved sequence hashes and
geometry. `score_profiles.py` ports the original native-profile runner for all
four models, including atomic resume and identity repeats. Cerberus uses
`cerberus_backend.py`; the TensorFlow/Baskerville Borzoi and Enformer backends
retain their source behavior. `reduce_profiles.py` uses the same tested
alignment/transforms as crop verification and writes the member-sum schema.
`construct_effects.py --member-sums FILE...` accepts these per-dataset files.

Optional Snakemake targets start `inference_sequence_edits_`. They never feed
publication targets. Supply FASTA in local `reference.hg38_fasta` and local
`sequence_edit_inference.<model>.checkpoints`, plus `params` for Cerberus/Borzoi
and `python` for each model's existing environment. Empty checkpoint lists
fail before inference. No checkpoints are downloaded or environments installed.
The [environment records](../../workflow/envs/README.md) separate PyTorch
inference from the archived Borzoi and Enformer TensorFlow requirements.
Representative input assembly has been checked against exact saved sequence
hashes for three constructs per study and all four models (24 construct/model
comparisons). Native-profile resume/reduction tests use a clearly identified
CPU mock backend; they do not validate model predictions. Resume signatures
hash checkpoint contents (all SavedModel files for Enformer), params and
backend code. Reduction requires the bound manifest SHA and writes a SHA256
audit for every consumed profile. The AG1 and Cerberus adapters reproduced the released member sums on GPU for three constructs per study ([GPU parity](../reviews/gpu_parity_20261202.md)); Borzoi and Enformer remain untested on GPU. Cerberus, Borzoi and
Enformer require their compatible model libraries and checkpoints; source
implementation revisions not recorded in saved metadata remain unresolved.

## Reproducibility

The selected SWAP-seq calculation uses weighted percent-space aggregation
with 452 contributing constructs. Equal-construct log-space averaging gives
a different estimate. The experimental weighting and exclusions above define
the selected benchmark.

Frozen panel/table SHA-256 values are in
[the source record](../fragments/sequence_edits_frozen_sources.tsv).
`verify_inference_inputs.py` checks reconstructed inputs against saved
sequence hashes; [script documentation](../../workflow/scripts/sequence_edits/README.md)
describes the preparation and scoring commands.

## AG2 and version agreement

`ag2_prime_editing_v1` adds the native `ve_member_sums.parquet` and
`swap_member_sums.parquet` plus each study's original manifest, completion,
provenance and selected-track records. AG2 used hosted `ALL_FOLDS` with client
2.0.0; the saved member field `checkpoint=0` indexes orientations' shared
model selection and does not identify released weights. No immutable hosted
weights hash is available. The existing AG1 artifacts remain inputs without
rescoring. Package import copies AG2 records byte for byte.

`inference_sequence_edits_ag2_{prepare,calls,reduce}` repeat this run through
the hosted API with your own key: AG2 manifests on the AG1 inputs with the
deposited request tracks, one `ag2_profiles.py` job per condition label
(`thp1`, `cd14`) and the Task 15 reduction to `member_sums.parquet`. Reducing
all 2,892 saved research profiles with this code reproduces both deposited
member-sum tables bitwise. Live calls for 3 Variant-EFFECTS and 3 SWAP-seq
constructs on 2026-12-04 had the research sequence IDs and tracks, and member
sums within 1.5% of the deposit except one SWAP-seq CAGE sum at 3.4%, after a
hosted-model change; the research code run the same day gave bit-identical
profiles ([review](../reviews/ag2_parity_20261204.md)). These rules
never feed publication targets.
Sequence edits at other loci use the RNA readout only:
[scoring new sequence edits](../scoring_new_edits.md).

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
