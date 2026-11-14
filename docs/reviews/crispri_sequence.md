# CRISPRi and sequence-edit migration review

The selected CRISPRi and PPIF sequence-edit downstream calculations reproduce
the frozen publication results. The review preserves the existing scientific
definitions and source outputs. It adds missing tests/documentation/registry
fragments, a runnable example, and an opt-in native-profile sequence-edit route.
No source-workspace writes, commits, pushes, submissions, cancellation, model
inference or full simulations were performed by this area review.

## Scientific context and source selection

Reviewed `papers/simon/AG_benchmarking_versions/AG_Benchmarking_Outline_v16.docx`
directly through its DOCX XML and `results/coordination/v16.txt`, especially
R1/R2 and M4-M6. Figure 1 distinguishes K562 link-ranking performance from
cell-type transfer and precise sequence-edit effect prediction. Figure 2b/c
then examines shared rankings and model-associated molecular features. These
questions use distinct cohorts and estimands; merging their eligibility would
change the experiments. Task 12's PPIF-only design limits across-gene claims.

Applicable source records: `sp_analysis/docs/agent_reference.md` Task 1/2/11/12/14;
Task 12 README/jobs and corrected 2026-11-10 analysis; Task 11 figure-generation
records; the forward-pass runbook. Repository conventions are in
`docs/development.md`. Local source AGENTS and Sherlock AGENTS/storage/software
were read. Host `sh04-16n25.int`, allocation 52231775; scoped commands used one
thread and fit the shared allocation.

## Source-to-destination contracts

| Sources, relative to research_root | Destination / calculation |
|---|---|
| CRISPR_comparison/resources/crispr_data K562 benchmark; sp_analysis/data/CRISPRi/heldout four-cell table | CRISPRi observation artifacts; immutable labels/weights/coordinates |
| Task1/Task2/Task5 AlphaGenome scoring outputs; Task14 completed Cerberus runs | Pair-level score artifacts with status/context/checkpoint/permutation fields |
| sp_benchmarking/results/secondary/r8_mainline_ag and r5_heldout; documented comparator files | Comparator artifacts; ABC candidate overlap aggregation is recomputed downstream |
| Task9 cached DNase/Extended feature tables | Feature artifacts; fixed-recall calls and gene bootstrap are recomputed |
| Task 12 prepared source measurements/alleles and mmc4.xlsx | Sequence-edit observation artifact; effects and design hierarchy retained |
| Task 12 option_b/unified_thp1 member-sum parquets | Sequence-edit per-member prediction artifact; ensemble ratios, construct weights, edit effects and metrics recomputed |
| Task 12 saved native profiles | Optional small crop artifact for reduction verification |
| Current Figure 1/2/S1/S2 panel tables | Frozen reference tables only |

Exact paths, row/column selections and source checksums live in
`config/release/crispri.yaml`, `config/release/sequence_edits.yaml` and the
manifest fragments. `docs/benchmarks/crispri.md` and `sequence_edits.md` define
all counting units and downstream contracts. The frozen sequence-edit panel
copies were compared byte-for-byte to their source paths; hashes are in
`docs/fragments/sequence_edits_frozen_sources.tsv`. Public release locations
remain `UNRESOLVED`; no DOI or URL was invented.

## Independent scientific checks

K562 retains the exact 7,638/425 nine-predictor cohort; heldout retains
1,798/63 across GM12878/HCT116/Jurkat/WTC11, excluding K562. Both classes carry
the original direct-effect weights. Every retained heldout permutation score
was independently extracted from the configured unstranded track, confirming
that the multi-track source scalar is not used. Figure 2b correlations all
use the fixed 9,053/433 cohort. Figure 2c/S2a retain their own 9,055/434 and
9,090/439 cohorts and gene-resampling units.

Hand examples check missing versus zero scores, half-open ABC overlaps and
summation, distance boundaries, incomplete checkpoints, tied feature values,
inclusive recall thresholds and sampled-gene multiplicities. The R estimator
is tested against hand-valued tied/perfect/reversed AUPRCs with and without
weights. Perfect-predictor AUPRC below one follows the source endpoint-trimming
convention rather than average precision.

SWAP-seq weights follow experimental design/missingness in percent space,
exclude BioRep 1 FlowFISH 4/5, distinguish newOverlap designs, and retain 452
constructs. The excluded-only barcode has no weight. All109 observed edit
means are reconstructed within 1.3e-13 pp. Tests distinguish the result from
log-space or equal-construct means. Edit/library membership and experimental
replicates remain distinct from model members. The shared cohort contains
222 Variant-EFFECTS and 102 SWAP edits, split 124/98 and 33/69 proximal/distal.

Native-bin reduction tests cover fractional mask edges, reverse-complement
strand exchange, inverse transforms, fixed-left-boundary indel alignment,
max-pooling inserted bases, deletion zeros and pseudocounts. Reference/alternate
member sums are averaged before their ratio. Corrupt member sums or inconsistent
mask/construct metadata and duplicate construct/replicate measurements now fail.
These checks do not change valid released values.

## Exact tested commands

Commands ran from the repository root. Interpreters/settings used:

```bash
PY=/scratch/users/skpritch/miniforge3/envs/alphagenome/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
$PY -m pytest tests/crispri tests/sequence_edits -q --basetemp=results/coordination/crispri_sequence_pytest5
$PY workflow/scripts/crispri/verify_frozen.py --results results --outdir results/crispri/verification --iterations 10000
$PY workflow/scripts/crispri/feature_separation.py --config config/benchmarks/crispri.yaml --analysis fig2c --observations results/crispri/cohorts/k562/observations.tsv.gz --features results/release/crispri_k562_feature_table_v1/dnase_features.tsv.gz --iterations 10000 --outdir results/crispri/feature_separation/fig2c --data-dir results/release
$PY workflow/scripts/crispri/feature_separation.py --config config/benchmarks/crispri.yaml --analysis s2a --observations results/crispri/cohorts/k562/observations.tsv.gz --features results/release/crispri_k562_feature_table_v1/extended_features.tsv.gz --lococv results/release/crispri_comparator_scores_v1/k562_re2g_extended_lococv_crispr.tsv.gz --iterations 10000 --outdir results/crispri/feature_separation/s2a --data-dir results/release
$PY workflow/scripts/crispri/run_auprc.py --config config/benchmarks/crispri.yaml --metric-inputs results/example/crispri/cohorts/k562/metric_inputs --cohort figure1 --groups all --comparison-sets all=k562_all --curves rocr --iterations 200 --rscript /scratch/users/skpritch/miniforge3/envs/alphagenome/bin/Rscript --r-libs /home/groups/engreitz/software/skpritch/task11_r_library --outdir results/example/crispri/auprc/k562_figure1
$PY workflow/scripts/sequence_edits/verify_inference_inputs.py --observations results/release/sequence_edits_observations_v1 --predictions results/release/sequence_edits_predictions_v1 --crops results/release/sequence_edits_profile_crops_v1 --fasta /oak/stanford/groups/engreitz/Users/skpritch/sp_analysis/data/hg38/hg38.fa --annotation resources/reference/sequence_edits_ppif_annotation.json --out-dir results/coordination/crispri_sequence_review/input_reconstruction
```

The scoped suite passed 53 tests, including freshly rebuilt full-data cohorts,
all sequence-edit frozen tables/statistics, 10,000-bootstrap distance contrasts,
and raw crop reduction. The CRISPRi verifier passes all numerical/identity
checks, including inherited completed 10,000 AUPRC bootstraps and freshly rerun
10,000 gene bootstraps. Its S1 plot-score tolerance is now the same 1e-12 used
for statistics: source-text round-trip differences peak at 2.84e-14. Numerical
outputs were not altered to match. Example expected tables use 200 bootstraps;
independent hand examples anchor the estimator.

## Native inference route and its limits

`prepare_inference.py` rebuilds all four models' zero-shift hg38 inputs from
release alleles and an indexed FASTA. Representative inputs reproduce saved
reference/alternate hashes and eligibility exactly for 24 construct/model
comparisons, including promoter insertion and SWAP deletions/readout overlaps.
`score_profiles.py` ports the original Task 12 native-profile runner;
`cerberus_backend.py` preserves the PyTorch/Baskerville Cerberus backend.
`reduce_profiles.py` shares the tested alignment/transforms and emits member
sums accepted by `construct_effects.py --member-sums FILE...`.

CPU mock tests cover identity repeats, resume, checkpoint-content changes,
SavedModel variable-file hashing, reduction and mismatched-manifest rejection.
The mock backend is explicitly not a model prediction test. Resume binds
checkpoint contents, params and backend/helper code; reduction requires the
manifest SHA/purpose and writes per-profile SHA audits. Empty checkpoint lists
fail before inference. Per-model environments/checkpoints remain user-configured.
No GPU backend was run, so current-library/checkpoint compatibility is untested.

## Dependency provenance

ENCODE_rE2G current HEAD is 39527a13904af9a23af465ec13f4a690013c27e5;
tracked files are clean, while chr22_test_run.log, example_notebooks/ and
run_chr22_test.sh are untracked. CRISPR_comparison current HEAD is
e77135d3729f0255ebf778efeb7f1738a4ef319f and its checkout is clean. Neither
repository has a root AGENTS.md; their READMEs were read. Current revisions
do not establish the historical generator revision of frozen comparator
predictions. Those historical revisions remain unresolved in model metadata.
The vendored Plot and Bootstrap R files are byte-identical to current source
(SHA 80310359b4be6a428702c61dcf2923f1385be024881a63f86fc10a5351885625 and
81a90d9975e7b70acbd0bbc214ab80d62b2b7fac45b9441bd18820219ee5dbe6).

## Discrepancies and path punch list

- v16 Figure 2b says 403 positives and M6 describes pairwise intersections;
  the selected figure uses fixed 9,053/433. Figure 2c's selected comparator is
  DNase, while M6 says Extended. Keep selected figures; reconcile prose later.
- v16 M5 says equal-construct/log-space means. Corrected experimental hierarchy
  is weighted percent space with 452 constructs. The Task 12 source README also
  retains an obsolete equal-log-ratio table row.
- v16 S1c/d's one-negative-beyond-1-Mb statement belongs to shared_five 2104;
  final shared_seven 1798 has none (43+316+1439=1798; maximum 772,969 bp).
- Raw multiRNA heldout track provenance and downstream single-unstranded
  readouts need separate descriptions. Preserve current figures pending a
  manuscript/regeneration decision.
- Scoped downstream code/rules contain no source-workspace runtime paths.
  Source paths in release maps/provenance are intentional. Additional source
  documentation edits require confirmation and were not applied.

Presentation changes add a standalone Figure 1 predictor key, neutral numeric
AUPRC comparison labels in place of unsupported significance wording, and
bottom margin for S1f/h context keys. Render rules now depend explicitly on
renderer/style/config inputs. S1 assembly already preserved vector text/axes;
only point clouds are rasterized. Black could not run because the configured
alphagenome environment lacks it; no installation or environment switch occurred.

Verification artifacts contain 47 passing CRISPRi comparisons plus one PR-vertex
inventory row; 648 profile-crop sums have maximum relative difference
7.16e-16; 109 SWAP endpoint checks have maximum error 1.28e-13 pp. All 18
CRISPRi and 17 sequence-edit release file hashes match their manifest fragments.
The native inference prepare/profile/reduce DAG passes an absolute-target dry
run; GPU execution remains untested.

The scoring reviewer also inspected AlphaGenome port HEAD
0f1bd2e78948d30aa2511cdf98a2b14f53c9c2d1 with a dirty annotations.py exon-index
patch archived in workflow/envs/patches. This inspected state is distinct from
unrecorded historical AG generator revisions. Frozen Cerberus provenance pins
Baskerville 7d4973ea33d9ecd39a4c3c7b8afd747bd5e6dd61, with source/checkpoint hashes
under resources/reference/scoring/. Model fragments retain this distinction.
