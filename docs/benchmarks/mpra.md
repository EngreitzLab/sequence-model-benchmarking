# MPRA promoter responsiveness

Figure 2e-i and Supplementary Figure S3 compare AlphaGenome with the upstream
enhancer x promoter MPRA of Tan et al. (2026). AlphaGenome predicts RNA for
the assayed reporter constructs and for the same promoters placed at
in-genome host loci. Basal promoter strength, enhancer activity and promoter
responsiveness are estimated from predictions with the experimental
definitions and compared with the measured estimates.

| Panel | Content | Unit |
|---|---|---|
| 2e | Reporter cartoon; MPRA equal-compatibility reconstruction (miniature of S3d) | 5,592 203Ex78P pairs |
| 2f | Enhancer activity | 186 enhancer/library estimates |
| 2g | Basal promoter strength | 325 promoter/library estimates |
| 2h | Basal-residualized responsiveness | 325 promoter/library estimates |
| 2i | AlphaGenome equal-compatibility reconstruction (S3g) | 5,592 pairs |
| S3a | Reporter and in-genome sequence contexts | Schematic |
| S3b | Predicted versus measured expression | 17,067 reporter; 12,122 in-genome records |
| S3c | Reporter basal strength versus responsiveness | 325 per assay |
| S3d-f | MPRA equal compatibility, responsiveness, inverse basal | 5,592 pairs |
| S3g-i | AlphaGenome versions of d-f | 5,592 pairs |
| S3j | In-genome enhancer activity | 145 enhancer/library estimates |
| S3k | Host-specific in-genome basal strength | 3,419 promoter-host/library values, 42 hosts |
| S3l | Basal-residualized in-genome responsiveness | 321 estimates |
| S3m | Basal strength versus responsiveness | 325 MPRA; 321 in-genome |
| S3n | In-genome basal averaged across loci | 325 estimates, 301 promoters |
| S3o | S3k values colored by host | 3,419 values |
| S3p | Responsiveness by K562 housekeeping class | 165 per assay |
| S3q | Responsiveness by TATA/ETS/YY1 class | 178 / 178 / 175 |

## Inputs

All inputs are release artifacts listed in
`resources/manifest_fragments/mpra.tsv` (sizes total about 22 MB).
`staging_record.json` in each artifact gives source paths and checksums.

| Artifact | Files | Contents |
|---|---|---|
| `mpra_reporter_observations_v1` | `pairs.tsv.gz`, `processed_expression_*.tsv`, `promoter_responsiveness_source.tsv` | 17,067 pairs: library, enhancer/promoter IDs, `BC_count`, `median_log2p1_bc_score`, source `presp`/`basal` (one value per promoter, combined across libraries). |
| `mpra_reporter_constructs_v1` | `inserts.tsv.gz`, `construct_template.gb`, `flanks.fa`, `construct_manifest.parquet`, `geometry.json`, `sequence_changes_2026-11-10.tsv` | Exact insert sequences per library, template, shuffled flanks, construct hashes and coordinates, scorer settings. |
| `mpra_reporter_alphagenome_v1` | `rna_track571_scores.parquet` | Raw track 571 sums per pair, condition (full, shuffled insert, shuffled enhancer) and region, before log transform. |
| `mpra_ingenome_alphagenome_v1` | `pair_inventory.tsv.gz`, `pair_replicates.tsv.gz`, `sequence_scores.tsv.gz`, `hosts.tsv`, `shuffle_blocks.tsv.gz`, `build_report.json` | Host assignments and exclusion flags; per-replicate focal/background sequence IDs; raw exon-union sums; host windows, screened intervals and shuffle seeds. |
| `mpra_promoter_annotations_v1` | `promoter_motif_annotations.tsv`, `motif_instances.tsv`, `reference_sequence_checks.tsv`, `gene_class_labels.tsv` | Motif families per insert with exact-match mapping blocks; K562 `ubiquitousExpressedGene.Feature` per gene. |

Coordinates are 0-based half-open. Insert coordinates in `construct_manifest`
are construct-relative; host intervals are GRCh38.

## Commands

Environment: the `alphagenome` conda environment (Python 3.12, pandas 2.3,
numpy 2.4, scipy 1.17, matplotlib, pyarrow, PyYAML). Single-threaded; the
full chain takes about 30 s and under 400 MB.

```bash
# Author side only: stage artifacts and frozen tables from the research workspace
python workflow/scripts/release/stage_mpra.py
python workflow/scripts/release/stage_mpra.py --freeze-source-data

# Statistics and figures
snakemake -s workflow/Snakefile -c1 mpra_figure_2 mpra_figure_s3

# Construct reconstruction check (17,067 SHA-256 matches expected)
python workflow/scripts/mpra/constructs.py --constructs-dir results/release/mpra_reporter_constructs_v1 \
    --pairs results/release/mpra_reporter_observations_v1/pairs.tsv.gz --check

pytest tests/mpra
```

Individual steps are in `workflow/scripts/mpra/README.md`.

## Outputs

| Directory | Files |
|---|---|
| `results/mpra/reporter_parameters/` | `observations.tsv` (parameter, library, sequence, MPRA and aligned/raw AG values), `statistics.tsv`, `alignment.json`, `pair_metrics.parquet`, `pair_effects.parquet`, `expression_records.tsv.gz`, `coverage.tsv`, `excluded_pairs.tsv.gz` |
| `results/mpra/residuals/` | 2h residuals, regressions and correlations (with CCC) |
| `results/mpra/basal_response/` | S3c table and correlations |
| `results/mpra/reconstructions/` | `{mpra,ag}_formula_comparisons.tsv.gz` (three models, long format), exclusions, `statistics.tsv` (r, rho, RMSE, points outside display) |
| `results/mpra/ingenome_parameters/` | Pair metrics, enhancer and promoter parameters, host basals, mean basals, residuals, basal-response table, expression records, correlations |
| `results/mpra/promoter_classes/` | Gene-class and motif observations, box statistics, gene-class audit |
| `results/figures/figure_2/` | `2e`-`2i` `.svg`/`.png` without panel letters |
| `results/figures/figure_s3/` | `S3a`-`S3q` and `figure_s3` `.svg`/`.png` |

Each analysis directory has `provenance.json`.

## Scientific definitions

Reporter (`upstream_mpra_parameters_logmeans_v2`):

1. Exclusions in order: missing source `presp` or `basal`; enhancer ID
   containing `seq14780` or `gabpa` (case-insensitive); `BC_count < 10`.
   10,405 pairs remain (5,725 in 203Ex78P, 4,680 in 30Ex500P).
2. z = log2(track 571 sum over `reporter_exon_union_with_barcode` + 1e-6).
   Alignment z' = a z + b matches the mean and sample SD of
   `median_log2p1_bc_score` over the 10,405 pairs pooled across libraries
   (a = 0.549641, b = -6.905093).
3. Within each library, for each assay: basal = mean log2 expression over the
   negative-control enhancers `seq5999`, `noTFBS`, `CTCF` (exact IDs);
   activity = mean over promoters of expression minus basal, eligible with at
   least 15 promoters; responsiveness = no-intercept slope of
   (expression - basal) on activity over eligible enhancers, with at least
   four enhancers. This is log2 Expr = log2 P_basal + P_resp log2 E_act with
   the basal fixed. MPRA responsiveness is the supplied source `presp`.
4. 2h: within each assay and library, OLS of responsiveness on an intercept and
   that assay's own log2 basal; residuals are not standardized.
5. Reconstructions (203Ex78P pairs with finite basal, activity and
   responsiveness; 5,592 per assay): with b = log2 basal and a = log2
   activity, equal compatibility b + a; responsiveness b + R a; inverse basal
   b - b a (Expr = P_basal E_act^(-log2 P_basal)). The x-axis is each assay's
   own log2 expression (measured, or aligned AG). No parameter is fitted.

In-genome (`S3_matched_background_v6`):

1. Focal and background sums are log2(+1e-6) per replicate and averaged over
   three shuffles. Calibration cohort: reporter-eligible pairs without
   construction or primary exclusion (7,151: 4,663 and 2,488). Alignment
   a = 0.556052, c = -6.639608 is applied to focal and background means.
2. Basal at a host is the aligned background mean of that donor-host pair.
   Effects subtract each pair's matched background. Activity and
   responsiveness use the reporter estimators on these effects. No reporter
   basal value enters an in-genome effect; reporter estimates are x-axis
   references only.
3. S3l/S3m use the equal-weight mean of host basals within the parameter
   cohort. S3k/S3o use every scored host with a measured MPRA basal; S3n
   averages those host values per promoter/library.

Gene class: exact gene-symbol join to K562 labels; 165 estimates common to
the three assays. Motifs: inserts with exactly one of TATA, ETS, YY1.
Boxes: linear-interpolation quartiles, whiskers at observations within
1.5 IQR. Correlations are descriptive. Shared sequences, shared hosts and
repeated MPRA `presp` values make observations dependent; no tests are run.

## Prediction provenance

| Element | Reporter | In-genome |
|---|---|---|
| Scorer | `sp_AlphaGenome/scripts/scoring/score_mpra_constructs.py`, sha256 `a408f203...` (identical snapshot in run `inputs/`) | `scripts/scoring/score_explicit_sequences.py`, current sha256 `36847fa7...` (not pinned by the run sidecar) |
| Builder | the scorer; insert table from `scripts/prep/prepare_mpra_sequence_correction.py` (`5346bc5d...`) | `scripts/prep/build_end_cont_presp2.py` (`b40667c4...`, equals `build_report.json` code hash); `validate_end_cont_presp2.py` |
| Model | alphagenome-pytorch 0.3.1.dev12+g0f1bd2e78.d20260928; `model_all_folds.safetensors` `8c1cde57...` | same checkpoint hash; package revision UNRESOLVED |
| Track | `rna_seq` 571, K562 polyA+ RNA-seq, unstranded | same |
| Geometry | 16,384 bp, construct at offset 6,212, forward strand, barcode `GTGCTCCCTCGATAAC`, flanks from hg38 chr1:4,275,899-4,288,934 dinucleotide-shuffled with seed 20260526 | 1,048,576 bp windows centered on host TSS; promoter footprint replaced at TSS; three shuffles, base seed 20261013 |
| Readout | Sum over reporter exon union including barcode | Sum over host transcript exon union |
| Sequence correction | 2026-11-10: exact assay inserts for eight enhancers (492 pairs) | Focal enhancers use verified genomic coordinates; their sequence hashes equal the exact assay inserts for all 165 enhancer/library IDs, so the correction does not change in-genome sequences |
| Run | 2026-11-10, job 51818838 (A100, H200, H100) | 2026-10-13, job 47717333 |

Regeneration when an upstream element changes:

| Change | Regenerate |
|---|---|
| Insert sequences, template, barcode, flanks or offset | Reporter scoring, then all reporter outputs (2e-i, S3b-i) and S3j-q references |
| Checkpoint or track | Both scoring routes and everything downstream |
| Host selection, windows or shuffle seeds | In-genome build and scoring, then S3b, S3j-o, S3p/q in-genome columns |
| Experimental tables or eligibility | `reporter_parameters` onward; in-genome calibration cohort |
| Motif annotation | `promoter_classes` (S3q) |

## Optional inference

CPU preparation reconstructs the reporter or endogenous DNA using released
construct designs. Configure an indexed hg38 FASTA for the endogenous route:

```bash
snakemake -s workflow/Snakefile -c1 inference_mpra_reporter_prepare
snakemake -s workflow/Snakefile -n inference_mpra_endogenous_prepare
snakemake -s workflow/Snakefile -n inference_mpra_reporter inference_mpra_endogenous
```

The first command writes reporter inputs; the other commands preview the
endogenous preparation and GPU work. Full endogenous FASTAs require about
48 GB and use 32 shards. For a small construction check, the direct
`prepare_sequences.py` commands support `--check-only --max-pairs 8`;
check-only manifests cannot be used for inference. Required paths and scoring
settings are in [the local-settings example](../../config/scoring/local.example.yaml)
and [MPRA scoring configuration](../../config/scoring/mpra.yaml).

Endogenous preparation retains host assignments, donor TSS offsets and exon
unions. It reconstructs the 401 historically reused sequences for rescoring.
Host selection and motif annotation remain frozen inputs. GPU inference with
these adapters is untested and requires the model libraries and checkpoint.
These targets write under `results/inference/mpra/`; paper targets continue
to use the released predictions until an explicit artifact override is supplied.

## Verification

`tests/mpra/test_estimators.py` checks the estimators on hand-derived
examples. `tests/mpra/test_frozen_tables.py` (`requires_data`) compares every
regenerated panel table and statistic with the frozen tables in
`figures/*/source_data/` at 1e-9, checks that each transferred motif lies in
one exact-match block, and rebuilds construct hashes.

## Limitations

- The reporter and in-genome alignments are fitted in sample, pooled across
  libraries. Responsiveness and within-library correlations are invariant to
  them; RMSE and the inverse-basal reconstruction are not.
- MPRA responsiveness is one source value per promoter, repeated in both
  libraries for the 24 shared promoters.
- Rendered panels reproduce content and encodings, not pixel layout. Title
  underlines are omitted; fonts fall back to Liberation Sans without Arial.

## AlphaGenome 2 reporter

S5e-l uses `mpra_reporter_alphagenome2_v1/reporter_exon_sums.parquet` and the
same corrected 17,067 reporter observations. `mpra_ag2_reporter_parameters`
and `mpra_ag2_reporter_models` reuse the reporter estimators with
`config/benchmarks/mpra_ag2.yaml`. The 10,405-pair alignment cohort matches
mean and sample SD of `log2(RNA + 1e-6)` to measured expression. Parameters
and basal-adjusted responsiveness are fitted within library. These are
in-sample fits. Expression uses 17,067 pairs; each reconstruction uses 5,592.
AG2 in-genome restoration is outside S5e-l and is not part of these rules.

```bash
snakemake -s workflow/Snakefile -c1 mpra_ag2_reporter_models ctcf_ag2_readouts
snakemake -s workflow/Snakefile -c1 mechanistic_figure_s5
```

The figure target additionally needs the separately supplied Car2 simulation
inputs for its overlays. Raw AG2 numerical steps use only the deposited data.

The deposited AG1 reporter table contains only the 17,067 full-construct
reporter exon sums used by these analyses. Its historical `staging_record.json`
predates this selection; the current artifact manifest and import record
identify the selected table and checksum. Optional inference/control outputs
are separate from this publication input.
