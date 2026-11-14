# Sequence ablations (Figure 2d, Supplementary Figure S2b-g)

These analyses ask which parts of the sequence between and around an
enhancer and its target gene AlphaGenome needs in order to rank CRISPRi
enhancer-gene pairs. A reference background is edited (regional masks,
annotated features, translated control masks or composition-controlled
internal randomizations), the focal 2 kb enhancer permutation score is
recomputed on that background, and AUPRC and predicted RNA are compared
with the native background on the same pairs.

| Panel | Content | Analysis output |
|---|---|---|
| 2d | Relative decrease in RNA and AUPRC after five regional ablations | `results/ablations/regional/fig2d_{replicates,summary}.tsv` |
| S2b | Regional RNA decrease in CRISPRi positives versus negatives, gene-bootstrap intervals | `results/ablations/regional/s2b_{statistics,plotted}.tsv` |
| S2c | Native versus regionally ablated score and RNA agreement | `results/ablations/regional/s2c_spearman.tsv`, `cohort/pair_table.tsv.gz` |
| S2d | Actual-mask minus translated-control AUPRC per feature and range | `results/ablations/feature/s2d_{contributors,means,bootstrap_statistics}.tsv` |
| S2e | Native versus feature-ablated score and RNA agreement | `results/ablations/feature/s2e_spearman.tsv`, `cohort/source_table.tsv.gz` |
| S2f | Composition controls: AUPRC change and log2 RNA change with bootstrap bands | `results/ablations/composition/s2f_statistics.tsv` |
| S2g | Distributed-layout composition agreement | `results/ablations/composition/s2g_spearman.tsv` |

S2a belongs to the CRISPRi analysis.

## Inputs

All inputs are release artifacts listed in
`resources/manifest_fragments/ablations.tsv` (checksums there). Staging is
author-side: `workflow/scripts/release/stage_ablations.py` with the source
map `config/release/ablations.yaml`. Staging copies scorer values as text,
so every number is bit-identical to the research scorer outputs.

| Artifact | File | Rows | Contents |
|---|---|---:|---|
| `ablations_regional_k562_v1` | `scores.tsv.gz` (22.7 MB) | 152,192 | Native (round 5) and 15 exon-protected edited backgrounds (round 6), 9,512 pairs each |
| | `mask_geometry.tsv.gz` (1.2 MB) | 9,512 | Edited and original intervals for the five masks, target-gene exon union, focal window and overlaps |
| | `labels.tsv.gz` | 9,512 | `Regulated`, `ValidConnection`, gene ID, coordinates |
| `ablations_feature_k562_v1` | `scores.tsv.gz` (49.2 MB) | 501,266 | `native_n3` (9,516 pairs) and 60 runs: 12 feature/range actual masks plus 4 translated controls each |
| | `conditions.tsv`, `labels.tsv.gz` | | Condition map; labels for the 9,516 native pairs |
| `ablations_composition_k562_v1` | `scores.tsv.gz` (39.7 MB) | 34 runs, all rows | Native 10-shuffle score, reference-only native RNA, 12 historical and 20 round-4 composition backgrounds, including failed and out-of-context rows |
| | `conditions.tsv`, `labels.tsv.gz` | | Layout/method/fraction map; labels for all 10,356 benchmark pairs |

Every artifact also has `run_metadata.json` with the scorer settings from
each run sidecar (focal permutations, width, shuffle mode, seed policy,
track, scorer source checksum) and the SHA-256 of each source file.

### Score file columns

One row per pair and condition. Coordinates are 0-based half-open;
`pair_id` is `chrom:start-end|gene_id`.

| Column | Meaning |
|---|---|
| `mean_lfc` | Mean over focal shuffles of `log2((alt + 1e-8)/(ref + 1e-8))` for the exon sum on track 571 |
| `score_oriented` | `-mean_lfc`; the E-G score (larger = stronger predicted enhancement) |
| `perm_mean_lfcs` | Comma-separated per-shuffle LFCs (6 decimals; their mean matches `mean_lfc` to 5e-6) |
| `ref_log2_sum`, `reference_target_sum` | Reference-background RNA before focal shuffling: `log2(exon sum + 1e-8)` and the linear exon sum |
| `mean_alt_log2_sum` | Mean focal-shuffled log2 exon sum |
| `focal_permutation_seeds`, `reference_shuffle_seed`, `background_replicate` | Pair-specific focal seeds; seed and index of the reference background |
| `mask_bp`, `reference_changed_bp`, `identity_perturbation` | Masked bases, bases changed by the reference edit, empty/unchanged flag |
| `translated_offset`, `control_replicate`, `actual_mask_bp`, `translated_mask_bp` | Translated-control geometry (feature runs) |
| `internal_bp_perturbed` | Selected internal bases (composition runs); matched across methods per pair and fraction |
| `failure_reason`, `is_within_context`, `context_window` | Scoring status and model input length |

Releasing the reference RNA, the per-shuffle LFCs and the mean LFC lets the
score, RNA readouts and cohorts be recomputed without inference. Raw
per-shuffle exon sums were not written by the scorer; `perm_mean_lfcs` is
the finest saved resolution.

## Commands

Environment: the analysis Python (numpy, pandas, scipy,
matplotlib, PyYAML) and R with `yardstick`, `caTools`, `dplyr`, `ROCR`,
`data.table` (interpreter paths in `config/local.yaml`). Single-threaded;
peak memory under 1 GB.

```bash
snakemake -s workflow/Snakefile -c1 paper_statistics paper_figures   # includes the ablation rules
```

Equivalent direct commands from the repository root (`D=results/release`,
`A=results/ablations`, `C=config/benchmarks/ablations.yaml`, `R_LIBS_USER` set):

```bash
python workflow/scripts/ablations/regional.py prepare --scores $D/ablations_regional_k562_v1/scores.tsv.gz \
  --labels $D/ablations_regional_k562_v1/labels.tsv.gz --geometry $D/ablations_regional_k562_v1/mask_geometry.tsv.gz \
  --config $C --out $A/regional/cohort
Rscript --vanilla workflow/scripts/ablations/auprc_bootstrap.R $A/regional/cohort/auprc_input.tsv $A/regional/auprc 0 42
python workflow/scripts/ablations/regional.py summarize --dir $A/regional --config $C

python workflow/scripts/ablations/feature.py prepare --scores $D/ablations_feature_k562_v1/scores.tsv.gz \
  --labels $D/ablations_feature_k562_v1/labels.tsv.gz --conditions $D/ablations_feature_k562_v1/conditions.tsv \
  --config $C --out $A/feature/cohort
Rscript --vanilla workflow/scripts/ablations/auprc_bootstrap.R $A/feature/cohort/auprc_input.tsv $A/feature/auprc 1000 42 combo
python workflow/scripts/ablations/feature.py summarize --dir $A/feature --config $C

python workflow/scripts/ablations/composition.py prepare --scores $D/ablations_composition_k562_v1/scores.tsv.gz \
  --labels $D/ablations_composition_k562_v1/labels.tsv.gz --conditions $D/ablations_composition_k562_v1/conditions.tsv \
  --run-metadata $D/ablations_composition_k562_v1/run_metadata.json --config $C --out $A/composition/cohort
Rscript --vanilla workflow/scripts/ablations/auprc_bootstrap.R $A/composition/cohort/auprc_input.tsv $A/composition/auprc 1000 42
python workflow/scripts/ablations/composition.py summarize --dir $A/composition --config $C

python figures/figure_2/render_ablations.py --regional $A/regional --out results/figures/figure_2
python figures/supplementary/figure_s2/render_ablations.py --regional $A/regional --feature $A/feature \
  --composition $A/composition --out results/figures/figure_s2
```

Run times on one CPU: regional under 1 min; feature bootstrap about
35 min; composition bootstrap about 12 min. Use a small iteration count
(for example 10) to check a setup: the first draws of a longer run are
identical because the picks are generated sequentially from one seed.

`prepare` writes `cohort/` (pair tables, AUPRC input, `checks.json`, `provenance.json`); the R step writes `auprc/` (points, draws, R versions); `summarize` writes the panel tables and a `provenance.json` that also records the R outputs and script checksums.

## Definitions

**E-G score.** `-mean_lfc` from the focal 2 kb dinucleotide permutation of
the enhancer-centered window, scored on the edited reference.

**AUPRC.** Vendored CRISPR_comparison `calculate_performance_one_pred`
(yardstick PR curve without the start row; the final all-pairs row is
dropped before `caTools::trapz`). No case weights.

**Regional (2d, S2b, S2c).** Five disjoint masks: the benchmark enhancer,
2 kb outside each enhancer boundary, the TSS-centered 1 kb promoter, 2 kb
outside each promoter boundary, and the remaining intervening sequence.
The target gene's exon union (GENCODE v46, all transcripts) is removed from
every mask before shuffling; each remaining interval is dinucleotide
shuffled separately, three reference shuffles per region. Each background
receives ten focal 2 kb shuffles, with pair-specific focal seeds identical
to the native control (round 5). The focal shuffle is applied after the
reference edit and does not exempt exons or enhancer-flank bases. Fixed
cohort: 9,512 pairs, 387 positives, 2,058 genes; empty or unchanged masks
stay in.

- 2d RNA: `100 * mean_pairs_and_shuffles(1 - (edited + 1e-8)/(native + 1e-8))`
  on linear exon sums before focal shuffling; increases are negative.
- 2d AUPRC: `100 * (native - edited)/native` per reference shuffle
  (native 0.6866487416036849); bars are means of three shuffles, dots each
  shuffle. No interval.
- S2b: per-pair linear percent decreases averaged over the three shuffles,
  then averaged within positives (387) and negatives (9,125). Marginal 95%
  percentile intervals from 10,000 target-gene bootstrap draws (NumPy PCG64,
  seed 42, blocks of 250 draws); each draw samples all 2,058 genes with
  replacement and keeps all their pairs with multiplicity; one draw is shared
  by both classes and all regions.
- S2c: edited score = mean of three shuffle scores; edited RNA = mean of
  three `log2(sum + 1e-8)` values. Spearman over all 9,512 pairs; scatter
  shows positives.

**Feature-specific (S2d, S2e).** Non-promoter enhancer candidates, 1 kb
TSS promoters, gene exons (promoter bases removed) and 15 bp CTCF motif
cores, each in an enhancer-proximal range, the full unprotected internal
span or a gene-proximal range (20 kb from each boundary; focal enhancer and
gene body protected by 1 kb). The actual mask and four translated masks
(nonzero circular shifts, same base count) each get their own background
shuffle (`b0`; `b1`-`b4`); all are scored with three focal shuffles whose
seeds equal the native `native_n3` run. Cohort per feature/range: pairs
scored in the actual run (actual `mask_bp > 0`): 5,447-9,321 pairs and
112-398 positives; native, actual and controls use identical pairs.
S2d plots `AUPRC(actual) - AUPRC(translated_i)` for i = 0..3 and their mean.
Intervals (`s2d_bootstrap_statistics.tsv`, not plotted): 1,000 paired
target-gene draws per condition, R `set.seed(42)` at the start of each
condition, percentiles of within-draw differences, no multiplicity
adjustment. S2e: Spearman of native versus actual score and RNA
(`ref_log2_sum`) over each cohort; translated controls do not enter.

**Composition (S2f, S2g).** 25/50/75/100% of eligible internal sequence
(focal enhancer and gene body protected by 2 kb) selected as one centered
block, distributed 100 bp blocks, or single bases; blocks edited by
dinucleotide shuffle, permutation or uniform A/C/G/T replacement; single
bases by permutation or uniform replacement; selected bases matched per
pair and fraction. Ten focal shuffles per background. Cohort: valid
pairs scored, in context and finite in all 34 runs (9,514 pairs, 351
positives, 2,041 genes). S2f: `AUPRC(edited) - AUPRC(native)` and the mean
over pairs of `ref_log2_sum(edited) - ref_log2_sum(native, reference-only run)`,
with 95% percentile intervals from 1,000 paired target-gene draws (R
`set.seed(42)`, one set of picks for all series; differences within draws).
S2g: Spearman for the distributed layout over all pairs; scatter shows
positives.

## Prediction provenance

| Family | Mask builder | Scorer and revision | Checkpoint, track, context | Seeds |
|---|---|---|---|---|
| Regional native (round 5) | `sp_AlphaGenome/scripts/prep/prepare_regional_ablation.py` | `scripts/scoring/run_regional_ablation.py` -> `variant_scorer.py` (`variant_scorer_common.py` sha256 `3ba21405...`) | `model_all_folds.safetensors`; track 571 exon sum; midpoint-centered adaptive context | focal `stable-pair-v1`, namespace `task9-focal-v1`, base seed 42 |
| Regional exon-protected (round 6) | `prepare_regional_nonexonic.py` (snapshot in the round-6 `code/prep/`) | `run_regional_nonexonic.py`, same scorer checksum | same | reference `task9-reference-v1`, 3 backgrounds; focal as native |
| Feature v3 | `prepare_neighborhood_ablation_production.py`, `build_internal_feature_ablation_manifests.py`, `build_perturbation_manifests.py`, `scoring/common/neighborhood_geometry.py`; feature catalog `internal_ablations/inputs/feature_catalog.tsv.gz` | `run_neighborhood_ablation_production.py` / `run_neighborhood_ablation_resume.py`, scorer `3ba21405...` | same model and track; adaptive context expanded to contain the domains, up to 1 Mb | as above; 3 focal shuffles |
| Composition, historical (rounds 2-3; native) | round-2 centered and round-3 distributed/single-base specs (`internal_scramble*/inputs/`) | `variant_scorer.py` (no checksum recorded in sidecars); native `standard_permutation/...10perm.tsv`, RNA `reference_scores/...ref_only.tsv` | same model and track; midpoint adaptive context | global seed 42 (not pair-specific) |
| Composition, round 4 | `prepare_internal_composition.py` with `config/task5_internal_composition_2026-10-09.json` | `run_internal_composition.py` -> `variant_scorer_composition.py` (sha256 `e231ae72...`) | same | `stable-pair-v1`, `inrepo-altschul` |

The AlphaGenome implementation is the PyTorch port in `alphagenome-pytorch`
(checkout revision `0f1bd2e`; the run sidecars do not record the revision
used at scoring time). `prepare_task13_annotated_intervals.py` and
`run_task13_annotated_intervals.py` (Task 13, focal-window composition) are
not used by any selected panel.

Regeneration if an upstream element changes: a scorer, checkpoint or track
change requires rescoring every family. A change to regional mask geometry
requires round 6 only (the native control is mask-independent) unless the
focal seeds or context policy change, which requires the native too. A
feature-catalog or translation change requires the 60 feature runs; the
native `native_n3` changes only with context geometry. A composition spec
change requires the affected round; the historical native is shared by all
composition conditions.

## Verification

Regenerated statistics match the frozen publication tables in
`figures/*/source_data/` (`tests/ablations/test_frozen_tables.py`,
tolerance 1e-10; observed differences are at the 1e-13 level or below).
`tests/ablations/test_mechanics.py` checks the readouts and the bootstrap
mechanics on hand-derived fixtures. Run `pytest tests/ablations`.

## Limitations

Optional upstream routes are implemented in `workflow/scripts/ablations/infer.py`:
the exact released reference masks/specs and original pair order are passed to
the frozen round-6 and round-4 engines. Author-side staging is
`python workflow/scripts/release/stage_ablation_designs.py`; recipes are in
`ablations_inference_designs_v1/conditions.json`, with a separate manifest
fragment `resources/manifest_fragments/ablations_inference.tsv`.
See [the script README](../../workflow/scripts/ablations/README.md) for exact
CPU and optional GPU commands. These routes do not change the paper targets.
Feature annotations and translated masks are released as frozen designs;
selection of a new annotation catalog or new translations is outside these
reproduction routes. GPU execution of these adapters remains untested.

- One actual-mask background per feature condition; the four translated
  contrasts show control variation conditional on it and are not
  confidence intervals.
- Bootstrap intervals hold scores and shuffle realizations fixed.
- The composition native is a historical run whose focal shuffles are not
  seed-paired with the round-4 conditions; the regional and feature natives
  are seed-paired.
- In regional runs the focal window overlaps the enhancer flanks (median
  1,480 of 4,000 flank bases), so part of each flank edit is re-shuffled by
  the focal perturbation.
- The schematics for S2d and S2f are placed in the SVG exports only.

The retained centered dinucleotide composition runs at 25%, 50%, 75% and 100%
resumed partway through scoring. Their archived metadata does not preserve
RNG state or pin the scorer revision, so exact uninterrupted replay cannot be
established. A legacy resume implementation skips a reference-shuffle RNG draw;
the numerical effect on the retained results is unmeasured. The new adapter
refuses partial legacy resumes. The affected outputs are S2f's centered
series; regional and feature ablations use separate inputs.
