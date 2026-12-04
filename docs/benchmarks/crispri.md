# CRISPRi enhancer-gene benchmarks

This analysis compares performance in K562 with transfer to less represented
cell types, then compares model rankings and feature associations. CRISPRi
labels test regulatory links after epigenetic repression. They do not directly
validate precise sequence-edit effects. `config/benchmarks/crispri.yaml` owns
each definition.

## Inputs and staging

`stage_crispri.py` reads only sources named in `config/release/crispri.yaml`. It
verifies source SHA256 values and Cerberus completion markers, selects
columns/rows without changing values, and writes deterministic gzip files.
`resources/manifest_fragments/crispri.tsv` records every output checksum, source
path and size. The released package is imported separately with
`workflow/scripts/release/import_zenodo.py`.

| Source group | Released artifact | Contract |
|---|---|---|
| EPCrisprBenchmark K562 training table | `crispri_k562_benchmark_v1` | 10,356 tested pairs, 471 positives; original labels, eligibility and annotations |
| Four-cell heldout CRISPRi table | `crispri_heldout_benchmark_v1` | 2,460 tested pairs; K562 excluded; frozen direct-effect weights |
| Task 1 and Task 5 AlphaGenome scores | `alphagenome_crispri_k562_scores_v1` | Raw permutation/gradient scores, status/context fields, context-sweep scores |
| Task 2 AlphaGenome scores | `alphagenome_crispri_heldout_scores_v1` | Raw pooled gradient and per-track permutation scores |
| Task 15 saved AG2 predictions | `alphagenome2_crispri_scores_v1` | Single TSS-centered gradient and midpoint permutation; scored status and context flags retained |
| Task 14 completed Cerberus runs | `cerberus_crispri_scores_v1` | Gradient/permutation for primary_K562 and four heldout cell types; checkpoint counts |
| Secondary benchmark r8_mainline_ag/r5_heldout and comparator sources | `crispri_comparator_scores_v1` | Comparator matrices, K562 ABC candidates, Extended LOCOCV CRISPRi predictions |
| Task 9 cached feature tables | `crispri_k562_feature_table_v1` | Per-link DNase and Extended features; no new feature inference |

Downstream scripts read release artifacts and repository references only.
Ensembl versions are stripped for the documented gene joins; duplicate join keys
fail. Genomic intervals are zero-based and half-open. `Regulated` means
`Significant AND EffectSize < 0`; `ValidConnection` excludes promoter/exon
overlaps. Observations preserve absent predictions and their status. Figure 1
metric inputs set each ineligible prediction to zero; an eligible computed zero
remains identifiable through its status and imputation flag.

## Cohorts and estimators

| Comparison | Eligibility and counting unit | Retained pairs / positives |
|---|---|---|
| Figure 1b/c | ValidConnection; all 11 predictors with predictor-specific zero imputation | 10,356 / 471 |
| Figure 1d and S1c/d | Four heldout cells; nine predictors with predictor-specific zero imputation; direct-effect weights on both classes | 2,460 / 72 |
| Figure 2b | One fixed K562 seven-predictor cohort for all ten displayed correlations | 9,053 / 433 |
| Figure 2c | AlphaGenome permutation + DNase comparator, finite features per feature | 9,055 / 434 |
| Figure S2a | AlphaGenome permutation + Extended LOCOCV comparator | 9,090 / 439 |

Main K562 predictors: AlphaGenome 1 and 2 gradient/permutation, Cerberus
gradient/permutation, ENCODE-rE2G Extended/DNase, ABC Extended/DNase, and
negative absolute distance to TSS. Heldout omits Extended comparators.
For permutation, the oriented score is minus the mean alternate-to-reference
log fold change. The AG2 input already contains this oriented score. Gradient
and comparator scores retain their orientation. AlphaGenome requires
in-context finite scores; permutation additionally requires scored status and
ten shuffles. Cerberus requires scored status, all eight checkpoints and, for
permutation, ten shuffles. All eligibility reasons are saved per pair.

ENCODE-rE2G DNase and Extended use the unweighted arithmetic mean of matched
candidate element scores for each tested link. The secondary matrices retain the
same-cell target-gene matches and Ensembl repairs. Cerberus uses Task 14 r1
gradients and r2 permutation scores, including the corrected WTC11 scores.

K562 ABC DNase sums candidate scores for the same chromosome and
version-stripped target gene whose intervals overlap the tested interval.
Boundary-touching intervals do not overlap. Heldout ABC DNase uses the frozen
comparator matrix rather than applying K562 overlap aggregation again.

Heldout permutation selects unstranded RNA track 573 (GM12878), 577 (HCT116),
566 (Jurkat), or 586 (WTC11). Multi-track source files retain their original
track lists; the selected track is extracted from `track_mean_lfcs` at six
decimal places. A single-track source uses its full-precision scalar. The stored
multi-track scalar is never substituted for the selected track.

Distance groups are [0,20 kb), [20,100 kb), and [100 kb,infinity). K562 strata
contain 421/196, 1,399/193 and 8,536/82 pairs/positives. Heldout strata contain
50/18, 355/25 and 2,055/29. Heldout positive and negative case weights both
enter weighted prevalence and AUPRC.

PR curves use vendored CRISPR_comparison ROCR functions for unweighted K562 and
yardstick weighted curves for heldout. AUPRC uses the source yardstick curve,
drops first and last vertices, and integrates with caTools::trapz. This differs
from average precision and can give a perfect predictor AUPRC below one. 10,000
paired link resamples use R boot seed 42; each resample is shared across
predictors, with scores fixed. Each distance group is resampled separately. P
values invert two-sided percentile intervals, retain the 1/R resolution floor,
and use Benjamini-Hochberg adjustment in separate eight-contrast families for
pooled K562, distal K562 and pooled heldout. Raw and adjusted P values are
saved.

Figure 2b uses Spearman correlations over all pairs, average ranks for ties.
Figure 2c/S2a select inclusive score thresholds recovering at least ceil(0.7 *
positives) positives and keep calls fixed during resampling. Cliff's delta
compares model-positive against model-negative feature values. A gray third bar
uses the observed CRISPRi labels on each panel's own cohort. Both calculations
use the same feature derivations, with ties contributing zero; distance uses
absolute values and inTAD uses raw >0. Paired target-gene resampling retains
every link and multiplicity of a sampled gene. The uncertainty unit therefore
differs from Figure 1's link bootstrap. Positive association of a feature with
calls is descriptive and does not establish causal use of that feature by a
model.

S1e-h each retain their source-specific context-comparison cohort. They are not
collapsed onto either publication benchmark cohort.

## Commands and checks

The workflow selects its benchmark YAML through `benchmarks.crispri` in the
merged configuration. That same file is passed to cohort/statistics scripts and
renderers. A script's explicit `--config PATH` loads that complete YAML mapping;
it does not merge or substitute the publication defaults. Missing, malformed or
empty files fail. Score orientations must be numeric +1 or -1. Cohort provenance
records the selected file hash and effective predictor definitions, including
orientation.

Renderers accept `--benchmark-config PATH`. Without it, they resolve
`benchmarks.crispri` through the shared configuration loader. An explicit
missing path fails rather than falling back. Each renderer writes
`crispri_render_provenance.json` with the selected configuration and rendered
panel checksums. Alternative score definitions can legitimately differ from the
frozen publication tables; frozen verification does not redefine them.

Use the configured Python and Rscript interpreters. Author-side staging:

```bash
python workflow/scripts/release/stage_crispri.py
snakemake --snakefile workflow/Snakefile --cores 1 example
snakemake --snakefile workflow/Snakefile --cores 1 "$PWD/results/crispri/verification/comparison.tsv"
python -m pytest tests/crispri -q
```

`crispri_verify` compares cohort link identities, heldout weights, point AUPRCs,
intervals, P values, context scores, model agreement, feature classification and
gene-bootstrap intervals against frozen publication tables. Numerical tolerance
is 1e-12, except exact identity/weight/count comparisons and 1e-15
classification thresholds. The source plot text can differ by 2.84e-14 from
round-trip source scores; this is covered by the same numerical tolerance. The
example loads the explicit legacy `config/benchmarks/crispri_example.yaml`, uses
200 paired bootstraps and independent hand-valued estimator tests. Full
publication bootstraps remain 10,000.

## Interpretation and reproducibility

Figure 2b uses one fixed 9,053-pair cohort with 433 positives. Figure 2c uses
the DNase comparator; S2a uses Extended. Their eligible cohorts remain
independent of the expanded Figure 1 cohort.

Held-out permutation source files include multi-track RNA predictions. The
analysis extracts the specified unstranded track; regeneration must preserve
that selection and the saved precision. The historical ENCODE-rE2G revision that
produced the comparator predictions remains unresolved. Current source checkouts
cannot establish that historical revision.