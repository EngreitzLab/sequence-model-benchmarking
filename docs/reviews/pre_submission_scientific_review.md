# Scientific review before submission

Reviewed the December 1 v22 migration against executable research calculations,
Task 12 and Task 15 method records, and the extracted v22 manuscript. No
consequential numerical defect was found in the inspected formulas. This is a
source and experimental-design review; the separate workflow runs own complete
bootstrap and frozen-reference verification.

## Findings sent to the implementing agents

| Finding | Evidence at inspection | Effect and correction |
|---|---|---|
| SWAP distances absent from new S5 source tables | `workflow/scripts/sequence_edits/edit_effects.py:170-173` assigns `distance_bp` only to Variant-EFFECTS. A direct read of the current pooled table found missing values for all 102 SWAP edits; the 222 Variant-EFFECTS distances were present. `version_agreement.py:46` exports this column. | S5c/d metadata lose distances for 102/324 edits. Assign `swap.distance_bp = swap.distance_kb * 1000` before pooling. Distance groups and correlations already use the correct units and are unaffected. |
| Link metadata silently omitted from S5a/b | `workflow/scripts/sequence_edits/version_agreement.py:39` selects optional `start`, `end`, `gene_id`, `distance_bp`, while cohort builders emit `chromStart`, `chromEnd`, `measuredGeneEnsemblId`, `distance_abs`. | Rename the actual cohort fields before selecting source-data columns. The selected numerical scores and Spearman correlations are unaffected. |
| AG2 benchmark configuration cannot be selected through portable defaults | `workflow/rules/mpra.smk:253` hardcodes the AG2 YAML; `config/config.yaml` has no `benchmarks.mpra_ag2`. The AG2 artifact IDs are also literal rule inputs. | Expose an AG2 benchmark key and use its artifact definitions if configuration overrides are supported. This does not change default manuscript numbers. AG2 CTCF similarly uses fixed definitions; document those as fixed or make them configurable. |

All three findings were corrected before submission: source-table coordinates
and distances are now required, and AG2 benchmark paths and definitions are
configurable. The configured-output tests check source-table distances;
MPRA/CTCF override checks ran successfully with paths containing spaces and a
changed epsilon that altered the fitted alignment. Numerical definitions and
the reference statistics were preserved.

## Calculations inspected

| Analysis | Independent inspection |
|---|---|
| Figure 1 CRISPRi cohorts | `cohort_mask` retains valid full cohorts for `missing_predictions: zero`; `metric_frame` replaces only ineligible predictor scores. Builders retain original scores, eligibility, imputation and failure status separately, including genuine computed zeros. K562 is 10,356/471; held-out is 2,460/72. AG1/Cerberus permutation orientation is minus `mean_lfc`; AG2 uses already oriented scores. Distance is minus absolute distance. The >=100 kb bin has no upper bound. |
| Held-out weights and PR/AUPRC | The `direct_vs_indirect_negative` weight is retained for positive and negative rows and passed as a case weight. Baseline precision uses weighted class masses. AUPRC preserves the published yardstick/caTools endpoint convention. Bootstrap indices are shared across predictors, and scores remain fixed. |
| Multiplicity | Configured all-K562, distal-K562 and held-out families each contain eight contrasts; `auprc_metrics.R` adjusts each invocation's family using BH with the raw 1/R floor. Sequence contrasts adjust the six pooled CAGE Pearson/CCC tests together. These definitions agree with the current research scripts. The manuscript's conflicting unadjusted-test descriptions remain editorial issues already recorded in the v22 audit. |
| Separate CRISPRi cohorts | Figure 2b retains its 9,053/433 seven-predictor intersection. Figure 2c and S2a retain 9,055/434 and 9,090/439. New observed-label Cliff's delta uses each panel's own cohort, signed positive-minus-negative superiority and zero contribution from ties. |
| SWAP aggregation | Raw reference and alternate sums are averaged over checkpoint/orientation members before the ratio. Percent effects, including -100% for zero alternate CAGE, are then averaged with weights 1/(barcodes per group * groups per retained replicate * retained replicates per edit). Design grouping, `newOverlap` exemptions and excluded BioRep 1 FlowFISH replicates 4/5 match the Task 12 record and experimental endpoint hierarchy. No log-space averaging is substituted. |
| Sequence eligibility and statistics | Nine series share 222 Variant-EFFECTS and 102 SWAP edits; proximal is <=10 kb. The trans-effect exclusion remains explicit. Pearson and population-moment Lin CCC operate on uncalibrated percent effects. Proximal/distal resampling is stratified by distance and paired across model series. |
| S5 agreement | Links require all predictor imputation flags to be false, giving the 6,182/418 shared eligible cohort rather than the zero-imputed Figure 1 cohort. Link comparisons use Spearman; edit comparisons use Pearson on the shared 324 edits. Rules consume newly built cohorts and edit effects rather than using frozen source tables as numerical inputs. |
| Human AG1 contact | Every enhancer-by-promoter overlapping bin is selected from the per-construct geometry. The executed numerator is `mean(exp(condition_pixels))` in float64 and the denominator is the matched background/locus baseline mean. Ratios are calculated before the ten-locus arithmetic mean and sample-SD/sqrt(n) SEM. Mean-log diagnostics are not used as plotted values. |
| AG2 contact and Car2 | AG2 pixels are treated as linear O/E without exponentiation. Human reductions use arithmetic pixel means divided by their matched baseline means. Car2 uses `exp(mean(log(condition_pixels))-mean(log(baseline_pixels)))`; AG1 retains its corresponding exponentiated mean-log difference. A direct metadata read found 22 Car2, 156 HCT116 and 156 K562 AG2 pixels, all positive and tagged `linear_OE`. Geometry checks compare expected interval-overlap pixels with supplied bins. |
| MPRA inputs and alignment | Reporter routines consume experimental pair observations and pre-fit raw exon sums, select full constructs and the barcode-inclusive reporter exon union, and form `log2(sum+1e-6)`. They refit the pooled mean/sample-SD alignment on the 10,405 experimentally eligible pairs. Controls and parameter fitting remain library-specific; barcode counts filter eligibility without weighting fits. The methods and Task 15 record identify track 571 as the AG1-equivalent observed K562 output. |
| MPRA parameters and reconstructions | Basal is mean log2 expression across surviving negative controls. Activity is mean basal-subtracted log2 expression, requiring at least 15 promoters. Responsiveness is `sum(a*y)/sum(a*a)` without an extra intercept, requiring at least four enhancers with varying activity. Observed responsiveness comes from the source fit. Basal residuals are OLS residuals with an intercept within each assay/library and keep their original units. The 5,592-pair reconstructions are b+a, b+R*a and b-b*a; they are in sample. |
| In-genome MPRA | Focal/background sums are transformed before averaging the three shuffles. Alignment uses the 7,151-pair calibration cohort and applies the same transformation to both means. Effects subtract each pair's matched host background. Host-specific, all-host mean-basal and parameter-fitting cohorts remain distinct; reporter basal values are references rather than substitutes for host backgrounds. |

## Sources and limits

Read source implementations included `figure_1/scripts/prepare_full_benchmark.py`,
`full_benchmark_metrics.R`, `prepare_task12_swap_correction.py`,
`_shared/compute_mpra_parameters.py`, and `supplementary/S_5/scripts/benchmark.py`
and `compute.py`. Method records included the Task 12 README and Task 15 MPRA
and Foldes plans, plus the relevant project-reference sections. All research
sources and prediction artifacts were read only.

The review did not repeat full bootstrap computations, model inference or the
simulation trajectories. Raw sequence-profile alignment and the original
experimental source fits were not rederived. PPIF remains a one-gene
benchmark; MPRA calibration/reconstructions remain in sample. AG2 Car2 contact
uses imputed ES-E14 rather than AG1's observed mESC map. Human HCT116 contact
also changes library/assay between AG1 4DN in situ Hi-C and AG2 ENCODE intact
Hi-C, so that comparison does not isolate model version. AG1's natural-log
contact interpretation remains inferred and is disclosed in the method docs.
