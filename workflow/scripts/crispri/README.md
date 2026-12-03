# CRISPRi analysis scripts

These scripts generate Figure 1b-d, S1c-h, Figure 2b/c and S2a from released
pair-level observations, predictions and feature tables. Scientific definitions
and source selection are in [the benchmark](../../../docs/benchmarks/crispri.md)
and [the review](../../../docs/reviews/crispri_sequence.md). The Figure 1a and
S1a/b cartoons are figure assets rather than numerical analyses.

## Inputs and outputs

`build_k562_cohorts.py` and `build_heldout_cohorts.py` match predictors, retain
eligibility reasons and write observations, exclusions, coverage, cohort counts
and metric inputs under `results/crispri/cohorts/`. Missing predictions stay
missing; zero scores remain valid. Figure 1 cohorts are 10,356/471 K562 and
2,460/72 heldout with predictor-specific zero imputation. Figure 2b retains its
fixed 9,053/433 cohort. Feature comparisons have separate cohorts. Heldout
excludes K562 and carries direct-effect weights for both classes.

`run_auprc.py` invokes `auprc_metrics.R` using the endpoint-trimmed
CRISPR_comparison estimator. Its sorted-threshold implementation is checked
against the vendored estimator on the full cohort and eight seeded resamples
before every bootstrap. `model_agreement.py`, `feature_separation.py` and
`context_comparisons.py` write their own statistics under `results/crispri/`.
Steps record inputs, code and settings in `provenance.json`. Frozen figure
tables are verification references rather than calculation inputs.

## Commands

Run from the repository root with configured Python/R interpreters and staged
release artifacts. Definitions are in
[crispri.yaml](../../../config/benchmarks/crispri.yaml).

```bash
snakemake -s workflow/Snakefile -c1 crispri_k562_cohorts crispri_heldout_cohorts
snakemake -s workflow/Snakefile -c1 crispri_auprc_k562 crispri_auprc_heldout
snakemake -s workflow/Snakefile -c1 crispri_verify
snakemake -s workflow/Snakefile -c1 example
python workflow/scripts/crispri/verify_frozen.py --results results --outdir results/crispri/verification --iterations 10000
```

The example uses 200 paired link bootstraps and frozen expectations in
`tests/expected/crispri/`. Publication AUPRC uses 10,000 paired link resamples;
feature uncertainty resamples target genes. `verify_frozen.py` checks
identities, weights, statistics and intervals. Hand-valued tests cover estimator
endpoints, ABC overlaps, ties, bin boundaries and gene multiplicities.

## Limits

Heldout raw permutation files retain multiRNA track lists; the benchmark
extracts the configured single unstranded track from `track_mean_lfcs`.
Six-decimal per-track serialization is retained. GPU parity of the migrated
AG1 and Cerberus scorers was checked on subsets; see [scoring](../scoring/README.md). Current
source/checkpoint hashes identify inspected artifacts and do not establish every
historical generator revision. Manuscript discrepancies and pending prose
corrections are in the review.