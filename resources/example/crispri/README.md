# CRISPRi example

This subset retains every K562 benchmark link on chr4, chr10, chr15, chr21
and chr22 and its matching source scores. The source contains 423 tested
links and 52 positives. Eligibility across all nine predictors retains
323 links and 50 positives. Missing predictions stay missing; zeros stay zero.

`snakemake --snakefile workflow/Snakefile --cores 1 example` rebuilds the
cohort, runs the vendored R AUPRC estimator with 200 paired link bootstraps
(seed 42), compares the frozen tables in `tests/expected/crispri/`, and renders
panel 1b2. The example requires no release download or model inference.

`make_example.py --data-dir results/release --outdir resources/example/crispri`
regenerates this subset from the release artifacts without changing values.

The [external benchmarking example](../../../docs/scoring_new_data.md#benchmark-scores-against-crispri) uses the same experimental links and the AG1 normalized gradient. Its YAML and predictor configuration are in this directory.
