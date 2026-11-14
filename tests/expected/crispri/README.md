# CRISPRi expected values

`auprc_hand.tsv` contains six labeled links. After removing the first and last
precision-recall vertices, trapezoid integration gives tied/perfect/reversed
AUPRCs 7/20, 2/3, 3/20. Case weights change these to 17/42, 3/5, 51/350;
weighted positive prevalence is 2.5/(2.5+2) = 5/9. A perfect predictor has
AUPRC below one because this source estimator omits the end segments.

`example_statistics.tsv` and `example_pvalues.tsv` are frozen seed-42,
200-bootstrap outputs of the vendored R estimator on the chromosome subset
in `resources/example/crispri/README.md`. These are regression expectations;
the hand example independently tests the estimator. `example_cohort_counts.tsv`
contains every configured cohort/bin, including 323 links and 50 positives
in the nine-predictor example cohort. Full-data tests independently check the
publication cohort identities and direct-effect weights.
