# Expected MPRA values

Hand derivations for `toy_expected.json`:

- Alignment: sd(y)/sd(x) = 2/1 = 2; b = mean(y) - 2 mean(x) = 12 - 2 = 10.
- Basal: the only negative control is CTCF, so log2 P_basal(P1) = 0 and (P2) = -2.
- Effects (expression - basal): P1 = 0, 1, 2 and P2 = 0, 3, 6 for CTCF, E1, E2.
  Activity is the mean over the two promoters: CTCF 0, E1 2, E2 4.
- No-intercept slope with x = (0, 2, 4): P1 = (0 + 2 + 8) / 20 = 0.5;
  P2 = (0 + 6 + 24) / 20 = 1.5. The ratio 1:3 of the generating R is
  recovered; the absolute scale is halved because activity averages the two
  promoters' effects (the estimator's normalization, mean R = 2).
- OLS of y = (1, 3, 2) on x = (0, 1, 2): slope 0.5, intercept 1.5, fitted
  (1.5, 2, 2.5), residuals (-0.5, 1, -0.5); residuals sum to zero.
- Formulas for (b, a, R): equal b + a; responsiveness b + R a; inverse basal
  b - b a, i.e. log2(2^b * (2^a)^(-b)). Row 1: -1.5, -1, -2 + 1 = -1.
  Row 2: -1, 1 - 1 = 0, 1 + 2 = 3. Row 3: 1, 3, 0.

`requires_data` tests compare regenerated `results/mpra/` tables with the
frozen publication tables in `figures/figure_2/source_data/` and
`figures/supplementary/figure_s3/source_data/` (absolute tolerance 1e-9).
