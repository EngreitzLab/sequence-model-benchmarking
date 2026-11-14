# Expected values for ablation tests

`expected_values.json` holds hand-derived values.

- `percent_decrease`: `100 * (1 - (edited + 1e-8) / (native + 1e-8))`. 75 of 100
  is a 25% decrease; 120 of 100 is -20% (an increase stays negative); 0 of 0
  is 0% because of the epsilon.
- `relative_auprc_decrease`: `100 * (native - edited) / native` with native
  0.8: 0.6 gives 25%, 0.8 gives 0%, 0.9 gives -12.5%.
- `translated_contrasts`: actual 0.70 minus controls 0.72, 0.68, 0.70, 0.66
  gives -0.02, 0.02, 0, 0.04; their mean is 0.01.
- `class_means` (`tests/fixtures/ablations/class_means.tsv`): positives are
  A(10), C(30), C(50) -> mean 30 for `value_a` and (-5 + 0 + 2) / 3 = -1 for
  `value_b`; negatives A(0), B(20) -> 10 and (1 + 3) / 2 = 2. Every bootstrap
  draw must equal the mean over the rows of the sampled genes, repeated by
  multiplicity, using one gene draw for both classes.
- `two_gene_bootstrap` (`tests/fixtures/ablations/bootstrap_two_genes.tsv`):
  ENSG1 has scores 6 (T), 5 (F), 2 (T); ENSG2 has 4 (T), 3 (F), 1 (F). The
  vendored estimator drops the yardstick start row and the final
  (all-pairs) row. With both genes, the remaining (recall, precision) points
  are (1/3, 1), (1/3, 1/2), (2/3, 2/3), (2/3, 1/2), (1, 3/5); the trapezoid
  gives 1/3 * (1/2 + 2/3) / 2 + 1/3 * (1/2 + 3/5) / 2 = 7/36 + 11/60 = 17/45.
  A draw with one gene twice leaves two points at equal recall, so its area
  is 0. RNA means: ENSG1 rows 10, 20, 30 (20); ENSG2 rows 40, 50, 60 (50);
  both genes 35. A draw keeps all rows of a sampled gene, so ENSG1 twice
  gives 20, not a mean over two sampled rows.
