# CRISPRi v22 implementation

Figure 1 uses 10,356/471 K562 and 2,460/72 heldout pairs/positives, with 11
and nine predictors. Metric inputs assign zero to each predictor's ineligible
links. Observations retain raw scores, eligibility status and separate
`eligible__*` and `imputed__*` flags. Figure 2b retains 9,053/433; Figure 2c and
S2a retain 9,055/434 and 9,090/439. Their gray bars use observed CRISPRi labels
on each panel's own cohort.

## Source contracts

| Source | Repository destination |
|---|---|
| Released `predictions/ag2_e2g/gradient/{k562,GM12878,HCT116,Jurkat,WTC11}_scores.parquet` | `alphagenome2_crispri_scores_v1/{k562,heldout}_rna_gradient.tsv.gz` |
| Released `predictions/ag2_e2g/permutation/{primary_K562,heldout_GM12878,heldout_HCT116,heldout_Jurkat,heldout_WTC11}.parquet` | `alphagenome2_crispri_scores_v1/{k562,heldout}_permutation.tsv.gz` |
| Author Task 15 r1 gradient and r3 permutation TSVs | The same four artifacts; paths and hashes are in `config/release/crispri.yaml` |
| Current Figure 1, S1, Figure 2c and S2a tables | Frozen comparison tables under each figure's `source_data/` |
| Current S1b scoring schematic | `figures/supplementary/figure_s1/assets/s1b_rna_gradient_schematic.{svg,png}` |

`stage_ag2_crispri.py` checks the package manifest before conversion. Author
TSV staging and package parquet staging produce byte-identical deterministic
gzip outputs for all four artifacts. Both use the single manifest fragment
`resources/manifest_fragments/crispri_ag2.tsv`; the author stager excludes AG2
rows from `crispri.tsv`.

AG1 retains the published dual-window gradient. AG2 uses saved TSS-centered
gradients and midpoint permutations. Heldout AG1 permutation still extracts
one unstranded track from each multi-track source. Cerberus retains r1
gradients and r2 permutations. The expanded Figure 1 cohort does not change
Figure 2b, Figure 2c or S2a eligibility.

## Numerical checks

Fresh computation used one CPU in allocation 54260473 on `sh04-16n27.int`,
without new inference, installs or scheduler submissions. Every AUPRC group
used 10,000 paired link bootstraps, seed 42. Figure 2c and S2a each used
10,000 paired target-gene bootstraps. Archived bootstrap draws were comparison
references only.

| Quantity | Result |
|---|---|
| K562 strata, pairs/positives | 421/196; 1,399/193; 8,536/82 |
| Heldout strata, pairs/positives | 50/18; 355/25; 2,055/29 |
| Distal group | `[100000, infinity)` |
| K562 all-predictor eligibility intersection for S5 | 6,182/418 |
| AG2 K562 gradient imputation | 3,690 links, 18 positives |
| AG1 K562 gradient imputation | 594 links, seven positives |
| AG1 and AG2 K562 permutation imputation | 646 links, seven positives each |
| Fresh AUPRC points, intervals and bootstrap ranges versus full-benchmark source tables | Maximum absolute difference 0 across eight cohort/distance groups |
| P values and BH-adjusted P values | Exact numeric agreement in pooled K562, distal K562 and pooled heldout families, eight contrasts per family |
| K562 PR curves | 90,735 vertices; maximum absolute difference 1.07e-14 |
| Heldout PR curves | 18,329 vertices; maximum absolute difference 9.77e-15 |
| Observed-label Cliff's deltas | Maximum absolute difference 1.11e-16 |
| Full frozen verifier | Every numerical and identity check passed |
| Full AUPRC runtime and peak RSS | K562 164.11 s / 726 MB; heldout 52.61 s / 274 MB |
| Feature bootstrap runtime | Figure 2c 39.60 s; S2a 47.31 s |

The sorted-threshold bootstrap estimator is the current source implementation.
Each run checks it against the vendored CRISPR_comparison estimator on the
full cohort and eight seeded resamples. It preserves the published endpoint
trimming, ties and case weights. Raw P values retain their 1/R resolution
floor before BH adjustment.

## Verification commands

Commands run from the repository root with the configured AlphaGenome Python
and Rscript. All numerical commands set `OMP_NUM_THREADS=1`,
`OPENBLAS_NUM_THREADS=1` and `MKL_NUM_THREADS=1`.

```bash
python -m pytest tests/crispri tests/workflow/test_crispri_dependencies.py -q
python -m pytest tests/crispri/test_cohorts.py tests/crispri/test_render_config.py -q
python workflow/scripts/crispri/verify_frozen.py --results results/coordination/v22_crispri_validation --outdir results/coordination/v22_crispri/verification --iterations 10000
```

The first test run passed 41 tests. The second passed 17 tests, including the
additional full-data imputation/intersection test, for 42 distinct tests.
The explicit legacy example uses `config/benchmarks/crispri_example.yaml`;
explicit benchmark overrides and real Snakemake dependency tests remain active.
Black was unavailable in the required environment; no formatter was installed.

Fresh analysis outputs and numerical evidence are under
`results/coordination/v22_crispri/`. `verification/comparison.tsv`,
`numerical_comparison.json` and `pr_curve_comparison.json` record the checks.
Source research files were read only.
