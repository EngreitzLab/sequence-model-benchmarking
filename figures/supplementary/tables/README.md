# Supplementary tables

Updated 2026-11-18 against manuscript v18 and the current figure records.
Each workbook has one worksheet and a matching TSV. Table numbering is
independent of supplementary figure numbering.

| Table | Title | Rows | Downloads |
|---|---|---:|---|
| S1 | Software used for prediction and analysis | 73 | [XLSX](Table_S1_software.xlsx), [TSV](Table_S1_software.tsv) |
| S2 | Reference datasets and experimental sources | 43 | [XLSX](Table_S2_data_sources.xlsx), [TSV](Table_S2_data_sources.tsv) |
| S3 | DNA sequence model inference track accession data | 84 | [XLSX](Table_S3_inference_tracks.xlsx), [TSV](Table_S3_inference_tracks.tsv) |
| S4 | Pairwise AUPRC comparisons and score correlations in K562 | 144 | [XLSX](Table_S4_K562_pairwise_AUPRC.xlsx), [TSV](Table_S4_K562_pairwise_AUPRC.tsv) |
| S5 | Pairwise AUPRC comparisons and score correlations in held-out cell types | 21 | [XLSX](Table_S5_heldout_pairwise_AUPRC.xlsx), [TSV](Table_S5_heldout_pairwise_AUPRC.tsv) |

The retired Atlas table is preserved as
[old_Table_S3_Atlas_tracks.xlsx](old_Table_S3_Atlas_tracks.xlsx) and
[TSV](old_Table_S3_Atlas_tracks.tsv), with 42 rows. Its historical references
do not describe the active manuscript. Atlas-only software and dataset D28
are excluded from active S1/S2; their rows remain in the manifest.
Dataset IDs are stable, so S2 has gaps in its numbering.

The tables include corrected SWAP-seq design-group/replicate weighting,
exact reporter MPRA inserts, inward-facing human CTCF cassettes and
promoter-associated RNA masks. S3 includes mouse contact track 3 and CTCF
ChIP track 96. Human contact in Figure 2n and selected S4b uses
`mean(exp(condition log pixels)) / mean(exp(control log pixels))`.
Car2 Figure 2l retains `exp(mean(condition log pixels) - mean(control log pixels))`.
The natural-log convention is inferred from the stated Orca preprocessing
protocol. S4c contains the human RNA comparison.

Software versions describe retained production records. Missing historical
versions and unresolved correspondence to public sources remain explicit.
Public data hosting is pending; local paths and artifact IDs identify the
inputs used. Tables do not assert that an unpublished artifact is downloadable.

## Pairwise statistics

S4 contains all 36 unique comparisons among nine predictors in each of four
K562 distance groups. The full cohort has 7,638 links and 425 positives.
S5 contains all 21 comparisons among seven predictors on 1,798 held-out links
with 63 positives, retaining direct-effect case weights. Figure 2b uses a
separate 9,053-pair cohort.

Differences are predictor A minus predictor B. Pointwise 95% intervals use
differences within 10,000 paired link-bootstrap draws, seed 42. Two-sided
P values invert percentile intervals without multiplicity adjustment.
The numerical P-value floor is 0.0001; display and resolution columns
identify values reported as `<0.0001`. Predictions are fixed. Resampling
does not cluster links by gene or element. Existing AUPRC fields are preserved
when adding score correlations.

Each row also reports Pearson r and Spearman rho between predictor scores for
all links and for CRISPRi-positive links (`Regulated=TRUE`). These use the same
common-predictor cohort and distance bin as that row's AUPRC comparison.
The `Links` and `Positive links` columns give the correlation sample sizes.
The Figure 2b cohort differs from the cohort used here.

Correlations are unweighted in both tables, including the pooled held-out
cell types. `Case weighted` refers to AUPRC; `Correlation case weighted` is
`No`. Scores use their benchmark orientation, so higher values predict
stronger enhancing effects; the distance baseline is negative absolute TSS
distance. No further score transformation is applied. Spearman uses average
ranks for ties. All retained scores must be finite, without pair-specific
deletion. `NA` denotes fewer than two observations or a constant score vector.
Correlations are descriptive and have no P values or confidence intervals.

## Provenance and maintenance

The [manifest](manifest.json) records current hashes, historical source hashes
and retired Atlas rows. Its manuscript hash identifies the earlier v17
provenance source; it does not claim v18 has been edited. The
[validation record](validation.json) describes the checks performed on this set.

Edit active TSVs, then regenerate workbooks and output hashes:

```bash
python figures/supplementary/tables/export_workbooks.py
python figures/supplementary/tables/export_workbooks.py --check
```

After staging the paper inputs and building the Figure 1 cohorts, refresh
the correlation columns before exporting workbooks:

```bash
python figures/supplementary/tables/add_pairwise_correlations.py --cohort-root results/crispri/cohorts
python figures/supplementary/tables/add_pairwise_correlations.py --cohort-root results/crispri/cohorts --check
```

The cohort root contains `k562/metric_inputs/figure1_*.tsv` and
`heldout/metric_inputs/figure1d_all.tsv`. The manifest records their hashes.

Worksheet cells are text to preserve identifiers and numerical representations.
The exporter checks the retired Atlas workbook without rewriting it.
The paper targets do not replace these curated metadata tables.
