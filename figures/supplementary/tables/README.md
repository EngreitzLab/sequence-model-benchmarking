# Supplementary tables

Each workbook has one worksheet and a matching TSV. Table numbering is
independent of supplementary figure numbering.

| Table | Title | Rows | Downloads |
|---|---|---:|---|
| S1 | Software used for prediction and analysis | 78 | [XLSX](Table_S1_software.xlsx), [TSV](Table_S1_software.tsv) |
| S2 | Reference datasets and experimental sources | 48 | [XLSX](Table_S2_data_sources.xlsx), [TSV](Table_S2_data_sources.tsv) |
| S3 | DNA sequence model inference tracks and output metadata | 117 | [XLSX](Table_S3_inference_tracks.xlsx), [TSV](Table_S3_inference_tracks.tsv) |
| S4 | Pairwise AUPRC comparisons and score correlations in K562 | 220 | [XLSX](Table_S4_K562_pairwise_AUPRC.xlsx), [TSV](Table_S4_K562_pairwise_AUPRC.tsv) |
| S5 | Pairwise AUPRC comparisons and score correlations in held-out cell types | 36 | [XLSX](Table_S5_heldout_pairwise_AUPRC.xlsx), [TSV](Table_S5_heldout_pairwise_AUPRC.tsv) |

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

Software versions describe retained production records. AG2 uses the hosted API with client 2.0.0 and model ALL_FOLDS. S3 records API conditions, track names and observed/imputed status; API response columns are not global track indices. Frozen source hashes are in `provenance/ag2_sources.json`. The ES-E14 Car2 contact track is imputed.

Study-generated data use reserved DOI [10.5281/zenodo.24738764](https://doi.org/10.5281/zenodo.24738764). The author confirmed that this record remains a draft. Local paths identify historical production inputs; the deposit manifest gives portable packaged paths. Active Table S2 uses this DOI; the archived package retains the earlier reserved identifier in its historical table snapshot.

## Pairwise statistics

S4 compares all 11 predictors on the Figure 1 K562 cohort (10,356 links,
471 positives) overall and in the three Figure 1 distance strata. S5 compares
all nine held-out predictors on 2,460 links (72 positives) with the Figure 1d
direct-effect weights. Both tables use the Figure 1 scores, including zero
scores for links ineligible for each predictor.

Differences are predictor A minus predictor B. Pointwise 95% intervals and
two-sided P values use the saved 10,000 paired link-bootstrap draws from
Figure 1 (seed 42) and percentile-interval inversion. For every contrast
tested in Figure 1 the tables copy its estimate, interval, raw P value and
Benjamini-Hochberg-adjusted P value. Additional pairwise comparisons form
one BH family per cohort and distance group. Each row gives its comparison
family and test count. Raw P values below the bootstrap resolution enter BH
as 0.0001. The adjusted display marks the resulting conservative upper bounds.

Pearson r and Spearman rho are unweighted correlations of the same predictor
scores, reported for all links and for CRISPRi-positive links in each group.
Spearman uses average ranks for ties. Figure 2b uses its own 9,053-link cohort.

## Provenance and maintenance

The [manifest](manifest.json) records current hashes, historical source hashes
and retired Atlas rows. Its original manuscript hash identifies v17 provenance; `reviewed_against` identifies v22. The manuscript was not edited. The
[validation record](validation.json) describes the checks performed on this set.

Edit active TSVs, then regenerate workbooks and output hashes:

```bash
python figures/supplementary/tables/export_workbooks.py
python figures/supplementary/tables/export_workbooks.py --check
```

Rebuild S4/S5 after running `deposited_statistics`. From the repository root
in the analysis environment:

```bash
python workflow/scripts/release/export_pairwise_inputs.py \
  --results results --out results/tables/figure1_inputs
python figures/supplementary/tables/add_pairwise_correlations.py \
  --figure-analysis results/tables/figure1_inputs --rscript Rscript
python figures/supplementary/tables/add_pairwise_correlations.py \
  --figure-analysis results/tables/figure1_inputs --rscript Rscript --check
```

Replace `--results results` with the configured output directory if different.
The exporter uses recomputed 10,000-draw outputs, and the builder verifies its
input hashes before exporting TSV and XLSX. `--check` compares numeric cells
within `1e-12` for serialization differences and other cells exactly.
The 2026-11-20 common-predictor bootstrap is retained under `provenance/`.

Worksheet cells are text to preserve identifiers and numerical representations.
The exporter checks the retired Atlas workbook without rewriting it.
The paper targets do not replace these curated metadata tables.
