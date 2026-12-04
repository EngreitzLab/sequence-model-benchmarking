# Supplementary tables

Each workbook has one worksheet and a matching TSV. Table numbering is
independent of supplementary figure numbering.

| Table | Title | Rows | Downloads |
|---|---|---:|---|
| S1 | Software used for prediction and analysis | 80 | [XLSX](Table_S1_software.xlsx), [TSV](Table_S1_software.tsv) |
| S2 | Reference datasets and experimental sources | 50 | [XLSX](Table_S2_data_sources.xlsx), [TSV](Table_S2_data_sources.tsv) |
| S3 | DNA sequence model inference tracks and output metadata | 117 | [XLSX](Table_S3_inference_tracks.xlsx), [TSV](Table_S3_inference_tracks.tsv) |
| S4 | Pairwise AUPRC comparisons and score correlations in K562 | 220 | [XLSX](Table_S4_K562_pairwise_AUPRC.xlsx), [TSV](Table_S4_K562_pairwise_AUPRC.tsv) |
| S5 | Pairwise AUPRC comparisons and score correlations in held-out cell types | 36 | [XLSX](Table_S5_heldout_pairwise_AUPRC.xlsx), [TSV](Table_S5_heldout_pairwise_AUPRC.tsv) |

S1 gives the software versions and public code revisions. The AlphaGenome exon-index patch and the implementation of Lin's concordance correlation coefficient are linked in the table.

S2 gives source accessions and filenames relative to the root of the [study archive](https://doi.org/10.5281/zenodo.24738764). The availability column distinguishes original inputs from deposited derivatives. The dataset IDs retain their original numbering. Use the five files linked above for the preprint. The December 2 archive includes earlier S1-S3 files with author-side paths and a superseded deposit identifier in S2.

S3 lists one row per model track and strand. For AG1, indices are zero-based within each species and head. For Cerberus, Borzoi and Enformer they refer to the model's output targets. AG2 uses named tracks with the ALL_FOLDS model and API client 2.0.0. An empty track index indicates selection by name. The source column gives file or experiment accessions for local models and observed or imputed status for API tracks. A blank means the release metadata supply no individual accession. WTC11 is also called GM25256. Cerberus RNA track categories distinguish gradient and permutation inputs. For WTC11, tracks 3878/3879 contributed to both methods, and 4141/4142 contributed to gradients. See the [track selection and model-specific signal transforms](../../../docs/scoring.md) and [sequence-edit readouts](../../../docs/benchmarks/sequence_edits.md).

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

## Regenerate the tables

The [manifest](manifest.json) gives file checksums and dimensions. Excel stores numeric estimates and counts as numbers and preserves accessions and formatted P values as text.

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
