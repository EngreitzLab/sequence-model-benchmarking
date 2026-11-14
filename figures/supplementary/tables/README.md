# Supplementary tables

Tables S1-S4 retain the titles and numbering in manuscript v17. Tables S5/S6
contain additional pairwise statistics for Figure 1; v17 does not yet list
them. Each workbook has one worksheet, with a matching TSV for text searches.

| Table | Title | Rows | Downloads |
|---|---|---:|---|
| S1 | Software used for prediction and analysis | 78 | [XLSX](Table_S1_software.xlsx), [TSV](Table_S1_software.tsv) |
| S2 | Reference datasets and experimental sources | 44 | [XLSX](Table_S2_data_sources.xlsx), [TSV](Table_S2_data_sources.tsv) |
| S3 | AlphaGenome Atlas tracks used for variant annotation | 42 | [XLSX](Table_S3_Atlas_tracks.xlsx), [TSV](Table_S3_Atlas_tracks.tsv) |
| S4 | DNA sequence model inference track accession data | 84 | [XLSX](Table_S4_inference_tracks.xlsx), [TSV](Table_S4_inference_tracks.tsv) |
| S5 | Pairwise AUPRC comparisons in K562 | 144 | [XLSX](Table_S5_K562_pairwise_AUPRC.xlsx), [TSV](Table_S5_K562_pairwise_AUPRC.tsv) |
| S6 | Pairwise AUPRC comparisons in held-out cell types | 21 | [XLSX](Table_S6_heldout_pairwise_AUPRC.xlsx), [TSV](Table_S6_heldout_pairwise_AUPRC.tsv) |

The tables use the selected Figure 1/2 and S1-S4 analyses, including corrected
SWAP-seq weighting, exact reporter MPRA inserts and inward-facing human CTCF
cassettes. S4 includes the mouse contact and CTCF ChIP tracks. Software versions
describe retained production records; missing historical versions remain
explicit. Dataset IDs are stable, so S2 contains gaps in its numbering.

Table S3 is retained because v17 explicitly names the Atlas metadata table.
S-LDSC-only regression inputs and software are excluded from S1/S2, and
Figure S5 remains outside manuscript scope. Atlas scores are not required by
the repository's paper targets. Table numbers and supplementary figure numbers
refer to separate series.

## Manuscript status

The [manifest](manifest.json) identifies the inspected v17 file by SHA-256 and
records source and packaged table checksums. The [validation record](validation.json)
includes table cross-references and Figure 1 comparisons. Table content follows the selected
analyses where v17 prose remains stale. The
[reconciliation record](../../../docs/maintenance.md#manuscript-reconciliation)
lists manuscript corrections still needed, including SWAP-seq aggregation and
CTCF panel/readout descriptions. The manuscript file was not edited.

S2 retains original accessions and historical source paths where these identify
the input used. Public-source correspondence is explicitly unresolved where
identity has not been established. Repository paths and artifact IDs connect
the updated rows to the [input manifest](../../../resources/manifest.tsv);
public hosting of the complete inputs is pending.

## Pairwise statistics

S5 contains all 36 unique comparisons among nine predictors in each of four
K562 distance groups. The full cohort has 7,638 links and 425 positives.
S6 contains all 21 comparisons among seven predictors on 1,798 held-out links
with 63 positives, retaining direct-effect case weights. These are the
Figure 1 cohorts; Figure 2b has a separate 9,053-pair cohort.

Differences are predictor A minus predictor B. Each pointwise 95% interval
uses differences within 10,000 paired link-bootstrap draws, seed 42.
Two-sided P values invert percentile intervals without multiplicity adjustment.
The numerical P-value floor is 0.0001; the display and resolution columns
identify values reported as `<0.0001`. Predictions are fixed, and resampling
does not cluster links by gene or element. The source statistics are retained
unchanged; their production record is identified in the manifest's source paths.

## Maintenance

Edit the TSVs, then regenerate workbooks and output hashes from the repository
root using Python's standard library:

```bash
python figures/supplementary/tables/export_workbooks.py
python figures/supplementary/tables/export_workbooks.py --check
```

All worksheet cells are text to preserve exact identifiers and numerical
representations. The paper targets generate figures and statistics; they do
not replace these curated manuscript metadata tables.
