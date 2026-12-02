# Pre-submission updates

The companion now implements the current v22 numerical routes and Figures 1,
2 and S1-S5. The reserved data DOI is `10.5281/zenodo.24738764`; the author
confirmed that the record remains a draft. Validation used the local December
1 archive with the SHA256 pinned in `config/release/zenodo.yaml`.

## Implemented changes

- Figure 1/S1 use eleven K562 and nine held-out predictors, full cohorts of
  10,356/471 and 2,460/72 links/positives, predictor-specific zero imputation,
  open-ended distal bins and eight-contrast BH families. Figure 2 retains its
  separate cohorts and adds experimental-label feature-separation bars.
- Figure 1e-g uses Cerberus/AG1/AG2 CAGE; h/i contain nine-readout CCC. Corrected
  percent-space SWAP weights are unchanged. S5a-d agreement uses its own
  shared eligible cohorts and original scores.
- Human AG1 contact now exponentiates each pixel before averaging. AG2 contact
  is already linear O/E. Car2 retains geometric ratios. S4 uses the current
  three-panel assembly; AG2 reporter and cassette calculations supply S5e-q.
- Archive import verifies all 417 packaged files and prepares 232 artifact
  files. The complete repository manifest has 267 files. The 35 excluded
  files are explicit; `deposited_statistics` needs only the supplied subset.
- The active supplementary tables retain their scientific values. Table S2
  uses the corrected reserved DOI, with matching workbook and manifest.
  S4/S5 can be regenerated from repository-computed bootstrap draws without
  a path into the research workspace.
- CI pins R 4.5.3 because the pinned conda R packages reject R 4.6.1. The
  corrected 23-pin environment solves; Node 24 actions replace the older
  versions. The R/Python comparison test now preserves the environment PATH.

## Verification

The analysis environment was the existing `alphagenome` installation. All
work ran within the current CPU allocation; no model inference, new environment
installation or full simulation was launched. Scientific sources and the
manuscript remained unchanged.

| Check | Result |
|---|---|
| Archive file verification | 417 files, 736,315,363 bytes, all hashes match |
| Imported artifact verification | 232 files pass; complete local 267-file release also passes |
| Archive-only workflow | `deposited_statistics`: 25 steps, fresh output directory, 6 min 12 s |
| Complete local targets | `paper_statistics paper_figures`: 44 scheduled steps, 3 min 51 s; unchanged analyses reused existing outputs |
| Data-dependent and unit checks | 198 passed, 1 optional regeneration test skipped; 4 workflow regression tests passed separately |
| Clean configuration checks | 148 passed, 55 data-dependent checks skipped with `SMB_LOCAL_CONFIG=/dev/null` |
| Hosted CI | Fresh installation, 143 tests, registry checks and five-step example pass; 56 checks skipped for unavailable inputs or local software |
| Supplementary table check | S4/S5 agree with independently recomputed inputs and 10,000-draw results within `1e-12`; all workbooks match TSVs |
| CRISPRi numerical comparison | Eight fresh 10,000-bootstrap groups and three BH families match current point estimates, intervals and P values exactly |
| Precise-edit comparison | All 60,000 distance-contrast draws agree within `9.99e-15`; six tests and BH values agree within `1e-12` |
| Mechanistic comparison | AG2 reporter differences at most `1.8e-15`; plotted cassette ratios at most `8.9e-16` |
| Configuration and paths | Real calculations succeed with spaces in input/output/interpreter/config paths; an MPRA epsilon override changes the fit |
| Figure review | Current assemblies inspected; label collisions and missing keys fixed; all 17 S5 panels fit the canvas |

Commands exercised from the repository root include:

```bash
python workflow/scripts/release/import_zenodo.py --package PACKAGE --output results/zenodo_import_20261201
python workflow/scripts/release/verify_manifest.py --data-dir results/zenodo_import_20261201 --deposited-only
SMB_LOCAL_CONFIG=results/coordination/zenodo_reproduction_20261201.yaml snakemake -s workflow/Snakefile -c1 deposited_statistics
snakemake -s workflow/Snakefile -c2 paper_statistics paper_figures
python workflow/scripts/release/export_pairwise_inputs.py --results results/zenodo_reproduction_20261201 --out results/tables/figure1_inputs
python figures/supplementary/tables/add_pairwise_correlations.py --figure-analysis results/tables/figure1_inputs --rscript Rscript --check
python -m pytest -q --ignore=tests/workflow
python -m pytest -q tests/workflow
SMB_LOCAL_CONFIG=/dev/null python -m pytest -q
python workflow/scripts/release/merge_registries.py --check
python figures/supplementary/tables/export_workbooks.py --check
snakemake -s workflow/Snakefile -n paper_statistics paper_figures
```

`PACKAGE` was the unpacked local December 1 deposit. Python and Rscript were
resolved from the existing analysis environment; R used its recorded user
library. The isolated configuration removed `research_root`, reference genome
and checkpoint settings. Final workflow inspection reported no work remaining.
Logs and numerical comparisons are retained under ignored `results/coordination/`.

## Independent review and limits

The [scientific review](pre_submission_scientific_review.md) checked the
experimental definitions rather than only frozen-table agreement. Missing S5
coordinate/distance annotations and AG2 configuration overrides were corrected.
The [portability review](pre_submission_portability_review.md) found conflicting
AG2 import overwrites, unquoted paths and incomplete bootstrap provenance
checks; all were fixed and tested. Existing formatting follows the local
ENCODE-rE2G and CRISPR_comparison repository conventions. Source TSV/SVG bytes
retain significant empty fields and original whitespace.

The draft deposit intentionally omits ablation predictions, ChIP profiles and
simulation artifacts needed for complete figures. Public downloading remains
untested while the record is a draft. AG2 hosted weights have no immutable
checkpoint hash; contact comparisons also change output tracks/assays. MPRA
fits are in sample. Historical S2f shuffle predictions remain frozen, including
their documented replay limitation. Manuscript-only discrepancies remain in
the [v22 assessment](v22_repository_audit_20261201.md); the Word file was not edited.
