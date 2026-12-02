# Release maintenance

These instructions maintain the v22 release inputs and figure records.
Readers importing the deposited package should use [reproduction](reproduction.md).
Author-side staging requires the analysis environment and access to the original
research workspace; it does not run model inference.

## Stage artifacts

Set `research_root` in `config/local.yaml` to the research workspace root and
`data_dir` to `results/release`. Run from the repository root:

```bash
python workflow/scripts/release/stage_crispri.py
python workflow/scripts/release/stage_sequence_edits.py --profile-crops \
  --package /path/to/AG_benchmarking_data_v1
python workflow/scripts/release/stage_ablations.py
python workflow/scripts/release/stage_ablation_designs.py
python workflow/scripts/release/stage_mpra.py
python workflow/scripts/release/stage_ctcf.py
python workflow/scripts/release/stage_mechanistic_ag2.py \
  --package /path/to/AG_benchmarking_data_v1 --area mpra --data-dir results/release
python workflow/scripts/release/stage_mechanistic_ag2.py \
  --package /path/to/AG_benchmarking_data_v1 --area ctcf --data-dir results/release
python workflow/scripts/release/merge_registries.py
python workflow/scripts/release/verify_manifest.py
```

The research-workspace stagers read source maps in `config/release/`; the AG2
mechanistic stager reads the pinned package manifest. Stagers copy or select
required fields and record paths and checksums. Frozen comparison tables can
be refreshed separately. Staging does not run model inference.
Source research inputs remain unchanged.

`stage_crispri.py --source-data` refreshes the CRISPRi frozen tables and records
their source and output checksums and sizes in `results/crispri/staging/source_data_index.tsv`.
`--only ARTIFACT_ID/FILE` restages a single release input. The local staging
directory retains the previous comparator and Cerberus permutation files with
their original manifest under `previous/ea05cfe6bc9ba6ee71dc4a72c9a433f3a5382b51/`.

This sequence includes optional sequence-edit profile crops and ablation
inference designs. Paper calculations do not require those artifacts, but a
complete manifest verification checks them.

## Documentation and figure records

[Development conventions](development.md) describe registry updates and tests.
The [figure index](../figures/README.md) records the selected Figure 1/2 and
S1-S5 artwork. The [supplementary tables](../figures/supplementary/tables/README.md)
include manuscript provenance and source/output manifests. Reference exports
are snapshots for inspection; generated figures
are written separately under `results/figures/`.

The [review archive](reviews/README.md) retains the implementation reviews and
execution records. Their dates, task boundaries and manuscript versions are
historical. Current instructions and scientific limitations belong in the
reproduction and benchmark guides.

Before a paper release, reconcile the manuscript with the implemented cohort
and aggregation definitions, assign public artifact URLs, and complete the
paper/software citation metadata and repository license. Preserve upstream
license notices. Do not substitute an inferred DOI or accession for missing
metadata.

## Manuscript reconciliation

The [v22 audit](reviews/v22_repository_audit_20261201.md) records the remaining
manuscript corrections. Current calculation definitions include:

| Location | Implemented definition |
|---|---|
| Figure 1b-d and S1c/d | All 10,356 K562 links (471 positives), eleven predictors; all 2,460 held-out links (72 positives), nine predictors. Predictor-specific ineligible scores receive zero; eligibility and imputation flags are retained |
| Figure 2b/c and S2a | Separate cohorts: 9,053/433, 9,055/434 and 9,090/439 links/positives. Figure 2c uses rE2G DNase; S2a uses Extended and includes experimental-label separation |
| Figure 1e-i | CAGE scatterplots for Cerberus, AG1 and AG2; nine-readout CCC comparisons on 324 edits. SWAP-seq preserves percent-space design/replicate weighting |
| S3 caption | Each reconstruction d-i uses 5,592 pairs; observed reconstructions are d-f. S3n has 325 mean-basal estimates; S3o has 3,419 host-specific values |
| Figure 2n and S4b | AG1 human contact is float64 `mean(exp(condition pixels))/mean(exp(matched baseline pixels))`, followed by across-locus mean and SEM. Car2 retains geometric ratios |
| S4a-c | Standard composition: Car2 CTCF ChIP in a, human contact in b and human RNA in c. RNA uses GENCODE v46 exons from transcripts starting within 500 bp of the nominated promoter |
| S5a-q | AG1/AG2 agreement a-d; AG2 MPRA e-l; AG2 CTCF m-q. AG2 contact pixels are already linear O/E. Car2 uses imputed ES-E14 rather than AG1's mESC track |
| Supplementary table list | S3 contains inference tracks; S4 and S5 contain K562 and held-out pairwise statistics |

These notes do not modify the manuscript. Earlier implementation reviews retain
their historical cohorts and panel numbering; use the benchmark guides for
current definitions.

## Draft data release

The author confirmed reserved DOI
[10.5281/zenodo.24738764](https://doi.org/10.5281/zenodo.24738764) for the draft
data record. The December 1 archive `AG_benchmarking_data_v1.tar.gz` and its
unpacked package exist locally. The archive SHA256 and package-manifest SHA256
are pinned in [zenodo.yaml](../config/release/zenodo.yaml). The record remains
unpublished; its public API currently returns 404.

From the repository root, import the unpacked package into a new artifact directory:

```bash
python workflow/scripts/release/import_zenodo.py \
  --package /path/to/AG_benchmarking_data_v1 --output resources/data
snakemake -s workflow/Snakefile -c1 deposited_statistics
```

Set `data_dir: resources/data` in `config/local.yaml` for this command. The
importer checks package hashes, restores artifact directories and prepares AG2
inputs. Import provenance and conversion manifests are written under
`resources/data/.import/`; tracked manifests remain unchanged. Conflicting
existing artifacts require a new output directory.

`deposited_statistics` covers the deposited CRISPRi, precise-edit, MPRA and
CTCF numerical inputs, including AG2. Complete paper targets also require the
excluded ablation, ChIP and simulation artifacts. Optional profile crops are
excluded as well. The full manifest verifier expects the complete artifact
set; use `--artifact ARTIFACT_ID` to verify selected installed artifacts.

After the author publishes the record, the downloader obtains file URLs from
the Zenodo API and checks the pinned archive hash:

```bash
python workflow/scripts/release/download_zenodo.py --output results/downloads --extract
python workflow/scripts/release/import_zenodo.py \
  --package results/downloads/AG_benchmarking_data_v1 --output resources/data
```

Before publication, reconcile the remaining manuscript references, refresh or
document the deposit's older code snapshot, and confirm software citation and
license metadata. Keep manuscript, software and data identifiers distinct.
Preserve upstream license notices and complete original-study accessions in
registry source fragments; merge and verify the registries after changes.
