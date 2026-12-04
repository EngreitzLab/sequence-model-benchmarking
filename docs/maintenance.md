# Release maintenance

These instructions maintain the release inputs and figure records.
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

## Published data release

Zenodo published the December 1 archive on December 2, 2026. The archive and
package-manifest SHA-256 values are pinned in the [release configuration](../config/release/zenodo.yaml).
[Zenodo record](https://doi.org/10.5281/zenodo.24738764)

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

To download and verify the published archive, run

```bash
python workflow/scripts/release/download_zenodo.py --output results/downloads --extract
python workflow/scripts/release/import_zenodo.py \
  --package results/downloads/AG_benchmarking_data_v1 --output resources/data
```

Before releasing the preprint, reconcile the remaining manuscript references, refresh or
document the deposit's older code snapshot, and confirm software citation and
license metadata. Keep manuscript, software and data identifiers distinct.
Preserve upstream license notices and complete original-study accessions in
registry source fragments; merge and verify the registries after changes.
