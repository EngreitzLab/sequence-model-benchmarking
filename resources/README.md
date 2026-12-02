# Resources

`manifest.tsv` records release artifact identity, SHA-256 and byte count.
The reserved data DOI is still a draft. `deposit_manifest.tsv` identifies its
232 supplied artifact files; 35 additional files are marked `NOT_IN_DEPOSIT`
in the complete 267-file manifest. Store the artifacts under the
configured `data_dir`; large releases and checkpoints are excluded from Git.

`example/crispri/` contains the runnable inputs for `snakemake -s
workflow/Snakefile -c1 example`. `example/table_previews/` contains five-record
schema examples for the other analyses; these are incomplete and are not
workflow inputs. `reference/` contains small analysis references.
The area manifests in `manifest_fragments/` are merged by
`python workflow/scripts/release/merge_registries.py` and verified with
`python workflow/scripts/release/verify_manifest.py` after staging.
Use `--deposited-only --data-dir resources/data` to verify only the imported
deposit files. The archive and manifest hashes are pinned in
[`config/release/zenodo.yaml`](../config/release/zenodo.yaml).

Read [data sources](../docs/data_sources.md) and
[reproduction](../docs/reproduction.md) for analysis instructions.
[Release maintenance](../docs/maintenance.md) describes staging.
