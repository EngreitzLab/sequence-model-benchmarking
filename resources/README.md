# Resources

`manifest.tsv` records release artifact identity, SHA-256 and byte count.
Public release locations remain `UNRESOLVED`. Store the artifacts under the
configured `data_dir`; large releases and checkpoints are excluded from Git.

`example/crispri/` contains the runnable inputs for `snakemake -s
workflow/Snakefile -c1 example`. `example/table_previews/` contains five-record
schema examples for the other analyses; these are incomplete and are not
workflow inputs. `reference/` contains small analysis references.
The area manifests in `manifest_fragments/` are merged by
`python workflow/scripts/release/merge_registries.py` and verified with
`python workflow/scripts/release/verify_manifest.py` after staging.

Read [data sources](../docs/data_sources.md) and
[reproduction](../docs/reproduction.md) for analysis instructions.
[Release maintenance](../docs/maintenance.md) describes staging.
