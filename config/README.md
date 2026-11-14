# Configuration

`config.yaml` supplies portable defaults. Copy `local.example.yaml` to the
ignored `local.yaml` for artifact locations, interpreter paths and references.
`SMB_LOCAL_CONFIG` can point to an alternative local file. Dataset identities,
model implementations and output tracks are recorded in the TSV registries.

`benchmarks/` defines analysis-specific eligibility, aggregation and statistics.

Set `benchmarks.crispri` in local configuration to select an alternate CRISPRi
benchmark YAML. The workflow passes that same file to analyses and renderers;
direct render commands also accept `--benchmark-config PATH`. Generated-output
validation uses the configured `results_dir`, with no fallback to the checkout's
default results. Missing required outputs fail when release data are present.
`analyses` selects the areas included in the paper targets. A complete figure
is assembled only when all its contributing areas are selected. Named area
targets and the small example remain available independently of that selection.
`scoring/` specifies sequence construction and model settings where migrated.
`release/` maps author-side research inputs to release artifacts; public
reproduction does not need the research root.

Areas maintain registry rows in `fragments/`; regenerate the shared tables with
`python workflow/scripts/release/merge_registries.py`. A model may appear in
separate rows for different analyses or settings. Consult the owning benchmark
definition before selecting a row. `UNRESOLVED` means metadata has not been
established and must not be treated as a download location or revision.
