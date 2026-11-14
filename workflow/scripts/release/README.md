# Release preparation

The `stage_*.py` scripts prepare the observations, frozen predictions and design
records used by Figures 1, 2 and S1-S4. They read the original research workspace
and write `<data_dir>/<artifact_id>/`, plus area-owned registry fragments and
compact figure comparison tables. They do not modify research inputs or run
models. Public users start with the prepared artifacts.

Each area source map under `config/release/` identifies original files and
selected columns. `stage_ablation_designs.py` additionally prepares frozen
mask/pair recipes for optional rescoring. Sequence-edit native-profile crops
require `stage_sequence_edits.py --profile-crops`; they verify profile reduction
and are optional for paper statistics. Exact staging commands and required local
configuration are in [reproduction](../../../docs/reproduction.md#author-side-staging).
Staging uses the CPU analysis environment, including NumPy, pandas and PyArrow.

From the repository root, after staging:

```bash
python workflow/scripts/release/merge_registries.py
python workflow/scripts/release/merge_registries.py --check
python workflow/scripts/release/verify_manifest.py
```

The merger combines area fragments into `resources/manifest.tsv`, the dataset,
model and track registries, and `docs/figure_map.tsv`. Conflicting artifact,
dataset or panel identities fail. Distinct model/track use records remain
separate. The verifier checks every listed artifact's bytes and SHA-256; repeat
`--artifact ARTIFACT_ID` to restrict verification to selected artifacts.

All 230 staged files pass verification locally. Public archive locations remain
`UNRESOLVED`; the original workspace is required for author staging. Final plot
tables are comparison references, while the released pair, construct and
condition predictions support recalculation. See [input formats](../../../docs/input_formats.md)
and [data sources](../../../docs/data_sources.md) for those contracts.
