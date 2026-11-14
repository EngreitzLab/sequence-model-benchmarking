# Shared configuration and provenance

These helpers support all selected analyses. Scientific eligibility and
statistical definitions remain in the owning analysis directory.

`config.py` merges tracked defaults with `config/local.yaml`, or the file named
by `SMB_LOCAL_CONFIG`. Relative paths resolve against the repository root.
Artifact paths use `<data_dir>/<artifact_id>/<file>`; explicit
`artifact_overrides` can select a regenerated artifact. See the
[configuration contract](../../../config/README.md).

`provenance.py` records input/output SHA-256 values, parameters, code hashes and
installed package versions beside generated results. Its default output is
`provenance.json`; figure assembly uses a distinct filename to preserve area
records. A record establishes file identity, not historical source-version
certainty or scientific correctness. Callers supply the files whose identities
matter to their calculation.

`load_crispr_comparison.R` loads the pinned upstream metric functions without
executing their top-level plotting imports. The vendored files retain their
original implementation and MIT license. Their source revision and checksums
are in [SOURCE.md](vendor/crispr_comparison/SOURCE.md). The weighted AUPRC
convention is explained in [the CRISPRi definition](../../../docs/benchmarks/crispri.md).

From the repository root, in the analysis environment:

```bash
python -m pytest tests/common tests/crispri/test_auprc.py -q
```

The vendor checksum checks passed locally. Full analysis checks and the
remaining environment/inference limits are in
[the integration review](../../../docs/reviews/integration.md).
