# Validation inputs and outputs

`release_dir` and `results_dir` use the active configuration, including
`SMB_LOCAL_CONFIG`. MPRA, ablation and CTCF frozen-table comparisons read
only the configured output root. With release data staged, missing requested
statistics fail and identify the configured path. Checkout-default outputs
are never a fallback. Frozen publication references remain in `figures/`.

The existing `requires_data` skip applies when the configured release root
is absent, so CI can run without downloaded releases. Optional inference
design sources retain explicit source-availability skips.

Full MPRA sequence-hash reports and the 15-condition ablation preparation
audit are additional CPU audits, outside the paper-statistics target.
They skip only when their entire directory is absent under the configured
output root. A directory that exists with missing reports/checks fails as
an incomplete audit. Test-generated scratch files use pytest's `tmp_path`.

`common/test_configured_results.py` runs the actual comparison entry points
with a separate output root and poisoned or stale default sentinels. It
checks valid configured outputs, missing requested outputs and no-release
skips, plus the optional-audit distinction between absent and partial output.
