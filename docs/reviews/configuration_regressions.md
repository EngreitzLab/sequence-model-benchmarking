# Configuration and dependency regressions

Reviewed 2026-11-14 after an external instance reported ignored CRISPRi
benchmark overrides, missing analysis-code dependencies and validation of
outputs outside the configured result directory. All three findings were
reproduced. Earlier checks using the default configuration did not exercise
these contracts.

## Findings and corrections

| Finding | Before | After |
|---|---|---|
| Alternate CRISPRi benchmark | The workflow loaded alternate YAML for some settings but passed a hardcoded default path to analysis CLIs. A reversal left all 417 nonzero example gradients unchanged. | One resolved path supplies rule inputs, analyses and renderer arguments. The workflow reverses all 417 nonzero gradients. Explicit missing/malformed configs fail. Selected config hashes and effective predictor definitions are recorded. |
| Edited analysis code | Changing the cohort builder or shared helper in an isolated checkout left Snakemake reporting all outputs up to date. | Numerical rules declare their scripts and helpers. AUPRC rules also declare the R program, loader and both vendored metric files. Changing the builder/helper schedules and executes recomputation; changed score values are asserted. Each changed R dependency schedules AUPRC recomputation. |
| Configured validation outputs | With staged inputs and an empty alternate output root, selected MPRA, ablation and CTCF comparisons all passed against valid default outputs. | Tests resolve outputs through the shared configured fixture. The same three checks fail at the missing configured paths. Separate regressions use valid alternate results with deliberately stale or invalid default outputs. |

CRISPRi rendering had a related hardcoded benchmark read. Figure 1/2 and S1/S2
renderers now accept `--benchmark-config`; absent that flag they resolve the
configured benchmark. CLI tests inspect actual SVG changes and selected-config
provenance. Shell paths are quoted, including config paths and checkouts with
spaces. Default observations match exactly, and the example PNG has zero changed
decoded pixels; encoded metadata may differ.

Missing required paper outputs fail when released data are present. No-release
CI skips remain. Optional CPU preparation audits skip only when their complete
configured audit namespace is absent; partial audits fail. The remaining literal
`RESULTS=REPO / "results"` in an ablation test belongs to its synthetic isolated
Snakemake fixture, not to a lookup of publication outputs.

## Verification evidence

- The initial isolated workflow regressions failed all three cases; after the
  fixes they pass, with the additional R-dependency case also passing. Logs:
  `results/coordination/crispri_contract_before.log`,
  `crispri_contract_after.log` and `crispri_contract_paths.log`.
- The configured-output reproduction changed from three false passes to three
  expected missing-output failures. Logs:
  `results/coordination/validation_root_before.log` and
  `validation_root_after.log`.
- Configured-output regressions passed 6/6; focused MPRA/ablation/CTCF checks
  passed 73/73. CRISPRi checks passed 33/33. Exact standalone and rendering
  commands are under `results/coordination/configfix_crispri_20261114/`.
- `snakemake -s workflow/Snakefile -c1 example` rebuilt its five steps
  successfully in 16.3 seconds. Log: `results/coordination/configfix_example.log`.
- `snakemake -s workflow/Snakefile -n paper_statistics paper_figures` schedules
  the affected CRISPRi analyses, verification and rendering, followed by figure
  assembly. Log: `results/coordination/configfix_paper_dry_run.log`.

An independent reviewer inspected config forwarding, script/helper/R dependency
coverage, path quoting and output-directory behavior. No blocking issue remained
within these reported contracts. Full-suite results are recorded in the
[integration review](integration.md).

The frozen predictions and publication definitions remain unchanged, including
the author's decision to retain the historical S2f composition realizations.
The full publication bootstraps were not rerun for these wiring changes; small
executed workflows and isolated mutations check recomputation behavior. No GPU
inference, scheduler submission, environment install, source-workspace edit,
commit or push was performed.
