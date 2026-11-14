# Workflow

Run `snakemake -s workflow/Snakefile -c1 example` from the repository root to
exercise a small CRISPRi preparation, analysis and rendering path. The
`paper_statistics` and `paper_figures` targets consume staged release artifacts.
See [reproduction](../docs/reproduction.md) for their prerequisites and outputs.

`scripts/` owns numerical calculations and explicit input/output contracts.
`rules/` declares dependencies; separate `inference_*` targets are opt-in.
`envs/` separates the CPU analysis environment from model-specific inference.
Figure renderers live under `figures/` and consume numerical results.

The default CPU targets never submit scheduler jobs or load model weights.
Choose a cluster allocation outside this workflow when needed. The migrated
code does not modify the original research workspace.
