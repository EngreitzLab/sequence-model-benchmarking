# Figure 1

[Current PNG](reference/figure_1.png) | [Current SVG](reference/figure_1.svg)

Reference exports preserve the selected research assembly captured on
2026-12-01. Source paths and checksums are in the
[main-figure manifest](../reference_manifest.json).

CRISPRi prediction and PPIF sequence-edit effects. Methods are specified in [CRISPRi](../../docs/benchmarks/crispri.md) and [sequence edits](../../docs/benchmarks/sequence_edits.md). Panels a-d compare eleven K562 and nine held-out predictors, including AG2, with predictor-specific zero imputation. Panels e-g compare CAGE effects and h/i retain corrected SWAP-seq experimental weights. Distal effects and cross-cell-type CRISPRi prediction test different kinds of transfer.

After staging the required artifacts, run from the repository root in the
analysis environment:

```bash
snakemake -s workflow/Snakefile -c1 crispri_render_figure_1 sequence_edits_render
python figures/figure_1/render.py
```

The renderer consumes numerical outputs under `results/`, with no model
inference or fitting during assembly. `config.yaml` sets panel positions.
`source_data/` contains frozen comparison tables; `assets/` contains required
artwork. Complete SVG and 450 dpi PNG exports go to
`results/figures/figure_1/`. `--results-dir` selects another output root.

See `caption.md` for transformations and uncertainty definitions. Numerical
checks and remaining limitations are documented in the linked analysis reports.
The assembled layout requires visual review before publication; font fallback
uses bundled Liberation Sans when Arial is not supplied locally.
