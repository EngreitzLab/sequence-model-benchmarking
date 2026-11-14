# Figure 2

[Current PNG](reference/figure_2.png) | [Current SVG](reference/figure_2.svg)

Reference exports preserve the selected research assembly captured on
2026-11-14; source paths and checksums are in the
[main-figure manifest](../reference_manifest.json).

Molecular-feature comparisons, MPRA parameters and CTCF architecture. Methods are specified in [CRISPRi](../../docs/benchmarks/crispri.md), [ablations](../../docs/benchmarks/ablations.md), [MPRA](../../docs/benchmarks/mpra.md) and [CTCF](../../docs/benchmarks/ctcf.md). Panel b uses one fixed shared cohort. Panels e/i are equal-compatibility reconstructions; h uses own-basal residuals. Panels k/l compare Car2, m/n ten human loci; the contact transformations differ.

After staging the required artifacts, run from the repository root in the
analysis environment:

```bash
snakemake -s workflow/Snakefile -c1 crispri_render_figure_2 ablations_render_2d mpra_figure_2 ctcf_figure_2
python figures/figure_2/render.py
```

The renderer consumes numerical outputs under `results/`, with no model
inference or fitting during assembly. `config.yaml` sets panel positions.
`source_data/` contains frozen comparison tables; `assets/` contains required
artwork. Complete SVG and 450 dpi PNG exports go to
`results/figures/figure_2/`. `--results-dir` selects another output root.

See `caption.md` for transformations and uncertainty definitions. Numerical
checks and remaining limitations are documented in the linked analysis reports.
The assembled layout requires visual review before publication; font fallback
uses bundled Liberation Sans when Arial is not supplied locally.
