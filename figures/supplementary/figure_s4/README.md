# Supplementary Figure 4

The [reference PNG](reference/figure_s4.png) and [SVG](reference/figure_s4.svg)
preserve the selected `supplementary/S_4/draft_s4.svg` composition: Car2 CTCF
ChIP difference profiles with cassette cartoons in panel a, and ten-locus
human contact/expression responses in panel b. Rendering reads
`results/ctcf/`; frozen tables in `source_data/` verify those calculations.

```bash
snakemake -s workflow/Snakefile -c1 ctcf_figure_s4
```

Outputs: `results/figures/figure_s4/figure_s4.{svg,png}`, 180 x 188 mm,
450 dpi PNG with editable SVG text. The renderer preserves the selected
draft's nonlinear horizontal cartoon spacing and piecewise FC axis.
See [CTCF methods](../../../docs/benchmarks/ctcf.md) for masks, tracks,
simulation and limitations. The research directory's standard build still
produces an older assembly; the repository uses the selected `draft_s4` layout.
