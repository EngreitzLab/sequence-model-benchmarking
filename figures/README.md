# Figures

Selected assemblies are [Figure 1](figure_1/README.md),
[Figure 2](figure_2/README.md), [S1](supplementary/figure_s1/README.md),
[S2](supplementary/figure_s2/README.md), [S3](supplementary/figure_s3/README.md)
and [S4](supplementary/figure_s4/README.md), with AG2 comparisons in
[S5](supplementary/figure_s5/README.md). Current reference exports can be viewed without installing software:

| Figure | PNG | SVG |
|---|---|---|
| 1 | [PNG](figure_1/reference/figure_1.png) | [SVG](figure_1/reference/figure_1.svg) |
| 2 | [PNG](figure_2/reference/figure_2.png) | [SVG](figure_2/reference/figure_2.svg) |

The [main-figure manifest](reference_manifest.json) records source paths and
checksums. The [supplementary index](supplementary/README.md) includes S1-S5
exports, source selections and [supplementary tables](supplementary/tables/README.md). S4 contains Car2 CTCF profiles and human
contact/expression comparisons. S5 contains AG1/AG2 agreement, reporter MPRA
and CTCF results; the former S-LDSC figure remains excluded.

Render all selected figures with `snakemake -s workflow/Snakefile -c1
paper_figures` after staging the complete input set. The public data deposit
excludes ablation, ChIP and simulation inputs needed for some panels; see
[reproduction](../docs/reproduction.md). Numerical analysis stays in
`workflow/scripts/`; the figure folders contain renderers, layouts, captions,
required artwork and frozen tables used for comparison.

New SVG and 450 dpi PNG exports go under `results/figures/`. Arial is supplied
locally; the bundled Liberation Sans font is the portable fallback. See
[_shared/README.md](_shared/README.md) for presentation conventions and
[the panel map](../docs/figure_map.tsv) for numerical dependencies.
