# Figure S4

Car2 CTCF ChIP difference profiles are panel a, ten-locus human contact is b
and human RNA is c. This is the standard three-panel source composition.

Run from the repository root in the analysis environment with CTCF artifacts
staged. The complete figure requires ChIP and simulation inputs excluded
from the public deposit:

```bash
snakemake -s workflow/Snakefile -c1 ctcf_figure_s4
```

The renderer reads `results/ctcf/` and writes
`results/figures/figure_s4/figure_s4.{svg,png}` at 180 x 188 mm. Human contact
uses float64 `mean(exp(condition pixels))/mean(exp(baseline pixels))` within
locus and background. RNA uses matched promoter-exon sum ratios. Simulation
contact and RNA proxies retain their own baseline normalization.

`config.yaml` records the composition; `source_data/` contains frozen numerical
comparisons. See [CTCF methods](../../../docs/benchmarks/ctcf.md), `caption.md`
and the reference [PNG](reference/figure_s4.png)/[SVG](reference/figure_s4.svg).
