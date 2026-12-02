# Figure S1

Scoring schematics, held-out benchmarking and context comparisons. Panels c/d
use all 2,460 valid links (72 positives) across GM12878, HCT116, Jurkat and
WTC11, with nine predictors and predictor-specific zero imputation. Pairwise
context and centering comparisons retain their separate eligible cohorts.

Run from the repository root after importing CRISPRi artifacts, using the
analysis environment:

```bash
snakemake -s workflow/Snakefile -c1 crispri_render_figure_s1
```

The renderer reads CRISPRi statistics and writes panels and the complete figure
under `results/figures/figure_s1/`. `config.yaml` records positions; `assets/`
contains scoring cartoons and `source_data/` contains frozen comparison tables.
This target does not run model inference.

See [CRISPRi methods](../../../docs/benchmarks/crispri.md) for weighting,
eligibility and the eight BH-adjusted held-out comparisons. `caption.md` and the
reference [PNG](reference/figure_s1.png)/[SVG](reference/figure_s1.svg) record
the current eight-panel composition.