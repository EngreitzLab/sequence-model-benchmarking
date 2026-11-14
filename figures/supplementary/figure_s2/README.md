# Figure S2

Feature separation and sequence ablations. Methods are specified in [CRISPRi](../../../docs/benchmarks/crispri.md) and [ablations](../../../docs/benchmarks/ablations.md). Panel a compares AlphaGenome with rE2G Extended. Regional RNA is b, regional agreement c, feature ablations d/e, and composition controls f/g. Regional, feature and composition experiments retain their separate cohorts and permutation settings.

After staging the required artifacts, run from the repository root in the
analysis environment:

```bash
snakemake -s workflow/Snakefile -c1 crispri_render_figure_s2 ablations_render_s2
python figures/supplementary/figure_s2/render.py
```

The renderer consumes numerical outputs under `results/`, with no model
inference or fitting during assembly. `config.yaml` sets panel positions.
`source_data/` contains frozen comparison tables; `assets/` contains required
artwork. Complete SVG and 450 dpi PNG exports go to
`results/figures/figure_s2/`. `--results-dir` selects another output root.

See `caption.md` for transformations and uncertainty definitions. Numerical
checks and remaining limitations are documented in the benchmark guides.
The current reference artwork is available as [PNG](reference/figure_s2.png)
and [SVG](reference/figure_s2.svg).
The assembled layout requires visual review before publication; font fallback
uses bundled Liberation Sans when Arial is not supplied locally.
