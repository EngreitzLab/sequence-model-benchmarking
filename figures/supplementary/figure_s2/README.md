# Figure S2

Feature separation and sequence ablations. Panel a compares AlphaGenome with
rE2G Extended and includes experimental-label separation on 9,090 links
(439 positives). Regional RNA and agreement are b/c, feature ablations d/e,
and composition controls f/g. Each analysis retains its own cohort and
permutation settings.

Run from the repository root in the analysis environment after staging the
required artifacts. Complete S2 rendering requires the ablation inputs
excluded from the public deposit:

```bash
snakemake -s workflow/Snakefile -c1 crispri_render_figure_s2 ablations_render_s2
python figures/supplementary/figure_s2/render.py
```

Assembly reads numerical outputs under `results/`; it performs no model
inference or fitting. SVG and 450 dpi PNG exports go to
`results/figures/figure_s2/`; `--results-dir` selects another output root.
`config.yaml` records positions, `source_data/` contains frozen comparisons,
and `assets/` contains artwork.

See [CRISPRi methods](../../../docs/benchmarks/crispri.md),
[ablation methods](../../../docs/benchmarks/ablations.md) and `caption.md` for
estimators and limitations. Reference [PNG](reference/figure_s2.png) and
[SVG](reference/figure_s2.svg) preserve the selected composition. Arial is
used when supplied locally; bundled Liberation Sans is the fallback.
