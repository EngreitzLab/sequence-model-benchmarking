# Figure S1

Scoring schematics and context comparisons accompany the evaluation of
CRISPRi prediction transfer. This uses the selected Cerberus-inclusive S1,
with eight panels. Pairwise context/centering cohorts remain separate from
the seven-predictor held-out cohort.

```bash
snakemake -s workflow/Snakefile -c1 crispri_render_figure_s1
```

Run from the repository root after staging CRISPRi artifacts. The analysis
environment supplies Python and R. The rule produces panels and the complete
figure under `results/figures/figure_s1/`. The renderer consumes CRISPRi
statistics; `config.yaml` sets positions. Scoring cartoons are tracked in
`assets/` and frozen comparison tables in `source_data/`.

See [CRISPRi definitions](../../../docs/benchmarks/crispri.md) for cohorts,
weighting and estimators. [Reference PNG](reference/figure_s1.png) and
[SVG](reference/figure_s1.svg) preserve the current `S_1_cerb` artwork.
`caption.md` follows that record. Full GPU rescoring is separate from reproduction.
