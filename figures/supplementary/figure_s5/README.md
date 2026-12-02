# Supplementary Figure 5

[Current PNG](reference/figure_s5.png) | [Current SVG](reference/figure_s5.svg)

Panels a-d compare AG1 and AG2 on the shared eligible CRISPRi links and PPIF
edits. Panels e-l test AG2 reporter expression, enhancer activity and promoter
responsiveness. Panels m-q compare AG2 cassette RNA and contact readouts.

The numerical routes start from pair-level scores, per-member edit predictions,
reporter exon sums before fitting, and condition-level cassette readouts. The
[sequence-edit](../../../docs/benchmarks/sequence_edits.md),
[MPRA](../../../docs/benchmarks/mpra.md) and
[CTCF](../../../docs/benchmarks/ctcf.md) guides specify their inputs and cohorts.
The link agreement cohort has 6,182 links, distinct from Figure 1's full cohort;
edit agreement uses the 324 shared edits. Correlations use original scores.

From the repository root in the analysis environment, with all required inputs:

```bash
snakemake -s workflow/Snakefile -c1 version_agreement_render mechanistic_figure_s5
python figures/supplementary/figure_s5/render.py
```

Outputs are `results/figures/figure_s5/S5a.svg` through `S5q.svg`, their PNGs,
and the assembled `figure_s5.{svg,png}`. `--results-dir` selects another root
for assembly. `source_data/` contains numerical comparison references.

The data deposit supports these model statistics; the simulation overlay also
requires the separately retained simulation artifacts. AG2 contact values are
linear O/E, with geometric ratios for Car2 and arithmetic ratios for human
loci. Contact tracks differ between model versions, including imputed ES-E14
for AG2 Car2 and different HCT116 assays. These are not matched-track tests of
model improvement. Reporter alignment and reconstruction fits are in sample.
