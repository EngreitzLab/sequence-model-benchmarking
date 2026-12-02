# Supplementary figures

Current reference exports were copied from the selected research figure
records on 2026-12-01. This repository covers S1-S5. The exports below can be
viewed without installing software or downloading the paper inputs.

| Figure | Current content | Reference exports | Reproduction |
|---|---|---|---|
| S1 | Scoring schematics; nine-predictor held-out comparison on 2,460 pairs; AlphaGenome centering and context comparisons | [PNG](figure_s1/reference/figure_s1.png), [SVG](figure_s1/reference/figure_s1.svg) | [Guide](figure_s1/README.md), [caption](figure_s1/caption.md) |
| S2 | Extended feature separation (a), regional RNA comparison (b), regional agreement (c), feature ablations (d/e), composition controls (f/g) | [PNG](figure_s2/reference/figure_s2.png), [SVG](figure_s2/reference/figure_s2.svg) | [Guide](figure_s2/README.md), [caption](figure_s2/caption.md) |
| S3 | Reporter and in-genome MPRA comparisons; expression reconstructions; host-specific and mean basal strength; gene classes and motifs (a-q) | [PNG](figure_s3/reference/figure_s3.png), [SVG](figure_s3/reference/figure_s3.svg) | [Guide](figure_s3/README.md), [caption](figure_s3/caption.md) |
| S4 | Car2 CTCF profiles (a), human contact (b) and RNA (c) | [PNG](figure_s4/reference/figure_s4.png), [SVG](figure_s4/reference/figure_s4.svg) | [Guide](figure_s4/README.md), [caption](figure_s4/caption.md) |
| S5 | AG1/AG2 agreement (a-d), AG2 MPRA (e-l), AG2 CTCF (m-q) | [PNG](figure_s5/reference/figure_s5.png), [SVG](figure_s5/reference/figure_s5.svg) | [Guide](figure_s5/README.md), [caption](figure_s5/caption.md) |

## Source selection

Source paths below are relative to the research
`sp_analysis/sp_AlphaGenome/figures/supplementary/` directory. They identify
provenance; reproduction uses the files in this repository and released artifacts.

| Figure | Selected source | Status |
|---|---|---|
| S1 | `S_1/figure_s1.{png,svg}` | AG2-inclusive figure with predictor-specific zero imputation and BH correction |
| S2 | `S_2/figure_s2.{png,svg}` | Seven current panels; distributed-shuffling agreement is S2g |
| S3 | `S_3/figure_s3.{png,svg}` | Seventeen panels; mean basal strength is S3n and host-colored values are S3o |
| S4 | `S_4/figure_s4.{png,svg}` | Current standard three-panel assembly incorporates the former selected draft |
| S5 | `S_5/figure_s5.{png,svg}` | AG2; the old `S_5_SLDSC` remains outside scope |

[reference_manifest.json](reference_manifest.json) records source filenames,
byte sizes and SHA-256 values. The reference exports preserve the selected
artwork. Repository renderers write their outputs under `results/figures/`
and may differ in typography or placement; figure guides describe those
presentation differences. Numerical comparisons use each figure's
`source_data/` tables.

## Reproduction status

After obtaining the paper artifacts, run from the repository root:

```bash
snakemake -s workflow/Snakefile -c1 paper_statistics paper_figures
```

The [panel map](../../docs/figure_map.tsv) links every panel to its numerical
output and renderer. CPU statistics and complete exports have been checked
locally. The data DOI remains a draft and intentionally excludes inputs needed
for ablations, ChIP and simulation panels. Fresh installation is untested. S2f retains
historical shuffle realizations with an
[exact-replay limitation](../../docs/benchmarks/ablations.md#limitations).
GPU inference is separate from these targets.

[Supplementary tables S1-S5](tables/README.md) include the pairwise K562
and held-out comparisons in S4 and S5, respectively.
