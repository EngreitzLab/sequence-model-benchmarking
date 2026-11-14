# Supplementary figures

Current reference exports were copied from the selected research figure
records on 2026-11-14. This repository covers S1-S4. The exports below can be
viewed without installing software or downloading the paper inputs.

| Figure | Current content | Reference exports | Reproduction |
|---|---|---|---|
| S1 | Scoring schematics; seven-predictor held-out comparison on 1,798 pairs; AlphaGenome centering and context comparisons | [PNG](figure_s1/reference/figure_s1.png), [SVG](figure_s1/reference/figure_s1.svg) | [Guide](figure_s1/README.md), [caption](figure_s1/caption.md) |
| S2 | Extended feature separation (a), regional RNA comparison (b), regional agreement (c), feature ablations (d/e), composition controls (f/g) | [PNG](figure_s2/reference/figure_s2.png), [SVG](figure_s2/reference/figure_s2.svg) | [Guide](figure_s2/README.md), [caption](figure_s2/caption.md) |
| S3 | Reporter and in-genome MPRA comparisons; expression reconstructions; host-specific and mean basal strength; gene classes and motifs (a-q) | [PNG](figure_s3/reference/figure_s3.png), [SVG](figure_s3/reference/figure_s3.svg) | [Guide](figure_s3/README.md), [caption](figure_s3/caption.md) |
| S4 | Car2 CTCF profiles (a) and per-locus human contact/expression comparisons (b) | [PNG](figure_s4/reference/figure_s4.png), [SVG](figure_s4/reference/figure_s4.svg) | [Guide](figure_s4/README.md), [caption](figure_s4/caption.md) |

## Source selection

Source paths below are relative to the research
`sp_analysis/sp_AlphaGenome/figures/supplementary/` directory. They identify
provenance; reproduction uses the files in this repository and released artifacts.

| Figure | Selected source | Status |
|---|---|---|
| S1 | `S_1_cerb/figure_s1.{png,svg}` | Cerberus-inclusive figure; the older AlphaGenome-only `S_1/` is excluded |
| S2 | `S_2/figure_s2.{png,svg}` | Seven current panels; distributed-shuffling agreement is S2g |
| S3 | `S_3/figure_s3.{png,svg}` | Seventeen panels; mean basal strength is S3n and host-colored values are S3o |
| S4 | `S_4/draft_s4.{png,svg}` | Selected figure; the source's standard `build.py` still renders the earlier assembly |
| S5 | `S_5/figure_s5.{png,svg}` | S-LDSC analysis outside this manuscript's scope; not included in paper targets or reference exports |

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
locally. Public input hosting and fresh installation are pending. S2f retains
historical shuffle realizations with an
[exact-replay limitation](../../docs/benchmarks/ablations.md#limitations).
GPU inference is separate from these targets.

[Supplementary tables S1-S6](tables/README.md) are available as TSV and XLSX.
Tables S1-S4 retain v17's numbering; S5/S6 are additional Figure 1 pairwise
statistics. Atlas Table S3 is retained because v17 names it explicitly. It
does not add the excluded S-LDSC Figure S5 to the paper workflow.
