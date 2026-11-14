# Supplementary Figure S3

Promoter responsiveness and expression reconstructions in reporter and
in-genome sequence contexts. Canvas 180 x 200 mm; rows a-c, d-i, j-m, n-q
(`config.yaml`). [MPRA methods](../../../docs/benchmarks/mpra.md) describe
definitions and inputs. Current reference artwork: [PNG](reference/figure_s3.png)
and [SVG](reference/figure_s3.svg).

```bash
snakemake -s workflow/Snakefile -c1 mpra_figure_s3
# or, after the mpra statistics rules:
python figures/supplementary/figure_s3/render.py --mpra-results results/mpra --outdir results/figures/figure_s3
```

Outputs: `results/figures/figure_s3/S3a`-`S3q` and `figure_s3` (`.svg`, 450 dpi `.png`).

| File | Role |
|---|---|
| `render.py` | Panel layout and assembly; reads `results/mpra/` only |
| `mpra_plotting.py` | Drawing helpers and encodings shared with `figures/figure_2/render_mpra.py` |
| `config.yaml` | Panel placements |
| `caption.md` | Legend for the current panels |
| `source_data/` | Frozen publication tables (column subsets) with `SOURCES.tsv` giving each source path and SHA-256 |

| Panel | Analysis output |
|---|---|
| a | Schematic; RNA profiles are illustrative |
| b | `reporter_parameters/expression_records.tsv.gz`, `ingenome_parameters/expression_records.tsv.gz` |
| c | `basal_response/` |
| d-i | `reconstructions/` |
| j, k, l, m, n, o | `ingenome_parameters/` enhancer, host basal, residual, basal-response and mean-basal tables |
| p, q | `promoter_classes/` |

Encodings follow the current S3 record (`display_config.json`, version
S3_v17_mean_basal_row4): promoter colors MYC `#4C86B5`, RPS9 `#C77DA6`, BAX
`#C55A5A`, HBG2 `#4FA6A5`; the six formula promoters add FTH1 `#b9a642` and
GTSF1 `#56b65f` (the formula MYC fragment differs from the parameter-plot
fragment); MPRA `#4FA6A5`, AG reporter `#C55A5A`, AG in-genome `#7570B3`;
TATA/ETS/YY1 `#E6A04B`/`#4C86B5`/`#4FA6A5`; housekeeping `#1b9e77`,
non-housekeeping `#d95f02`. Host colors in o are assigned from
tab20/tab20b/tab20c after sorting hosts by gene and ID, which reproduces the
frozen `S3o_locus_colors.tsv`. Box jitter is a SHA-256 hash of
library/promoter (width 0.12); the frozen motif jitter came from a retained
legacy table, so point x-positions in q differ while all values agree.

Differences from the frozen artwork: no title underlines; S3o's locus note
sits inside the panel; standalone formula panels carry a three-column key.
`tests/mpra/test_frozen_tables.py` checks every plotted value and statistic
against `source_data/`.
