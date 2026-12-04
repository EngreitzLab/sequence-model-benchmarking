# Reproduction

The paper workflow starts with experimental observations and saved model
predictions. It recomputes benchmark statistics and renders the figures.
Full-figure source tables provide numerical comparisons. Model inference is
separate and is never a dependency of the paper targets.

## Small example

From the repository root, with the [analysis environment](installation.md):

```bash
snakemake -s workflow/Snakefile -c1 example
```

The included [example files](../resources/example/crispri/README.md) contain
423 K562 links, including 52 positives. Eligibility across all nine predictors
retains 323 links and 50 positives. The workflow calculates AUPRC with 200
paired bootstrap resamples, checks expected results and draws a PR panel.
The recorded example took about 16 seconds on one CPU core after installation.

Outputs are under `results/example/` (or the configured `results_dir`):

| Output | Contents |
|---|---|
| `crispri/cohorts/k562/` | Matched observations, cohort counts and metric inputs |
| `crispri/auprc/k562_figure1/` | AUPRC estimates, intervals, pairwise comparisons and PR curves |
| `crispri/example_check.ok` | Created after the expected-value checks pass |
| `figures/figure_1/1b2.{svg,png}` | Precision-recall panel |

## Paper calculations

Download the [published dataset](https://doi.org/10.5281/zenodo.24738764) and
import it from the repository root with the analysis environment active:

```bash
python workflow/scripts/release/download_zenodo.py --output results/downloads --extract
python workflow/scripts/release/import_zenodo.py \
  --package results/downloads/AG_benchmarking_data_v1 --output resources/data
python workflow/scripts/release/verify_manifest.py --data-dir resources/data --deposited-only
```

The downloader checks Zenodo's checksum and the pinned SHA-256. If you already
have the unpacked archive, pass its directory to the import command. The
importer checks all 417 package files, prepares the AG2 inputs and writes its
provenance under `resources/data/.import/`. It stops on conflicting files.
The default `data_dir` is `resources/data`. If you import elsewhere, set
`data_dir` to that path in `config/local.yaml`.

The archive supports CRISPRi, precise-edit, MPRA and CTCF readout statistics:

```bash
snakemake -s workflow/Snakefile -n deposited_statistics
snakemake -s workflow/Snakefile -c1 deposited_statistics
```

This target regenerates bootstraps and fitted parameters from observations and
saved predictions. It includes AG2 and S5 agreement calculations. It does not
require ablation, ChIP or simulation inputs, which were intentionally excluded
from the deposit. With the default results directory, the public inputs support complete renders of
Figures 1, S1 and S3:

```bash
snakemake -s workflow/Snakefile -c1 \
  "$PWD/results/figures/figure_1/figure_1.svg" \
  "$PWD/results/figures/figure_s1/figure_s1.svg" \
  "$PWD/results/figures/figure_s3/figure_s3.svg"
```

A full render of Figures 2 and S2 requires ablation inputs. Figures 2, S4 and
S5 also use ChIP profiles or simulation outputs. The published artwork for all
seven figures is in the [figure index](../figures/README.md). The renderers
recalculate panels and use their own layouts. Use the reference PNGs or SVGs
for the manuscript artwork.

With the complete input set, run:

```bash
python workflow/scripts/release/verify_manifest.py
snakemake -s workflow/Snakefile -n paper_statistics paper_figures
snakemake -s workflow/Snakefile -c1 paper_statistics
snakemake -s workflow/Snakefile -c1 paper_figures
```

Statistics are written under `results/<analysis>/`; panels and complete figures
under `results/figures/`. The [panel map](figure_map.tsv) gives the calculation,
output and renderer for each panel. The [benchmark guides](benchmarks/) specify
cohorts and estimators. [Data sources](data_sources.md) distinguishes observations,
model predictions and reference tables.

`verify_manifest.py` checks every listed file, including optional sequence-edit
profile crops and ablation inference designs. Repeat `--artifact ARTIFACT_ID`
to check selected artifacts when only part of the release is installed.

## Verification and limits

```bash
python -m pytest -q
python workflow/scripts/release/merge_registries.py --check
```

Data-dependent tests skip when the release is absent. When it is present,
run the paper calculations before comparing generated results with the frozen
tables. Missing required outputs in the configured `results_dir` fail those
comparisons. [Test documentation](../tests/README.md) describes optional checks.
For an installation containing only the deposited subset, run
`python -m pytest -q -m 'not requires_data'`; the full data-dependent suite
expects the complete artifact and output set.

The CPU calculations and figure exports have been checked locally in an
existing environment. The [hosted installation check](installation.md#requirements) also ran the
small example. The full production simulations have not been rerun.

S2f retains historical centered dinucleotide-shuffle predictions at 25%, 50%,
75% and 100%. Their runs resumed partway through scoring; the saved records
cannot establish the exact shuffle sequence for uninterrupted replay. The
effect on the retained numerical results is unmeasured. The
[ablation guide](benchmarks/ablations.md#limitations) describes this limit.

Maintainers preparing artifacts from the research workspace should use
[release maintenance](maintenance.md).
