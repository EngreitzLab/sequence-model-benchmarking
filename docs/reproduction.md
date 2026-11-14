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

Public input locations are pending. The complete paper calculations require
the files listed in [the manifest](../resources/manifest.tsv); a public download
command will be added when the archive is published. The included example and
[supplementary reference figures](../figures/supplementary/README.md) are
available without that archive.

Place each artifact at `<data_dir>/<artifact_id>/<file>` and set `data_dir`
in `config/local.yaml` as described in [installation](installation.md#local-configuration).
Then run:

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

The CPU calculations and figure exports have been checked locally in an
existing environment. Fresh installation and remote GitHub Actions execution
remain untested. CPU preparation checks do not validate the numerical output
of the GPU adapters, and the full production simulations have not been rerun.

S2f retains historical centered dinucleotide-shuffle predictions at 25%, 50%,
75% and 100%. Their runs resumed partway through scoring; the saved records
cannot establish the exact shuffle sequence for uninterrupted replay. The
effect on the retained numerical results is unmeasured. The
[ablation guide](benchmarks/ablations.md#limitations) describes this limit.

Maintainers preparing artifacts from the research workspace should use
[release maintenance](maintenance.md).
