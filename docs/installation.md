# Installation

The analysis environment runs the example and reproduces paper statistics and
figures on a CPU. Inference uses separate environments listed in the
[environment records](../workflow/envs/README.md).

## Requirements

Install Git and conda before starting. Local analysis runs used Linux on
Stanford Sherlock. macOS and Windows have not been tested. The
[environment specification](../workflow/envs/analysis.yaml) records Python 3.12,
Snakemake, the scientific Python packages, CairoSVG, R 4.5.3 and the R packages
used by the CRISPRi metrics. Historical local validation used R 4.6.1 with
separately installed CRAN packages; the pinned conda builds require R 4.5.

The specification passed a fresh Linux installation in
[GitHub Actions](https://github.com/EngreitzLab/sequence-model-benchmarking/actions/runs/46831174512)
on 2026-12-01 (Pacific time). The hosted run passed 143 tests, skipped 56 checks
requiring unavailable inputs or local software, and completed the small
example. Complete paper calculations under R 4.5.3 remain untested; see the
[CI diagnosis](reviews/ci_20261201.md). No GPU is needed for the example or
the paper calculations.

## Install and run the example

```bash
git clone https://github.com/EngreitzLab/sequence-model-benchmarking.git
cd sequence-model-benchmarking
conda env create -f workflow/envs/analysis.yaml
conda activate smb-analysis
snakemake -s workflow/Snakefile -c1 example
```

Run subsequent commands from the repository root. The example uses included
files without a local configuration or public data download. It took 16.3
seconds on one CPU core in the recorded Linux run, excluding installation;
memory was not measured. See [reproduction](reproduction.md#small-example) for
the output files and expected cohort.

## Local configuration

For full paper reproduction or an existing environment:

```bash
cp config/local.example.yaml config/local.yaml
```

Edit the copied file before running. Replace the example interpreter paths
with `python` and `Rscript` when using the active `smb-analysis` environment,
or with actual executable paths. Set `data_dir` to the directory containing
`<artifact_id>/<file>` entries from the manifest. `config/local.yaml` is
excluded from Git. Paths resolve relative to the repository root.

| Setting | Use |
|---|---|
| `data_dir` | Directory of downloaded or staged artifacts; default `resources/data` |
| `results_dir` | Output directory; default `results` |
| `software.python`, `software.rscript` | Executables for the analysis environment |
| `software.r_libs` | Optional R library directory when packages are installed separately |
| `software.arial_font_dir` | Optional Arial TTF directory; otherwise the included Liberation Sans is used |
| `software.extra_pythonpath` | Optional Python package directory for an existing environment; unnecessary in a complete installation |

Reference genomes and checkpoint settings are needed only for inference.
`research_root` is used only by the [release staging commands](maintenance.md).
For an existing installation, the recorded R packages came from CRAN in a
separate user library. Set `software.r_libs` to use that library.

## Computational requirements

The example and paper commands above use one CPU core. The recorded ablation
calculations used less than 1 GB peak memory: regional calculations took under
one minute, feature bootstraps about 35 minutes, and composition bootstraps
about 12 minutes. These are individual steps, not a full-paper runtime estimate.
Peak memory and end-to-end timing for the complete paper workflow remain
unmeasured. Full publication analyses retain their specified resampling counts.

For an execution preview, use `snakemake -s workflow/Snakefile -n example`.
Font behavior is described in [figure conventions](../figures/_shared/README.md).
