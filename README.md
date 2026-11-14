# Sequence model benchmarking

Analysis code for *Benchmarking DNA sequence models on molecular features
underlying enhancer-promoter communication*. The repository compares sequence
model predictions with experimental perturbations and tests molecular features
of enhancer-promoter regulation.

The paper workflow calculates statistics and generates Figures 1, 2 and S1-S4
from experimental observations and saved model predictions. Model inference is
a separate workflow. Full paper inputs are awaiting public release; the small
CRISPRi example is included in this repository.

## Getting started

With Git and conda installed:

```bash
git clone https://github.com/EngreitzLab/sequence-model-benchmarking.git
cd sequence-model-benchmarking
conda env create -f workflow/envs/analysis.yaml
conda activate smb-analysis
snakemake -s workflow/Snakefile -c1 example
```

The example builds a CRISPRi comparison, calculates AUPRC with bootstrap
intervals, and writes a precision-recall panel under `results/example/`.
It uses included data and needs no model weights or GPU. The recorded example
run took about 16 seconds on one CPU core, excluding installation.

The analyses have run in an existing Linux environment on Stanford Sherlock.
A fresh installation of the environment specification remains untested. See
[installation](docs/installation.md) for configuration and requirements, and
[reproduction](docs/reproduction.md) for expected outputs and paper commands.

## Analyses

| Analysis | Panels | Comparison |
|---|---|---|
| [CRISPRi](docs/benchmarks/crispri.md) | 1a-d, S1a-h, 2b/c, S2a | Enhancer-gene prediction in K562 and held-out cell types; context and molecular-feature associations |
| [Sequence edits](docs/benchmarks/sequence_edits.md) | 1e-h | PPIF expression effects of Variant-EFFECTS and SWAP-seq edits across distance and model/readout combinations |
| [Ablations](docs/benchmarks/ablations.md) | 2d, S2b-g | Contributions of sequence regions, genomic features and composition to AlphaGenome scores |
| [MPRA](docs/benchmarks/mpra.md) | 2e-i, S3a-q | Enhancer activity, basal promoter activity and promoter responsiveness in reporter and endogenous contexts |
| [CTCF](docs/benchmarks/ctcf.md) | 2j-n, S4a/b | Expression and contact responses to cassette architecture at Car2 and human loci |

[Browse Figures 1, 2 and S1-S4](figures/README.md), download the
[supplementary tables](figures/supplementary/tables/README.md), or use the
[panel map](docs/figure_map.tsv) to find each panel's calculation and renderer.
The benchmark guides specify cohorts, estimators and scientific limitations.

## Reproduce the paper

Once the [input artifacts](docs/data_sources.md) are available, configure their
location as described in [installation](docs/installation.md#local-configuration)
and run:

```bash
python workflow/scripts/release/verify_manifest.py
snakemake -s workflow/Snakefile -c1 paper_statistics
snakemake -s workflow/Snakefile -c1 paper_figures
```

These commands use saved predictions. [Input formats](docs/input_formats.md)
describes the tables and example files. [Scoring](docs/scoring.md) describes
CRISPRi inference; the other benchmark guides describe their inference routes.
GPU execution of the repository's inference adapters remains unvalidated.

## Repository organization

| Directory | Contents |
|---|---|
| `config/` | Settings, dataset/model/track registries and benchmark definitions |
| `workflow/` | Snakemake rules, analysis and scoring scripts, environment specifications |
| `resources/` | Artifact manifest, runnable example and compact reference inputs |
| `figures/` | Renderers, captions, reference artwork and numerical comparison tables |
| `docs/` | Installation, reproduction, input formats and benchmark methods |
| `tests/` | CPU checks and numerical comparisons |
| `results/` | Generated predictions, statistics and figures; excluded from Git |

Developer instructions and release maintenance are in
[development](docs/development.md). Use
[GitHub Issues](https://github.com/EngreitzLab/sequence-model-benchmarking/issues)
for questions about the code. Paper citation metadata and the repository license
are pending; see [data sources](docs/data_sources.md).
