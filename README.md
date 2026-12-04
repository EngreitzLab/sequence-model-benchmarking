# Sequence model benchmarking

Analysis code for *Benchmarking DNA sequence models on molecular features
underlying enhancer-promoter communication* by Simon K. Pritchard, Maya U.
Sheth, Andreas R. Gschwind, Yingxuan Tan, Anshul Kundaje and Jesse M. Engreitz.

The paper workflow calculates statistics and generates Figures 1, 2 and S1-S5
from experimental observations and saved model predictions. Model inference is
optional. The small CRISPRi example runs with the files in this repository.
The data release includes study observations and saved predictions.
[Zenodo](https://doi.org/10.5281/zenodo.24738764)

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
A fresh Linux installation, unit checks and the example passed
[GitHub Actions](https://github.com/EngreitzLab/sequence-model-benchmarking/actions/runs/46831174512). See
[installation](docs/installation.md) for configuration and requirements, and
[reproduction](docs/reproduction.md) for expected outputs and paper commands.

## Analyses

| Analysis | Panels | Comparison |
|---|---|---|
| [CRISPRi](docs/benchmarks/crispri.md) | 1a-d, S1a-h, 2b/c, S2a | Enhancer-gene prediction in K562 and held-out cell types; context and molecular-feature associations |
| [Sequence edits](docs/benchmarks/sequence_edits.md) | 1e-i, S5a-d | PPIF expression effects and AG1/AG2 agreement on separately defined shared cohorts |
| [Ablations](docs/benchmarks/ablations.md) | 2d, S2b-g | Contributions of sequence regions, genomic features and composition to AlphaGenome scores |
| [MPRA](docs/benchmarks/mpra.md) | 2e-i, S3a-q, S5e-l | Enhancer activity, basal promoter activity and promoter responsiveness; AG2 reporter comparisons |
| [CTCF](docs/benchmarks/ctcf.md) | 2j-n, S4a-c, S5m-q | Expression and contact responses to cassette architecture at Car2 and human loci |

[Browse Figures 1, 2 and S1-S5](figures/README.md), download the
[supplementary tables](figures/supplementary/tables/README.md), or use the
[panel map](docs/figure_map.tsv) to find each panel's calculation and renderer.
The benchmark guides specify cohorts, estimators and scientific limitations.

## Reproduce the paper

The [reproduction guide](docs/reproduction.md) provides archive import commands.
After importing it and configuring `data_dir`, the supported calculations are:

```bash
snakemake -s workflow/Snakefile -c1 deposited_statistics
```

The deposit intentionally excludes ablation predictions, ChIP profiles and
simulation artifacts. With those additional inputs, `paper_statistics` and
`paper_figures` reproduce the complete figure set. These targets use saved
predictions. [Input formats](docs/input_formats.md)
describes the tables and example files. [Scoring](docs/scoring.md) describes
CRISPRi inference; the other benchmark guides describe their inference routes.

## Apply the methods to new data

For new CRISPRi pairs, run the manuscript gradient and permutation scorers, then
benchmark the scores against experimental labels with CRISPR_comparison.
For new sequence edits, the workflow returns target-gene RNA effects for
comparison with your measurements. Both routes support AlphaGenome,
AlphaGenome 2 and Cerberus. See the [enhancer-gene guide](docs/scoring_new_data.md)
and [sequence-edit guide](docs/scoring_new_edits.md).

GPU parity of the AG1 and Cerberus CRISPRi scoring and sequence-edit adapters
was checked on subsets ([review](docs/reviews/gpu_parity_20261202.md)); the
other inference adapters remain unvalidated on GPU. Live AG2 calls were checked
on subsets against the research code ([review](docs/reviews/ag2_parity_20261204.md)).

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
