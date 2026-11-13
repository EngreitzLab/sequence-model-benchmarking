# Sequence model benchmarking

Analysis code for benchmarking DNA sequence-to-function models on enhancer-gene
linking and regulatory perturbations. The planned analyses cover AlphaGenome
and Cerberus enhancer-gene scores, sequence-edit comparisons that also include
Borzoi and Enformer, and mechanistic and downstream analyses of AlphaGenome.

**Status:** Repository setup. This README records the agreed organization;
the directories, workflows and data releases described below have not yet been
added. Installation and execution commands will accompany the implemented
components.

## Overview

The analysis follows:

```text
Source data -> Model predictions -> Benchmark statistics -> Figures
```

Inputs include experimental observations, reference annotations and model
predictions. Outputs include selected benchmark cohorts, numerical results,
publication source tables and figures.

The repository will support separate reproduction routes:

- Reproduce statistics and figures from released predictions and intermediate
  results. This is the default route and does not require model inference.
- Run model inference from prepared sequences and reference inputs, then run
  the downstream analyses. Model-specific environments and computational
  requirements will be documented separately.

The organization follows the `config/`, `resources/` and `workflow/`
conventions used by [scE2G](https://github.com/EngreitzLab/scE2G),
[ENCODE-rE2G](https://github.com/EngreitzLab/ENCODE_rE2G) and
[CRISPR_comparison](https://github.com/EngreitzLab/CRISPR_comparison).
The [ENCODE-rE2G paper repository](https://github.com/EngreitzLab/ENCODE-rE2G-Paper)
provides a precedent for organizing paper analyses alongside their underlying
software dependencies.

## Repository structure

The intended layout is:

```text
sequence-model-benchmarking/
|-- README.md
|-- LICENSE
|-- CITATION.cff
|-- .gitignore
|-- .github/workflows/ci.yml
|-- config/
|   |-- config.yaml
|   |-- local.example.yaml
|   |-- datasets.tsv
|   |-- models.tsv
|   |-- tracks.tsv
|   |-- scoring/
|   `-- benchmarks/
|-- workflow/
|   |-- Snakefile
|   |-- rules/
|   |-- scripts/
|   `-- envs/
|-- resources/
|   |-- README.md
|   |-- manifest.tsv
|   |-- example/
|   `-- reference/
|-- figures/
|   |-- _shared/
|   |-- figure_1/
|   |-- figure_2/
|   `-- supplementary/
|-- docs/
|-- tests/
`-- results/
```

### Configuration

`config/` separates scientific settings from machine-specific file locations.

| File or directory | Contents |
|---|---|
| `config.yaml` | Selected analyses and default input/output locations. |
| `local.example.yaml` | Template for local paths and resource settings; populated local configuration stays untracked. |
| `datasets.tsv` | Logical dataset IDs, experimental contexts and references to resource-manifest entries. |
| `models.tsv` | Model IDs, implementation revisions, checkpoint sets and environment references. |
| `tracks.tsv` | Species, assay, biosample, accession, output head, track index and proxy designation where applicable. |
| `scoring/` | Model-specific context, placement, transformations, perturbation settings and ensemble rules. |
| `benchmarks/` | Analysis-specific eligibility, cohorts, aggregation, metrics and bootstrap settings. |

Scoring configurations will cover AlphaGenome, Cerberus, Borzoi and Enformer
where used. Benchmark configurations will cover `crispri`, `sequence_edits`,
`ablations`, `mpra`, `ctcf` and `sldsc`.

Cohorts remain explicit and specific to each comparison. For example, the
Cerberus-inclusive Figure 1 cohort and the Figure 2 model-agreement cohort
have different eligibility definitions. Configuration records must preserve
those differences, along with score direction, missing-value handling and
the unit resampled in each bootstrap.

### Workflow and analysis code

`workflow/Snakefile` will expose targets such as `example`, `paper_statistics`
and `paper_figures`. Inference will have explicit targets. Figure reproduction
from downloaded predictions will not automatically launch GPU scoring.
These target names describe the planned interface and are not yet runnable.

`workflow/rules/` connects declared inputs and outputs. Rule files will cover
downloads, scoring, each benchmark and figure generation. Scientific
calculations belong in `workflow/scripts/`; scripts should also accept
ordinary command-line arguments. Existing analysis scripts will be migrated
incrementally, with Snakemake rules added around them.

| Script directory | Responsibilities | Figure coverage |
|---|---|---|
| `common/` | Shared input validation, coordinate handling, provenance and numerical functions used by multiple analyses. | Shared. |
| `scoring/` | AlphaGenome/Cerberus gradient and permutation scoring; model-specific forward prediction for the experiments that use it. | Predictions consumed by downstream analyses. |
| `crispri/` | Prediction matching, cohort selection, PR/AUPRC, bootstraps, context comparisons, model agreement and feature separation. | Figure 1b-d, S1 comparisons, Figure 2b/c and S2a. |
| `sequence_edits/` | Variant-EFFECTS and SWAP-seq construct preparation, prediction reduction, experimental weighting and effect-size statistics. | Figure 1e-h. |
| `ablations/` | Regional and feature-specific masks, composition controls, edited/native comparisons and uncertainty calculations. | Figure 2d and S2b-g. |
| `mpra/` | Reporter and endogenous sequence preparation, alignment, parameter estimation, residualization and expression reconstructions. | Figure 2e-i and S3. |
| `ctcf/` | Cassette reconstruction, exon/contact readouts, CTCF profiles and cohesin-simulation summaries. | Figure 2j-n and S4. |
| `sldsc/` | Annotation preparation and analysis of released regression outputs, with the upstream regression procedure documented separately. | S5. |

Each analysis records its selected observations, exclusions, statistics and
provenance. Assay-specific calculations, including SWAP-seq weighting and MPRA
alignment, remain with the owning analysis. Shared functions retain the exact
estimators and transformations used in the paper.

`workflow/envs/` will separate CPU analysis from model-specific inference,
including the required PyTorch and TensorFlow environments. Dependency
revisions and checkpoints will be pinned. Required modifications to upstream
implementations will be retained in a pinned fork or included patch.

### Resources

`resources/manifest.tsv` will identify downloadable inputs and released
intermediates by artifact ID, version, location and checksum. Dataset
configuration selects these artifacts by ID. Manifest entries cover
experimental observations, predictions and retained intermediates such as
S-LDSC regression outputs.

`resources/example/` will contain small inputs for a complete benchmark
example without model weights. Expected outputs belong in `tests/expected/`.
`resources/reference/` will contain small reference tables required by the
analysis.

Large genomes, checkpoints and prediction archives will be downloaded to
configurable storage locations and excluded from Git. Public configurations
will use dataset identifiers and portable paths.

### Figures and source tables

`figures/` contains presentation code and compact publication source tables.
Shared plotting functions belong in `_shared/`. Main figures have their own
directories; `supplementary/` will contain `figure_s1/` through `figure_s5/`
and `tables/`.

A typical figure directory will contain:

```text
README.md
caption.md
config.yaml
render.py
assets/
source_data/
```

`assets/` contains required schematics and assembly inputs. `source_data/`
contains frozen publication tables for comparison with regenerated results.
Statistical calculations remain in the analysis scripts; rendering consumes
their outputs and writes new exports under `results/figures/`.

Migration will retain the selected figure implementations and their required
dependencies, including the selected S4 layout with Car2 CTCF profiles and
human contact/expression comparisons. Historical layouts and execution
archives remain in the research workspace.

### Documentation

| File or directory | Contents |
|---|---|
| `docs/installation.md` | Tested environments, dependency setup and computational requirements. |
| `docs/reproduction.md` | Commands for reproducing the paper from released predictions and intermediates. |
| `docs/input_formats.md` | Input schemas, coordinate conventions and required identifiers. |
| `docs/scoring.md` | Model inference, scorer definitions and links to model-specific settings. |
| `docs/data_sources.md` | Experimental datasets, reference annotations and access instructions. |
| `docs/figure_map.tsv` | Each panel's benchmark configuration, numerical output and rendering command. |
| `docs/benchmarks/` | One document per analysis, with definitions, commands, expected outputs and computational requirements. |

Public documentation will describe the reproducible analysis. Internal job
histories and machine-specific execution records remain in the research
workspace.

### Tests

`tests/fixtures/` and `tests/expected/` will supply small numerical examples.
Tests will cover coordinate and allele alignment, score direction,
missing-prediction handling, cohort membership and selected numerical results.
A small example will exercise input preparation through statistics and
rendering.

CI will run CPU checks without downloading model weights or running the full
paper analysis. Checks should detect consequential changes, including a change
to the AUPRC estimator or percent-space aggregation.

### Generated results

`results/` will contain `predictions/`, a directory for each benchmark, and
`figures/`. Generated outputs will be excluded from Git and may be stored
outside the checkout through configuration. Analysis outputs will record the
input versions and settings used to generate them.

## Get the repository

```bash
git clone https://github.com/EngreitzLab/sequence-model-benchmarking.git
cd sequence-model-benchmarking
```

Analysis installation instructions and tested execution commands will be added
as the corresponding components are integrated.

## Citation and license

Paper citation details and `CITATION.cff` will be added with the preprint.
The repository license will be added before the public code release;
upstream code and data retain their own license terms.
