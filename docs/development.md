# Development conventions

These conventions apply to every analysis in this repository.
The root README describes the organization; [release maintenance](maintenance.md)
contains staging commands and the historical review index.

## Data flow

```text
research workspace --(author-side staging)--> release artifacts --> analyses --> panels/figures
```

- A release artifact is a directory `<data_dir>/<artifact_id>/` containing
  one or more compact files. IDs are lowercase snake case ending in a version,
  for example `crispri_k562_benchmark_v1`. `resources/manifest.tsv` lists
  every artifact file with its checksum.
- Analyses read only release artifacts, files in `resources/reference/`, and
  outputs of earlier repository steps. They never read the research workspace.
- Author-side staging scripts in `workflow/scripts/release/stage_<area>.py`
  read the research workspace through `research_root` (from
  `config/local.yaml`) and the source map in `config/release/<area>.yaml`
  (paths relative to `research_root`). They write
  `results/release/<artifact_id>/...`. Staging may select columns, rows or
  file formats, but must not alter scientific values; record any selection.
- Artifacts start at the resolution needed to redo the downstream
  calculation: pair-level scores for CRISPRi, construct-level predictions for
  SWAP-seq, per-construct predictions before fitting for MPRA, condition-level
  readouts plus the masks/intervals needed to verify aggregation for CTCF.
  Final plot tables are comparison references, not starting inputs.

## Scripts

- Location: `workflow/scripts/<area>/`. Python scripts use `argparse` with
  explicit input and output paths; R scripts take explicit arguments.
- Import shared helpers after adding `workflow/scripts` to `sys.path`:
  `from common import config, provenance`.
- Every step writes `provenance.json` beside its outputs with
  `common.provenance.write(...)`.
- No absolute paths, no `$GROUP_HOME`/`$SCRATCH` assumptions, no reliance on
  the current working directory or notebook state. Seeds are explicit.
- Shared code goes in `workflow/scripts/common/` only when two or more areas
  use it. Assay-specific calculations remain with their area.
- AUPRC and PR curves retain the vendored CRISPR_comparison estimator through
  `common/load_crispr_comparison.R`. The full-cohort bootstrap uses the current
  figure implementation's equivalent sorted-threshold calculation, checked
  against the vendored estimator and all current 10,000-draw reference results.
  Changes must preserve ties, case weights and PR integration semantics.
- Format Python with `black`.

## Snakemake

- One rules file per area: `workflow/rules/<area>.smk`. It is included
  automatically by `workflow/Snakefile`, which provides `CFG`, `DATA`,
  `RESULTS`, `SCRIPTS`, `FIGURES`, `PY`, `RSCRIPT`, `R_LIBS` and
  `artifact(id, file)`.
- Rule names are prefixed with the area (`crispri_...`). Each file appends its
  final statistics to `PAPER_STATISTICS`, figure outputs to `PAPER_FIGURES`,
  and example outputs to `EXAMPLE`.
- Inference and other expensive steps use rule names starting `inference_`
  and are never inputs of `paper_statistics`, `paper_figures` or `example`.
- R steps set `R_LIBS_USER` from `R_LIBS` when it is non-empty and set
  `OMP_NUM_THREADS=1`.
- Declare executed scripts and imported local helpers as rule inputs, including
  the R program, loader and vendored metric functions. A shell command that names
  a script does not make that script a Snakemake dependency.
- Resolve the selected benchmark path once and use it for rule inputs and CLI
  arguments. Quote path arguments; configuration filenames and output roots may
  contain spaces.

## Outputs

- Statistics: `results/<area>/<analysis>/`.
- Panels: `results/figures/<figure>/<panel>.{svg,png}`; full figures
  `results/figures/<figure>/<figure>.{svg,png}`.
- Frozen publication tables used for comparison: `figures/<figure>/source_data/<panel>*.tsv`.

## Figures

- `figures/_shared/style.py` sets typography and writes SVG plus 450 dpi PNG.
- Each figure directory has `README.md`, `caption.md`, `config.yaml`,
  render scripts, `assets/` (schematics and artwork) and `source_data/`.
  Where several areas contribute to one figure, each area owns
  `figures/<figure>/render_<area>.py` and its panels' `source_data/` files.
  Update the figure assembly (`render.py`, `config.yaml`, `README.md`,
  `caption.md`) when a change affects more than one analysis.
- Rendering consumes analysis outputs; it performs no numerical analysis.

## Registries and fragments

Edit each analysis's registry fragments, then merge them with
`python workflow/scripts/release/merge_registries.py`:

| Fragment | Merged into |
|---|---|
| `resources/manifest_fragments/<area>.tsv` | `resources/manifest.tsv` |
| `config/fragments/<area>_datasets.tsv` | `config/datasets.tsv` |
| `config/fragments/<area>_models.tsv` | `config/models.tsv` |
| `config/fragments/<area>_tracks.tsv` | `config/tracks.tsv` |
| `docs/fragments/<area>_figure_map.tsv` | `docs/figure_map.tsv` |

Column definitions:

- manifest: `artifact_id, version, file, kind, sha256, bytes, description, staging_source, release_location`
  (`kind` is observation, prediction, intermediate or reference;
  `release_location` is `UNRESOLVED` until a release exists).
- datasets: `dataset_id, description, experimental_context, species, assembly, artifact_ids, citation`.
- models: `model_id, implementation, revision, checkpoints, context_bp, output_resolution_bp, environment, notes`.
- tracks: `model_id, species, head, track_index, assay, biosample, strand, accession, proxy_for, used_in`.
- figure map: `figure, panel, analysis, benchmark_config, numerical_output, render_command, status`.

## Tests

- `tests/<area>/test_*.py` (pytest). Fixtures in `tests/fixtures/<area>/`,
  expected values in `tests/expected/<area>/`, each with a short note on how
  the expected values were justified.
- Tests that need staged release data use `@pytest.mark.requires_data` and
  are skipped when the data are absent. CI runs the remaining tests.
- Use the shared `results_dir` fixture for generated analysis outputs.
  With released data present, missing required comparison outputs fail. Optional
  preparation audits may skip when their entire configured audit directory is
  absent, but partial audits fail. See [test contracts](../tests/README.md).

## Release metadata

Do not invent download URLs, DOIs, accessions or checksums. Use
`UNRESOLVED` and describe what is missing.


## Add an enhancer-gene model

Implement the model-specific scorer under `workflow/scripts/scoring/`. Declare its biosample and track selection explicitly, record the reference assembly and model revision, and return a status for each tested link. For comparisons with the paper, document how the output resolution, strand convention and supported sequence context affect each score. Preserve the tested cohort, the score orientation and the treatment of ineligible links specified in the [CRISPRi methods](benchmarks/crispri.md).

Register the validator in `MODEL_SECTIONS`, add the model field to `Cohort`, and register the methods and output directory in [cohorts.py](../workflow/scripts/scoring/cohorts.py). Add the preparation and inference rules in [scoring.smk](../workflow/rules/scoring.smk). Check a small cohort against the model's native implementation and run [the manuscript invariance tests](../tests/scoring/test_manuscript_invariance.py). The [worked CRISPR_comparison example](scoring_new_data.md#benchmark-scores-against-crispri) shows how to pass the resulting predictor to the experimental benchmark.
