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

The data DOI [10.5281/zenodo.24738764](https://doi.org/10.5281/zenodo.24738764)
is reserved for a draft record. The December 1 archive can be imported locally;
public downloads become available after the author publishes the record.

For an unpacked `AG_benchmarking_data_v1` directory:

```bash
python workflow/scripts/release/import_zenodo.py \
  --package /path/to/AG_benchmarking_data_v1 --output resources/data
python workflow/scripts/release/verify_manifest.py --data-dir resources/data --deposited-only
```

The importer verifies all package files, restores the original artifact layout
and prepares AG2 inputs. It refuses to replace conflicting existing artifacts.
Its provenance and conversion manifests are under `resources/data/.import/`.
It does not modify the source archive or tracked repository manifests.

After publication, this command obtains download links from the Zenodo API,
checks the API checksum and the pinned SHA256, and extracts the archive:

```bash
python workflow/scripts/release/download_zenodo.py --output results/downloads --extract
python workflow/scripts/release/import_zenodo.py \
  --package results/downloads/AG_benchmarking_data_v1 --output resources/data
```

The download currently returns a clear error while the record remains a draft.
It has not been tested against the unpublished file endpoint.

Place each artifact at `<data_dir>/<artifact_id>/<file>` and set `data_dir`
in `config/local.yaml` as described in [installation](installation.md#local-configuration).
The archive supports CRISPRi, precise-edit, MPRA and CTCF readout statistics:

```bash
snakemake -s workflow/Snakefile -n deposited_statistics
snakemake -s workflow/Snakefile -c1 deposited_statistics
```

This target regenerates bootstraps and fitted parameters from observations and
saved predictions. It includes AG2 and S5 agreement calculations. It does not
require ablation, ChIP or simulation inputs, which were intentionally excluded
from the deposit. Complete paper figures require those additional artifacts.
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
