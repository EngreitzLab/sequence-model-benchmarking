# Sequence-model scoring

This directory owns CRISPRi pair preparation, AlphaGenome permutation/RNA-gradient
scoring, eight-checkpoint Cerberus scoring, AlphaGenome 2 (hosted API) cohort
scoring and generic explicit-sequence forward inference. These outputs support Figures 1/S1, Figure 2b/c/S2a and assay-specific
MPRA/CTCF analyses. [Scoring definitions](../../../docs/scoring.md) specify the
estimators; [the review](../../../docs/reviews/ctcf_scoring.md) records validation
and historical provenance limits.

## Contracts

`prepare_crispri_pairs.py` converts released observations to explicit scorer
inputs and prepares the historical reachable cohort. Shared annotation, geometry,
sequence, tracks and shuffle modules define coordinates and eligibility.
`config/scoring/runs.yaml` fixes routes, raw tracks and context controls.
Permutation outputs retain failure/context/count fields; finite zeros stay valid.
Heldout raw multiRNA scores are preserved, while the downstream CRISPRi builder
extracts its configured single unstranded track. The benchmark remains unchanged.

AG outputs include score tables and hash-bound run settings/checkpoints.
Cerberus preparation writes its input/config records; scoring uses transactional
SQLite work units, a separate pilot and production stores, and completion records.
`explicit_forward.py` accepts fixed-length sequences, region masks, organism and
track metadata; it writes region readouts, manifests/provenance and optional
native profiles. Checkpoint, input and code identities are recorded for resume.

User cohorts ([scoring new data](../../../docs/scoring_new_data.md)) reuse the AG1
and Cerberus scorers and add AG2. `cohorts.py` validates the cohort file and holds the
extension points for further model sections. `prepare_crispri_pairs.py --generic`
converts any EPCrisprBenchmark or scorer-format table (`pairs.prepare_generic_pairs`).
`select_tracks.py` lists one ontology's AG1 RNA-seq tracks (`tracks.permutation_rule`),
one Cerberus biosample's tracks and categories (`cerberus.prepare.category_rule`)
or the request-local AG2 identities of a cohort `ag2` section; it never searches
other biosamples. `cerberus_prepare.py --cell-config` prepares
one cohort from those categories. `build_cerberus_track_table.py` (author-side,
network) rebuilds the shipped Cerberus ENCODE RNA track table.

AG2 (`alphagenome2/`, `alphagenome2_{permutation,gradient,conditioning}.py`)
separates a call stage from a reduce stage. `alphagenome2_permutation.py plan`
replays the AG1 geometry and seed stream through `permutation_groups.py`, the
torch-free grouping and seed plan shared with `alphagenome/permutation.py`.
`call` makes the API calls of one call set and shard into a resumable SQLite
store (`alphagenome2/store.py`) under the research retry, stall and per-key
concurrency policy (`alphagenome2/calls.py`); `reduce` writes pair scores
without the client. `alphagenome2_gradient.py` stores each gene's window mean
and element crops of the contributions and reduces them to Gaussian scores.
`alphagenome2_conditioning.py` samples 256 raw-count cells. Keys are the
user's own (`alphagenome2/client.py`); the client import is guarded, so plans,
reducers and tests run in the analysis environment.

## Commands

Run from the repository root after configuring references, checkpoints and
compatible model environments using
[local.example.yaml](../../../config/scoring/local.example.yaml).

```bash
snakemake -s workflow/Snakefile -c1 scoring_prepare_inputs
snakemake -s workflow/Snakefile -n inference_scoring_primary
snakemake -s workflow/Snakefile -c1 scoring_prepare_cerberus
snakemake -s workflow/Snakefile -n inference_cerberus_pilot
snakemake -s workflow/Snakefile -c1 scoring_prepare_cohorts
snakemake -s workflow/Snakefile -n inference_cohorts
python workflow/scripts/scoring/select_tracks.py --model cerberus --description 'RNA:K562' --output cerberus_tracks.tsv
python workflow/scripts/scoring/select_tracks.py --model ag2 --ag2-settings '{"arms": ["proxy_sc"], "condition": "EFO:0002067"}' --output ag2_tracks.tsv
python workflow/scripts/scoring/explicit_forward.py --manifest sequence_manifest.tsv --regions region_manifest.tsv --metadata track_metadata.parquet --track-config 'rna_seq:571' --resolution 1 --model checkpoint.safetensors --output results/scoring/explicit/readouts.tsv --expected-organism human --prepare-only
```

The final command is a schema/configuration example using caller-supplied files.
Named inference targets are opt-in and never dependencies of publication targets.
Use a suitable allocation/scheduler profile for execution; full 1 Mb AG gradients
require the historically validated H200 class. No inference is requested by the
dry-run examples above.

## Checks and limits

CPU tests use analytic stub models to check reductions, gradients and geometry;
AG2 tests use a fake client and fake keys, and make no API call; live calls
were checked on subsets ([review](../../../docs/reviews/ag2_parity_20261204.md)).
`verify_saved_outputs.py` is an author-only comparison against frozen research
inputs, windows, eligibility, categories and shuffles; its source map is not a
publication or inference dependency. Frozen source/checkpoint hashes are in
`resources/reference/scoring/`; selected implementation patches are archived
under `workflow/envs/patches/`.

AG1 and Cerberus GPU parity was checked on subsets of the released scores
([GPU parity](../../../docs/reviews/gpu_parity_20261202.md)). Inspected AG/Baskerville revisions and
matching preparation hashes do not prove every historical runtime version.
Changing tracks, masks, checkpoints, shuffle order or precision requires a new
score release and downstream comparisons. Preserve the legacy sequential RNG
stream; failed pre-permutation groups cannot be resumed by guessing its state.
