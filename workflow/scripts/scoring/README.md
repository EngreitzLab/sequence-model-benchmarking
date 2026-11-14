# Sequence-model scoring

This directory owns CRISPRi pair preparation, AlphaGenome permutation/RNA-gradient
scoring, eight-checkpoint Cerberus scoring and generic explicit-sequence forward
inference. These outputs support Figures 1/S1, Figure 2b/c/S2a and assay-specific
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

## Commands

Run from the repository root after configuring references, checkpoints and
compatible model environments using
[local.example.yaml](../../../config/scoring/local.example.yaml).

```bash
snakemake -s workflow/Snakefile -c1 scoring_prepare_inputs
snakemake -s workflow/Snakefile -n inference_scoring_primary
snakemake -s workflow/Snakefile -c1 scoring_prepare_cerberus
snakemake -s workflow/Snakefile -n inference_cerberus_pilot
python workflow/scripts/scoring/explicit_forward.py --manifest sequence_manifest.tsv --regions region_manifest.tsv --metadata track_metadata.parquet --track-config 'rna_seq:571' --resolution 1 --model checkpoint.safetensors --output results/scoring/explicit/readouts.tsv --expected-organism human --prepare-only
```

The final command is a schema/configuration example using caller-supplied files.
Named inference targets are opt-in and never dependencies of publication targets.
Use a suitable allocation/scheduler profile for execution; full 1 Mb AG gradients
require the historically validated H200 class. No inference is requested by the
dry-run examples above.

## Checks and limits

CPU tests use analytic stub models to check reductions, gradients and geometry.
`verify_saved_outputs.py` is an author-only comparison against frozen research
inputs, windows, eligibility, categories and shuffles; its source map is not a
publication or inference dependency. Frozen source/checkpoint hashes are in
`resources/reference/scoring/`; selected implementation patches are archived
under `workflow/envs/patches/`.

GPU numerical parity remains untested. Inspected AG/Baskerville revisions and
matching preparation hashes do not prove every historical runtime version.
Changing tracks, masks, checkpoints, shuffle order or precision requires a new
score release and downstream comparisons. Preserve the legacy sequential RNG
stream; failed pre-permutation groups cannot be resumed by guessing its state.
