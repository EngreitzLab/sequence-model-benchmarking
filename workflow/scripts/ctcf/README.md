# CTCF architecture scripts

These scripts generate Figure 2j-n and S4a-c and AG2 S5m-q.
[The benchmark](../../../docs/benchmarks/ctcf.md) defines readouts, baselines,
coordinate conventions and simulation units;
[the review](../../../docs/reviews/ctcf_scoring.md) records source selection,
checks and scientific ambiguities. The Figure 2j architecture cartoon is an asset.

## Inputs and outputs

Release artifacts contain condition-level RNA/contact readouts, exon values,
contact pixels, exact construct edits/cassette DNA, ChIP arrays and simulation
trajectory counts. Sources are pinned in
[ctcf.yaml](../../../config/release/ctcf.yaml). Scripts use release inputs;
frozen figure tables are comparison references.

`car2_readouts.py`, `human_readouts.py`, `chip_profiles.py` and
`simulation_summary.py` write under `results/ctcf/`, with `provenance.json`.
Human RNA ratios are formed within locus/background before mean/SEM across
ten loci. Human contact ratios average linear enrichment before normalization.
Car2 retains geometric ratios. AG2 pixels are already linear O/E.
Contact and simulation bridged-time ratios remain separate quantities.
Simulation summaries pool trajectory counts before normalization and bootstrap
trajectories rather than treating updates as independent observations.

## Commands

Run from the repository root with staged releases and configured interpreters.

```bash
snakemake -s workflow/Snakefile -c1 ctcf_car2_readouts ctcf_human_readouts ctcf_simulation_summary ctcf_chip_profiles ctcf_verify_constructs
snakemake -s workflow/Snakefile -c1 ctcf_figure_2 ctcf_figure_s4
python workflow/scripts/ctcf/compare_reference.py --ctcf results/ctcf --figures figures --out-dir results/ctcf/reference_comparison
snakemake -s workflow/Snakefile -c1 ctcf_prepare_inputs
snakemake -s workflow/Snakefile -n inference_ctcf
```

`ctcf_prepare_inputs` needs indexed hg38/mm10 FASTAs and metadata configured
as in [local.example.yaml](../../../config/scoring/local.example.yaml).
`prepare_sequences.py` rebuilds exact released edits. Optional RNA/ChIP inference
uses [explicit_forward.py](../scoring/explicit_forward.py); `score_contact.py`
handles 2,048 bp contact maps. Inference supports `--prepare-only` and never
feeds publication targets. Full simulation execution is separate; existing
trajectory summaries suffice for figure reproduction.

## Checks and limits

`verify_constructs.py` checks assembled hashes, cassette motif orientations,
RNA masks, strand tracks and interval-to-contact-pixel mappings.
`compare_reference.py` fails on mismatched numerical contracts. The simulator
smoke check covers short trajectories and does not establish full-run parity.
See [simulation commands](../../../docs/benchmarks/ctcf.md#simulation) for
building the engine and running its smoke check.

GPU parity is untested. Car2 cassette placements include documented
approximations and observed bars are digitized. Human contact uses an HCT116
proxy and fold-change displays retain a historical log-base interpretation.
Simulation expression/contact proxies have no calibrated conversion to RNA.
Matching current source or input hashes does not prove an unrecorded historical
runtime revision; the review distinguishes inspected and historical provenance.
