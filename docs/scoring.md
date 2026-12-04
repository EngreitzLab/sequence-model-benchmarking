# CRISPRi sequence-model scoring

The repository owns CRISPRi input construction, AlphaGenome permutation and
RNA-gradient scorers, the eight-checkpoint Cerberus scorer and the AlphaGenome 2
hosted-API permutation and RNA-gradient scorers. Downstream
paper targets consume released scores and never invoke these GPU routes.
`config/scoring/runs.yaml` pins the historical AlphaGenome routes, including
context sweeps and heldout raw-track definitions. `config/scoring/local.example.yaml`
shows external reference/model settings; source research code is unnecessary.
New enhancer-gene tables run the same AG1 and Cerberus scorers as user
cohorts with their own pairs, ontology and Cerberus biosample, and the AG2
hosted-API scorers with their own condition or conditioning cells and API keys
([scoring new data](scoring_new_data.md)). Cohort rules
write under `results/predictions/scoring/cohorts/`, and
`tests/scoring/test_manuscript_invariance.py` checks that the manuscript
commands are unchanged. The same cohort file can hold `edit_cohorts` for
sequence edits at any locus ([scoring new sequence edits](scoring_new_edits.md)).

## Score contracts

| Method | Target and reduction |
|---|---|
| AG permutation | 1 bp exon union; ten 2 kb dinucleotide shuffles; mean across tracks/shuffles of log2(alt+1e-8)-log2(ref+1e-8); enhancing score is its negative |
| AG RNA-gradient | Mean natural log exon sum across strand-matched RNA tracks; absolute channel-summed input times gradient; normalized Gaussian weighting (2,400 bp, sigma 300), divided by whole-window mean+1e-10 |
| Cerberus permutation | 786,432 bp input; inverse sum-sqrt transform per RNA track; 32 bp exon-overlap weights; average checkpoints/categories before LFC; ten frozen shuffles shared by all eight checkpoints |
| Cerberus RNA-gradient | Differentiate mean natural log of eight-checkpoint mean category sums; combine signed checkpoint gradients before absolute channel sum; Gaussian and window normalization as AG |
| AG2 permutation | AG1 geometry, seed stream and shuffles; 262,144 bp windows become 524,288 bp; `predict_sequence` RNA arms sum one named track over the exon union, `predict_variant` single-cell arms take the target gene's gene-strand channel mean; AG1 LFC and orientation |
| AG2 RNA-gradient | Server-centred 1,048,576 bp TSS window, server-chosen tracks and objective `log(mean_t S_t + 1e-6)`, mean-centred gradient x input; absolute channel sum, Gaussian and window normalization and context rule as AG |

RNA tracks, geometry and chromosome-edge padding are explicit in
`workflow/scripts/scoring/{tracks,annotation,geometry,sequence}.py`.
Permutation centers between enhancer midpoint and gene-body midpoint, or on
the enhancer for the placement control. It requires exon boundaries and the
enhancer midpoint to be at least 5 kb inside context. AG adaptively selects
131,072/262,144/524,288/1,048,576 bp. Fixed-window controls prefilter to the
historical 512 kb reachable cohort. Gradients use dual gene-edge windows
with 5 kb padding, with gene-centered fallback for long genes; each eligible
window is normalized separately before averaging.

K562 AG permutation uses unstranded track 571. Historical heldout raw files
contain custom strand-selected RNA tracks. The paper builder selects only
the configured unstranded track from `track_mean_lfcs`; preserve this selection
and its six-decimal serialization. Scored zeros remain valid. For Figure 1,
the benchmark retains every valid tested link and assigns zero to each
predictor that could not score it.
Status and count fields distinguish imputed zeros from computed zeros.
Figure 2b uses a separate shared-eligibility cohort.

Cerberus preserves the frozen library -> experiment -> assay/strand category
aggregation. WTC11 permutation uses the sum of tracks 3878 and 3879 from
ENCSR450EXF. WTC11 gradients retain both ENCSR450EXF and ENCSR673UKZ.
RNA inverse transform is `((y+1)^2-1)/scale`,
with scale 0.3. Checkpoint files f0c0-f7c0, parameters, download URLs/checksums
and inspected Baskerville source hashes are recorded in `resources/reference/scoring/`.
These manuscript categories are preset data (`cerberus/prepare.py`
`MANUSCRIPT_CELLS`) and equal the general category rule for the five
descriptions, apart from the WTC11 permutation restriction. User cohorts
apply that rule to `cerberus_rna_tracks.tsv`, the ENCODE RNA-seq tracks of
the human head built by `build_cerberus_track_table.py` (provenance in
`cerberus_rna_tracks.provenance.json`).

The AG2 requests, arms and post-call steps are specified in
[scoring new data](scoring_new_data.md#alphagenome-2). The deposited AG2 scores
(`alphagenome2_crispri_scores_v1`) are frozen research Task 15 outputs; their
settings are the `alphagenome2` presets of `config/scoring/runs.yaml`, which a
user cohort can repeat with its own API key. No AG2 call is part of a
manuscript route.

## Execution routes

```bash
# CPU input preparation from released observations.
snakemake -s workflow/Snakefile -c1 scoring_prepare_inputs
# Inspect a GPU route without running it.
snakemake -s workflow/Snakefile -n inference_scoring_primary
# Cerberus CPU preparation, then an explicitly requested GPU pilot.
snakemake -s workflow/Snakefile -c1 scoring_prepare_cerberus
snakemake -s workflow/Snakefile -n inference_cerberus_pilot
```

Cerberus GPU rules run `software.cerberus_command` when set, otherwise
`software.inference_python`; the validated Cerberus runtime (torch
2.11.0+cu128 in an Apptainer image) is recorded in
[workflow/envs/cerberus.md](../workflow/envs/cerberus.md).
Use a scheduler profile or allocation suitable for each GPU route. Rule
resources describe 64 GB host memory and four hours; full 1 Mb AG gradients
require the historically validated H200 class. On H200 subsets, these
adapters reproduced the released scores within float32/bf16 rounding
([GPU parity](reviews/gpu_parity_20261202.md)); H100 and the user cohort
routes are untested. The environment specifications record existing
versions; fresh installation has not been tested.

AG resumes bind input, checkpoint and scorer code hashes. The FASTA uses its
index hash, size and mtime because rehashing a complete genome on every
restart is costly. Legacy sequential shuffles depend on input/group order.
Resumes containing pre-permutation failed groups are refused because their
consumed RNG state cannot be inferred safely. Cerberus stores complete work
units transactionally in SQLite; pilot and production stores are separate,
and production requires a completed pilot with matching code/config signature.

## Implementation provenance and validation

AlphaGenome uses `alphagenome-pytorch` revision
`0f1bd2e78948d30aa2511cdf98a2b14f53c9c2d1`; the research exon-index patch is
archived in `workflow/envs/patches/` and is unnecessary for the repository's
own annotation code. Cerberus uses Baskerville revision
`7d4973ea33d9ecd39a4c3c7b8afd747bd5e6dd61` with frozen source hashes.
No unrelated research options are retained; removed flags are listed in the
scorer module docstrings. New weights, precision, augmentations or track
selection define a new score release.

CPU stub models check reductions against independent analytic calculations.
`verify_saved_outputs.py` additionally reconstructs historical pair inputs,
windows, eligibility, category selection and frozen shuffles. Its source map
requires the research workspace and is never used by paper or inference
rules. CPU geometry checks cannot establish numerical network parity; the
GPU subset comparison is in [GPU parity](reviews/gpu_parity_20261202.md). Historical comparison reports
are indexed under [release maintenance](maintenance.md).

## Regeneration boundaries

New inference writes separate outputs; adopting them requires the same downstream comparisons used
for the current release.

| Changed input or definition | Outputs requiring regeneration |
|---|---|
| CRISPRi sequence window, annotation mask, track, checkpoint or shuffle implementation | Affected pair-level scores, then cohort statistics and Figures 1/S1 or 2b/c/S2a; a changed sequential seed stream can affect later pairs as well |
| Sequence-edit allele construction or model settings | Affected model/study native profiles and member sums, then construct effects and Figure 1e-i |
| Native-profile inverse transform, strand mapping or indel readout alignment | Re-reduce complete saved profiles if available; the released verification crops cover a subset, so otherwise regenerate affected predictions |
| SWAP-seq replicate exclusions or design weights | Construct aggregation and downstream statistics/figures; existing construct predictions remain usable |
| Ablation mask, reference realization or focal permutation settings | Affected condition scores and downstream Figure 2d/S2 statistics; retain the exact pair order for sequential seeds |
| MPRA reporter architecture, endogenous background or exon readout | Affected construct predictions, fitted parameters, residuals and reconstructions; changes to fitting alone require downstream recomputation only |
| CTCF cassette DNA or corrected RNA mask | Affected condition/readout predictions, then their normalized comparisons; the promoter-label bug found in the new builder was fixed before inference and does not invalidate archived outputs |
| Contact logarithm interpretation | Reinterpret Figure 2l/S4b ratios from existing raw readouts; Figure 2n's raw differences do not require GPU rescoring |
| Simulation geometry or physical parameters | Affected trajectories and summaries; a display/summary change alone can reuse trajectory readouts |

Changing eligibility, estimators or uncertainty definitions requires new
downstream results with explicit labels, not adjustment to force agreement with
the frozen tables. Historical source versions that cannot be established remain
limitations even when current preparation reproduces sequence hashes exactly.
