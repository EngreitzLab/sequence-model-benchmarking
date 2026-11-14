# CTCF and scorer migration review

Review date: 2026-11-13. Scope: v16 methods M2/M3/M10, Figure 2j-n,
and the selected `supplementary/S_4/draft_s4.svg` composition. All research
inputs and dependency checkouts were read-only. No inference, GPU job,
full simulation, install, commit or push was performed.

## Verified downstream contracts

| Contract | Evidence |
|---|---|
| P/E cassettes face inward; I is divergent | 252/252 reconstructed cassette scans passed JASPAR MA0139.1, score >=0.8; all 88 selected simulation geometries have matching barrier legs |
| Human RNA uses the nominated promoter | All 204 mask checks pass; GENCODE v46 transcripts within 500 bp of nominated TSS, overlapping exons counted once; tracks 119/390 match target strand |
| Contact pixels include every overlapped bin | All 320 human enhancer/promoter interval mappings pass at 2,048 bp; Car2 scorer means equal recomputed float32 block means |
| Human RNA normalization precedes averaging | 160 locus/background/architecture rows; each divided by its matched no-cassette sum; n=10 means and sample-SD/sqrt(10) SEM |
| Contact quantities stay distinct | Fig2n is condition-minus-control mean log enrichment; Fig2l/S4b use exp of that difference under the historical natural-log inference; simulation B/B0 is bridged-time FC and Q/Q0 is an expression proxy |
| Selected S4 uses Car2 occupancy profiles | Eight 8,192-bin raw, aligned and signed difference profiles match the selected draft exactly; mouse profiles do not establish human occupancy |
| Simulation summaries use trajectories | Five independent seeds per geometry; pool counts before ratios, bootstrap 5,000 trajectory samples and share baseline resamples |

`results/ctcf/reference_comparison/reference_comparison.json` records the
comparison against frozen research figure tables. Fig2k and Fig2l AG values
match exactly; Fig2m/n means match exactly; all S4 human RNA/contact and
simulation point estimates/intervals agree within 3.6e-15. S4a arrays agree
exactly. Frozen tables are comparisons, never analysis inputs.

The seven downstream Snakemake steps completed in 21 seconds with one CPU.
The scientific checker now exits nonzero on failed contracts; the inherited
checker previously only wrote failure counts. The independent simulator smoke reproduced 202,000 updates each for Car2
and CCND2, both thresholds, matching released counts and onset counts exactly
(`results/ctcf/simulator/independent_smoke/smoke.json`).

## Sources and provenance

`config/release/ctcf.yaml` maps each released file to the source build/run.
Car2 uses `foldes_recapitulation/build_1Mb`, CE1 deletion baseline and track 26.
Human inputs use `foldes_exp_inward_2026-11-05` plus
`foldes_exp_promoter_exons_2026-11-10`; the earlier outward-cassette human
build is excluded. Car2 simulation uses the first production run's Car2 rows;
human simulation uses the inward-cassette production run. SYT10's scrubbed
and native backgrounds are identical because no eligible scrub targets occur.

AlphaGenome weights are the all-folds checkpoint, SHA-256
`8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595`.
The inspected port revision is `0f1bd2e78948d30aa2511cdf98a2b14f53c9c2d1`.
The dependency's exon-index patch is archived under `workflow/envs/patches/`;
the repository scorer computes exon unions independently and does not require
that patch. Run-time provenance cannot prove that every historical run used
the currently inspected source revision; historical sidecars retain that limit.

## CRISPRi scorer review

The shared geometry reproduces the historical input tables and saved context
eligibility without a model. Existing reports in `results/scoring/verification/`
show exact rebuilt input hashes, zero AG placement/eligibility mismatches,
zero Cerberus geometry/track mismatches and zero differences across 117,640
frozen Cerberus shuffles. The AG shuffle comparison covers 2,000 random
function-equivalence trials plus 500 sampled realized shuffles. A historical
June rerun matches all 9,710 jointly scored permutation values within 1e-6
(maximum absolute difference 6.93e-8); this is historical evidence, not a GPU
validation of the migrated driver.

Raw heldout AG permutation files contain strand-selected custom RNA tracks.
The downstream benchmark extracts the configured unstranded per-track LFC
(573/577/566/586), consistent with v16. The existing figure calculation is
preserved, per user instruction. Serialized per-track values have six-decimal
precision; regenerated single-track floats must not silently replace them.

The inherited CPU stub test compared an LFC near 4e-4 to double precision
while the scorer subtracts float32 log2 signals near 12. Its relative-only
bound was smaller than ordinary float32 cancellation error. The test retains
the independent double-precision expected value and now uses an explicit
ULP bound for this scale; scientific reductions are unchanged.

Resume settings now bind input bytes, checkpoint SHA-256, reference-index
bytes/reference stat and scorer code. AG permutation refuses resumes containing
failed groups whose historical seed consumption cannot be reconstructed.
Cerberus preparation requires eight distinct checkpoints and respects explicit
thread settings. GPU execution remains untested in this migration.

## Limitations and remaining work

Car2 P/E cassette sequences and placements are documented approximations;
reporter tags are omitted and native Car2 RNA is the model target. Car2 observed
bars are digitized normalized reporter values. Human contact is HCT116 proxy
track 2, not a K562 measurement. Contact FC conversion assumes natural logs;
raw log-enrichment differences remain available. Insertions alter genomic
distance and therefore the contact head's distance normalization.

Simulation uncertainty is Monte Carlo trajectory uncertainty only. The model
omits human endogenous barriers and competing enhancers, so native/scrubbed
aliases share geometry. It has no calibrated conversion to spatial contact
probability or transcript abundance. Full simulations were not rerun.

The downstream, selected figure renderers and comparisons are complete.
All 169 CTCF 1 Mb inputs were reconstructed exactly from reference FASTAs plus
compact released alternate edit strings (160 human, nine Car2). Independent
cross-review caught a human promoter-mask label collision in the new preparer;
the corrected masks now have the distinct `target_promoter_exon_union` name,
and a regression test retains both full-gene and promoter-associated masks.
Human/car2 RNA, Car2 ChIP and both contact metadata preflights pass without
loading weights. Opt-in Snakemake inference routes and named CPU preparation
targets are present. The 28 CTCF/scoring tests passed, with a separate additional test confirming
that changed explicit-forward weights are rejected before model loading. Black was unavailable
in the mandated environment; no installation or interpreter substitution
was performed.

The source [AlphaGenome1 paper](https://storage.googleapis.com/deepmind-media/papers/alphagenome.pdf)
and [official AG1 metadata documentation](https://google-deepmind-alphagenome.readthedocs-hosted.com/exploring_model_metadata.html)
describe log-fold contact enrichment relative to a distance expectation.
[Orca source documentation](https://jzhoulab.github.io/orca-docs/_modules/orca_models.html)
uses exponentiation of logged expectations. These support the historical
natural-log inference without directly proving AlphaGenome1's training log
base. `log_base_verified: false` is explicit in the benchmark configuration.
Changing this interpretation would affect Fig2l and S4b contact FC; Fig2n's
model-unit differences remain available. This applies to the pinned AG1
checkpoint, not a later model's linear observed/expected output contract.


The final CPU named targets `scoring_prepare_inputs`, `ctcf_prepare_inputs`,
`ctcf_compare_reference` and `ctcf_figure_s4` completed successfully. The five
released scorer input routes retain exactly the original required columns
and row order (10,356 K562; 68/396/75/1,921 heldout rows), recorded in
`results/scoring/verification/released_input_routes.json`. Heldout K562 is
excluded from the released heldout benchmark and from new inference routes;
it remains only in the historical six-cohort verification evidence.
Named `inference_scoring_primary` and `inference_ctcf` dry-runs resolve the
expected GPU jobs without executing them. Independent MPRA and ablation code
reviews are in adjacent `cross_review_*.md` files.
