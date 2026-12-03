# GPU parity of the AG1 and Cerberus adapters

Review of 2026-12-02. Every tested GPU adapter in snapshot `197f597` (`main`)
reproduces the released research scores within the tolerances fixed before
inference. Most values are bit-identical. The tested adapters are AG1
RNA-gradient, AG1 permutation, Cerberus gradient and permutation, and the AG1
and Cerberus sequence-edit profile routes. All categorical, eligibility and
status fields agree exactly. AG2, Borzoi and Enformer were not tested here,
and the user cohort and edit-set routes added afterwards were not run on GPU.

## Results

| Adapter | Subset | Rows | Categorical fields | Score field | Max abs diff | Max rel diff | Bit-identical | Pearson | Tolerance | Verdict |
|---|---|---:|---|---|---:|---:|---:|---:|---|---|
| AG1 RNA-gradient, dual 1 Mb | 50 K562 genes, all pairs | 777 | row set, `is_within_context`, `score_window`, status: exact | `normalized_score` | 4.2e-6 | 1.3e-7 | 762/777 | 1.0 | rel 1e-4 | Pass |
| | | | | `raw_score` | 2.3e-10 | 1.3e-7 | 762/777 | 1.0 | rel 1e-4 | Pass |
| | | | | `mean_abs_gradient` | 0 | 0 | 777/777 | 1.0 | rel 1e-4 | Pass |
| AG1 permutation, midpoint adaptive | First 200 window groups plus 5 rows with no fitting context | 205 | row set, row order, `context_window`, `n_permutations`, `is_within_context`, `failure_reason`, track: exact | `mean_lfc` | 9.5e-7 | 3.5e-3 (near-zero value) | 183/205 | 1.0 | abs 1e-5 | Pass |
| | | | | `std_lfc` | 9.4e-8 | 1.4e-7 | 203/205 | 1.0 | abs 1e-5 | Pass |
| Cerberus gradient | Repository pilot: 32 primary K562 pairs and 8 per held-out cohort | 64 (60 scored) | row set, `n_checkpoints` (8), `score_window`, `context_window`, status: exact | `normalized_score` | 2.5e-4 | 2.3e-6 | 7/60 | 1.0 | rel 1e-3 | Pass |
| | | | | `raw_score` | 0 | 0 | 60/60 | 1.0 | rel 1e-3 | Pass |
| | | | | `mean_abs_gradient` | 1.9e-10 | 2.3e-6 | 7/60 | 1.0 | rel 1e-3 | Pass |
| Cerberus permutation | Same pilot | 64 (60 scored) | row set, `n_checkpoints`, `n_permutations` (10), `context_window`, status: exact | `mean_lfc`, `std_lfc` | 0 | 0 | 60/60 | 1.0 | abs max(1e-4, 1e-3 x ref) | Pass |
| AG1 sequence edits | 3 Variant-EFFECTS and 3 SWAP-seq constructs; 1 checkpoint x 2 orientations x CAGE/RNA | 24 | eligibility, observed, TSS deletion, mask bp, sequence IDs: exact | ref/alt member sums | 0 | 0 | 24/24 | 1.0 | rel 1e-4 | Pass |
| Cerberus sequence edits | Same constructs; 8 checkpoints x 2 orientations x CAGE/RNA | 192 | Same as AG1: exact | ref/alt member sums | 0 | 0 | 192/192 | 1.0 | rel 1e-3 | Pass |

Unscored rows compare as missing on both sides: 4 Cerberus pilot rows,
174 out-of-context gradient rows and 5 permutation rows with no fitting
context. AG1 unscored rows are 0 on both sides, as the route sets
`nan_out_of_context: false`.

The non-identical AG1 values sit at the float32 rounding level. In the
gradient, 15 single-window or `both` rows differ only in the Gaussian sum,
and every window mean is exact. In the permutation, 22 rows across all four
context tiers differ by 1e-21 to 9.5e-7, below the research repeat floor.

The Cerberus pilot `raw_score` and permutation values are bit-identical. The
window-mean denominator differs by a median relative 1.8e-8. The repository and
the frozen Task 14 scorer compute that mean identically (float64 over float32
attributions), so the difference comes from bf16 backward-pass
nondeterminism, or from the research production GPU, at positions far from
the element.

## Inputs and subset choice

| Check | Result |
|---|---|
| Snapshot `scoring_prepare_inputs` vs research `data/CRISPRi/K562_pairs_input.tsv` | Byte-identical (sha256 `f5629dbb...`) |
| AG1 permutation group order | The released table's row order equals the repository scorer order for all 10,353 rows (rows with no fitting context first, then first-occurrence window groups) |
| AG1 permutation subset | Rows of the first 200 groups, which form a prefix of the legacy sequential seed stream; rows with no fitting context draw no seeds. Contexts: 83 x 1 Mb, 54 x 512 kb, 40 x 256 kb, 23 x 128 kb |
| AG1 gradient subset | 50 genes stratified by released `score_window`, including CCDC26 (longer than 1 Mb, gene-centred fallback, out of context) and one missing-annotation row |
| Snapshot `scoring_prepare_cerberus` vs research Task 14 r1 prepared inputs | Pair rows, windows, permutation starts, pilot selection and all 101,540 frozen shuffles (seed and alternate hash) identical for all 5 cohorts |
| Sequence-edit inputs, `prepare_inference.py --compare-associations` | Exact sequence hashes and geometry for `{ve,swap}_{ag,cerberus}` (constructs from `selected_constructs.json`) |

Both permutation-bearing GPU jobs were preempted after 7 min and resumed. The
AG1 resume skipped 55 checkpointed pairs and their seed draws, and still
matched the released row order and shuffles. The Cerberus resume used the
SQLite unit store.

## Environment and identities

| Item | Value |
|---|---|
| AG1 interpreter | The research AlphaGenome conda environment: Python 3.12.13, torch 2.5.1+cu124, cuDNN 9.1.0, numpy 2.4.3, pandas 2.3.3, safetensors 0.7.0 |
| alphagenome-pytorch | Editable install, `0.3.1.dev12+g0f1bd2e78.d20260928`; HEAD `0f1bd2e78948d30aa2511cdf98a2b14f53c9c2d1` as pinned. The only modification is uncommitted `variant_scoring/annotations.py`, whose diff body equals `workflow/envs/patches/alphagenome-pytorch_0f1bd2e_exon-index.patch`. Model code is unmodified; default dtype policy is full float32 |
| Cerberus interpreter | The runtime in [workflow/envs/cerberus.md](../../workflow/envs/cerberus.md): venv inside `pytorch_2.11.0_cu128.sif` (Apptainer, staged to `$L_SCRATCH_JOB`), Python 3.12.3, torch 2.11.0+cu128, numpy 2.5.4, pandas 3.0.6; bf16 mixed precision |
| Baskerville | Clean checkout at `7d4973ea33d9ecd39a4c3c7b8afd747bd5e6dd61`; `seqnn.py`, `dataset.py`, `blocks.py`, `layers.py` match `cerberus_source_hashes.json` |
| AG1 weights | `model_all_folds.safetensors` sha256 `8c1cde57...95` = `runs.yaml` pin |
| Cerberus weights | f0c0-f7c0 `model_best.pth` and `params.json` match `cerberus_download_manifest.json` |
| Hardware | All GPU allocations ran on NVIDIA H200 141 GB, driver 550.163.01 |
| Thread settings | `OMP_NUM_THREADS=1` as in the repository rules; research used 2 |

## Jobs

| Job ID | Resources | Contents | Allocations (elapsed) | Status |
|---|---|---|---|---|
| 54407520 | owners; 1 GPU `GPU_MEM:141GB`; 2 CPU; 64G; 1 h | AG1 gradient | 7:00 | Completed, 0:0 |
| 54407519 | owners; 1 GPU `GPU_GEN:HPR`; 2 CPU; 64G; 1.5 h | AG1 permutation, then `ve_ag`/`swap_ag` profiles | 7:43 preempted; 15:49 | Completed, 0:0, 1 restart |
| 54407518 | owners; 1 GPU `GPU_GEN:HPR`; 2 CPU; 64G; 1.5 h | Cerberus pilot, then `ve_cerberus`/`swap_cerberus` profiles | 7:43 preempted; 14:26 | Completed, 0:0, 1 restart |
| 54412390 | engreitz; CPU; 2 CPU; 16G; 1 h; `afterany` on the two above | sacct record, profile reduction, comparisons | 6:33 | Completed, 0:0 |

GPU time used was 52.7 min (0.88 GPU-h). All jobs used a self-requeue
template with a restart cap of 3. The submitted scripts, logs, tolerance
notes and per-row comparison tables (`comparison/*_rows.tsv.gz`) are outside
the repository, in the reviewer's `$SCRATCH/smb_parity/` working directory.

Pilot technical checks passed. The chain-rule error was 0. Finite-difference
relative errors were 0.3-1.6% against the 20% limit. Unchanged-sequence
permutation controls gave zero LFC. Sequence-edit identity repeats passed for
every checkpoint. Cerberus peak host RSS was 17.2 GB and AG1 peak was 4.8 GB.

## Tolerances

Tolerances were fixed before submission. AG1 is float32 on both sides, and
research reruns were byte-identical, so gradient scores use relative 1e-4.
Permutation uses absolute 1e-5, between the float32 repeat floor (6.9e-8 to
1.9e-6) and the 1e-4 to 1e-3 shift that a seed divergence causes. Cerberus
runs in bf16, and research pilot and production overlapped within 3e-5
relative, so Cerberus scores use relative 1e-3.

## Findings for the repository

- No adapter code defect was found. The resume paths for AG1 permutation and
  the Cerberus pilot were exercised by real preemption.
- At `197f597` Cerberus had no reproducible runtime recipe: the parity runs
  called the container directly because `software.inference_python` cannot
  express a container invocation, and `workflow/envs/cerberus.md` was cited
  but missing. Branch `new_data_benchmarking_and_AG2_code` adds
  `workflow/envs/cerberus.md` and `software.cerberus_command`.
- The docs stating that GPU execution of these adapters was untested now
  point to this review.

## Code changes after the snapshot

Branch `new_data_benchmarking_and_AG2_code` edits files these adapters load:
`scoring/cerberus/prepare.py`, the cohort-cell lookup in `cerberus_score.py`,
the grouping helpers that `scoring/alphagenome/permutation.py` now imports
from `scoring/permutation_groups.py`, and `sequence_edits/{prepare_inference,reduce_profiles}.py`.
The GPU jobs were not repeated on the branch. Its CPU evidence is:

- the manuscript Cerberus `run_config.json` and all 19 prepared outputs are byte-identical;
- the manuscript sequence-edit preparation is byte-identical for all 8 study/model datasets;
- `tests/expected/scoring/shuffle_vectors.tsv` and the manuscript job records are unchanged;
- the cohort-cell lookup returns the frozen scorer's key for all 5 manuscript cohorts.

Scorer provenance hashes cover these files, so an inference store written at
`197f597` refuses to resume under the branch.

## Limits

- Subsets cover 777 of 10,353 gradient rows, 205 permutation rows, the
  64-pair Cerberus pilot and 6 sequence-edit constructs. The permutation
  subset is the stream prefix; later groups depend on the same
  stream and were not replayed.
- Per-shuffle AG1 values are absent from both the released table and the
  research source. Only `mean_lfc` and `std_lfc` were compared, and
  `std_lfc` constrains the shuffle spread.
- The Cerberus comparison covers the repository pilot cohorts (no held-out
  K562); production mode itself was not run.
- Every allocation ran on H200, so H100 parity was not observed. The research
  GPU SKU per production row is not recorded.
