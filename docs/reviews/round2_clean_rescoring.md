# Round-2 clean rescoring proposal

This proposal is inactive. On 2026-11-14 the author chose to preserve the frozen
results and document the resume limitation. No GPU allocation or inference was
launched. The commands below remain a reference if that decision is revisited;
they are not an approved execution plan.

The frozen legacy interval-reference scorer consumes an extra master RNG
draw for its reference shuffle but skips only focal draws when resuming
completed groups. The four original centered-dinucleotide runs have retained
partial-resume logs. Their exact source revision and DNA/RNG hashes are
unavailable, so the historical realizations cannot be reconstructed from
those logs alone. New guarded inference refuses partial legacy resumes.

## Selected outputs

Run from the repository root. This dry-run selects only the four raw score
outputs and their required CPU preparation/identity steps:

```bash
snakemake -s workflow/Snakefile --cores 1 --dry-run \
  "$PWD/results/inference/ablations/composition/centered_dinucleotide_25/scores.tsv" \
  "$PWD/results/inference/ablations/composition/centered_dinucleotide_50/scores.tsv" \
  "$PWD/results/inference/ablations/composition/centered_dinucleotide_75/scores.tsv" \
  "$PWD/results/inference/ablations/composition/centered_dinucleotide_100/scores.tsv"
```

The staged original pair order and interval masks are used. The pinned
round-6 engine supplies the legacy-sequential, seed-42, midpoint-adaptive,
single-track-571 method with ten focal 2 kb dinucleotide shuffles.
This defines a new clean run; it does not claim exact replay of an unknown
historical source revision.

The dry-run completed successfully and selected exactly 12 jobs: four CPU
prefix checks, four identity bindings and four GPU scoring rules. No
collection, bootstrap or figure rule was selected. The captured output is
`results/coordination/round2_clean_dry_run.log`.

## Resource proposal

| Setting | Proposed value | Evidence |
|---|---|---|
| Allocations | One independent allocation per condition | A partial legacy checkpoint cannot safely resume |
| GPU | One Hopper GPU, `GPU_GEN:HPR` | Current `sh_node_feat` lists this feature; the permutation runbook records better Hopper throughput |
| CPU and RAM | Two CPUs, 64 GB host RAM | Current permutation runbook and the original Task 5 validated resource tier |
| Partition and wall time | `gpu`, 24 hours per condition | Current `scontrol` reports `PreemptMode=OFF` and a two-day maximum; the original 75% run's retained segment took 16:36:30 after earlier work |
| Recovery | No automatic requeue or partial resume | A stopped run needs a new output path and a clean restart |

Twenty-four hours is a planning request, not a measured clean-run duration.
Four allocations would request up to 96 GPU-hours. The original round-2
execution doc records 18-hour allocations with `GPU_MEM:80GB` and 64 GB RAM;
later resumed segments are not valid timings for a complete clean run.
For example, final retained 25%, 50% and 100% segments lasted 1:03:25,
2:41:38 and 1:48:21 because earlier work had already completed.

The non-preemptible allocation proposal departs from the default four-hour
`owners` self-requeue protocol. It requires explicit approval before any
submission. The source engine remains unchanged.

## Direct scoring command

After approval, execute one condition per approved GPU allocation, selecting
`fraction=25`, `50`, `75` or `100`. Use a fresh output path; existing legacy
partials are deliberately rejected. These author-side input paths match the
current local configuration.

```bash
fraction=25
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
export PYTHONDONTWRITEBYTECODE=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
/scratch/users/skpritch/miniforge3/envs/alphagenome/bin/python -B \
  workflow/scripts/ablations/infer.py \
  --designs results/release/ablations_inference_designs_v1 \
  --family composition --condition "centered_dinucleotide_${fraction}" \
  --fasta /oak/stanford/groups/engreitz/Users/skpritch/sp_analysis/data/hg38/hg38.fa \
  --annotation /oak/stanford/groups/engreitz/Users/skpritch/sp_analysis/data/hg38/gencode.v46.annotation.parquet \
  --metadata /oak/stanford/groups/engreitz/Users/skpritch/sp_analysis/data/hg38/track_metadata_human.parquet \
  --checkpoint /oak/stanford/groups/engreitz/Users/skpritch/model_all_folds.safetensors \
  --checkpoint-sha256 8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595 \
  --output "results/inference/ablations/composition/centered_dinucleotide_${fraction}/scores.tsv"
```

The rule-based route also requires the CPU prefix check and writes its
provenance. Review the dry-run before choosing a scheduler executor. Do not
run the scoring command on a login node or in the current CPU-only allocation.

Any accepted new predictions require a separate comparison with the frozen
pair coverage and values. Updating publication inputs then requires explicit
author approval, rebuilding the composition cohort and its bootstrap, and
updating affected S2f/g tables and panels. Historical protected outputs are
not overwritten by this plan.
