# Ablation analysis scripts

`infer.py` provides CPU preparation checks and optional GPU rescoring from
`ablations_inference_designs_v1`. The release retains the exact original pair
order, masks and compact recipes; `stage_ablation_designs.py` stages them as
deduplicated gzip files. No research checkout is imported at runtime.

```bash
python workflow/scripts/release/stage_ablation_designs.py
python workflow/scripts/ablations/infer.py \
  --designs results/release/ablations_inference_designs_v1 \
  --family regional --condition enhancer_b0 --fasta "$HG38_FASTA" \
  --annotation "$GENCODE_V46" --metadata "$HUMAN_TRACK_METADATA" \
  --output results/ablations/preparation_checks/regional/enhancer_b0/checks.json --prepare-only
snakemake -s workflow/Snakefile --cores 1 --dry-run inference_ablations
```

Actual `inference_ablations` execution requires GPU allocations. It is outside
the paper targets. Each condition has a required CPU prefix check before
scoring; CPU checks export DNA hashes and seeds without prediction values.
Checks with zero archived DNA hashes are labeled smoke checks. Historical
composition runs did not save those hashes, while stable runs did.

The prefix check requires every selected pair exactly once and at least one
scored sequence. Structural exclusions such as `no_perturbation_intervals`
must match archived expectations; construction failures cannot pass.

Before model loading, a separate rule binds checkpoint content, code and
scientific inputs in `scores.tsv.resume.json`. Changed identities and
preexisting outputs without an identity are rejected. Stable-pair runs may
resume matching partial checkpoints. Partial legacy-sequential runs are
refused because the frozen interval-reference engine cannot safely replay
their RNG stream. Start a new output path and complete those runs without
partial resume. This guard does not establish that frozen historical values
are incorrect. The four-condition review plan is
[round2_clean_rescoring.md](../../../docs/reviews/round2_clean_rescoring.md).

Raw run sidecars and all collected labels, geometry/conditions and metadata
are declared workflow files. Missing collected companions rerun collection.
The collector retains per-condition identities and rejects mixed checkpoint,
reference, design or adapter identities. Engine closures may differ between
the historical and round-4 composition conditions. Engine routes use
`software.inference_python`; collection uses the CPU analysis interpreter.

`legacy/standard/engine.py` is the frozen round-6 regional/feature engine;
`legacy/composition/engine.py` is the round-4 composition extension. Each
retains only the imported common helpers: annotation, checkpoints, constants,
models, neighborhood geometry, pair loading, prediction targets, sequence
padding and tracks. Including package initializers, there are 22 pinned source
files. Imports are package-relative; numerical functions are unchanged.
`config/scoring/ablations_implementation_sources.json` records source hashes.
Run with `PYTHONDONTWRITEBYTECODE=1`.

Statistics for Figure 2d and Supplementary Figure S2b-g. Definitions,
inputs, commands, provenance and limitations are in
[docs/benchmarks/ablations.md](../../../docs/benchmarks/ablations.md).

| Script | Step |
|---|---|
| `ablation_io.py` | Readers, linear percent decrease, relative AUPRC decrease, translated contrasts, NumPy gene bootstrap of class means |
| `regional.py` | `prepare`: 9,512-pair cohort, mask disjointness/exon-protection/seed checks, AUPRC input. `summarize`: 2d, S2b, S2c tables |
| `feature.py` | `prepare`: 12 feature/range cohorts with native, actual and four translated controls. `summarize`: S2d contrasts and intervals, S2e Spearman |
| `composition.py` | `prepare`: 9,514-pair common cohort over 34 runs. `summarize`: S2f changes and intervals, S2g Spearman |
| `auprc_bootstrap.R` | Vendored CRISPR_comparison AUPRC for every `score__*` column, means of `rna__*` columns, optional paired target-gene bootstrap per group |

Inputs are the release artifacts `ablations_{regional,feature,composition}_k562_v1`.
Outputs go to `results/ablations/{regional,feature,composition}/` with
`provenance.json`. Rules: `workflow/rules/ablations.smk`. Configuration:
`config/benchmarks/ablations.yaml`.
