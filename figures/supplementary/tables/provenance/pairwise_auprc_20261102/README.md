# Pairwise AUPRC tables

This is the historical November 2 analysis. Its table numbers, source paths
and commands describe that snapshot, not the current manuscript. Current
tables and portable commands are documented in [the table guide](../../README.md).
Historical Tables S5 and S6 contain the comparisons for the former
`figure_1_cerb` cohorts.

| Table | Cohort | Predictors | Comparisons |
|---|---|---:|---:|
| Former S5 (`Table_S5_K562_pairwise_AUPRC.xlsx`) | K562 shared-all; all distances and each Figure 1c distance bin | 9 | 144 |
| Former S6 (`Table_S6_heldout_pairwise_AUPRC.xlsx`) | Held-out shared-all; GM12878, HCT116, Jurkat and WTC11 pooled | 7 | 21 |

Each workbook has one worksheet and an identical TSV export. Headers occupy
row 1; all cells are text, matching Tables S1-S4. `legends.tsv` provides the
table legends and column definitions. Positive differences favor predictor A.

## Inputs and method

Inputs are the frozen `metric_input.tsv` files under
`figure_1_cerb/analysis/task14_cerberus/primary/{all,0_20kb,20_100kb,100kb_1mb}/`
and `figure_1_cerb/analysis/task14_cerberus/heldout/`, relative to the figures
root. Each comparison uses the full shared-all cohort for its distance group.
Held-out links retain their `direct_vs_indirect_negative` case weights.

`compute_pairwise.R` loads the vendored CRISPR_comparison metric functions.
It uses primary trapezoidal AUPRC, 10,000 paired link-bootstrap resamples per
group, seed 42, and fixed predictions. It calculates each difference within
each draw before computing its pointwise 95% percentile interval. Two-sided
P values invert percentile intervals using Figure 1's existing implementation.
No multiple-testing correction is applied. This bootstrap does not account
for dependence among links sharing a gene or element.

K562 draws are computed for all nine predictors. Held-out draws are reused
from `figure_1_cerb/analysis/heldout_pvalues_20261029/paired_bootstrap.rds`.
The reused R object is matched to the complete current input, including weights.
The code also compares existing K562 draws and all 14 previously reported
contrasts. Each group's point estimates and marginal confidence intervals
must match Figure 1 within 1e-12.

`P value (unadjusted)` stores the numerical value with a lower reporting limit
of 0.0001. `Below P-value resolution` identifies values below that limit;
`P value display` records these as `<0.0001`. Zero is never reported as a
P value. The intervals describe AUPRC differences, not individual predictors.

## Reproduction

Run within a CPU allocation from the workspace root:

```bash
export R_LIBS_USER="$GROUP_HOME/software/skpritch/task11_r_library"
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
TABLE_PROVENANCE=sp_analysis/sp_AlphaGenome/figures/supplementary/tables/provenance/pairwise_auprc_20261102
"$SCRATCH/miniforge3/envs/alphagenome/bin/Rscript" --vanilla "$TABLE_PROVENANCE/compute_pairwise.R" --pilot
"$SCRATCH/miniforge3/envs/alphagenome/bin/Rscript" --vanilla "$TABLE_PROVENANCE/compute_pairwise.R"
"$SCRATCH/miniforge3/envs/alphagenome/bin/python" -B "$TABLE_PROVENANCE/package_tables.py"
```

The production command reuses completed local K562 R objects when their
inputs and draw counts match. It writes results only within this provenance
directory. Packaging writes the S5/S6 TSV and XLSX files. Python's standard
library writes XLSX files using the Table S1 styles; no additional dependency
is required. The existing figure source tables and Tables S1-S4 are checked
against their pre-run SHA256 hashes. `inputs_before.json` retains those hashes;
`manifest.json` records validation and output hashes.

## Run log

| Round | Allocation | Resources | Work | Record |
|---|---|---|---|---|
| 1, 2026-11-02 | Existing SLURM allocation 50684028, sh04-16n26 | 2 CPUs used within a 4-CPU, 16-GB allocation; no GPU | Pilot, complete K562 draws and contrasts, held-out reuse, table export | `pilot.log`, `run.log`, `execution.tsv`, `manifest.json` |

`execution.tsv` records elapsed time per cohort. No job was submitted or
cancelled for these tables. Additional documentation edits are listed in
`reference_punch_list.json` for author approval.
