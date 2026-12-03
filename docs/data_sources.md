# Data sources

[resources/manifest.tsv](../resources/manifest.tsv) identifies individual artifact
files by ID, version, SHA-256 and size. `staging_source` records the author-side
source relative to the research root. The data deposit has reserved DOI
[10.5281/zenodo.24738764](https://doi.org/10.5281/zenodo.24738764). The author
confirmed on 2026-12-01 that it remains a draft, so public downloads are not
yet available. This identifier is for data, not the manuscript or software.

| Analysis | Starting inputs | Comparison references |
|---|---|---|
| CRISPRi | Experimental labels and direct-effect weights, pair-level scores, features and context comparisons | Figure 1/S1 metrics; Figure 2b/c and S2a tables |
| Sequence edits | Observed PPIF effects, design/replicate records and construct-level model predictions | Corrected Figure 1e-i and S5c/d tables |
| Ablations | Pair/condition/replicate scores, experimental labels and mask geometry | Figure 2d and S2b-g tables |
| MPRA | Experimental observations and per-construct reporter/endogenous predictions before alignment and fitting | Figure 2e-i, S3a-q and AG2 S5e-l parameters and reconstructions |
| CTCF | Condition-level RNA/contact readouts and sequence/mask records; separate ChIP and simulation inputs | Figure 2j-n, S4a-c and AG2 S5m-q |

Frozen source tables under `figures/*/source_data/` provide numerical checks.
They cannot substitute for the starting inputs above. Staging code and maps
retain the origin of each released field. Artifact hashes establish identity,
not the validity of the original experiment or model output.

The model and track registries retain analysis-specific settings as separate
rows when necessary. A repeated model ID can denote different context lengths,
checkpoint sets or use-specific records; it is not a unique lookup key. Track
accessions and checkpoint metadata that cannot be established are marked
`UNRESOLVED`. See [scoring](scoring.md) for implementation revisions and patches.

The [supplementary tables](../figures/supplementary/tables/README.md) provide
software versions, experimental sources and model-track metadata. Tables
S4/S5 contain additional Figure 1 pairwise statistics.

The [supplementary index](../figures/supplementary/README.md) records the current
S1-S5 source selections. S4 uses the current standard three-panel assembly;
S5 contains AG2 comparisons. The older S-LDSC figure remains outside scope.

The repository license and final citation metadata remain pending. Existing third-party license notices are retained;
their terms are not replaced by a repository-wide license.

## Deposit contents and limits

The December 1 `AG_benchmarking_data_v1.tar.gz` is 415,186,065 bytes, SHA256
`711939cdb68827fa2aacb1ea783ff62f3ee600bc0556980924a8aea8629af562`.
It includes original observations, pre-fit MPRA predictions, per-member precise
edit readouts, AG2 contact pixels, exact designed DNA and inference provenance.
The [release configuration](../config/release/zenodo.yaml) pins the archive
and unpacked manifest. Archived code is an earlier snapshot; use this repository
for the updated portable analysis commands.

The deposit excludes ablation prediction tables, ChIP profiles, simulation
artifacts and optional RNA/profile verification arrays. These exclusions prevent
the complete `paper_figures` target from running with this archive alone.
`deposited_statistics` runs the supported numerical analyses. Missing artifacts
retain explicit `NOT_IN_DEPOSIT` locations in the manifest; complete-paper
commands require them separately.

AG2 records identify the hosted client, model selection and production metadata.
The AG2 CRISPRi request settings are the `alphagenome2.presets` of
`config/scoring/runs.yaml`; [scoring new data](scoring_new_data.md) lists each call.
An immutable server checkpoint checksum was not supplied. AG2 Car2 uses imputed
ES-E14 contact, while AG1 uses mESC; HCT116 also differs in assay/library between
versions. These comparisons do not isolate model-version effects on a matched
contact track. The benchmark guides retain the calculation-specific limits.
