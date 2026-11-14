# Data sources

[resources/manifest.tsv](../resources/manifest.tsv) identifies individual artifact
files by ID, version, SHA-256 and size. `staging_source` records the author-side
source relative to the research root; `release_location` is `UNRESOLVED` until
an archive is published. No paper DOI or release URL has been assigned here.

| Analysis | Starting inputs | Comparison references |
|---|---|---|
| CRISPRi | Experimental labels and direct-effect weights, pair-level scores, features and context comparisons | Figure 1/S1 metrics; Figure 2b/c and S2a tables |
| Sequence edits | Observed PPIF effects, design/replicate records, construct-level model predictions and readout profiles | Corrected Figure 1e-h tables |
| Ablations | Pair/condition/replicate scores, experimental labels and mask geometry | Figure 2d and S2b-g tables |
| MPRA | Experimental observations and per-construct reporter/endogenous predictions before alignment and fitting | Figure 2e-i and S3a-q parameters, reconstructions and statistics |
| CTCF | Condition-level RNA/contact readouts, sequence/mask records, ChIP profiles and simulation blocks | Figure 2j-n and selected draft S4a/b |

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
S5/S6 contain additional Figure 1 pairwise statistics.

The [supplementary index](../figures/supplementary/README.md) records the
current S1-S4 source selections and includes reference exports captured on
2026-11-14. S1 uses `S_1_cerb`; S4 uses `S_4/draft_s4`. The older S1 and
standard S4 assemblies are excluded. Figure S5 (S-LDSC) is outside the manuscript
scope.

The repository license and final citation metadata remain pending. Existing third-party license notices are retained;
their terms are not replaced by a repository-wide license.

The [release proposal](maintenance.md#proposed-public-release) specifies archive
contents and the separate manuscript, software and data citations. No public
archive has been created yet.
