# Release maintenance

These instructions prepare input archives from the original research workspace.
Readers with released artifacts can use [reproduction](reproduction.md) directly.

## Stage artifacts

Set `research_root` in `config/local.yaml` to the research workspace root and
`data_dir` to `results/release`. Run from the repository root:

```bash
python workflow/scripts/release/stage_crispri.py
python workflow/scripts/release/stage_sequence_edits.py --profile-crops
python workflow/scripts/release/stage_ablations.py
python workflow/scripts/release/stage_ablation_designs.py
python workflow/scripts/release/stage_mpra.py
python workflow/scripts/release/stage_ctcf.py
python workflow/scripts/release/merge_registries.py
python workflow/scripts/release/verify_manifest.py
```

Each stager reads its source map in `config/release/`, copies or selects the
required fields, and records source paths and checksums. It can also refresh
its frozen numerical comparison tables. It does not run model inference.
Source research inputs remain unchanged.

This sequence includes optional sequence-edit profile crops and ablation
inference designs. Paper calculations do not require those artifacts, but a
complete manifest verification checks them.

## Documentation and figure records

[Development conventions](development.md) describe registry updates and tests.
The [figure index](../figures/README.md) records the selected Figure 1/2 and
S1-S4 artwork. The [supplementary tables](../figures/supplementary/tables/README.md)
include a v17 checksum and source/output manifests. Reference exports are snapshots for inspection; generated figures
are written separately under `results/figures/`.

The [review archive](reviews/README.md) retains the implementation reviews and
execution records. Their dates, task boundaries and manuscript versions are
historical. Current instructions and scientific limitations belong in the
reproduction and benchmark guides.

Before a paper release, reconcile the manuscript with the implemented cohort
and aggregation definitions, assign public artifact URLs, and complete the
paper/software citation metadata and repository license. Preserve upstream
license notices. Do not substitute an inferred DOI or accession for missing
metadata.

## Manuscript reconciliation

The v17 text inspected on 2026-11-14 retained differences from the implemented
calculations. Reconcile these before creating the manuscript release:

| Location | Implemented definition |
|---|---|
| Figure 2b caption and M6 | One shared 9,053-pair cohort, 433 positives, for all displayed correlations |
| Figure 2c in M6 | ENCODE-rE2G DNase comparator; Extended is used for S2a |
| M5 SWAP-seq averaging | Weighted percent effects across barcode/design/replicate groups; 452 contributing constructs |
| S1c/d caption | The final seven-predictor cohort has no pair at or beyond 1 Mb |
| M3 track-table reference | Table S2 D48 describes the selection; individual track indices and ENCODE accessions are in Table S4 |
| M7 and S2 caption cross-references | Feature panels are S2d/e; composition panels are S2f/g. S2e's cohort reference should point to d, and S2g's distributed-condition reference to f |
| S3 caption | Reconstructions d-i use enhancer-promoter pairs, including 5,592 pairs for the displayed 203Ex78P subset; 325 is a promoter-parameter count. Motif classes are panel q |
| M10 panel references | Car2 RNA/contact are 2k/l; human RNA/contact are 2m/n. Selected S4a is Car2 ChIP and S4b contains per-locus human comparisons |
| M10 human RNA mask | GENCODE v46 exons from transcripts whose TSS lies within 500 bp of the nominated promoter |
| M10 and S4b contact display | Figure 2n uses contact log-enrichment differences; 2l and S4b exponentiate differences, assuming natural log. Mouse contact track 3 and CTCF ChIP track 96 are listed in Table S4 |
| Supplementary table list | S1-S4 preserve v17 titles. S5/S6 contain additional Figure 1 pairwise statistics and need entries if retained in the manuscript |

The table manifest records the SHA-256 of the inspected v17 document.
These notes do not modify the manuscript. The benchmark guides retain the
calculation definitions independent of draft numbering.

## Proposed public release

This is a packaging proposal; no archive or DOI has been created. The current
manifest contains 230 files totaling 358,382,074 bytes (358.4 MB, decimal).
One versioned data deposit can contain the following separate downloads:

| Proposed download | Contents | Current file sizes before archive compression |
|---|---|---|
| `paper-inputs-v1.tar.gz` | Observations, saved predictions, masks and reference records used by CRISPRi, sequence-edit, ablation, MPRA and CTCF calculations | 114 files; 156,524,038 bytes |
| `inference-audit-inputs-v1.tar.gz` | `ablations_inference_designs_v1` and `sequence_edits_profile_crops_v1` | 116 files; 201,858,036 bytes |

Preserve the `<artifact_id>/<file>` directory layout in each archive. Include
`manifest.tsv` and a short archive README with the associated code tag.
Archive sizes above exclude those additional metadata files. Code, the small
example and figure reference exports belong in the GitHub release. Reference
genomes and model weights should be obtained from their upstream distributions
using documented versions and checksums.

After publishing the data, replace `UNRESOLVED` in the manifest fragments with
version-specific archive URLs; the `file` column retains the path within each
artifact. Merge the registries and add download instructions
that check archive hashes, extract into `data_dir`, and run per-file manifest
verification. Document the optional archive separately; the existing default
verifier checks every manifest entry.

Archive the matching tagged code release separately through
[Zenodo's GitHub integration](https://help.zenodo.org/docs/github/).
Use distinct identifiers for the manuscript, code release and data deposit.
Zenodo permits [reserving a DOI before publication](https://help.zenodo.org/docs/deposit/describe-records/reserve-doi/).

A root `CITATION.cff` should identify the software authors, title, version,
release date, repository URL and code DOI. Add the manuscript as
`preferred-citation` once its citation is settled; record the data DOI in
`docs/data_sources.md` and the manuscript's data availability statement.
[GitHub's citation-file documentation](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/about-citation-files)
describes the supported fields. Use the paper author list for the manuscript
citation; establish software authorship separately. Omit identifiers that have
not been assigned.

Complete original-study DOIs/accessions in `config/datasets.tsv` through its
source fragments, and retain model/checkpoint identities in `config/models.tsv`.
The manuscript's supplementary source tables can supply candidate metadata, but
each entry must match the source used by the released analysis. The repository
license and any redistribution terms for included source data remain to be
settled before publication.
