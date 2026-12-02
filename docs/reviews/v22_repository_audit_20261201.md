# Repository alignment with manuscript v22

The companion needs numerical and workflow updates before it can reproduce
the current figures. Updating reference images and supplementary tables alone
does not update the executable analyses. Existing predictions are sufficient
for the identified changes; new inference is unnecessary.

This assessment used `AG_Benchmarking_Outline_v22.docx`, current source figures
under `sp_analysis/sp_AlphaGenome/figures/`, and the December 1 data archive.
The manuscript SHA256 is
`ed97f310e5cdc785d5d3c202c33daf019a3357936c07343906a462d9401dd225`.
Its hash and all seven figure-manifest hashes match the archive's publication
provenance. Scientific sources and the manuscript were read only.

## Scientific scope

V22 connects element-to-gene classification and precise-edit effects to
mechanistic benchmarks of enhancer activity, promoter responsiveness and
CTCF-dependent contact/expression. AG2 extends both the initial performance
comparison and the tests of intermediate molecular parameters. The repository
still implements the earlier figure set and lacks that AG2 extension.

The Figure 1 update affects the paper's cell-type-transfer conclusion. Current
held-out adjusted P values are 0.0502 for AG1 gradient versus rE2G DNase, and
0.0004 for both AG2 methods. The old unadjusted, intersection-cohort analysis
cannot substantiate the same claim. Preserve distinct cohorts for Figure 2
feature analyses and S5 agreement comparisons.

## Required update batch

| Panels | Current source | Required repository change |
|---|---|---|
| 1b-d, S1c/d | Eleven K562 and nine held-out predictors; 10,356 links/471 positives and 2,460/72. Predictor-specific ineligible scores receive zero. | Add AG2 inputs and eligibility flags; replace the old nine/seven-predictor intersections of 7,638/425 and 1,798/63. Add eight-contrast BH families and the open-ended distal distance bin. |
| 1e-i | Cerberus, AG1 and AG2 CAGE scatterplots; nine-readout CCC comparisons. | Replace executable RNA scatter definitions, add AG2, remap the two CCC panels to h/i, and update the six-contrast proximal/distal BH family. Preserve the 324-edit cohort and corrected SWAP percent-space/design/replicate weighting. |
| 2c, S2a | Third gray bars show feature separation of experimental CRISPR labels. | Add this calculation and rendering on each panel's own cohort. Existing local model statistics already match source. |
| 2n, S4b | Human contact is an arithmetic mean of linear enrichment, divided by the matched baseline mean. | For AG1 calculate `mean(exp(condition_pixels))/mean(exp(baseline_pixels))`, then summarize across loci. The current repository uses mean-log changes or their exponentiation. |
| S4a-c | The former selected draft is now the standard figure; contact and RNA are separate panels b/c. | Update the three-panel assembly, sources, caption and panel map. References to `draft_s4_*` are obsolete. |
| S5a-q | AG1/AG2 agreement a-d, AG2 reporter MPRA e-l, AG2 CTCF m-q. | Add prediction artifacts, numerical rules, renderers and figure targets. This S5 is unrelated to the excluded S-LDSC figure. |
| 2e-m, S2, S3 | Existing numerical definitions are mostly current; presentation changed. | Synchronize styling, labels and reference exports without changing matching calculations. |

The update must include `config/`, release manifests, numerical scripts,
Snakemake dependencies, frozen comparisons, figure maps and rendering. Current
reference artwork already differs from executable output: Figure 1 references
show CAGE while code renders RNA; Figure 2 references show contact fold changes
while code retains log differences.

## Numerical and scientific review

Independent area reviewers inspected the current calculations and experimental
definitions as well as reference values. Their detailed evidence is retained
locally under `results/coordination/audit_v22_crispri/` and
`results/coordination/audit_v22_mpra_ctcf/`.

- All 160 current human AG1 contact ratios are recoverable from the existing
  4,696 released pixels, with maximum absolute error `8.9e-16`. Native P+E is
  now `2.5809035309 +/- 0.2391622145` SEM; the repository's old log quantity is
  `0.9061996821 +/- 0.0994208728`. Relabeling the axis is insufficient.
- S3 compared numeric fields match current source exactly, including 29,189
  expression records and 5,592 pairs for each reconstruction. All 14 compared
  ablation TSVs match byte-for-byte. Preserve the frozen legacy composition
  runs. Human RNA differences are at most `2.3e-16`.
- Figure 2b remains 9,053 links/433 positives. Figure 2c and S2a have separate
  cohorts of 9,055/434 and 9,090/439. S5a/b use 6,182 shared eligible K562
  links; S5c/d use 324 edits. Do not replace these with Figure 1's full cohort.
- Save eligibility and imputation flags separately from computed zeros. AG2
  K562 gradient imputes 3,690 scores, including 18 positives. The distinction
  materially affects interpretation of the full-cohort benchmark.
- AG2 contact pixels are already linear observed/expected values. Do not
  exponentiate them. Human AG2 comparisons use arithmetic ratios; Car2 retains
  geometric ratios for both versions. AG2 Car2 uses imputed ES-E14, distinct
  from AG1's mESC output, so model and track changes are confounded.
- Reporter calibration and reconstruction comparisons are in sample. Keep
  their distinct 10,405-pair and 5,592-pair cohorts and matched endogenous
  basal estimates. Correlation alone does not establish reduced dynamic range.

No new inference, full bootstrap rerun or complete paper build was performed
during this audit. Source agreement is evidence of currency, not proof that
every scientific claim has been independently validated.

## Supplementary tables and data release

The five active TSVs, five workbooks and six associated metadata/builder files
in this checkout are byte-identical to the newly updated source copies. The
workbook checker passes, including the retained retired Atlas table. Active
row counts are S1 78, S2 48, S3 117, S4 220 and S5 36. These updates should be
preserved rather than regenerated from the older repository figure outputs.

The updated data archive is
`sp_analysis/sp_AlphaGenome/figures/supplementary/zenodo_dump/AG_benchmarking_data_v1.tar.gz`.
Its recorded size is 415,186,065 bytes and SHA256 is
`711939cdb68827fa2aacb1ea783ff62f3ee600bc0556980924a8aea8629af562`.
The unpacked package verifier independently passed all 417 manifested files
(736,315,363 bytes); this excludes the manifest itself. The archive producer
records verification of the compressed archive; this audit did not repeat it.

The package contains current AG2 predictions, exact designed-sequence records,
experimental observations, and preparation/scoring snapshots. Its
`materialize_artifacts.py --legacy-only` supports the older artifact layout;
new AG2/publication paths need integration into the companion. Of 230 entries
in the current repository artifact manifest, 195 have corresponding package
keys. The 35 absent entries include deliberately excluded ablation inputs and
predictions, ChIP, simulation artifacts and optional profile-verification data.
The package cannot supply the complete current paper target on its own.

One corresponding artifact has an intentionally changed checksum:
`mpra_reporter_alphagenome_v1/rna_track571_scores.parquet` selects 17,067
full-construct reporter sums. Update the input contract and checksum together.
All 230 repository release locations still say `UNRESOLVED`. The tables name
Zenodo DOI `10.5281/zenodo.24405527`; public availability and download URLs were
not established here. Do not invent file URLs from that identifier.

The archive's code snapshot includes 436 source files and uncommitted changes
above base commit `ea05cfe`; the commit alone does not identify it. After the
workflow migration, refresh the code snapshot or explicitly document its older
scope. Decide whether excluded inputs will be supplied separately or whether
public reproduction commands will expose only supported subsets.

## Manuscript and reference punch list

These changes were not made to the manuscript or source workspace:

- M11a says AG2 tests are unadjusted; M4 and current Figure 1 use BH. Some
  captions describe positive-only weights although both classes are weighted.
- R4/R5 and M11b retain the old S5 MPRA a-h/CTCF i-m assignments. Current
  assignments are e-l/m-q. R5's ten-locus support is S4b,c, not S2b.
- S3 reconstruction panels d-i contain 5,592 pairs each, not 325. Observed
  reconstructions are d-f, not d-g. S3n contains 325 mean-basal estimates;
  S3o contains 3,419 host-specific values. R4's `r=0.38` describes n, while
  host-specific k is `r=0.07`.
- M7 and the S2 caption retain obsolete panel letters. Current feature controls
  are d, composition controls f, distributed scatter g; positive-only scatter
  panels are c/e/g. Figure 2c/S2a captions omit the observed-label bars.
- The manuscript's final table list still describes retired Atlas and old
  inference-track numbering; current S3 is tracks, S4/S5 pairwise comparisons.
- The repository's table rebuild command points to absent
  `figures/figure_1/analysis/task15_full_benchmark`. It works in the source
  figure tree but needs the migrated analysis path for portable reproduction.
- Root README scope, figure maps, maintenance/data-source docs, model/track
  registries and CTCF `draft_s4_*` paths need synchronization with the approved
  update batch. Preserve unrelated dirty changes.

## CI and publication state

The [CI diagnosis](ci_20261201.md) reproduces the environment conflict and
records the local fix. R 4.6.1 conflicts with pinned conda R packages; R 4.5.3
solves all 23 direct pins in a 300-package dry-run plan. Actions were updated
and their unused shell wrapper disabled. Fresh installation and hosted CI
remain untested.

At inspection, remote `main` was `d56b309`; local HEAD was `ea05cfe`, two
commits ahead, with additional uncommitted table and analysis changes. This
turn changed only the CI workflow, analysis environment specification,
installation documentation and review records. Scientific migration was
assessed, not applied. Nothing was committed, pushed or uploaded.
