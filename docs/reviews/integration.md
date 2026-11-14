# Repository integration review

Local work is based on the agreed README commit `1a6f4ea`. At inspection,
`git ls-remote origin HEAD refs/heads/main` reported
`1a6f4ead6d32c07fc0792cfff91abbfabb4a16da` for both. No commit or push was made.
The source research workspace, protected results and manuscript were read-only.

## Integration changes

The shared registries merge area fragments without discarding distinct scoring
settings. A verifier checks every released file against its recorded size and
SHA-256. The example is the default Snakemake target, and expensive inference
is separate from paper statistics and figures. CI dry-runs the self-contained
example because full paper artifacts are not available publicly.

Figure 1, Figure 2 and S2 now assemble regenerated panel SVGs. S1, S3 and
selected draft S4 have their own renderers. Shared assembly retains SVG IDs,
records input/output hashes, supports a configured result directory and exports
450 dpi PNGs. Inspection corrected clipped Figure 1 legends, a Figure 2 panel
overlap and duplicated panel letters. Numerical outputs were unchanged.

The Figure 2a schematic was copied from
`sp_analysis/sp_AlphaGenome/figures/figure_2/2a/panel_2a.svg` to
`figures/figure_2/assets/model_inputs_2a.svg`. Other artwork provenance belongs
to its area's staging map. The new repository layouts preserve the selected
panels, with small spacing changes where migrated panel dimensions differ.

## Executed checks

Commands below run from the repository root in the author's existing
AlphaGenome environment. Local configuration specifies its Python/R paths,
R user library, CairoSVG package directory and optional Arial directory.
`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` bounds CPU work.

| Command | Evidence |
|---|---|
| `snakemake -s workflow/Snakefile -c1 example crispri_render_figure_1 crispri_render_figure_s1 crispri_render_figure_2 crispri_render_figure_s2` | Passed, including expected small-example metrics and rendering; log `results/coordination/example_crispri_render.log` |
| `SMB_LOCAL_CONFIG=results/coordination/portable.yaml snakemake -s workflow/Snakefile -c1 example` | Passed using tracked example inputs, an isolated output root, absent full paper data and bundled font fallback; log `results/coordination/portable_example.log` |
| `python workflow/scripts/release/verify_manifest.py` | All 230 files across 23 artifacts pass size/SHA-256 verification; log `results/coordination/manifest_final.log` |
| `python figures/figure_1/render.py` and `python figures/figure_2/render.py` | SVG and PNG exports produced; layout reports contain no canvas overflow |
| `snakemake -s workflow/Snakefile -c1 example paper_statistics paper_figures` | Passed with nine updated steps in 29.6 s; log `results/coordination/paper_targets_complete.log`. Final rerun after inference fixes reports all targets present and up to date; log `results/coordination/paper_targets_final_resume_review.log` |
| `python -m pytest -q --basetemp=results/tests/final_resume_review` | 143 passed, no skips, 65.14 s; two pandas deprecation warnings in comparison tests; log `results/coordination/pytest_final_resume_review.log` |
| `SMB_LOCAL_CONFIG=results/coordination/portable.yaml python -m pytest -q --basetemp=results/tests/no_release_resume_review` | 94 passed, 49 data-dependent tests skipped, 27.31 s; log `results/coordination/pytest_no_release_resume_review.log` |
| `python workflow/scripts/release/merge_registries.py --check` | Manifest, datasets, models, tracks and panel map agree with area fragments |

The 2026-11-14 [configuration regression follow-up](configuration_regressions.md)
reproduced and fixed ignored benchmark overrides, missing CRISPRi code
dependencies and comparisons against default rather than configured outputs.
Its final checks supersede the earlier suite counts:

| Command | Evidence |
|---|---|
| `python -m pytest -q --basetemp=results/tests/configfix_final` | 173 passed, no skips, 172.43 s; two existing pandas deprecation warnings; log `results/coordination/configfix_pytest_final.log` |
| `SMB_LOCAL_CONFIG=results/coordination/portable.yaml python -m pytest -q --basetemp=results/tests/configfix_no_data` | 124 passed, 49 data-dependent skips, 135.06 s; log `results/coordination/configfix_pytest_no_data.log` |
| `snakemake -s workflow/Snakefile -c1 example` | Five steps rebuilt successfully in 16.3 s; log `results/coordination/configfix_example.log` |

Isolated mutations now trigger cohort and AUPRC recomputation. The configured
orientation reverses all 417 nonzero example gradients. Validation rejects
missing configured outputs even when old defaults exist. Default example score
tables and decoded rendered pixels remain unchanged. The full paper bootstrap
targets were not rerun for these configuration/dependency changes.

The initial whole-suite test run revealed duplicate module names in separate
test directories. Pytest now uses importlib mode. A scorer test exposed a
float32 cancellation tolerance issue, reviewed independently against the
expected signal scale; the scientific scorer was unchanged.

The final integrated command uses completed valid bootstrap outputs. It does
not claim a fresh rerun of every expensive bootstrap in that invocation.
The area reviews distinguish inherited completed AUPRC/composition bootstraps
from newly recomputed feature and gene bootstraps. Authorized CPU jobs
52255301 and 52257081 completed successfully; their exact commands, resources
and checks are retained in the MPRA/ablation review.

Black is absent from the existing environment, so its formatting command could
not run. No environment was installed or changed. The inherited unverified
Black pin was removed from the runtime environment specification. The other
Python runtime pins match the inspected installed distributions; CairoSVG is
provided through a separate existing package directory recorded in local config.
A fresh environment solve and remote GitHub Actions remain untested.

## Independent preparation review

The main agent inspected the new sequence-edit allele assembly and native-profile
reducer. Fixed-left-boundary indel construction, reverse-complement track swaps,
per-track inverse transforms and reference-coordinate readout integration are
retained. The review found that profile identity checks did not bind the profile
to its manifest, and checkpoint resume identity used only size/time metadata.
The area owner added manifest/purpose checks, checkpoint-content hashes and
per-profile hash audit records. GPU forward equivalence remains untested.

## Release limitations

Public artifact locations, final citation metadata and a repository-wide license
remain unresolved. Full inference, production cohesin simulations and a fresh
environment installation were not run. Current dependency revisions are kept
separate from historical implementation versions that run records cannot prove.
The manuscript discrepancies and scientific limitations are in the area reviews.

The final ablation review established historical partial resumes for four
centered-dinucleotide conditions in S2f. The retained standard engine's legacy
resume path omits a reference-shuffle random draw when replaying completed
groups. Historical scorer revisions and RNG states are not available, so the
exact effect on saved rows cannot be established. Existing values are preserved.
The new adapter refuses unsafe partial legacy resumes. On 2026-11-14 the author
chose to retain the frozen realizations with this limitation documented.
The shuffle method remains dinucleotide-preserving; the uncertainty concerns
which shuffle realizations occurred after resume. [The release audit](release_audit.md#historical-composition-resumes)
lists exact logs and downstream regeneration boundaries.

## Final validation

All selected panels have analysis/artwork and rendering entries: 57 panel-map
rows for 56 conceptual panels because Figure 1b has two displays. Every mapped
output exists. Complete SVG/PNG exports are under `results/figures/figure_1`,
`figure_2`, `figure_s1`, `figure_s2`, `figure_s3` and `figure_s4`.
All six assemblies were inspected visually. S4 contains the selected draft's
Car2 occupancy and human contact/expression panels.

| Area | Numerical or preparation evidence |
|---|---|
| CRISPRi | 47 passing reference comparisons; exact 7,638/425 K562, 1,798/63 held-out and 9,053/433 correlation cohorts |
| Sequence edits | All 109 SWAP endpoints reconstructed within 1.28e-13 percentage points; 648 native-profile sums within 7.16e-16 relative error; 24 representative model/construct input hashes match |
| MPRA | Downstream tables agree within 1e-9; all 17,067 reporter constructs and 45,695 endogenous sequences reconstructed exactly |
| Ablations | Downstream tables agree within 1e-10; all 15 representative preparation prefixes pass, including 33 archived DNA/seed comparisons across 12 conditions; remaining three prefixes are explicitly sequence smoke checks |
| CTCF | Selected point estimates and intervals agree within 3.6e-15; S4 profile arrays and all 169 full-length input sequences match exactly; independent short simulator checks match counts |

Fresh reviewers inspected the inherited calculations against the design and
v16 methods. Cross-reviews of new inference code found and corrected a CTCF
promoter-mask name collision and missing MPRA checkpoint-content binding.
The archived predictions were not modified. Sequence-profile identity/resume
checks were also strengthened before any new inference. Code review and CPU
construction checks do not establish GPU prediction equivalence.

The ablation follow-up adds pre-scoring checkpoint/input/code identity binding,
explicit refusal of unsafe legacy partial resumes, complete recipe/FASTA-index
and output dependencies, and collector checks against mixed checkpoints or
references. Regression tests exercise missing-companion regeneration in an
isolated Snakemake run. All 15 recorded preparation prefixes were revalidated:
39 scored rows and six empty-mask exclusions match their archived expectations.

The final repository scan parsed 158 Python files, found no broken relative
Markdown links and no author-machine paths in tracked Python, Snakemake or YAML
files. `git diff --check` passed. The migration contains about 20 MB of Git
candidate files; 358,382,074 bytes of staged artifacts and generated outputs
remain ignored. No model checkpoint or large generated prediction is a Git
candidate. Audit details are under `results/coordination/`.

## Source-reference punch list

No stale runtime path requires a repository fix. Research paths in staging
maps and provenance are intentional. Source workspace and manuscript edits
remain outside the migration authorization:

- Reconcile v16's Figure 2b cohort/count, Figure 2c comparator and old S1
  distance statement with the selected analysis tables.
- Replace the obsolete SWAP equal-construct/log-space description in v16 M5
  and the Task 12 source README with the corrected weighted percent-space
  definition.
- Reconcile shifted S2/S3 panel citations, the CTCF Figure 2m/n citations and
  the MPRA host-specific versus host-averaged basal comparison.
- Describe raw multi-track held-out files separately from the configured
  downstream unstranded-track extraction. The initial reported multi-track
  mismatch was not present in the figure calculation. Existing figures and
  their six-decimal source-score precision remain unchanged.

Repository captions already use the selected panel assignments. Full scientific
details and remaining contact-readout interpretation limits are in the area
reviews. No source-reference correction, manuscript edit, commit or push was
performed.
