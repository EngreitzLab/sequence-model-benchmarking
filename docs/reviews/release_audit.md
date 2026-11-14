# Release readiness audit

Reviewed 2026-11-13. The selected scope is Figures 1, 2 and S1-S4, with the
author-selected draft S4 and no S5. The local CPU companion is reviewable;
public full-data reproduction remains blocked by unpublished artifacts.
This audit inspected contracts and source code independently of the area
reports. Final whole-suite and paper-target execution belongs to the
integration review.

## Findings

| Severity | Finding and evidence | Status |
|---|---|---|
| Release blocker | Every `release_location` in `resources/manifest.tsv` is `UNRESOLVED`. The staging maps require the original research workspace. A public reader cannot obtain full paper inputs from this repository. | Explicit in README, reproduction and data-source docs; author archive publication required |
| Release blocker | Final citation metadata and a repository-wide license are absent. Vendored metric code has separate upstream MIT terms. | Author decisions required; the pinned upstream MIT license is now included verbatim in the vendor directory |
| Reproducibility limit | `analysis.yaml` is based on inspected installed versions. CI requires a successful fresh solve, which has not been attempted; local runs do not establish that it will solve on GitHub Actions. | Explicit limitation; no environment installation or remote CI claimed |
| Reproducibility limit | The new GPU drivers have CPU construction/reduction checks, but have not run the networks. Historical saved-score agreement does not prove migrated GPU parity. Full production simulation reruns are also absent. | Explicit limitation; no new inference or simulation claim |
| Moderate, resolved | Only the PyTorch inference template existed although `sequence_edits/score_profiles.py` imports TensorFlow and, for Borzoi, TensorFlow `baskerville.seqnn`. | Separate recorded Borzoi/Enformer requirements and `workflow/envs/README.md` added; unresolved Python/CUDA compatibility retained |
| Moderate, resolved | Documented author staging omitted the separate ablation design stager. Fresh sequence-edit staging also omits optional profile crops unless requested. | Complete staging block now includes `stage_ablation_designs.py` and `--profile-crops`; optional artifact verification scope is explicit |
| Minor, resolved | S1a/b panel-map rows named a context statistic although their renderer copies schematic assets. | Fragment and merged rows now identify the actual SVGs |
| Minor, resolved | CI omitted the documented fragment/registry consistency check. | CI now runs `merge_registries.py --check` |
| Minor, resolved in integration | `config.analyses` was an inert list, and MPRA ignored its configured benchmark path. | Integration wires selected paper targets and the MPRA benchmark path; inference remains separately requested |
| High, resolved for new runs | Ablation checkpoint resumes did not bind model contents, and legacy interval-reference resumes could advance the RNG incorrectly. | Immutable identities now bind checkpoint/input/code contents before scoring; unbound partials and every partial legacy resume are refused |
| Moderate, resolved | Ablation collection companions and raw sidecars were undeclared DAG outputs; per-condition recipe files and the FASTA index were undeclared inputs. | Rules now track raw sidecars, immutable identities, all collected schema files, per-condition pairs/masks/specs and the FASTA index; the aggregate requires complete collected artifacts |
| Moderate, resolved | Ablation preparation accepted any returned failure status and used the analysis interpreter for model-library imports. | Preparation requires exact nonempty pair identity, archived permitted exclusions and constructed model inputs; model routes honor `software.inference_python` |

## Public and local contracts

The Snakefile's default is the tracked example. Its inputs come from
`resources/example/crispri`, and its cohort, metrics and rendering steps are
separate from paper artifacts and inference. CI checks this route without
weights or full release data. `tests/conftest.py` skips `requires_data` tests
when the configured data directory is absent; an empty or partial release is
not a complete release and should first pass manifest verification.

The merged panel map contains 57 rows for 56 conceptual panels because 1b
has separate full-feature and DNase displays. Counts are Figure 1: 9,
Figure 2: 14, S1: 8, S2: 7, S3: 17, S4: 2. Every listed numerical/artwork
path existed at audit time. Renderer inspection distinguishes copied
schematics from data-derived panels. Full assemblies require their contributing
analyses, while individual area targets remain available.

A scoped scan of executable Python, Snakemake and YAML under `workflow/`,
`figures/`, `config/` and `tests/` found no author-machine absolute paths
outside ignored `config/local.yaml`. Research paths in release maps and
archived metadata describe provenance. Local interpreter, reference, checkpoint
and source-package paths remain user settings. This check does not establish
fresh model-library compatibility.

The TensorFlow requirements were read directly from the manifest-listed
historical pip freezes. Both use TensorFlow 2.15.1, Keras 2.15.0 and h5py
3.10.0; Borzoi records NumPy 1.24.3/pandas 1.5.3, while Enformer records
NumPy 1.26.4/pandas 2.2.3. These differ from the CPU environment. The staged
`inference_runs.json` records separate TensorFlow and PyTorch Baskerville
revisions. Both export `baskerville`, so separate model import paths are
required. PyYAML is an added migrated-helper requirement, explicitly separated
from the historical freezes. No unrecorded Python version or solved CUDA
configuration was invented.

Staging imports were inspected against the CPU specification. The XLSX reader
in `stage_sequence_edits.py` uses Python `ZipFile` and XML parsing, so the
absence of openpyxl from `analysis.yaml` is not a missing staging dependency.
The vendored R loader evaluates function assignments without executing
top-level plotting imports; those imports do not imply a runtime need for
tidyverse, ggpubr or BiocParallel in the numerical route.

## Scientific scope and starting inputs

The v16 throughline separates enhancer-gene ranking and cell-type transfer
from precise PPIF edit effects, then uses feature associations and sequence
ablations to motivate MPRA parameter comparisons and CTCF architecture tests.
The released observations, pair/construct/condition predictions and design
records are sufficient starting resolutions for the implemented downstream
calculations. Frozen final figure tables remain comparison references.
Reproducing these calculations does not repeat the original experiments,
comparator training, motif discovery or every historical design-selection step.
Ablation annotations/translations and MPRA promoter motifs remain frozen
reference inputs; the documentation should retain that boundary when discussing
new annotations or models.

No additional scientific-definition change is justified by this audit. The
area reports identify manuscript reconciliation needs that still constrain
final claims: Figure 2b's fixed cohort and Figure 2c's comparator differ from
v16 M6; corrected SWAP-seq uses weighted percent-space effects; MPRA
host-specific and host-averaged basal comparisons have distinct correlations;
and the selected S4 differs from the older manuscript assignments. Those
differences remain author decisions. Associations, in-sample MPRA fits and
Monte Carlo simulation intervals retain the limitations documented in their
benchmark definitions.

## Ablation adapter closure

The focused follow-up inspected `ablations/infer.py`, `collect_scores.py`,
the frozen engine's output/metadata merge, downstream regional/feature/composition
readers, inference rules and CPU contract tests. CPU preparation is a branch of
`infer.py`; there is no separate preparation script. All 111 recipe conditions
match the registry in both membership and order. Every staged pair-file header
contains `Regulated` and `ValidConnection`; the frozen scorer restores these
through its coordinate/gene metadata join before collection. No dropped-label
or condition-order defect was found in the valid route.

The collector now retains complete run identities and rejects conditions with
different checkpoint, reference, design or adapter identities. It preserves the
fixed downstream score schema and copies the matching labels and condition or
geometry table. All required companions are declared outputs and aggregate
dependencies. Lazy per-condition input resolution covers pairs, interval masks
and compact specifications without requiring release data during default
workflow parsing. The FASTA index is explicit; its hash and FASTA size/mtime
bind resume identity without repeated whole-genome hashing.

The new CPU tests use interrupted mock scorers to check rejection before model
entry and an isolated real Snakemake DAG to check companion regeneration and
scientific input dependencies. They do not establish network numerical parity,
full-cohort GPU completion or the historical RNG state discussed below. Final
test counts belong to the integration report. No research inputs were changed.

## Historical composition resumes

The focused ablation adapter review found that the pinned standard engine's
legacy resume path advances the master RNG by ten focal draws for a completed
group (`legacy/standard/engine.py`, completed-group branch), while interval
reference perturbation consumes an additional master draw before those focal
draws. A partial resume of this path therefore cannot reproduce an uninterrupted
run's subsequent shuffle realizations. The new adapter must refuse this partial
legacy resume unless exact RNG replay is established. Stable-pair conditions use
separate seeds and have a different resume contract.

The RNG draws select realizations of the same dinucleotide shuffle procedure.
This resume defect does not switch the perturbation to random-base substitutions
or remove its dinucleotide constraint. It concerns exact realization replay in
the legacy interval-reference path, rather than all requeued permutation runs.

The current release uses this legacy interval-reference path for
`centered_dinucleotide_25`, `centered_dinucleotide_50`,
`centered_dinucleotide_75` and `centered_dinucleotide_100`. Their original source
directory, relative to `research_root`, is
`sp_analysis/sp_AlphaGenome/results/task5_AG_mechanistic_2026-05-11/internal_scramble_round2/`.
Retained logs establish historical partial resumes:

| Condition | Score under `scores/` | Evidence under `slurm/` |
|---|---|---|
| `centered_dinucleotide_25` | `scores_midpoint_adaptive_internal_25_as_ref.tsv` | `t5_int25_asref_rq-26938426.out:11`: resumed with 9,589 pairs |
| `centered_dinucleotide_50` | `scores_midpoint_adaptive_internal_50_as_ref.tsv` | `t5_int50_asref_h200_26518092.out:11`: 839 pairs; `t5_int50_asref_rq-27070269.out:11`: 8,939 pairs |
| `centered_dinucleotide_75` | `scores_midpoint_adaptive_internal_75_as_ref.tsv` | `t5_int75_asref_18h_26589877.out:11`: resumed with 889 pairs |
| `centered_dinucleotide_100` | `scores_midpoint_adaptive_internal_100_as_ref.tsv` | `t5_int100_asref_rq-26909061.out:11`: 8,339 pairs; `t5_int100_asref_rq-27237164.out:11`: 9,089 pairs |

Each score's `.run.json` records seed 42, ten permutations, dinucleotide
shuffling and `perturbation_as_reference: true`. These sidecars do not pin the
historical scorer revision or retain sequence hashes/RNG states. Thus partial
resumes are established, while exact historical shuffle parity remains
unresolved. The inspected engine defect does not establish which historical
code state generated every retained row. Its numerical effect on the saved
results has not been measured.

The direct figure boundary is S2f's centered/dinucleotide series at 25%, 50%,
75% and 100%, for both edited-minus-native AUPRC and mean log2 RNA change.
`composition.py` forms its common cohort by intersecting all 34 inputs.
Replacing these four inputs therefore requires rebuilding that cohort. If
eligibility remains unchanged, the distributed-series S2g correlations retain
their inputs; changed eligibility requires regenerating every composition
summary and S2g. Regional/feature ablations and Figure 2d use separate inputs.

On 2026-11-14 the author chose to retain the historical scores as frozen
realizations with this provenance limit documented. The selected figures and
numerical inputs remain unchanged; clean rescoring is not planned. A CPU prefix
check cannot reconstruct the missing historical RNG trajectory. No rescoring,
output replacement or job submission was performed for this finding.
