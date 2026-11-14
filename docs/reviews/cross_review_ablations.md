# Independent ablation adapter review

Reviewed 2026-11-13 by the CTCF/scoring owner. Scope: the new author-side
`release/stage_ablation_designs.py`, `ablations/infer.py`, and both vendored
legacy engines and their common-module closure. No full inference was run.

All 24 vendored files were checked against the recorded source SHA-256.
Their parsed syntax trees match their frozen source files exactly after
normalizing package-relative imports. Evidence is retained in
`results/coordination/ablation_source_review.json`. The standard engine is
the round6 snapshot (common scorer SHA `3ba2140583c31f0c...`); the composition
engine is the round4 modified scorer (`e231ae720e214805...`). Preserving both
avoids substituting the standard compact-mask implementation for composition
controls.

The staged recipes preserve pair order and exact mask/spec bytes. They record
content hashes, source sidecars and archived preparation examples separately
from runtime reference/model paths. The adapter routes the composition engine
only when the recorded compact engine version is `internal_composition_v1`;
other conditions use the standard snapshot. Recipe checksums are verified
before scoring. The adapter forwards reference-perturbation mode, stable seed
policy/engine, context-flank expansion and nonempty-mask requirements.

Inspection of both engines confirms that reference perturbations occur before
the focal enhancer permutation. Stable reference seeds are validated against
the pair/feature/range/replicate definition; focal seeds use the historical
pair/permutation-index definition. Legacy sequential RNG remains unchanged.
Composition controls preserve their own random-base or block operation for
the reference, while the focal scramble remains the selected historical
permutation. The runtime guard refuses an installed `ushuffle` when the
historical `auto` setting requires the in-repository realization.

CPU prepare-only mode replaces only the network forward operation with a
constant in-memory tensor. It exports DNA hashes, seeds and preparation
status without dummy RNA scores. Where archived stable-run hashes exist,
they are compared directly. A prefix check with zero archived hash matches
is a construction smoke test and cannot establish historical shuffle parity.
The full pair-order scoring route remains distinct from this prefix check.

No changed numerical or mask logic was found in the vendored code. The
source-AST comparison establishes import-only migration of those engines;
it does not validate the adapter's complete GPU execution, full-cohort
checkpoint/resume behavior or network numerical equivalence. The MPRA/ablation
owner retains the staged-condition CPU check results separately.
