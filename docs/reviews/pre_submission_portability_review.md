# Pre-submission portability review

The importer collision, sequence-edit/agreement path quoting and pairwise
provenance findings are resolved. The Zenodo DOI remains a draft. Review and
checks used the local archive without downloads, installations, inference or
scheduler submissions.

## Resolved findings

- The public importer now checks AG2 destination hashes before legacy copies or
  staging writes. Regression tests exercise each AG2 artifact family through
  `import_zenodo.main`, confirm divergent files survive unchanged, confirm no
  legacy artifact or import metadata was created, and permit identical files.
  The guard belongs to the public importer; author-side staging scripts retain
  their explicit restaging behavior.

- Sequence-edit and agreement rules now quote interpreter, script, input and
  output paths. `R_LIBS_USER` is quoted separately as an environment value;
  preassembled model flags remain intact. The original `swap_weights` command
  failed with exit 2 when `results_dir` contained spaces. The corrected rule
  completed against the imported archive under a new `fixed outputs with
  spaces` root with exit 0 and produced all declared outputs. MPRA and CTCF
  quoting changes are handled by the parallel MPRA review.

- The pairwise exporter now preflights every source before creating exported
  files. It requires companion analysis provenance and statistics recording seed 42
  and 10,000 iterations, verifies metric/statistics/draw/P-value hashes, checks model and
  replicate identities, and rejects non-finite or out-of-range AUPRC draws.
  Its manifest retains the validated analysis provenance and makes no claim
  about independently established draw freshness. Synthetic 10,000-row fixtures
  test a different seed, NaN, out-of-range values and altered metric inputs;
  valid fixtures export successfully. These fixtures do not run bootstraps.

## Checks and scope

`tests/common/test_release_import.py` passes: 13 tests in 0.95 seconds.
`sequence_edits_swap_weights` completed in 2.56 seconds with a configured output
root containing spaces. Both checks used one CPU in allocation 54260473 on
`sh04-16n27.int`. The exporter also validated the real recomputed K562 and
held-out inputs: five groups and 20 hashed source files.

`SMB_LOCAL_CONFIG=/dev/null` with `snakemake -s workflow/Snakefile --nolock
--cores 1 --dry-run --printshellcmds example` succeeded and planned five jobs.
The included example DAG therefore builds without the author-side local
configuration or source-workspace paths. This does not establish a fresh conda
installation or hosted CI success.

The default importer passes explicit package, output and fragment paths to its
AG2 subprocesses. Its sequence-edit package route selects only the AG2 artifact;
unused research-root configuration does not require author-side source data.
The downloader verifies both Zenodo's checksum and the pinned release SHA256,
and checks archive member paths and types before extraction.

The existing suite retains isolated CRISPRi tests for alternate benchmark
configurations and script/helper dependencies, plus configured-output comparison
checks. The root agent runs the full suite and archive-only statistics. The
associated path-reference scan found no additional stale paths requiring edits.

Evidence is in `results/pre_submission_portability_review/`:
`release_tests_fixed.log`, `space_root_fixed.log`, `pairwise_real_preflight.log`
and `clean_ci.log`. The earlier
`space_root.log` and `contract_probes.json` retain the original failure evidence.
