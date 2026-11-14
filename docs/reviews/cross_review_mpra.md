# Independent MPRA preparation and forward-scoring review

Reviewed 2026-11-13 by the CTCF/scoring owner, independently of the MPRA
implementation. Scope: `mpra/prepare_sequences.py`, `constructs.py`,
`scoring/explicit_forward.py`, `config/scoring/mpra.yaml`, and the existing
reporter/endogenous reductions. No inference was run for this review.

Reporter reconstruction replaces the GenBank enhancer/promoter/barcode
features in their original 1-based inclusive positions, then uses the frozen
6,212 bp construct offset in a 16,384 bp input. Flank hashes and the assembled
construct hash are checked. The two reporter-exon intervals shift by both
insert-length deltas; they include the intended barcode-bearing readout.
The MPRA test compares these intervals to archived scoring intervals rather
than deriving its expected values from the new builder.

Endogenous reconstruction orients the donor promoter to the host strand,
retains frozen native exons, and independently checks each frozen shuffle
block's source sequence, seed and alternate sequence. Blocks overlapping the
promoter replacement are excluded. Focal restoration and matched background
share the same host/promoter/replicate. Every assembled final input must match
the released sequence SHA; thus a strand, footprint or restoration error
cannot pass merely because the new builder agrees with itself. The source
selection uses three fixed replicate backgrounds and never substitutes a
new random realization.

The forward scorer validates organism, selected track metadata and sequence
hashes before scoring, resolves FASTA paths relative to the manifest, and
sums disjoint mask intervals at 1 bp. MPRA selects unstranded K562 polyA+
track 571 for both contexts. This avoids introducing strand-dependent changes
when the donor is reverse-complemented into a minus-strand host. No reverse-
complement ensemble or output transformation is introduced. Parameter fitting
continues to consume per-sequence/per-construct sums and matched readouts;
the renderer receives final numerical outputs.

One reproducibility defect was returned to the MPRA owner: the generic
forward resume signature initially identified weights only by path,
size and mtime, while `archived_checkpoint_sha256` was informational.
The requested correction verifies the expected checkpoint SHA before GPU
execution and binds code hashes into resume metadata. The final patch was inspected: inference computes the checkpoint SHA before
model loading, rejects an expected-checksum mismatch, and binds both scorer
and helper code hashes into run metadata. The MPRA rule passes the archived
checksum. CPU prepare-only mode records the expected identity without
loading weights. This review does not establish network numerical
parity, fresh environment reproducibility or validity of changed checkpoints.

A separate CPU regression test (`tests/scoring/test_forward_guard.py`)
confirms that a changed checkpoint is rejected before any model load.

No scientific readout or matched-background defect was found in the inspected
MPRA preparation/reduction code. Full cohort hash-check completion is reported
by the MPRA owner separately; this review does not claim to have rerun that
large preparation check.
