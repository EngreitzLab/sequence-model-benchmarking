# CTCF preparation cross-review

Reviewer: `mpra_ablations_high`.

The new allele builder applies alternate strings in reference-coordinate
order, verifies each supplied native/alternate checksum, and verifies the
final fixed-length allele checksum. This covers deletions, cassette
insertions and frozen scrub realizations without changing their random
seeds. The generated manifests contain 160 human and nine Car2 sequences.
Human RNA and contact baseline comparisons remain within each locus and
background before averaging loci; Car2 retains its CE1-deleted baseline.
The source-verification script separately checks cassette polarity and
reconstructs the promoter-selected exon masks from GENCODE.

A substantive readout error was found in the new human preparation route.
`promoter_exon_masks.tsv` has no `region_name` column. Concatenating those
rows onto the original regions left the promoter-specific readout unnamed,
while the full-gene exon union retained its original name. The original human staging code expects
`target_promoter_exon_union`. The owner labeled the new masks explicitly
before concatenation and regenerated the manifests. The new regression
`test_promoter_mask_keeps_distinct_region_name` checks distinct full-gene and
promoter-selected intervals. Regenerated human manifests now contain the
promoter-selected name. DNA hashes alone do not detect a readout-region error.

The contact scorer preserves the original 2,048 bp bins and mean over the
Cartesian product of enhancer/promoter bins. Independent CPU checks covered
an interval crossing a bin boundary and a two-bin versus one-bin reduction
with an analytically known mean. Organism indices were checked in the new
manifests: human=0, Car2 mouse=1. The human contact rule explicitly selects
the target promoter and enhancer regions; native and scrubbed baselines
remain separate in the manifest. No GPU inference was executed.

The owner's parallel MPRA review identified the lack of checkpoint-content
verification in the generic forward scorer. An optional expected SHA-256,
actual checkpoint-content hash and code hashes were added before model
loading. The final contact scorer and CTCF rules carry the expected checksum,
actual checkpoint-content hash and code hashes. The owner's independent
changed-weights guard test passed. All seven CTCF contract tests passed in
this review, including the promoter-mask regression and staged comparisons.
