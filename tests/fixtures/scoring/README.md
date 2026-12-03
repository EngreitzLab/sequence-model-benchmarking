# Scoring test fixtures

| File | Contents |
|---|---|
| `tiny.fa`, `tiny.fa.fai` | Two synthetic records (`chrA` 250 bp in mixed case, `chrB` 100 bp with N) written by a seeded generator (`random.Random(7)`), 60 bases per line, with a hand-computed faidx index. Used to test FASTA reading and N padding at both chromosome ends. |
| `ag2/task15_k562_permutation_calls.tsv` | 25 manuscript K562 pairs of the AG2 permutation run (research Task 15 r3): 22 scored pairs, 5 to 6 per AG1 context length, taken every 400th scored pair in input order, plus the first two `out_of_context` and the first `missing_annotation` pair. Columns: the plan geometry of `sp_analysis/data/task15_alphagenome2/prepared/r3/permutation/pairs.parquet`, the reference and ten alternate exon sums from `r3_20261120/permutation/values.parquet`, and `score_oriented`, `failure_reason` and `n_permutations` of the deposited `alphagenome2_crispri_scores_v1/k562_permutation.tsv.gz` |
| `ag2/task15_k562_gradient_geometry.tsv` | 11 manuscript K562 RNA-gradient pairs (research Task 15 r1) of the first four genes with both scored and out-of-context pairs and the first unresolved gene: the returned interval (`genes.tsv`), the research `raw_score` and `mean_abs_gradient` (`scores.tsv`) and the deposited eligibility, failure reason and `normalized_score` |

Both AG2 fixtures hold published manuscript data only; Task 16 data are read in
place by local-only tests and never copied.

All other scoring fixtures (genes, annotation tables, stub models) are built inside the tests.
