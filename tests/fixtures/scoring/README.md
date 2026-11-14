# Scoring test fixtures

| File | Contents |
|---|---|
| `tiny.fa`, `tiny.fa.fai` | Two synthetic records (`chrA` 250 bp in mixed case, `chrB` 100 bp with N) written by a seeded generator (`random.Random(7)`), 60 bases per line, with a hand-computed faidx index. Used to test FASTA reading and N padding at both chromosome ends. |

All other scoring fixtures (genes, annotation tables, stub models) are built inside the tests.
