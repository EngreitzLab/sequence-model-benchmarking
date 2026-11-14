# MPRA test fixtures

`toy_pairs.tsv` is one library with a negative control (`CTCF`) and two
enhancers tested on two promoters. Expression is generated exactly from
log2 Expr = log2 P_basal + R * a_e with log2 P_basal = 0 and -2,
R = 1 and 3, and per-pair effects R * (1, 2). Expected values are derived
by hand in `tests/expected/mpra/README.md`.
