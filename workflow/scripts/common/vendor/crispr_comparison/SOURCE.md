# Vendored CRISPR_comparison metric functions

| File | SHA-256 |
|---|---|
| `crisprComparisonPlotFunctions.R` | `80310359b4be6a428702c61dcf2923f1385be024881a63f86fc10a5351885625` |
| `crisprComparisonBootstrapFunctions.R` | `81a90d9975e7b70acbd0bbc214ab80d62b2b7fac45b9441bd18820219ee5dbe6` |

Both files are unmodified copies of `workflow/scripts/` from
[CRISPR_comparison](https://github.com/EngreitzLab/CRISPR_comparison) commit
`e77135d3729f0255ebf778efeb7f1738a4ef319f`, which includes the PR-calculation
fix in `0cb04b0`. The upstream MIT License, copyright (c) 2025 Andreas R.
Gschwind, is copied unchanged into [`LICENSE`](LICENSE) from the same commit.
Its SHA-256 is `71c9617ce42f9fff7978f659ce32a0ec3b2049511b05c8f1b20c9e57e9b07a84`.

`../../load_crispr_comparison.R` evaluates only the function assignments in
these files, so their plotting-package imports are not required for numerical
work. The reported AUPRC is the trapezoidal area under yardstick PR vertices
with the first and last points removed (caTools), as in the source benchmark.
It is not average precision. Changes to these files alter every AUPRC in the
paper; `tests/common/test_vendor_checksums.py` guards them.
