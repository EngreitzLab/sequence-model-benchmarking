"""Guard the vendored AUPRC implementation against accidental edits."""

from pathlib import Path

from common.provenance import sha256

VENDOR = Path(__file__).resolve().parents[2] / "workflow/scripts/common/vendor/crispr_comparison"
EXPECTED = {
    "crisprComparisonPlotFunctions.R": "80310359b4be6a428702c61dcf2923f1385be024881a63f86fc10a5351885625",
    "crisprComparisonBootstrapFunctions.R": "81a90d9975e7b70acbd0bbc214ab80d62b2b7fac45b9441bd18820219ee5dbe6",
}


def test_vendored_metric_files_unchanged():
    for name, digest in EXPECTED.items():
        assert sha256(VENDOR / name) == digest, name
