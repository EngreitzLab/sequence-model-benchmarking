"""Hand-computed endpoint-trimmed AUPRC; run the vendored R estimator."""

import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from common import config

REPO = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("weighted,expected,baseline", [
    (False, [7/20, 2/3, 3/20], .5),
    (True, [17/42, 3/5, 51/350], 5/9),
])
def test_hand_auprc(tmp_path, weighted, expected, baseline):
    cfg = config.load()["software"]
    rscript = cfg["rscript"]
    if not (shutil.which(rscript) or Path(rscript).is_file()):
        pytest.skip("Rscript unavailable")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    if cfg.get("r_libs"):
        env["R_LIBS_USER"] = cfg["r_libs"]
    command = [rscript, "--vanilla", str(REPO / "workflow/scripts/crispri/auprc_metrics.R"),
        "--input", str(REPO / "tests/fixtures/crispri/auprc_hand.tsv"), "--outdir", str(tmp_path),
        "--common-dir", str(REPO / "workflow/scripts/common"), "--iterations", "0",
        "--curves", "weighted" if weighted else "rocr"]
    if weighted:
        command.append("--weighted")
    run = subprocess.run(command, env=env, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    table = pd.read_csv(tmp_path / "point_statistics.tsv", sep="\t").set_index("model_id")
    np.testing.assert_allclose(table.loc[["tied", "perfect", "reversed"], "auprc"], expected, atol=1e-14, rtol=0)
    np.testing.assert_allclose(table.baseline_precision, baseline, atol=1e-14, rtol=0)
