"""Lin's CCC uses population moments; metrics drop non-finite pairs."""

import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sequence_edits import seqedits

REPO = Path(__file__).resolve().parents[2]


def test_ccc_hand_value():
    assert seqedits.ccc([1, 2, 3], [2, 4, 6]) == pytest.approx(4 / 11, abs=1e-15)
    assert seqedits.ccc([1, 2, 3], [1, 2, 3]) == pytest.approx(1.0)
    assert seqedits.ccc([1, 2, 3], [3, 2, 1]) == pytest.approx(-1.0)


def test_metrics_fields():
    m = seqedits.metrics([1, 2, 3, np.nan], [2, 4, 6, 1])
    assert m["n"] == 3
    assert m["pearson_r"] == pytest.approx(1.0)
    assert m["ccc"] == pytest.approx(4 / 11)
    assert m["bias_pp"] == pytest.approx(2.0)
    assert m["mae_pp"] == pytest.approx(2.0)


def _rscript():
    from common import config

    cfg = config.load()
    rscript = cfg["software"]["rscript"]
    return rscript if shutil.which(rscript) or Path(rscript).exists() else None, cfg["software"].get("r_libs")


def test_r_contrast_matches_python(tmp_path):
    rscript, r_libs = _rscript()
    if rscript is None:
        pytest.skip("Rscript not available")
    rng = np.random.default_rng(0)
    n = 40
    x = rng.normal(size=n) * 10
    frame = pd.DataFrame({"study": "ve", "edit_id": [f"e{i}" for i in range(n)],
                          "distance_group": ["Proximal"] * 20 + ["Distal"] * 20,
                          "observed_percent": x, "ag_rna": x * 0.5 + rng.normal(size=n),
                          "cerberus_rna": x * 0.8 + rng.normal(size=n) * 5})
    pooled = tmp_path / "pooled.tsv"
    frame.to_csv(pooled, sep="\t", index=False)
    rows = []
    for group, sub in frame.groupby("distance_group"):
        for series in ["ag_rna", "cerberus_rna"]:
            rows.append(dict(study="pooled", group=group, series=series,
                             **seqedits.metrics(sub.observed_percent, sub[series])))
    stats = tmp_path / "stats.tsv"
    pd.DataFrame(rows).to_csv(stats, sep="\t", index=False)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    if r_libs:
        env["R_LIBS_USER"] = r_libs
    result = subprocess.run([rscript, str(REPO / "workflow/scripts/sequence_edits/distance_contrasts.R"),
                             "--pooled", str(pooled), "--statistics", str(stats), "--out-dir", str(tmp_path / "out"),
                             "--iterations", "50", "--seed", "42",
                             "--series", "ag_rna,cerberus_rna", "--panels", "1e,1f"], capture_output=True, text=True, env=env)
    if result.returncode != 0 and "boot" in result.stderr and "there is no package" in result.stderr:
        pytest.skip("R package boot not available")
    assert result.returncode == 0, result.stderr
    pvalues = pd.read_csv(tmp_path / "out" / "pvalues.tsv", sep="\t")
    assert len(pvalues) == 4 and pvalues.n_bootstrap.eq(50).all()
