"""Exercise explicit benchmark configs through the real cohort CLI."""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO / "config/benchmarks/crispri_example.yaml"
EXAMPLE = REPO / "resources/example/crispri"


def cohort_command(config_path, output):
    files = {
        "benchmark": ("crispri_k562_benchmark_v1", "k562_crispri_benchmark.tsv.gz"),
        "ag-gradient": ("alphagenome_crispri_k562_scores_v1", "rna_gradient_dual_window_1mb.tsv.gz"),
        "ag-permutation": ("alphagenome_crispri_k562_scores_v1", "permutation_midpoint_10perm.tsv.gz"),
        "cerberus-gradient": ("cerberus_crispri_scores_v1", "rna_gradient.tsv.gz"),
        "cerberus-permutation": ("cerberus_crispri_scores_v1", "permutation.tsv.gz"),
        "comparators": ("crispri_comparator_scores_v1", "k562_comparators.tsv.gz"),
        "abc-dnase-candidates": ("crispri_comparator_scores_v1", "k562_abc_dnase_candidates.tsv.gz"),
    }
    command = [
        sys.executable, str(REPO / "workflow/scripts/crispri/build_k562_cohorts.py"),
        "--config", str(config_path), "--outdir", str(output), "--skip-expected",
    ]
    for argument, (artifact, filename) in files.items():
        command += ["--" + argument, str(EXAMPLE / artifact / filename)]
    return command


def run_cohort(config_path, output, local_config):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               SMB_LOCAL_CONFIG=str(local_config))
    return subprocess.run(cohort_command(config_path, output), env=env, capture_output=True, text=True)


def test_explicit_cli_orientation_changes_nonzero_scores_and_provenance(tmp_path):
    cfg = yaml.safe_load(DEFAULT_CONFIG.read_text())
    cfg["predictors"]["ag_rna_gradient_dual"]["orientation"] = -1
    alternate = tmp_path / "reversed.yaml"
    alternate.write_text(yaml.safe_dump(cfg, sort_keys=False))
    # A standalone --config is independent of the workflow's local override.
    local = tmp_path / "local.yaml"
    local.write_text("benchmarks:\n  crispri: nonexistent_global_config.yaml\n")
    outputs = [tmp_path / "default", tmp_path / "reversed"]
    for path, output in zip([DEFAULT_CONFIG, alternate], outputs):
        result = run_cohort(path, output, local)
        assert result.returncode == 0, result.stderr
    before, after = [pd.read_csv(out / "observations.tsv.gz", sep="\t", float_precision="round_trip")
                     for out in outputs]
    column = "score__ag_rna_gradient_dual"
    nonzero = np.isfinite(before[column]) & before[column].ne(0)
    assert nonzero.sum() == 417
    np.testing.assert_array_equal(after.loc[nonzero, column], -before.loc[nonzero, column])
    assert not after.loc[nonzero, column].eq(before.loc[nonzero, column]).any()
    pd.testing.assert_frame_equal(before.drop(columns=column), after.drop(columns=column))
    for path, output, orientation in zip([DEFAULT_CONFIG, alternate], outputs, [1, -1]):
        record = json.loads((output / "provenance.json").read_text())
        assert record["inputs"]["config"]["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
        assert record["inputs"]["config"]["path"].endswith(path.name)
        assert record["command"][record["command"].index("--config") + 1] == str(path)
        assert record["parameters"]["predictors"]["ag_rna_gradient_dual"]["orientation"] == orientation


@pytest.mark.parametrize("content,expected", [
    (None, "missing.yaml"), ("", "nonempty mapping"),
    ("[]\n", "nonempty mapping"), ("predictors: [\n", "Invalid CRISPRi benchmark config"),
])
def test_invalid_explicit_config_fails_without_fallback(tmp_path, content, expected):
    path = tmp_path / "missing.yaml"
    if content is not None:
        path.write_text(content)
    local = tmp_path / "local.yaml"
    local.write_text(yaml.safe_dump({"benchmarks": {"crispri": str(DEFAULT_CONFIG)}}))
    output = tmp_path / "output"
    result = run_cohort(path, output, local)
    assert result.returncode != 0
    assert str(path) in result.stderr and expected in result.stderr
    assert not output.exists()


@pytest.mark.parametrize("orientation", [0, True, "-1"])
def test_invalid_orientation_is_not_silently_applied(tmp_path, orientation):
    cfg = yaml.safe_load(DEFAULT_CONFIG.read_text())
    cfg["predictors"]["ag_rna_gradient_dual"]["orientation"] = orientation
    path = tmp_path / "invalid_orientation.yaml"
    path.write_text(yaml.safe_dump(cfg))
    result = run_cohort(path, tmp_path / "output", tmp_path / "absent_local.yaml")
    assert result.returncode != 0
    assert "Score orientation must be +1 or -1" in result.stderr
    assert not (tmp_path / "output").exists()
