"""Exercise configuration and code changes through real isolated Snakemake runs."""

import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

from common import config

REPO = Path(__file__).resolve().parents[2]
SCORE = "score__ag_rna_gradient_dual"


@pytest.fixture
def isolated_workflow(tmp_path):
    root = tmp_path / "companion checkout"
    for directory in ["workflow/scripts/common", "workflow/scripts/crispri", "resources/example/crispri"]:
        shutil.copytree(REPO / directory, root / directory,
                        ignore=shutil.ignore_patterns("__pycache__"))
    for name in ["workflow/Snakefile", "workflow/rules/crispri.smk",
                 "config/config.yaml", "config/benchmarks/crispri.yaml", "config/benchmarks/crispri_example.yaml"]:
        target = root / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO / name, target)
    software = config.load()["software"]
    local = {"analyses": ["crispri"], "results_dir": "outputs",
             "data_dir": "resources/example/crispri",
             "software": {"python": sys.executable,
                          "rscript": software["rscript"],
                          "r_libs": software.get("r_libs")}}
    (root / "config/local.yaml").write_text(yaml.safe_dump(local))
    executable = Path(sys.executable).with_name("snakemake")
    if not executable.exists():
        found = shutil.which("snakemake")
        if not found:
            pytest.skip("Snakemake is unavailable")
        executable = Path(found)
    env = os.environ | {"SMB_LOCAL_CONFIG": str(root / "config/local.yaml"),
                        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
                        "MKL_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"}

    def run(*extra, target="crispri_example_cohorts"):
        result = subprocess.run(
            [str(executable), "-s", "workflow/Snakefile", "--cores", "1",
             target, *extra], cwd=root, env=env,
            text=True, capture_output=True,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout + result.stderr

    return root, run


def observations(root):
    return pd.read_csv(root / "outputs/example/crispri/cohorts/k562/observations.tsv.gz",
                       sep="\t", float_precision="round_trip")


def test_workflow_uses_alternative_benchmark_config(isolated_workflow):
    root, run = isolated_workflow
    run()
    original = observations(root)
    alternate = yaml.safe_load((root / "config/benchmarks/crispri_example.yaml").read_text())
    alternate["predictors"]["ag_rna_gradient_dual"]["orientation"] = -1
    alternate_path = root / "config/reversed gradient.yaml"
    alternate_path.write_text(yaml.safe_dump(alternate))
    local_path = root / "config/local.yaml"
    local = yaml.safe_load(local_path.read_text())
    local["benchmarks"] = {"crispri": "config/reversed gradient.yaml"}
    local_path.write_text(yaml.safe_dump(local))
    run()
    changed = observations(root)
    nonzero = original[SCORE].notna() & original[SCORE].ne(0)
    assert nonzero.sum() > 0
    np.testing.assert_array_equal(changed.loc[nonzero, SCORE], -original.loc[nonzero, SCORE])


@pytest.mark.parametrize("source", ["build_k562_cohorts.py", "crispri_lib.py"])
def test_code_change_rebuilds_cohort_outputs(isolated_workflow, source):
    root, run = isolated_workflow
    run()
    original = observations(root)
    assert "Nothing to be done" in run("--dry-run")
    path = root / "workflow/scripts/crispri" / source
    text = path.read_text()
    if source == "build_k562_cohorts.py":
        old = 'score = lib.oriented(joined[spec["column"]].fillna(np.nan), spec["orientation"])'
        assert old in text
        text = text.replace(old, old.replace("score = ", "score = 2 * "), 1)
    else:
        text += "\n_original_oriented = oriented\ndef oriented(values, orientation):\n    return 2 * _original_oriented(values, orientation)\n"
    path.write_text(text)
    # Ensure the changed code is newer even on filesystems with coarse timestamps.
    newest = max(p.stat().st_mtime for p in (root / "outputs").rglob("*") if p.is_file())
    os.utime(path, (newest + 2, newest + 2))
    pending = run("--dry-run")
    assert "rule crispri_example_cohorts:" in pending
    run()
    changed = observations(root)
    nonzero = original[SCORE].notna() & original[SCORE].ne(0)
    assert nonzero.sum() > 0
    np.testing.assert_array_equal(changed.loc[nonzero, SCORE], 2 * original.loc[nonzero, SCORE])


def test_r_metric_dependencies_schedule_recalculation(isolated_workflow):
    root, run = isolated_workflow
    run(target="crispri_example_auprc")
    assert "Nothing to be done" in run("--dry-run", target="crispri_example_auprc")
    files = ["workflow/scripts/crispri/auprc_metrics.R",
             "workflow/scripts/common/load_crispr_comparison.R",
             "workflow/scripts/common/vendor/crispr_comparison/crisprComparisonPlotFunctions.R",
             "workflow/scripts/common/vendor/crispr_comparison/crisprComparisonBootstrapFunctions.R"]
    for name in files:
        path = root / name
        original = path.read_bytes()
        stamp = path.stat()
        path.write_bytes(original + b"\n# Dependency regression change.\n")
        newest = max(p.stat().st_mtime for p in (root / "outputs").rglob("*") if p.is_file())
        os.utime(path, (newest + 2, newest + 2))
        pending = run("--dry-run", target="crispri_example_auprc")
        assert "rule crispri_example_auprc:" in pending, name
        path.write_bytes(original)
        os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
