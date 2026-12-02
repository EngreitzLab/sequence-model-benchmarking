"""Render actual panels with explicit and globally selected display overrides."""

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from matplotlib.colors import to_hex, to_rgb

REPO = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO / "config/benchmarks/crispri_example.yaml"
CASES = [
    ("figures/figure_1/render_crispri.py", "1b2", ["--panels", "1b2"], "Config override sentinel"),
    ("figures/figure_2/render_crispri.py", "2b", ["--panels", "2b"], "#123abc"),
    ("figures/supplementary/figure_s1/render.py", "s1_key", ["--panels", "s1_key", "--no-assembly"], "Config override sentinel"),
    ("figures/supplementary/figure_s2/render_crispri.py", "s2a", [], "#123abc"),
]


@pytest.fixture
def render_inputs(tmp_path):
    results = tmp_path / "numerical inputs"
    auprc = results / "crispri/auprc/k562_figure1"
    auprc.mkdir(parents=True)
    for name in ["statistics", "pvalues"]:
        shutil.copyfile(REPO / f"tests/expected/crispri/example_{name}.tsv", auprc / f"{name}.tsv")
    cfg = yaml.safe_load(DEFAULT_CONFIG.read_text())
    curves = [dict(pred_uid=model, recall=recall, precision=precision)
              for model in cfg["predictors"] for recall, precision in [(0., 1.), (.7, .5), (1., .2)]]
    pd.DataFrame(curves).to_csv(auprc / "pr_curves.tsv", sep="\t", index=False)
    agreement = results / "crispri/model_agreement"
    agreement.mkdir()
    shutil.copyfile(REPO / "figures/figure_2/source_data/2b_statistics.tsv", agreement / "statistics.tsv")
    feature = results / "crispri/feature_separation/s2a"
    feature.mkdir(parents=True)
    source = REPO / "figures/supplementary/figure_s2/source_data"
    stats = pd.read_csv(source / "s2a_statistics.tsv", sep="\t").replace({"model": {"rE2G": "comparator"}})
    stats.to_csv(feature / "cliffs_delta_statistics.tsv", sep="\t", index=False)
    shutil.copyfile(source / "s2a_crispri_cliffs_delta.tsv", feature / "crispri_cliffs_delta.tsv")
    shutil.copyfile(source / "s2a_intervals.tsv", feature / "cliffs_delta_intervals.tsv")
    pd.DataFrame(columns=["feature", "p_value", "p_upper_display_bound"]).to_csv(feature / "pvalues.tsv", sep="\t", index=False)
    cfg["display"]["labels"]["ag_rna_gradient_dual"] = "Config override sentinel"
    cfg["display"]["agreement_colors"] = ["#123abc"] * 3
    cfg["display"]["colors"]["ag_permutation_midpoint"] = "#123abc"
    cfg["display"]["feature_family_colors"] = {key: "#123abc" for key in cfg["display"]["feature_family_colors"]}
    alternate = tmp_path / "benchmark with spaces.yaml"
    alternate.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return results, alternate


@pytest.mark.parametrize("script,panel,flags,sentinel", CASES)
@pytest.mark.parametrize("mode", ["explicit", "global"])
def test_rendered_override_and_provenance(tmp_path, render_inputs, script, panel, flags, sentinel, mode):
    results, alternate = render_inputs
    local = tmp_path / "local.yaml"
    local.write_text(yaml.safe_dump({"benchmarks": {"crispri": str(alternate if mode == "global" else DEFAULT_CONFIG)}}))
    output = tmp_path / "rendered outputs"
    command = [sys.executable, str(REPO / script), "--results", str(results), "--outdir", str(output), *flags]
    if mode == "explicit":
        command += ["--benchmark-config", str(alternate)]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", SMB_LOCAL_CONFIG=str(local))
    run = subprocess.run(command, env=env, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert sentinel in (output / f"{panel}.svg").read_text()
    record = json.loads((output / "crispri_render_provenance.json").read_text())
    assert record["inputs"]["benchmark_config"]["sha256"] == hashlib.sha256(alternate.read_bytes()).hexdigest()
    assert record["inputs"]["benchmark_config"]["path"].endswith(alternate.name)
    assert record["outputs"][panel + "_svg"]["sha256"] == hashlib.sha256((output / f"{panel}.svg").read_bytes()).hexdigest()


@pytest.mark.parametrize("script,panel,flags,sentinel", CASES)
def test_explicit_missing_render_config_fails(tmp_path, script, panel, flags, sentinel):
    missing = tmp_path / "missing benchmark.yaml"
    output = tmp_path / "output"
    command = [sys.executable, str(REPO / script), "--outdir", str(output), "--benchmark-config", str(missing), *flags]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    run = subprocess.run(command, env=env, capture_output=True, text=True)
    assert run.returncode != 0 and str(missing) in run.stderr
    assert not output.exists()
