"""Hand-derivable checks of the ablation readouts and bootstrap mechanics."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts" / "ablations"))
import ablation_io as io  # noqa: E402

FIXTURES = REPO / "tests/fixtures/ablations"
EXPECTED = json.loads((REPO / "tests/expected/ablations/expected_values.json").read_text())


def test_percent_decrease_signed_linear():
    e = EXPECTED["percent_decrease"]
    np.testing.assert_allclose(io.percent_decrease(e["edited"], e["native"]), e["expected"], atol=1e-6)


def test_relative_auprc_decrease_uses_native_denominator():
    e = EXPECTED["relative_auprc_decrease"]
    np.testing.assert_allclose(io.relative_auprc_decrease(e["native"], e["edited"]), e["expected"], atol=1e-12)


def test_translated_contrast_is_mean_of_individual_differences():
    e = EXPECTED["translated_contrasts"]
    out = io.translated_contrasts(e["actual"], e["translated"])
    np.testing.assert_allclose(out["contrasts"], e["contrasts"], atol=1e-12)
    assert out["mean"] == pytest.approx(e["mean"], abs=1e-12)


def test_gene_bootstrap_resamples_whole_genes_with_multiplicity():
    d = pd.read_csv(FIXTURES / "class_means.tsv", sep="\t")
    groups = np.where(d["class"].eq("positive"), 0, 1)
    values = d[["value_a", "value_b"]].to_numpy(float)
    est, draws = io.gene_bootstrap_class_means(values, d.gene_id.to_numpy(), groups, n_boot=7, seed=3, batch=3)
    np.testing.assert_allclose(est[0], EXPECTED["class_means"]["positive"])
    np.testing.assert_allclose(est[1], EXPECTED["class_means"]["negative"])
    genes = np.unique(d.gene_id)
    rng = np.random.default_rng(3)
    sampled = np.concatenate([rng.integers(0, 3, size=(n, 3)) for n in (3, 3, 1)])
    for b, picks in enumerate(sampled):
        rows = pd.concat([d.loc[d.gene_id.eq(genes[i])] for i in picks])  # every pair of each sampled gene
        for g, label in enumerate(["positive", "negative"]):
            block = rows.loc[rows["class"].eq(label), ["value_a", "value_b"]]
            if len(block):
                np.testing.assert_allclose(draws[b, g], block.mean().to_numpy())


def _rscript():
    sys.path.insert(0, str(REPO / "workflow" / "scripts"))
    from common import config

    cfg = config.load()
    rscript = cfg["software"]["rscript"]
    if shutil.which(rscript) is None and not Path(rscript).exists():
        pytest.skip("Rscript not available")
    env = os.environ.copy()
    if cfg["software"].get("r_libs"):
        env["R_LIBS_USER"] = cfg["software"]["r_libs"]
    env["OMP_NUM_THREADS"] = "1"
    return rscript, env


def test_r_gene_bootstrap_two_genes(tmp_path):
    rscript, env = _rscript()
    script = REPO / "workflow/scripts/ablations/auprc_bootstrap.R"
    subprocess.run([rscript, "--vanilla", str(script), str(FIXTURES / "bootstrap_two_genes.tsv"), str(tmp_path),
                    "40", "11", "-", "picks"], check=True, env=env, capture_output=True)
    e = EXPECTED["two_gene_bootstrap"]
    points = pd.read_csv(tmp_path / "auprc_points.tsv", sep="\t").set_index("series_id").estimate
    assert points["score__a"] == pytest.approx(e["point_auprc"], abs=1e-12)
    assert points["rna__x"] == pytest.approx(e["point_rna"], abs=1e-12)
    draws = pd.read_csv(tmp_path / "bootstrap_draws.tsv", sep="\t")
    picks = pd.read_csv(tmp_path / "bootstrap_picks.tsv", sep="\t")
    assert len(draws) == len(picks) == 40
    for draw, pick in zip(draws.itertuples(), picks.itertuples()):
        genes = pick.genes.split(",")
        assert len(genes) == 2
        both = len(set(genes)) == 2
        assert draw.score__a == pytest.approx(e["draw_auprc"]["both_genes" if both else "one_gene_twice"], abs=1e-12)
        assert draw.rna__x == pytest.approx(e["draw_rna"][pick.genes], abs=1e-12)
    # Same seed, same draws.
    again = tmp_path / "again"
    subprocess.run([rscript, "--vanilla", str(script), str(FIXTURES / "bootstrap_two_genes.tsv"), str(again),
                    "40", "11", "-", "picks"], check=True, env=env, capture_output=True)
    assert (again / "bootstrap_picks.tsv").read_text() == (tmp_path / "bootstrap_picks.tsv").read_text()
