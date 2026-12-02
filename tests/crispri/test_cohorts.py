"""Rebuild cohorts from staged pair-level artifacts; check frozen identities."""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from common import config
from crispri.build_heldout_cohorts import track_value

REPO = Path(__file__).resolve().parents[2]
CFG = REPO / "config/benchmarks/crispri.yaml"


def build(data, out, heldout=False, example=False):
    kind = "heldout" if heldout else "k562"
    files = {
        "benchmark": (f"crispri_{kind}_benchmark_v1", f"{kind}_crispri_benchmark.tsv.gz"),
        "ag-gradient": (f"alphagenome_crispri_{kind}_scores_v1", "rna_gradient_dual_window_1mb.tsv.gz"),
        "ag-permutation": (f"alphagenome_crispri_{kind}_scores_v1", "permutation_midpoint_10perm_tracks.tsv.gz" if heldout else "permutation_midpoint_10perm.tsv.gz"),
        "cerberus-gradient": ("cerberus_crispri_scores_v1", "rna_gradient.tsv.gz"),
        "cerberus-permutation": ("cerberus_crispri_scores_v1", "permutation.tsv.gz"),
        "comparators": ("crispri_comparator_scores_v1", f"{kind}_comparators.tsv.gz"),
    }
    if not example:
        files["ag2-gradient"] = ("alphagenome2_crispri_scores_v1", f"{kind}_rna_gradient.tsv.gz")
        files["ag2-permutation"] = ("alphagenome2_crispri_scores_v1", f"{kind}_permutation.tsv.gz")
    if not heldout:
        files["abc-dnase-candidates"] = ("crispri_comparator_scores_v1", "k562_abc_dnase_candidates.tsv.gz")
    command = [sys.executable, str(REPO / f"workflow/scripts/crispri/build_{kind}_cohorts.py"),
        "--config", str(REPO / "config/benchmarks/crispri_example.yaml" if example else CFG), "--outdir", str(out)]
    for arg, (artifact, filename) in files.items():
        command += ["--" + arg, str(data / artifact / filename)]
    if heldout:
        command += ["--permutation-tracks", str(REPO / "resources/reference/crispri_heldout_permutation_tracks.tsv")]
    if example:
        command.append("--skip-expected")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    run = subprocess.run(command, env=env, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    return pd.read_csv(out / "observations.tsv.gz", sep="\t", float_precision="round_trip")


def test_example_cohorts(tmp_path):
    build(REPO / "resources/example/crispri", tmp_path, example=True)
    actual = pd.read_csv(tmp_path / "cohort_counts.tsv", sep="\t")
    expected = pd.read_csv(REPO / "tests/expected/crispri/example_cohort_counts.tsv", sep="\t")
    pd.testing.assert_frame_equal(actual, expected)


@pytest.fixture(scope="module")
def cohorts(tmp_path_factory):
    data = Path(config.load()["data_dir"])
    if not (data / "crispri_k562_benchmark_v1/k562_crispri_benchmark.tsv.gz").exists():
        pytest.skip("CRISPRi release data absent")
    out = tmp_path_factory.mktemp("crispri_cohorts")
    return data, build(data, out / "k562"), build(data, out / "heldout", heldout=True)


@pytest.mark.requires_data
def test_frozen_cohort_identities_and_labels(cohorts):
    _, k562, heldout = cohorts
    for frame, flag, n, positive, panel in [(k562,"figure1",10356,471,"1b"), (heldout,"figure1d",2460,72,"1d")]:
        subset = frame[frame["cohort__"+flag]]
        frozen = pd.read_csv(REPO / f"figures/figure_1/source_data/{panel}_cohort_links.tsv", sep="\t", float_precision="round_trip")
        assert len(subset) == n and subset.Regulated.sum() == positive
        assert set(subset.name) == set(frozen.name)
        assert (subset.Significant & subset.EffectSize.lt(0)).equals(subset.Regulated)
        assert subset.ValidConnection.all()
        if panel == "1d":
            np.testing.assert_array_equal(subset.set_index("name").loc[frozen.name,"weight"], frozen.weight)
    fixed = k562[k562.cohort__shared_seven]
    assert len(fixed) == 9053 and fixed.Regulated.sum() == 433
    assert set(heldout.ExperimentCellType) == {"GM12878", "HCT116", "Jurkat", "WTC11"}
    assert (heldout[heldout.cohort__figure1d].distance_group == "outside_bins").sum() == 0
    assert (heldout[heldout.cohort__shared_five].distance_group == "outside_bins").sum() == 0


@pytest.mark.requires_data
def test_corrected_dnase_and_wtc11_scores(cohorts):
    _, k562, heldout = cohorts
    index = ["ExperimentCellType", "chrom", "chromStart", "chromEnd", "measuredGeneSymbol"]
    primary = k562.set_index(index)
    pooled = heldout.set_index(index)
    # Two overlapping candidates for LRRC47 and PEX10, and the repaired FEZ1 target.
    for frame, key, expected in [
        (primary, ("K562", "chr1", 3803570, 3805848, "LRRC47"), 0.10207481555749254),
        (primary, ("K562", "chr11", 125532640, 125533140, "FEZ1"), 0.3613673063268209),
        (pooled, ("WTC11", "chr1", 3070011, 3070510, "PEX10"), 0.00392220962717875),
    ]:
        assert frame.loc[key, "score__re2g_dnase"] == pytest.approx(expected, rel=0, abs=1e-14)
    wtc11 = pooled.loc[("WTC11", "chr1", 2545925, 2546424, "PEX10")]
    assert wtc11.score__cerberus_permutation == pytest.approx(0.002879905700683594, rel=0, abs=1e-15)


@pytest.mark.requires_data
def test_heldout_single_track_extraction_for_every_retained_pair(cohorts):
    data, _, heldout = cohorts
    raw = pd.read_csv(data / "alphagenome_crispri_heldout_scores_v1/permutation_midpoint_10perm_tracks.tsv.gz",
        sep="\t", dtype={"track_indices":str, "track_mean_lfcs":str}, float_precision="round_trip").set_index("name")
    subset = heldout[heldout.cohort__figure1d & heldout.eligible__ag_permutation_midpoint]
    extracted = []
    for row in subset.itertuples():
        source = raw.loc[row.source_name]
        value, _ = track_value(source.track_indices, source.track_mean_lfcs, source.mean_lfc, row.permutation_track_index)
        extracted.append(-value)
    np.testing.assert_array_equal(extracted, subset.score__ag_permutation_midpoint)
    assert (subset.loc[subset.Regulated,"weight"] < 1).any()
    assert (subset.loc[~subset.Regulated,"weight"] < 1).any()


@pytest.mark.requires_data
def test_full_cohort_imputation_flags_and_ag2_ag1_intersection(cohorts):
    _, k562, heldout = cohorts
    for model, pairs, positives in [
        ("ag2_rna_gradient", 3690, 18), ("ag_rna_gradient_dual", 594, 7),
        ("ag_permutation_midpoint", 646, 7), ("ag2_permutation", 646, 7),
        ("cerberus_rna_gradient", 2031, 11), ("cerberus_permutation", 2155, 15),
    ]:
        imputed = k562[f"imputed__{model}"]
        assert int(imputed.sum()) == pairs
        assert int(k562.loc[imputed, "Regulated"].sum()) == positives
        assert imputed.equals(~k562[f"eligible__{model}"])
        assert imputed.equals(k562[f"status__{model}"].ne("eligible"))
    flags = [column for column in k562 if column.startswith("imputed__")]
    complete = k562.loc[~k562[flags].any(axis=1)]
    assert (len(complete), int(complete.Regulated.sum())) == (6182, 418)
    assert heldout.loc[heldout.cohort__figure1d, "weight"].between(0, 1).all()
