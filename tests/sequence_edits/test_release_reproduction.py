"""Rebuild Figure 1e-i tables from staged release artifacts and compare them
with the frozen publication tables in figures/figure_1/source_data/."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts" / "sequence_edits"
SOURCE = REPO / "figures" / "figure_1" / "source_data"
EXPECTED = REPO / "tests" / "expected" / "sequence_edits"
CONFIG = REPO / "config" / "benchmarks" / "sequence_edits.yaml"
ANNOTATION = REPO / "resources" / "reference" / "sequence_edits_ppif_annotation.json"
OBS, PRED, CROPS = "sequence_edits_observations_v1", "sequence_edits_predictions_v1", "sequence_edits_profile_crops_v1"

pytestmark = pytest.mark.requires_data


def read(path):
    return pd.read_csv(path, sep="\t", float_precision="round_trip")


def run(*args):
    env = dict(os.environ, OMP_NUM_THREADS="1")
    result = subprocess.run([sys.executable, *map(str, args)], capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stderr


@pytest.fixture(scope="module")
def rebuilt(tmp_path_factory):
    from common import config

    data = Path(config.load()["data_dir"])
    ag2 = data / "ag2_prime_editing_v1"
    if not (data / OBS).exists() or not (data / PRED).exists() or not ag2.exists():
        pytest.skip("sequence-edit release artifacts not staged")
    out = tmp_path_factory.mktemp("sequence_edits")
    run(SCRIPTS / "construct_effects.py", "--member-sums", data / PRED / "member_sums.tsv.gz",
        ag2 / "ve_member_sums.parquet", ag2 / "swap_member_sums.parquet", "--config", CONFIG, "--out-dir", out / "construct_effects")
    run(SCRIPTS / "swap_weights.py", "--measurements", data / OBS / "swap_seq_barcode_measurements.tsv.gz",
        "--edit-effects", data / OBS / "swap_seq_edit_effects.tsv", "--model-table", data / OBS / "swap_seq_model_table.tsv",
        "--config", CONFIG, "--out-dir", out / "swap_weights")
    run(SCRIPTS / "edit_effects.py", "--observations", data / OBS,
        "--construct-effects", out / "construct_effects" / "construct_effects.tsv",
        "--construct-weights", out / "swap_weights" / "construct_weights.tsv",
        "--annotation", ANNOTATION, "--config", CONFIG, "--out-dir", out / "edit_effects")
    run(SCRIPTS / "agreement_statistics.py", "--edit-dir", out / "edit_effects", "--config", CONFIG,
        "--out-dir", out / "statistics")
    return data, out


def assert_frames_close(mine, frozen, atol=1e-12):
    assert list(mine.edit_id) == list(frozen.edit_id) if "edit_id" in frozen else True
    for column in frozen.columns:
        assert column in mine, column
        x, y = mine[column], frozen[column]
        if column == "distance_bp" and "distance_kb" in frozen:
            # Source tables leave SWAP bp blank; check the added annotation
            # against their experimental distance in kb without changing them.
            y = y.fillna(frozen.distance_kb * 1000)
        if pd.api.types.is_numeric_dtype(y) and not pd.api.types.is_bool_dtype(y):
            np.testing.assert_allclose(x.astype(float), y.astype(float), rtol=0, atol=atol, equal_nan=True,
                                       err_msg=column)
        else:
            assert (x.fillna("").astype(str) == y.fillna("").astype(str)).all(), column


def test_construct_weights_exact(rebuilt):
    _, out = rebuilt
    mine = read(out / "swap_weights" / "construct_weights.tsv")
    frozen = read(EXPECTED / "frozen_construct_weights.tsv")
    pd.testing.assert_frame_equal(mine, frozen, check_exact=True)
    check = read(out / "swap_weights" / "endpoint_verification.tsv")
    assert len(check) == 109 and check.difference_pp.abs().max() < 1e-10


def test_pooled_scatter_table(rebuilt):
    _, out = rebuilt
    assert_frames_close(read(out / "edit_effects" / "pooled_edits.tsv"), read(SOURCE / "1e_source_data.tsv"))


@pytest.mark.parametrize("panel,study", [("1h", "ve"), ("1i", "swap")])
def test_study_tables(rebuilt, panel, study):
    _, out = rebuilt
    pooled = read(out / "edit_effects" / "pooled_edits.tsv")
    mine = pooled[pooled.study.eq(study)].reset_index(drop=True)
    assert_frames_close(mine, read(SOURCE / f"{panel}_source_data.tsv"))


@pytest.mark.parametrize("panel", ["1e", "1f", "1g", "1h", "1i"])
def test_statistics(rebuilt, panel):
    _, out = rebuilt
    mine = read(out / "statistics" / "statistics.tsv")
    frozen = read(SOURCE / f"{panel}_statistics.tsv")
    merged = frozen.merge(mine, on=["study", "cohort", "group", "series"], suffixes=("", "_new"), validate="one_to_one")
    assert len(merged) == len(frozen)
    for column in ["n", "pearson_r", "spearman_rho", "ccc", "mae_pp", "max_absolute_error_pp", "bias_pp"]:
        np.testing.assert_allclose(merged[column + "_new"], merged[column], rtol=0, atol=1e-12, err_msg=column)


def test_cohort_counts(rebuilt):
    _, out = rebuilt
    pooled = read(out / "edit_effects" / "pooled_edits.tsv")
    assert pooled.groupby(["study", "distance_group"]).size().to_dict() == {
        ("swap", "Distal"): 69, ("swap", "Proximal"): 33, ("ve", "Distal"): 98, ("ve", "Proximal"): 124}
    swap = read(out / "edit_effects" / "swap_seq_edits.tsv")
    assert not swap.loc[swap.edit_id.str.contains("ZCCHC24_promoter"), "figure_included"].any()
    assert swap.loc[swap.edit_id.eq("chr10:81107490-81108294_PPIF_intron_1_116"), "ag_rna_n_constructs"].item() == 3


@pytest.mark.skipif(os.environ.get("SMB_FULL_BOOTSTRAP") != "1",
                    reason="Set SMB_FULL_BOOTSTRAP=1 for the 10,000-draw numerical regression")
def test_distance_contrasts(rebuilt, tmp_path):
    from common import config

    cfg = config.load()
    rscript = cfg["software"]["rscript"]
    if not (shutil.which(rscript) or Path(rscript).exists()):
        pytest.skip("Rscript not available")
    _, out = rebuilt
    env = dict(os.environ, OMP_NUM_THREADS="1")
    if cfg["software"].get("r_libs"):
        env["R_LIBS_USER"] = cfg["software"]["r_libs"]
    result = subprocess.run([rscript, str(SCRIPTS / "distance_contrasts.R"), "--pooled", str(out / "edit_effects" / "pooled_edits.tsv"),
                             "--statistics", str(out / "statistics" / "statistics.tsv"), "--out-dir", str(tmp_path),
                             "--iterations", "10000", "--seed", "42"], capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stderr
    mine, frozen = read(tmp_path / "pvalues.tsv"), read(SOURCE / "1e_1f_1g_distance_pvalues.tsv")
    for column in ["proximal", "distal", "delta_proximal_minus_distal", "ci_lower", "ci_upper", "p_raw", "p_adj_bh"]:
        np.testing.assert_allclose(mine[column], frozen[column], rtol=0, atol=1e-12, err_msg=column)



def test_configured_distance_results(results_dir):
    """A configured output root must contain current six-contrast results."""
    path = results_dir / "sequence_edits/distance_contrasts/pvalues.tsv"
    assert path.is_file(), f"Configured sequence-edit distance output is missing: {path}"
    mine, frozen = read(path), read(SOURCE / "1e_1f_1g_distance_pvalues.tsv")
    assert len(mine) == 6
    assert mine.n_bootstrap.eq(10000).all() and mine.seed.eq(42).all()
    assert mine.n_tests.eq(6).all() and mine.correction.eq("Benjamini-Hochberg").all()
    assert mine.panel.tolist() == frozen.panel.tolist()
    assert mine.model_id.tolist() == frozen.model_id.tolist()
    assert mine.metric.tolist() == frozen.metric.tolist()
    for column in ["proximal", "distal", "delta_proximal_minus_distal", "ci_lower", "ci_upper", "p_raw", "p_adj_bh"]:
        np.testing.assert_allclose(mine[column], frozen[column], rtol=0, atol=1e-12, err_msg=column)

def test_reduction_from_profile_crops(rebuilt, tmp_path):
    data, _ = rebuilt
    if not (data / CROPS).exists():
        pytest.skip("profile-crop artifact not staged")
    run(SCRIPTS / "verify_reduction.py", "--crops", data / CROPS, "--predictions", data / PRED,
        "--observations", data / OBS, "--annotation", ANNOTATION, "--config", CONFIG, "--out-dir", tmp_path)
    check = read(tmp_path / "reduction_check.tsv")
    assert check.relative_difference.max() < 1e-9
    assert set(check.dataset) == {"ve_ag", "ve_cerberus", "ve_borzoi", "ve_enformer",
                                  "swap_ag", "swap_cerberus", "swap_borzoi", "swap_enformer"}
    assert (check.edit_delta > 0).any() and (check.edit_delta < 0).any()


def test_ag2_package_import_preserves_native_records(release_dir, tmp_path):
    import json
    from common import provenance

    staged = release_dir / "ag2_prime_editing_v1"
    assert staged.is_dir(), f"AG2 release artifact missing: {staged}"
    package = tmp_path / "package"
    for study in ("ve", "swap"):
        for filename in [f"{study}_member_sums.parquet", *[
                f"{study}_{suffix}" for suffix in ("manifest.json", "provenance.json", "complete.json", "selected_tracks.tsv")]]:
            relative = "predictions/ag2_prime_editing" if filename.endswith(".parquet") else "inference_setup/alphagenome2/prime_editing"
            target = package / relative / filename
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes((staged / filename).read_bytes())
    output = tmp_path / "artifacts"
    fragment = output / ".import/sequence_edits.tsv"
    env = dict(os.environ, OMP_NUM_THREADS="1", SMB_LOCAL_CONFIG=str(tmp_path / "absent.yaml"))
    result = subprocess.run([sys.executable, str(REPO / "workflow/scripts/release/stage_sequence_edits.py"),
        "--package", str(package), "--data-dir", str(output), "--fragment", str(fragment),
        "--only", "ag2_prime_editing_v1"], capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stderr
    manifest = read(fragment)
    assert len(manifest) == 10 and manifest.artifact_id.eq("ag2_prime_editing_v1").all()
    for row in manifest.itertuples():
        assert not Path(row.staging_source).is_absolute()
        assert (package / row.staging_source).is_file()
        assert (output / row.artifact_id / row.file).read_bytes() == (staged / row.file).read_bytes()
    record = json.loads((output / ".import/sequence_edits_staging/staging_record.json").read_text())
    assert len(record) == 10
    for item in record.values():
        assert len(item["sources"]) == 1
        for filename, digest in item["sources"].items():
            assert digest == provenance.sha256(filename)
