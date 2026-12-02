"""Release ingestion must reject altered data and preserve existing artifacts."""

import csv
import io
import tarfile

import pytest

from release.download_zenodo import unpack
from release.import_zenodo import digest, import_legacy, verify_package


def package(tmp_path):
    root = tmp_path / "package"
    root.mkdir()
    (root / "scores.tsv").write_text("pair\tscore\na\t0.25\n")
    (root / "inference_setup").mkdir()
    score_hash = digest(root / "scores.tsv")
    mapping = root / "inference_setup/artifact_locations.tsv"
    with mapping.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["artifact_id", "original_file", "package_file", "packaged_sha256"])
        writer.writerow(["scores_v1", "predictions.tsv", "scores.tsv", score_hash])
    manifest = root / "MANIFEST.tsv"
    with manifest.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["file", "bytes", "sha256"])
        for path in (root / "scores.tsv", mapping):
            writer.writerow([path.relative_to(root), path.stat().st_size, digest(path)])
    return root, digest(manifest)


def test_altered_score_is_rejected(tmp_path):
    root, expected = package(tmp_path)
    (root / "scores.tsv").write_text("pair\tscore\na\t0.75\n")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        verify_package(root, expected)


def test_import_preserves_existing_different_scores(tmp_path):
    root, expected = package(tmp_path)
    verified = verify_package(root, expected)
    output = tmp_path / "data"
    target = output / "scores_v1/predictions.tsv"
    target.parent.mkdir(parents=True)
    target.write_text("keep this analysis input\n")
    with pytest.raises(FileExistsError):
        import_legacy(root, output, verified)
    assert target.read_text() == "keep this analysis input\n"


def test_import_matches_original_and_can_be_repeated(tmp_path):
    root, expected = package(tmp_path)
    verified = verify_package(root, expected)
    output = tmp_path / "data"
    import_legacy(root, output, verified)
    import_legacy(root, output, verified)
    assert (output / "scores_v1/predictions.tsv").read_text() == "pair\tscore\na\t0.25\n"


def test_archive_traversal_is_rejected_before_extraction(tmp_path):
    archive = tmp_path / "unsafe.tar.gz"
    with tarfile.open(archive, "w:gz") as handle:
        member = tarfile.TarInfo("package/../../outside")
        member.size = 1
        handle.addfile(member, io.BytesIO(b"x"))
    output = tmp_path / "extracted"
    with pytest.raises(ValueError, match="Unsafe archive path"):
        unpack(archive, output, "package")
    assert not output.exists()


@pytest.mark.parametrize("artifact", ["alphagenome2_crispri_scores_v1", "ag2_prime_editing_v1",
                                     "mpra_reporter_alphagenome2_v1", "ctcf_alphagenome2_v1"])
def test_public_import_rejects_ag2_conflict_before_any_copy(tmp_path, monkeypatch, artifact):
    import json
    from release import import_zenodo

    source, expected = package(tmp_path)
    config = tmp_path / "release.yaml"
    config.write_text(json.dumps({"manifest_sha256": expected, "doi": "test"}))
    output = tmp_path / "imported"
    target = output / artifact / "scores.tsv"
    target.parent.mkdir(parents=True)
    target.write_text("preserve my existing AG2 analysis\n")
    checkout = tmp_path / "checkout"
    fragments = checkout / "resources/manifest_fragments"
    fragments.mkdir(parents=True)
    artifacts = ["alphagenome2_crispri_scores_v1", "ag2_prime_editing_v1",
                 "mpra_reporter_alphagenome2_v1", "ctcf_alphagenome2_v1"]
    with (fragments / "ag2.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["artifact_id", "file", "sha256"])
        writer.writerows((name, "scores.tsv", digest(source / "scores.tsv")) for name in artifacts)
    monkeypatch.setattr(import_zenodo, "REPO", checkout)
    monkeypatch.setattr("sys.argv", ["import_zenodo", "--package", str(source), "--output", str(output),
                                     "--release-config", str(config)])
    with pytest.raises(FileExistsError, match="Different existing AG2 artifact"):
        import_zenodo.main()
    assert target.read_text() == "preserve my existing AG2 analysis\n"
    assert not (output / "scores_v1").exists()
    assert not (output / ".import").exists()
    target.write_bytes((source / "scores.tsv").read_bytes())
    import_zenodo.check_ag2_destinations(output)  # Identical existing files remain reusable.


def pairwise_inputs(tmp_path, seed=42, draw_value=0.5, stats_seed=42):
    import json
    import pandas as pd
    from release.export_pairwise_inputs import COHORTS

    results = tmp_path / "results"
    for cohort, branch, prefix, groups in COHORTS:
        base = results / "crispri/auprc" / branch
        base.mkdir(parents=True)
        record = {"step": f"crispri_auprc_{prefix}", "parameters": {
            "iterations": 10000, "seed": seed, "cohort": prefix, "groups": groups},
            "inputs": {}, "outputs": {}}
        for group in groups:
            metrics = results / "crispri/cohorts" / cohort / "metric_inputs" / f"{prefix}_{group}.tsv"
            metrics.parent.mkdir(parents=True, exist_ok=True)
            metrics.write_text("model\tlabel\n0.5\t1\n")
            record["inputs"][f"{group}_metric_input"] = {"sha256": digest(metrics)}
            estimates = base / group
            estimates.mkdir()
            stats = pd.DataFrame({"model_id": ["model"], "iterations": [10000], "seed": [stats_seed],
                                  "auprc": [0.5], "ci_lower": [0.4], "ci_upper": [0.6]})
            stats.to_csv(estimates / "statistics.tsv", sep="\t", index=False)
            pd.DataFrame({"model": [draw_value] * 10000, "replicate": range(1, 10001)}).to_csv(
                estimates / "bootstrap_draws.tsv.gz", sep="\t", index=False)
            names = ["statistics.tsv", "bootstrap_draws.tsv.gz"]
            if group in {"all", "100kb_plus"}:
                (estimates / "pvalues.tsv").write_text("p_raw\n0.5\n")
                names.append("pvalues.tsv")
            for name in names:
                record["outputs"][f"{group}/{name}"] = {"sha256": digest(estimates / name)}
        (base / "provenance.json").write_text(json.dumps(record))
    return results


@pytest.mark.parametrize("seed,stats_seed,value,match", [
    (7, 42, 0.5, "seed 42"),
    (42, 7, 0.5, "statistics with seed 42"),
    (42, 42, float("nan"), "Invalid bootstrap AUPRC"),
    (42, 42, 1.01, "Invalid bootstrap AUPRC"),
])
def test_pairwise_export_rejects_invalid_draws_before_writes(
        tmp_path, monkeypatch, seed, stats_seed, value, match):
    from release import export_pairwise_inputs

    results = pairwise_inputs(tmp_path, seed, value, stats_seed)
    out = tmp_path / "bundle"
    monkeypatch.setattr("sys.argv", ["export_pairwise_inputs", "--results", str(results), "--out", str(out)])
    with pytest.raises(ValueError, match=match):
        export_pairwise_inputs.main()
    assert not out.exists()


def test_pairwise_export_checks_hashes_and_retains_provenance(tmp_path, monkeypatch):
    import json
    from release import export_pairwise_inputs

    results = pairwise_inputs(tmp_path)
    out = tmp_path / "bundle"
    monkeypatch.setattr("sys.argv", ["export_pairwise_inputs", "--results", str(results), "--out", str(out)])
    export_pairwise_inputs.main()
    record = json.loads((out / "manifest.json").read_text())
    assert record["bootstrap"]["seed"] == 42
    assert set(record["analysis_provenance"]) == {"k562_figure1", "heldout_figure1d"}
    assert "fresh" not in record["note"]
    metrics = results / "crispri/cohorts/k562/metric_inputs/figure1_all.tsv"
    metrics.write_text("altered after analysis\n")
    with pytest.raises(ValueError, match="provenance checksum mismatch"):
        export_pairwise_inputs.main()
