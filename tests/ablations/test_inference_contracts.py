"""CPU-only regressions for resume identity and inference artifact contracts."""
import argparse
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from ablations import infer, collect_scores


@pytest.fixture
def scoring(tmp_path):
    files = {}
    for name in ["weights", "fasta", "annotation", "metadata", "designs", "pairs"]:
        path = tmp_path / name
        path.write_text(name)
        files[name] = path
    Path(str(files["fasta"]) + ".fai").write_text("index")
    code = tmp_path / "engine.py"
    code.write_text("# frozen engine\n")
    (tmp_path / "common").mkdir()
    (tmp_path / "common/helper.py").write_text("# frozen helper\n")
    args = argparse.Namespace(checkpoint=files["weights"], checkpoint_sha256=None,
        fasta=files["fasta"], annotation=files["annotation"], metadata=files["metadata"],
        output=tmp_path / "scores.tsv", family="regional", condition="native")
    paths = {k: files[k] for k in ["annotation", "metadata", "designs", "pairs"]}
    engine = SimpleNamespace(__file__=str(code), score_from_files=Mock())
    return engine, args, paths, {"seed_policy": "stable-pair-v1"}, {"engine": "standard"}


@pytest.mark.parametrize("change", ["weights", "code", "design", "settings"])
def test_interrupted_resume_rejects_changed_identity_before_engine(scoring, change):
    engine, args, paths, settings, recipe = scoring
    def interrupt(**kwargs):
        Path(str(args.output) + ".checkpoint.tsv").write_text("partial scores")
        raise RuntimeError("interrupted")
    engine.score_from_files.side_effect = interrupt
    with pytest.raises(RuntimeError, match="interrupted"):
        infer.run_inference(*scoring)
    engine.score_from_files.reset_mock()
    if change == "weights":
        old = args.checkpoint.stat()
        args.checkpoint.write_text("WEIGHTS")  # identical size and preserved timestamp
        os.utime(args.checkpoint, ns=(old.st_atime_ns, old.st_mtime_ns))
    elif change == "code":
        Path(engine.__file__).write_text("# altered code\n")
    elif change == "design":
        paths["designs"].write_text("changed design")
    else:
        settings["seed_policy"] = "legacy-sequential"
    with pytest.raises(ValueError, match="Resume identity differs"):
        infer.run_inference(*scoring)
    engine.score_from_files.assert_not_called()


def test_partial_checkpoint_without_identity_is_not_adopted(scoring):
    engine, args, *_ = scoring
    Path(str(args.output) + ".checkpoint.tsv").write_text("legacy partial")
    with pytest.raises(ValueError, match="has no resume identity"):
        infer.run_inference(*scoring)
    engine.score_from_files.assert_not_called()


def test_matching_identity_allows_stable_resume_but_rejects_legacy(scoring):
    engine, args, paths, settings, recipe = scoring
    infer.bind_resume_identity(args.output, infer.resume_identity(args, paths, settings, recipe, engine))
    partial = Path(str(args.output) + ".checkpoint.tsv")
    partial.write_text("stable partial")
    infer.run_inference(*scoring)
    engine.score_from_files.assert_called_once()
    # A separate legacy run with a valid matching identity still cannot resume.
    args.output = args.output.parent / "legacy.tsv"
    settings["seed_policy"] = "legacy-sequential"
    infer.bind_resume_identity(args.output, infer.resume_identity(args, paths, settings, recipe, engine))
    Path(str(args.output) + ".checkpoint.tsv").write_text("legacy partial")
    engine.score_from_files.reset_mock()
    with pytest.raises(ValueError, match="Partial legacy-sequential resume is unsafe"):
        infer.run_inference(*scoring)
    engine.score_from_files.assert_not_called()


def test_preparation_rejects_empty_missing_and_unexpected_failures():
    examples = {"a": {"failure_reason": "scored"}, "b": {"failure_reason": "no_perturbation_intervals"}}
    valid = [{"pair_id": "a", "failure_reason": "scored"},
             {"pair_id": "b", "failure_reason": "no_perturbation_intervals"}]
    infer.validate_preparation(valid, {"a", "b"}, examples, 2)
    cases = [([], {"a"}, 0), (valid[:1], {"a", "b"}, 1),
             ([{"pair_id": "a", "failure_reason": "model_failed"}], {"a"}, 1),
             ([{"pair_id": "a", "failure_reason": "no_perturbation_intervals"}], {"a"}, 1),
             (valid, {"a", "b"}, 0)]
    for rows, expected, count in cases:
        with pytest.raises(ValueError):
            infer.validate_preparation(rows, expected, examples, count)


def _raw_condition(base, family, condition):
    directory = base / family / condition
    directory.mkdir(parents=True)
    score = directory / "scores.tsv"
    score.write_text("chr\tstart\tend\tTargetGeneEnsemblID\tmean_lfc\tscore_oriented\nchr1\t10\t20\tg1\t-0.123456789123456\t0.123456789123456\n")
    Path(str(score) + ".run.json").write_text(json.dumps({"n_permutations": 10}))
    identity = {"family": family, "condition": condition, "checkpoint_sha256": "same weights",
                "inputs": {k: "same input" for k in ["designs", "annotation", "metadata"]},
                "fasta": {"index_sha256": "same reference"}, "code": {"adapter": "same code"}}
    Path(str(score) + ".resume.json").write_text(json.dumps(identity))
    (directory / "provenance.json").write_text("{}")
    return score


def test_collector_rejects_mixed_weights_before_writing_scores(tmp_path, monkeypatch):
    recipes = [{"family": "regional", "condition": c} for c in ["native", "enhancer_b0"]]
    design = tmp_path / "design"; design.mkdir()
    (design / "conditions.json").write_text(json.dumps({"conditions": recipes}))
    for row in recipes:
        path = _raw_condition(tmp_path / "predictions", row["family"], row["condition"])
    guard = Path(str(path) + ".resume.json")
    identity = json.loads(guard.read_text()); identity["checkpoint_sha256"] = "other weights"
    guard.write_text(json.dumps(identity))
    out = tmp_path / "collected"
    monkeypatch.setattr(sys, "argv", ["collect_scores.py", "--family", "regional", "--designs", str(design),
        "--predictions", str(tmp_path / "predictions"), "--reference", str(tmp_path / "reference"), "--out", str(out)])
    with pytest.raises(ValueError, match="different checkpoint"):
        collect_scores.main()
    assert not (out / "scores.tsv.gz").exists()


def test_snakemake_regenerates_companions_without_inference(tmp_path):
    snakemake = Path(sys.executable).with_name("snakemake")
    if not snakemake.exists():
        pytest.skip("Snakemake is unavailable")
    config_dir = tmp_path / "config/scoring"; config_dir.mkdir(parents=True)
    rows = [{"family": f, "condition": "native_n3" if f == "feature" else "native"}
            for f in ["regional", "feature", "composition"]]
    pd.DataFrame(rows).to_csv(config_dir / "ablations_conditions.tsv", sep="\t", index=False)
    data = tmp_path / "data"; designs = data / "ablations_inference_designs_v1"; designs.mkdir(parents=True)
    for name in ["pairs.tsv.gz", "mask.tsv.gz", "spec.tsv.gz"]:
        (designs / name).write_bytes(b"declared recipe input")
    for row in rows:
        row["pairs"] = "pairs.tsv.gz"
        if row["family"] == "regional":
            row["perturbation_intervals_path"] = "mask.tsv.gz"
        elif row["family"] == "composition":
            row["compact_perturbation_spec_path"] = "spec.tsv.gz"
    (designs / "conditions.json").write_text(json.dumps({"conditions": rows}))
    predictions = tmp_path / "results/inference/ablations"
    for row in rows:
        _raw_condition(predictions, row["family"], row["condition"])
        ref = data / f"ablations_{row['family']}_k562_v1"; ref.mkdir()
        pd.DataFrame({"pair_id": ["chr1:10-20|g1"], "Regulated": [True], "ValidConnection": [True]}).to_csv(ref / "labels.tsv.gz", sep="\t", index=False)
        name = "mask_geometry.tsv.gz" if row["family"] == "regional" else "conditions.tsv"
        pd.DataFrame({"pair_id": ["chr1:10-20|g1"]}).to_csv(ref / name, sep="\t", index=False)
    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(f'''
import sys
from pathlib import Path
sys.path.insert(0, {str(REPO / "workflow/scripts")!r})
from common import config as smb_config
REPO=Path({str(tmp_path)!r})
RESULTS=REPO / "results"
SCRIPTS=Path({str(REPO / "workflow/scripts")!r})
FIGURES=Path({str(REPO / "figures")!r})
PY={sys.executable!r}
RSCRIPT="Rscript"
R_LIBS=""
CFG={{"benchmarks":{{"ablations":{str(REPO / "config/benchmarks/ablations.yaml")!r}}}}}
EXAMPLE=[]
PAPER_STATISTICS=[]
PAPER_FIGURES=[]
def artifact(identifier, filename):
    return str(REPO / "data" / identifier / filename)
include: {str(REPO / "workflow/rules/ablations.smk")!r}
''')
    command = [str(snakemake), "-s", str(snakefile), "--cores", "1", "inference_ablations",
               "--allowed-rules", "inference_ablations", "inference_ablations_collect", "inference_ablations_collect_regional"]
    env = os.environ | {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    subprocess.run(command, cwd=tmp_path, env=env, check=True, capture_output=True)
    missing = []
    for row in rows:
        directory = predictions / "collected" / row["family"]
        for name in ["labels.tsv.gz", "run_metadata.json", "mask_geometry.tsv.gz" if row["family"] == "regional" else "conditions.tsv"]:
            path = directory / name; path.unlink(); missing.append(path)
    subprocess.run(command, cwd=tmp_path, env=env, check=True, capture_output=True)
    assert all(path.exists() for path in missing)
    # A missing raw run sidecar has an explicit scorer producer in the full DAG.
    raw = predictions / "regional/native/scores.tsv.run.json"
    raw.unlink()
    for name in ["fasta", "annotation", "metadata", "checkpoint"]:
        # All reference defaults are resolved under the real repository; override
        # them through this isolated fixture's config before building the DAG.
        path = tmp_path / name; path.write_text(name)
    Path(str(tmp_path / "fasta") + ".fai").write_text("index")
    text = snakefile.read_text().replace("EXAMPLE=[]", f'''CFG["reference"]={{"hg38_fasta":{str(tmp_path / "fasta")!r},"gencode_v46_annotation":{str(tmp_path / "annotation")!r},"alphagenome_track_metadata_human":{str(tmp_path / "metadata")!r}}}
CFG["checkpoints"]={{"alphagenome_all_folds":{str(tmp_path / "checkpoint")!r}}}
EXAMPLE=[]''')
    snakefile.write_text(text)
    result = subprocess.run([str(snakemake), "-s", str(snakefile), "--cores", "1", "--dry-run", str(raw)],
                            cwd=tmp_path, env=env, check=True, capture_output=True, text=True)
    assert "inference_ablations_condition" in result.stdout
    result = subprocess.run([str(snakemake), "-s", str(snakefile), "--cores", "1", "--dry-run", "inference_ablations"],
                            cwd=tmp_path, env=env, check=True, capture_output=True, text=True)
    for path in [designs / "pairs.tsv.gz", designs / "mask.tsv.gz", designs / "spec.tsv.gz", Path(str(tmp_path / "fasta") + ".fai")]:
        assert str(path) in result.stdout
