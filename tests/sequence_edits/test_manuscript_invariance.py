"""The manuscript sequence-edit jobs render exactly the recorded commands.

``tests/expected/sequence_edits/manuscript_sequence_edit_jobs.json`` was
rendered before user edit sets existed (aim 4, 2026-12-02, on top of the
uncommitted aims 1-3 tree) from every ``inference_sequence_edits_*`` job of
the eight manuscript study/model datasets and every ``sequence_edits_*``
publication job, with placeholder inputs. Any change to one of these rules'
inputs, outputs, wildcards, resources or shell command fails here. The
record is never regenerated after a code change; on a mismatch the rendered
record is written beside the test's temporary tree.
"""

from __future__ import annotations

import difflib
import importlib.util
import json
import os
import re
import subprocess
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
EXPECTED = REPO / "tests/expected/sequence_edits/manuscript_sequence_edit_jobs.json"
STUDIES = ("ve", "swap")
MODELS = ("ag", "cerberus", "borzoi", "enformer")
PUBLICATION_RULES = (
    "sequence_edits_construct_effects", "sequence_edits_swap_weights", "sequence_edits_edit_effects",
    "sequence_edits_statistics", "sequence_edits_distance_contrasts",
    "sequence_edits_marginal_densities", "sequence_edits_verify_reduction", "sequence_edits_render",
)
TARGETS = [
    *PUBLICATION_RULES,
    *[f"<RESULTS>/inference/sequence_edits/reduced/{s}_{m}/member_sums.tsv.gz"
      for s in STUDIES for m in MODELS],
]
ARTIFACT_FILES = {
    "sequence_edits_observations_v1": [
        "variant_effects_table_s3.tsv", "variant_effects_igvf_measurements.tsv",
        "variant_effects_alleles.tsv", "swap_seq_edit_effects.tsv",
        "swap_seq_barcode_measurements.tsv.gz", "swap_seq_model_table.tsv", "swap_seq_constructs.tsv"],
    "sequence_edits_predictions_v1": ["member_sums.tsv.gz", "inference_runs.json", "associations.tsv.gz"],
    "ag2_prime_editing_v1": ["ve_member_sums.parquet", "swap_member_sums.parquet",
                             "ve_selected_tracks.tsv", "swap_selected_tracks.tsv"],
    "sequence_edits_profile_crops_v1": ["profile_crops.npz", "profile_crops_index.tsv"],
}


def scoring_helpers():
    """``placeholder_tree``, ``parse_dry_run``, ``normalize`` from the scoring conftest."""
    spec = importlib.util.spec_from_file_location("_scoring_render", REPO / "tests/scoring/conftest.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sequence_edit_local(root: Path) -> dict:
    """Placeholder released artifacts, FASTA and per-model inference settings."""
    helpers = scoring_helpers()
    local = helpers.placeholder_tree(root)
    for artifact, files in ARTIFACT_FILES.items():
        for name in files:
            path = root / "data" / artifact / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("")
    local["sequence_edit_inference"] = {
        "ag": {"checkpoints": [str(root / "checkpoints/ag_all_folds.safetensors")],
               "python": "SE_PYTHON_AG"},
        "cerberus": {"checkpoints": [str(root / f"checkpoints/cerberus_{i}.pth") for i in range(2)],
                     "params": str(root / "checkpoints/cerberus_params.json"),
                     "python": "SE_PYTHON_CERBERUS"},
        "borzoi": {"checkpoints": [str(root / f"checkpoints/borzoi_{i}.h5") for i in range(2)],
                   "params": str(root / "checkpoints/borzoi_params.json"),
                   "python": "SE_PYTHON_BORZOI"},
        "enformer": {"checkpoints": [str(root / "checkpoints/enformer_saved_model")],
                     "python": "SE_PYTHON_ENFORMER"},
    }
    return local


def render(tmp_path: Path, local_update: dict | None = None, extra_targets=()):
    helpers = scoring_helpers()
    root = tmp_path / "smb render root"
    root.mkdir()
    local = sequence_edit_local(root)
    # The rules name the PPIF annotation relative to the working directory.
    (root / "workdir").mkdir()
    (root / "workdir/resources").symlink_to(REPO / "resources")
    update = local_update(root) if callable(local_update) else (local_update or {})
    config_path = root / "local.yaml"
    config_path.write_text(yaml.safe_dump({**local, **update}))
    env = os.environ | {"SMB_LOCAL_CONFIG": str(config_path), "OMP_NUM_THREADS": "1",
                        "PYTHONDONTWRITEBYTECODE": "1"}
    targets = [t.replace("<RESULTS>", str(root / "results")) for t in [*TARGETS, *extra_targets]]
    result = subprocess.run(
        [str(helpers.snakemake_executable()), "-s", str(REPO / "workflow/Snakefile"), "-n", "-p",
         "--forceall", "--directory", str(root / "workdir"), *targets],
        cwd=REPO, env=env, text=True, capture_output=True)
    output = helpers.normalize(result.stdout + result.stderr, root)
    assert result.returncode == 0, output
    return helpers.parse_dry_run(output), root


def manuscript_jobs(jobs):
    return [j for j in jobs if j["rule"].startswith("sequence_edits_")
            or (j["rule"].startswith("inference_sequence_edits_") and "ag2" not in j["rule"])]


def compare(jobs, root: Path):
    expected = json.loads(EXPECTED.read_text())["jobs"]
    if jobs == expected:
        return
    actual = root / "manuscript_sequence_edit_jobs.actual.json"
    actual.write_text(json.dumps({"jobs": jobs}, indent=1) + "\n")
    diff = difflib.unified_diff(json.dumps(expected, indent=1).splitlines(),
                                json.dumps(jobs, indent=1).splitlines(), "expected", "rendered",
                                lineterm="", n=1)
    pytest.fail(f"Manuscript sequence-edit jobs changed; rendered record: {actual}\n"
                + "\n".join(list(diff)[:200]))


def test_manuscript_sequence_edit_jobs_match_record(tmp_path):
    jobs, root = render(tmp_path)
    compare(manuscript_jobs(jobs), root)


def test_record_covers_every_manuscript_rule():
    text = (REPO / "workflow/rules/sequence_edits.smk").read_text()
    rules = set(re.findall(r"^rule (\w+):", text, re.MULTILINE))
    recorded = {job["rule"] for job in json.loads(EXPECTED.read_text())["jobs"]}
    assert recorded == {r for r in rules if "cohort" not in r and "ag2" not in r}
    counts = {}
    for job in json.loads(EXPECTED.read_text())["jobs"]:
        counts[job["rule"]] = counts.get(job["rule"], 0) + 1
    for rule in ("prepare", "profiles", "reduce"):
        assert counts[f"inference_sequence_edits_{rule}"] == len(STUDIES) * len(MODELS)
    assert all(counts[r] == 1 for r in PUBLICATION_RULES)


def edit_cohort_update(root: Path) -> dict:
    """A cohort file with one scoring cohort and one edit set using every edit model and arm."""
    for name in ("pairs.tsv", "edits.tsv", "cells.h5ad", "key_0"):
        (root / name).write_text("")
    data = {"version": 1,
            "cohorts": {"toy_pairs": {"pairs": str(root / "pairs.tsv"), "cell_type": "K562",
                                      "methods": ["ag1_permutation"], "ag1": {"ontology_curie": "EFO:0002067"}}},
            "edit_cohorts": {"toy_edits": {
                "edits": str(root / "edits.tsv"), "anchor": "tss",
                "methods": ["ag1_rna", "cerberus_rna", "ag2_rna"],
                "ag1": {"ontology_curie": "CL:0001054", "tracks": "gene_strand"},
                "cerberus": {"description": "RNA:CD14-positive monocyte female", "tracks": "gene_strand"},
                "ag2": {"arms": ["proxy_rna", "cond_rna"], "condition": "UBERON:0000178_CL:0001054",
                        "conditioning": {"anndata": str(root / "cells.h5ad"), "cells": "all"},
                        "proxy_rna_track": {"protocol": "polyA plus RNA-seq-encode-paired-ended", "strand": "gene"},
                        "cond_rna_track": {"protocol": "polyA plus RNA-seq-encode-paired-ended", "strand": "."}}}}}
    (root / "cohorts.yaml").write_text(yaml.safe_dump(data))
    return {"scoring": {"cohorts": str(root / "cohorts.yaml")},
            "alphagenome2": {"api_key_files": [str(root / "key_0")]},
            "software": {**sequence_edit_local(root)["software"], "alphagenome2_python": "AG2_PYTHON"}}


def test_manuscript_jobs_unchanged_with_edit_sets(tmp_path):
    jobs, root = render(tmp_path, edit_cohort_update, extra_targets=["inference_edit_cohorts"])
    compare(manuscript_jobs(jobs), root)
    edit_jobs = {j["rule"]: j for j in jobs if "edit_cohort" in j["rule"]}
    counts = {}
    for job in jobs:
        counts[job["rule"]] = counts.get(job["rule"], 0) + 1
    assert counts["prepare_edit_cohort_tracks"] == counts["prepare_edit_cohort_inputs"] == 3
    assert counts["inference_edit_cohort_profiles"] == counts["inference_edit_cohort_reduce"] == 2
    assert counts["inference_edit_cohort_ag2_calls"] == 2
    assert counts["inference_edit_cohort_ag2_reduce"] == 2
    assert counts["prepare_edit_cohort_ag2_conditioning"] == 1
    assert not any(j["rule"].startswith(("sequence_edits_", "inference_sequence_edits"))
                   and "cohorts/toy_edits" in j.get("output", "") for j in jobs)
    edits = edit_jobs["prepare_edit_cohort_edits"]["shell"]
    assert "--anchor tss" in edits and "prepare_edits.py" in edits
    for job in jobs:
        if job["rule"] == "inference_edit_cohort_profiles" and "/cerberus/" in job["output"]:
            assert job["shell"].startswith("OMP_NUM_THREADS=1 SE_PYTHON_CERBERUS ")
            assert job["resources"] == "gpu=1"
        if job["rule"] == "prepare_edit_cohort_inputs" and "/cerberus/" in job["output"]:
            assert "--model cerberus" in job["shell"] and "cerberus_params.json" in job["shell"]
            assert "--checkpoint '<ROOT>/checkpoints/cerberus_1.pth'" in job["shell"]
        if job["rule"] == "inference_edit_cohort_ag2_calls":
            assert job["shell"].count("--api-key-file '<ROOT>/key_0'") == 1
            assert "AG2_PYTHON" in job["shell"]
            assert ("--conditioning" in job["shell"]) == ("complete_cond_rna" in job["output"])
    for job in jobs:
        if "edit_cohort" in job["rule"] and "output" in job:
            assert "<ROOT>/results/predictions/sequence_edits/cohorts/toy_edits/" in job["output"]


def test_manuscript_ag2_preset_jobs(tmp_path):
    targets = [f"<RESULTS>/inference/sequence_edits/reduced/{s}_ag2/member_sums.parquet" for s in STUDIES]
    jobs, root = render(tmp_path, extra_targets=targets)
    ag2 = [j for j in jobs if j["rule"].startswith("inference_sequence_edits_ag2_")]
    assert sorted({j["rule"] for j in ag2}) == ["inference_sequence_edits_ag2_calls",
                                                "inference_sequence_edits_ag2_prepare",
                                                "inference_sequence_edits_ag2_reduce"]
    calls = sorted(j["wildcards"] for j in ag2 if j["rule"].endswith("_calls"))
    assert calls == [f"study={s}, label={l}" for s in sorted(STUDIES) for l in ("cd14", "thp1")]
    for job in ag2:
        if job["rule"].endswith("_prepare"):
            assert "--dataset" in job["shell"] and "_selected_tracks.tsv" in job["shell"]
        if job["rule"].endswith("_reduce"):
            assert "--selected-tracks" in job["shell"] and job["output"].endswith("member_sums.parquet")
    compare(manuscript_jobs(jobs), root)
