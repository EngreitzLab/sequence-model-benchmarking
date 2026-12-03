"""Isolated Snakemake dry runs of the scoring rules (no data, weights or GPU).

``render_scoring`` writes a local configuration whose references, checkpoints
and released benchmark tables are empty placeholder files under ``tmp_path``,
runs ``snakemake -n -p --forceall`` and returns one normalized record per job.
Machine-specific paths become ``<ROOT>`` (the placeholder tree) and ``<REPO>``.
``check_manuscript_preset`` compares every manuscript scoring job with
``tests/expected/scoring/manuscript_scoring_jobs.json``.
"""

from __future__ import annotations

import difflib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
CERBERUS_MANIFEST = REPO / "resources/reference/scoring/cerberus_download_manifest.json"
BASKERVILLE_FILES = ["seqnn.py", "dataset.py", "blocks.py", "layers.py"]
JOB_KEYS = ("input", "output", "wildcards", "resources")
EXPECTED = REPO / "tests/expected/scoring/manuscript_scoring_jobs.json"
PERMUTATION_ROUTES = [
    "primary_K562", "element_K562", "fixed_128kb", "fixed_256kb", "fixed_512kb", "fixed_1mb",
    "heldout_GM12878", "heldout_HCT116", "heldout_Jurkat", "heldout_WTC11",
]
GRADIENT_ROUTES = [
    "primary_K562", "centered_K562", "dual_128kb", "dual_256kb", "dual_512kb",
    "heldout_GM12878", "heldout_HCT116", "heldout_Jurkat", "heldout_WTC11",
]
CERBERUS_COHORTS = ["primary_K562", "heldout_GM12878", "heldout_HCT116", "heldout_Jurkat", "heldout_WTC11"]
SCORE = "<RESULTS>/predictions/scoring"
TARGETS = [
    "scoring_prepare_inputs",
    "inference_scoring_primary",
    "scoring_prepare_cerberus",
    "inference_cerberus_pilot",
    *[f"{SCORE}/alphagenome/permutation/{route}/scores.tsv" for route in PERMUTATION_ROUTES],
    *[f"{SCORE}/alphagenome/gradient/{route}/scores.tsv" for route in GRADIENT_ROUTES],
    *[f"{SCORE}/cerberus/inference/production/{c}/{m}/scores.tsv"
      for c in CERBERUS_COHORTS for m in ("permutation", "gradient")],
]


def compare(jobs, root: Path):
    expected = json.loads(EXPECTED.read_text())["jobs"] if EXPECTED.exists() else []
    if jobs == expected:
        return
    actual_path = root / "manuscript_scoring_jobs.actual.json"
    actual_path.write_text(json.dumps({"jobs": jobs}, indent=1) + "\n")
    diff = difflib.unified_diff(
        json.dumps(expected, indent=1).splitlines(), json.dumps(jobs, indent=1).splitlines(),
        "expected", "rendered", lineterm="", n=1)
    pytest.fail(f"Manuscript scoring preset changed; rendered record: {actual_path}\n"
                + "\n".join(list(diff)[:200]))


def snakemake_executable() -> Path:
    executable = Path(sys.executable).with_name("snakemake")
    if executable.exists():
        return executable
    found = shutil.which("snakemake")
    if not found:
        pytest.skip("Snakemake is unavailable")
    return Path(found)


def placeholder_tree(root: Path) -> dict:
    """Empty input files and the local configuration that names them."""
    files = {
        "data/crispri_k562_benchmark_v1/k562_crispri_benchmark.tsv.gz": "",
        "data/crispri_heldout_benchmark_v1/heldout_crispri_benchmark.tsv.gz": "",
        "reference/hg38.fa": "",
        "reference/gencode.v46.annotation.parquet": "",
        "reference/track_metadata_human.parquet": "",
        "checkpoints/model_all_folds.safetensors": "",
    }
    manifest = json.loads(CERBERUS_MANIFEST.read_text())
    for row in manifest["files"]:
        if row["path"].endswith("model_best.pth"):
            files[f"checkpoints/cerberus/{row['path']}"] = ""
    for name in BASKERVILLE_FILES:
        files[f"baskerville/{name}"] = ""
    for relative, text in files.items():
        path = root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
    return {
        "data_dir": str(root / "data"),
        "results_dir": str(root / "results"),
        "software": {
            "python": "PYTHON",
            "inference_python": "INFERENCE_PYTHON",
            "rscript": "RSCRIPT",
            "r_libs": None,
            "extra_pythonpath": None,
            "baskerville_src": str(root / "baskerville"),
        },
        "reference": {
            "hg38_fasta": str(root / "reference/hg38.fa"),
            "gencode_v46_annotation": str(root / "reference/gencode.v46.annotation.parquet"),
            "alphagenome_track_metadata_human": str(root / "reference/track_metadata_human.parquet"),
        },
        "checkpoints": {
            "alphagenome_all_folds": str(root / "checkpoints/model_all_folds.safetensors"),
            "cerberus_dir": str(root / "checkpoints/cerberus"),
        },
    }


def parse_dry_run(text: str) -> list[dict]:
    """Job records from ``snakemake -n -p`` output, sorted by rule and output."""
    jobs, current = [], None
    for line in text.splitlines():
        start = re.match(r"^(?:local)?rule (\S+):$", line)
        if start:
            current = {"rule": start.group(1)}
            jobs.append(current)
            continue
        if current is None:
            continue
        if not line.strip():
            current = None
        elif line.startswith("Shell command: "):
            current["shell"] = line[len("Shell command: "):]
        else:
            key, _, value = line.strip().partition(": ")
            if key == "resources":
                value = ", ".join(v for v in value.split(", ") if not v.startswith("tmpdir="))
            if key in JOB_KEYS:
                current[key] = value
    return sorted(jobs, key=lambda job: (job["rule"], job.get("output", "")))


def normalize(text: str, root: Path) -> str:
    return text.replace(str(root), "<ROOT>").replace(str(REPO), "<REPO>")


@pytest.fixture
def snakemake_bin():
    return snakemake_executable()


@pytest.fixture
def render_scoring(tmp_path):
    """Return ``render(targets, local_update=None) -> (jobs, raw_output)``.

    Targets may use ``<RESULTS>`` for the configured results root.
    """
    root = tmp_path / "smb render root"
    root.mkdir()
    local = placeholder_tree(root)
    executable = snakemake_executable()

    def write_config(local_update=None):
        config_path = root / "local.yaml"
        config_path.write_text(yaml.safe_dump({**local, **(local_update or {})}))
        return config_path

    def render(targets, local_update=None, expect_failure=False):
        config_path = write_config(local_update)
        env = os.environ | {"SMB_LOCAL_CONFIG": str(config_path), "OMP_NUM_THREADS": "1",
                            "PYTHONDONTWRITEBYTECODE": "1"}
        targets = [t.replace("<RESULTS>", str(root / "results")) for t in targets]
        result = subprocess.run(
            [str(executable), "-s", str(REPO / "workflow/Snakefile"), "-n", "-p", "--forceall",
             "--directory", str(root / "workdir"), *targets],
            cwd=REPO, env=env, text=True, capture_output=True,
        )
        output = normalize(result.stdout + result.stderr, root)
        if expect_failure:
            assert result.returncode != 0, output
            return [], output
        assert result.returncode == 0, output
        return parse_dry_run(output), output

    render.root = root
    render.write_config = write_config
    return render


@pytest.fixture
def check_manuscript_preset(render_scoring):
    """Render every manuscript scoring target and compare with the record."""

    def check(local_update=None):
        jobs, _ = render_scoring(TARGETS, local_update)
        compare(jobs, render_scoring.root)

    return check
