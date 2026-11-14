"""Exercise real validation entry points with configured and stale output roots."""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]


PROBE = r'''
import importlib.util
import inspect
import json
from pathlib import Path
import pandas as pd
import pytest

SOURCE = Path(__SOURCE__)
CHECKOUT = Path(__CHECKOUT__)
pytestmark = pytest.mark.requires_data

def load(area, filename):
    spec = importlib.util.spec_from_file_location("probe_" + area + filename.replace(".", "_"), SOURCE / "tests" / area / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    # Default output sentinels belong to this isolated checkout, never the user's tables.
    module.REPO = CHECKOUT
    module.RESULTS = CHECKOUT / "results" / area
    module.__file__ = str(CHECKOUT / "tests" / area / filename)
    module.S3 = CHECKOUT / "figures/source_data"
    module.S2 = CHECKOUT / "figures/source_data"
    return module

@pytest.mark.parametrize("area", ["mpra", "ablations", "ctcf"])
def test_requested_comparison(area, results_dir, release_dir, monkeypatch, tmp_path):
    if area == "mpra":
        module = load(area, "test_frozen_tables.py")
        function = module.test_basal_response_s3c
    elif area == "ablations":
        module = load(area, "test_frozen_tables.py")
        function = module.test_s2c
    else:
        module = load(area, "test_contracts.py")
        from ctcf import verify_constructs, compare_reference
        def verify(argv):
            out = Path(argv[argv.index("--out-dir") + 1]); out.mkdir(parents=True)
            (out / "verification.json").write_text(json.dumps(dict(cassettes_checked=252,cassettes_passed=252,mask_checks=204,mask_checks_passed=204)))
        def compare(argv):
            root = Path(argv[argv.index("--ctcf") + 1])
            value = pd.read_csv(root / "human/rna_per_locus.tsv", sep="\t").value.iloc[0]
            assert value == 1, "stale default CTCF sentinel was used"
            out = Path(argv[argv.index("--out-dir") + 1]); out.mkdir(parents=True)
            (out / "reference_comparison.json").write_text('{"passed": true}')
        monkeypatch.setattr(verify_constructs, "main", verify)
        monkeypatch.setattr(compare_reference, "main", compare)
        function = module.test_all_staged_contracts_and_frozen_tables
    available = dict(results_dir=results_dir, release_dir=release_dir, tmp_path=tmp_path)
    function(**{name: available[name] for name in inspect.signature(function).parameters})

@pytest.mark.parametrize("area", ["mpra", "ablations"])
def test_optional_preparation_audit(area, optional_result_dir):
    module = load(area, "test_preparation.py")
    function = module.test_complete_build_hash_reports_when_available if area == "mpra" else module.test_cpu_condition_checks_are_labelled_by_evidence
    kwargs = {"optional_result_dir": optional_result_dir} if "optional_result_dir" in inspect.signature(function).parameters else {}
    function(**kwargs)
'''


def write_comparisons(root, value):
    data = pd.DataFrame([dict(library="L", sequence_id="p", assay="mpra", x_value=value, y_value=value)])
    stats = pd.DataFrame([dict(assay="mpra", n=1, pearson_r=value, spearman_rho=value)])
    regional = pd.DataFrame([dict(region="enhancer", readout="rna", spearman_all=value, n_all=1)])
    for name, frame in [("mpra/basal_response/basal_response.tsv", data),
                        ("mpra/basal_response/statistics.tsv", stats),
                        ("ablations/regional/s2c_spearman.tsv", regional),
                        ("ctcf/human/rna_per_locus.tsv", pd.DataFrame({"value": [value]}))]:
        path = root / name; path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False)
    return data, stats, regional


def write_audits(root, valid):
    base = root / "mpra/preparation_full_check"
    for name, report in [("reporter", {"construct_hash_matches": 17067 if valid else -1}),
                         ("endogenous", {"pairs": 12122, "distinct_sequences": 45695, "pair_replicates": 36366})]:
        out = base / name; out.mkdir(parents=True, exist_ok=True)
        (out / "build_report.json").write_text(json.dumps(report))
    for i in range(15):
        out = root / "ablations/preparation_checks/regional" / str(i); out.mkdir(parents=True, exist_ok=True)
        (out / "checks.json").write_text(json.dumps(dict(status="passed" if valid else "failed",
            model_loaded=False, archived_DNA_hash_matches=0, verification="sequence_smoke")))


@pytest.fixture
def isolated_validation(tmp_path):
    checkout = tmp_path / "checkout"
    tests = checkout / "tests"; tests.mkdir(parents=True)
    shutil.copyfile(REPO / "tests/conftest.py", tests / "conftest.py")
    (tests / "test_probe.py").write_text(PROBE.replace("__SOURCE__", repr(str(REPO))).replace("__CHECKOUT__", repr(str(checkout))))
    default = checkout / "results"
    alternate = tmp_path / "configured_outputs"
    frames = write_comparisons(default, -99)
    frozen = checkout / "figures/source_data"; frozen.mkdir(parents=True)
    expected = write_comparisons(tmp_path / "expected", 1)
    for name, frame in zip(["S3c_basal_response.tsv", "S3c_statistics.tsv", "s2c_statistics.tsv"], expected):
        frame.to_csv(frozen / name, sep="\t", index=False)
    write_audits(default, False)
    release = tmp_path / "release"; release.mkdir()
    local = tmp_path / "local.yaml"
    env = os.environ | {"SMB_LOCAL_CONFIG": str(local), "PYTHONDONTWRITEBYTECODE": "1",
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
        "PYTHONPATH": str(REPO / "workflow/scripts")}

    def run(selector, release_present=True):
        local.write_text(json.dumps({"results_dir": str(alternate),
                                    "data_dir": str(release if release_present else tmp_path / "absent_release")}))
        return subprocess.run([sys.executable, "-B", "-m", "pytest", str(tests / "test_probe.py"),
            "-q", "-rs", "-k", selector, "--basetemp", str(tmp_path / "child_tmp")],
            cwd=checkout, env=env, capture_output=True, text=True)

    return default, alternate, run


@pytest.mark.parametrize("scenario", ["configured_valid", "configured_missing", "no_release"])
def test_comparisons_use_configured_outputs_with_stale_default(isolated_validation, scenario):
    default, alternate, run = isolated_validation
    if scenario == "configured_valid":
        write_comparisons(alternate, 1)
    else:
        write_comparisons(default, 1)  # stale default would falsely pass
    result = run("requested_comparison", scenario != "no_release")
    output = result.stdout + result.stderr
    if scenario == "configured_missing":
        assert result.returncode == 1 and "3 failed" in output, output
        assert "3 skipped" not in output, output
        assert str(alternate) in output, output
    else:
        assert result.returncode == 0, output
        assert ("3 skipped" if scenario == "no_release" else "3 passed") in output, output


@pytest.mark.parametrize("scenario", ["configured_valid", "configured_absent", "configured_partial"])
def test_optional_audits_never_use_default_reports(isolated_validation, scenario):
    _, alternate, run = isolated_validation
    if scenario == "configured_valid":
        write_audits(alternate, True)
    elif scenario == "configured_partial":
        (alternate / "mpra/preparation_full_check").mkdir(parents=True)
        (alternate / "ablations/preparation_checks").mkdir(parents=True)
    result = run("optional_preparation_audit")
    output = result.stdout + result.stderr
    if scenario == "configured_partial":
        assert result.returncode == 1 and "2 failed" in output, output
    else:
        assert result.returncode == 0, output
        assert ("2 skipped" if scenario == "configured_absent" else "2 passed") in output, output
