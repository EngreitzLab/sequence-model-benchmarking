"""Frozen inference design and CPU construction checks; no model inference."""
import json
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]


def test_condition_inventory_has_regional_feature_composition_routes():
    table = pd.read_csv(REPO / "config/scoring/ablations_conditions.tsv", sep="\t")
    assert not table.duplicated().any()
    assert table.groupby("family").size().to_dict() == {"regional": 16, "feature": 61, "composition": 34}


@pytest.mark.requires_data
def test_released_geometry_and_track_contract(release_dir):
    path = release_dir / "ablations_inference_designs_v1/conditions.json"
    if not path.exists():
        pytest.skip("Inference designs not staged")
    recipes = json.loads(path.read_text())["conditions"]
    assert len(recipes) == 111
    for row in recipes:
        settings = row["settings"]
        assert settings["center_strategy"] == "midpoint"
        assert settings.get("fixed_context") is None
        assert settings["track_config"] == "single:571"
        assert settings["seed"] == 42 and settings["permute_width"] == 2000
        assert settings["shuffle_mode"] == "dinucleotide"
        if row["family"] == "feature":
            assert settings["n_permutations"] == 3 and settings["context_flank_bp"] == 20000
        elif row["condition"] != "native_rna":
            assert settings["n_permutations"] == 10


@pytest.mark.requires_data
def test_cpu_condition_checks_are_labelled_by_evidence(optional_result_dir):
    directory = optional_result_dir("ablations/preparation_checks")
    paths = sorted(directory.glob("*/*/checks.json"))
    assert len(paths) >= 15, f"Configured preparation audit is incomplete: {directory}"
    for path in paths:
        check = json.loads(path.read_text())
        assert check["status"] == "passed" and check["model_loaded"] is False
        if check["archived_DNA_hash_matches"]:
            assert check.get("verification", "historical_DNA_parity") == "historical_DNA_parity"
        else:
            assert check["verification"] == "sequence_smoke"


@pytest.mark.requires_data
def test_existing_prefix_statuses_match_archived_expectations(release_dir,optional_result_dir):
    from ablations.infer import validate_preparation
    package = release_dir / "ablations_inference_designs_v1"
    if not (package / "conditions.json").exists():
        pytest.skip("Inference designs not staged")
    recipes = json.loads((package / "conditions.json").read_text())["conditions"]
    directory = optional_result_dir("ablations/preparation_checks")
    paths = sorted(directory.glob("*/*/checks.json"))
    assert len(paths) >= 15, f"Configured preparation audit is incomplete: {directory}"
    for path in paths:
        check = json.loads(path.read_text())
        recipe = next(row for row in recipes if row["family"] == check["family"] and row["condition"] == check["condition"])
        pairs = pd.read_csv(package / recipe["pairs"], sep="\t", nrows=3)
        expected = {f"{r.element_chr}:{int(r.element_start)}-{int(r.element_end)}|{str(r.gene_id).split('.')[0]}"
                    for r in pairs.itertuples()}
        examples = {f"{r['chr']}:{r['start']}-{r['end']}|{str(r['TargetGeneEnsemblID']).split('.')[0]}": r
                    for r in recipe["preparation_examples"]}
        validate_preparation(check["rows"], expected, examples)
