"""SWAP-seq experimental weights and percent-space aggregation (hand values)."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sequence_edits import seqedits

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "sequence_edits"
POLICY = {"excluded_replicates": [[1, 4], [1, 5]], "minimum_barcodes_per_design_group": 2,
          "new_overlap_groups_exempt_from_minimum": True}


@pytest.fixture
def measurements():
    return pd.read_csv(FIXTURES / "swap_measurements.tsv", sep="\t", dtype=str)


def test_design_groups():
    assert seqedits.design_group("E1_Barcode-2_2") == "E1"
    assert seqedits.design_group("E1_Barcode-1_newOverlap-1_3") == "E1_newOverlap-1"
    real = "TP_peg7_PPIFenh_s17-s18_STARR_188_Barcode-1_newOverlap-4_848"
    assert seqedits.design_group(real) == "TP_peg7_PPIFenh_s17-s18_STARR_188_newOverlap-4"


def test_weights_and_replicate_exclusion(measurements):
    weights, rows = seqedits.experimental_weights(measurements, ["E1", "E2"], POLICY)
    w = weights.set_index("allele_id").weight
    assert set(w.index) == {"E1_Barcode-1_1", "E1_Barcode-2_2", "E1_Barcode-1_newOverlap-1_3",
                            "E2_Barcode-1_5", "E2_Barcode-2_6"}
    assert "E1_Barcode-3_4" not in w.index  # measured only in excluded replicate (1, 4)
    assert not ((rows.BioRep == 1) & rows.FFRep.isin([4, 5])).any()
    np.testing.assert_allclose(w[["E1_Barcode-1_1", "E1_Barcode-2_2", "E1_Barcode-1_newOverlap-1_3"]],
                               [1 / 8, 1 / 8, 3 / 4], rtol=0, atol=1e-15)
    np.testing.assert_allclose(w[["E2_Barcode-1_5", "E2_Barcode-2_6"]], [0.5, 0.5], rtol=0, atol=1e-15)
    rows["p"] = rows["Swap-seq final effect size percent"].astype(float)
    endpoint = (rows.weight * rows.p).groupby(rows.edit_id).sum()
    np.testing.assert_allclose(endpoint[["E1", "E2"]], [18.75, -15.0], rtol=0, atol=1e-12)


def test_minimum_barcodes_applies_without_exemption(measurements):
    policy = dict(POLICY, new_overlap_groups_exempt_from_minimum=False)
    weights, _ = seqedits.experimental_weights(measurements, ["E1"], policy)
    # Without the exemption the single-barcode newOverlap group in (1,1) and
    # (2,1) is dropped; replicate (2,1) then has no groups at all.
    assert set(weights.allele_id) == {"E1_Barcode-1_1", "E1_Barcode-2_2"}
    np.testing.assert_allclose(weights.weight, [0.5, 0.5])


def test_percent_space_aggregation(measurements):
    weights, _ = seqedits.experimental_weights(measurements, ["E1", "E2"], POLICY)
    constructs = pd.read_csv(FIXTURES / "swap_construct_predictions.tsv", sep="\t")
    constructs = constructs.assign(study="swap", model="m", genome="hg38", readout="rna")
    scores = seqedits.aggregate_swap(constructs, weights)
    observed = scores[scores.construct_set.eq("observed")].set_index("edit_id")
    np.testing.assert_allclose(observed.loc[["E1", "E2"], "predicted_percent"], [68.75, -30.0], rtol=0, atol=1e-12)
    assert observed.loc["E1", "n_constructs"] == 3
    log_space = 100 * np.expm1(np.mean(np.log1p(np.array([-40, -20]) / 100)))
    assert abs(observed.loc["E2", "predicted_percent"] - log_space) > 0.5
    unweighted = scores[scores.construct_set.eq("all_constructs")].set_index("edit_id")
    np.testing.assert_allclose(unweighted.loc["E1", "predicted_percent"], (-50 + 0 + 100 + 999) / 4)


def test_missing_retained_prediction_fails(measurements):
    weights, _ = seqedits.experimental_weights(measurements, ["E2"], POLICY)
    constructs = pd.read_csv(FIXTURES / "swap_construct_predictions.tsv", sep="\t")
    constructs = constructs[constructs.allele_id.eq("E2_Barcode-1_5")].assign(
        study="swap", model="m", genome="hg38", readout="rna")
    with pytest.raises(ValueError, match="Missing retained construct"):
        seqedits.aggregate_swap(constructs, weights)


def test_duplicate_measurement_fails(measurements):
    duplicated = pd.concat([measurements, measurements.iloc[:1]], ignore_index=True)
    with pytest.raises(ValueError, match="Duplicated construct"):
        seqedits.experimental_weights(duplicated, ["E1", "E2"], POLICY)
