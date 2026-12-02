"""Small independent examples for eligibility, matching and feature comparisons."""

import numpy as np
import pandas as pd
import pytest

from crispri import crispri_lib as lib
from crispri.build_k562_cohorts import abc_dnase_sum
from crispri.build_heldout_cohorts import track_value
from crispri.feature_separation import cliffs_delta, threshold, weighted_delta
from crispri.check_example import compare


def test_missing_and_zero_scores_are_distinct():
    joined = pd.DataFrame({"source_row_present": [False, True, True, True, True],
        "is_within_context": [True, False, True, True, True],
        "failure_reason": ["scored", "scored", "scored", "scored", "scored"],
        "n_permutations": [10, 10, 9, 10, 10]})
    score = pd.Series([np.nan, 1, 1, np.nan, 0])
    status = lib.status_from_rules(joined,
        ["is_within_context", "failure_reason_scored", "n_permutations", "finite_score"], score, 10)
    assert list(status) == ["source_row_missing", "out_of_context", "incomplete_permutations", "nonfinite_score", "eligible"]
    np.testing.assert_array_equal(lib.oriented(pd.Series([0, -2]), -1).to_numpy(), [0, 2])


def test_checkpoints_and_duplicate_keys():
    frame = pd.DataFrame({"source_row_present": [True, True], "n_checkpoints": [7, 8]})
    assert list(lib.status_from_rules(frame, ["n_checkpoints"], pd.Series([1., 1.]), n_checkpoints=8)) == ["incomplete_checkpoints", "eligible"]
    with pytest.raises(ValueError, match="Duplicated"):
        lib.left_join(pd.DataFrame({"key": [1]}), pd.DataFrame({"key": [1, 1]}), ["key"], "scores")


def test_distance_bin_boundaries():
    groups = lib.distance_groups(pd.Series([0, 19999, 20000, 99999, 100000, 999999, 1000000]),
        {"0_20kb": [0, 20000], "20_100kb": [20000, 100000], "100kb_1mb": [100000, 1000000]})
    assert [np.flatnonzero(v).tolist() for v in groups.values()] == [[0, 1], [2, 3], [4, 5]]


def test_abc_sums_matching_half_open_overlaps(tmp_path):
    candidates = pd.DataFrame({"#chr": ["chr1"]*5, "gene": ["g"]*5,
        "TargetGeneEnsemblID": ["g.2", "g.1", "g", "other", "g"],
        "CellType": ["K562"]*4 + ["Jurkat"], "start": [0, 5, 10, 1, 1],
        "end": [5, 10, 20, 9, 9], "ABC.Score.Feature": [.1, .2, 9, 9, 9]})
    path = tmp_path / "candidates.tsv"
    candidates.to_csv(path, sep="\t", index=False)
    universe = pd.DataFrame({"chrom": ["chr1", "chr1"], "chromStart": [2, 30], "chromEnd": [10, 40],
        "measuredGeneEnsemblId": ["g.5", "g.5"]})
    score, status, counts = abc_dnase_sum(universe, path)
    assert score.iloc[0] == pytest.approx(.3) and np.isnan(score.iloc[1])
    assert list(status) == ["eligible", "prediction_missing"] and list(counts) == [2, 0]


def test_heldout_uses_selected_track():
    assert track_value("132,133,403,404,573", "10,20,30,40,0.123456", 20.0246912, 573) == (.123456, "six_decimal_places")
    assert track_value("566", "0.123456", .123456789123, 566) == (.123456789123, "source_scalar")
    with pytest.raises(ValueError, match="ambiguous"):
        track_value("573,573", "1,2", 1.5, 573)


def test_cliffs_delta_ties_and_inclusive_recall():
    # Positive features 1,3; negative features 1,2: two wins, one loss, one tie.
    x, positive = np.array([1., 3., 1., 2.]), np.array([True, True, False, False])
    result = cliffs_delta(x, positive)
    assert result["cliffs_delta"] == .25
    assert (result["n_positive_higher"], result["n_negative_higher"], result["n_tied"]) == (2, 1, 1)
    value, calls = threshold(np.array([.9, .8, .8, .1]), np.array([True, True, True, False]), .5)
    assert value == .8 and calls.tolist() == [True, True, True, False]


def test_gene_multiplicity_matches_explicit_duplication():
    x = np.array([1., 1., 2., 3.])
    positive = np.array([True, False, False, True])
    codes, multiplicity = np.array([0, 1, 1, 2]), np.array([[2, 1, 3]])
    left, right = np.searchsorted(x, x, "left"), np.searchsorted(x, x, "right")
    weighted = weighted_delta(multiplicity, codes, positive, left, right)[0]
    repeated = np.repeat(np.arange(len(x)), multiplicity[0, codes])
    assert weighted == cliffs_delta(x[repeated], positive[repeated])["cliffs_delta"]


def test_example_check_rejects_nonfinite(tmp_path):
    columns = {"cohort": ["example"], "group_id": ["all"], "n_pairs": [1], "n_positive": [1], "n_negative": [0]}
    expected, actual = tmp_path / "old.tsv", tmp_path / "new.tsv"
    pd.DataFrame(columns).to_csv(expected, sep="\t", index=False)
    columns["n_pairs"] = [np.nan]
    pd.DataFrame(columns).to_csv(actual, sep="\t", index=False)
    with pytest.raises(SystemExit, match="nonfinite"):
        compare("counts", actual, expected)


def test_full_cohort_imputes_each_predictor_and_preserves_computed_zero():
    obs = pd.DataFrame({"name": ["a", "b", "c"], "Regulated": [True, False, True],
                        "ValidConnection": [True, True, False],
                        "score__a": [0., np.nan, 9.], "status__a": ["eligible", "source_row_missing", "eligible"],
                        "score__b": [np.nan, -.2, 8.], "status__b": ["out_of_context", "eligible", "eligible"]})
    spec = {"predictors": ["a", "b"], "missing_predictions": "zero"}
    mask = lib.cohort_mask(obs, spec)
    assert mask.tolist() == [True, True, False]
    inputs = lib.metric_frame(obs.loc[mask], spec)
    assert inputs.a.tolist() == [0., 0.]
    assert inputs.b.tolist() == [0., -.2]
    assert obs.status__a.iloc[0] == "eligible"
    assert obs.status__a.iloc[1] == "source_row_missing"
    assert not lib.cohort_mask(obs, {"predictors": ["a", "b"]}).any()


def test_open_ended_distal_bin_includes_distant_links():
    groups = lib.distance_groups(pd.Series([99999, 100000, 1000000, 2500000]),
                                 {"100kb_plus": [100000, None]})
    assert groups["100kb_plus"].tolist() == [False, True, True, True]


def test_publication_bh_families_have_eight_distinct_contrasts():
    from pathlib import Path
    cfg = lib.load_yaml(Path(__file__).resolve().parents[2] / "config/benchmarks/crispri.yaml")
    assert cfg["auprc"]["correction"] == "BH"
    for family in ["k562_all", "k562_100kb_plus", "heldout_all"]:
        comparisons = cfg["auprc"]["comparisons"][family]
        assert len(comparisons) == len(set(map(tuple, comparisons))) == 8
