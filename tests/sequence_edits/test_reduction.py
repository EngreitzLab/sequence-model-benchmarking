"""Profile reduction: fractional bins, indel alignment, strands, inverses."""

import numpy as np
import pandas as pd
import pytest

from sequence_edits import seqedits

RAMP = np.arange(20, dtype=float)[:, None]


def test_fractional_bins():
    ones = np.ones((5, 1))
    assert seqedits.integrate(ones, [(2, 10)], 0, 4)[0] == pytest.approx(2.0)
    with pytest.raises(ValueError):
        seqedits.integrate(ones, [(0, 24)], 0, 4)


def test_substitution_uses_reference_mask():
    total = seqedits.aligned_integrate(RAMP, [(2, 12)], 0, 1, start=5, ref_len=3, alt_len=3)
    assert total[0] == sum(range(2, 12)) == 65


def test_deletion_alignment():
    # Reference bases 6-8 are deleted (anchor 5); reference 9-11 sit at 6-8.
    total = seqedits.aligned_integrate(RAMP, [(2, 12)], 0, 1, start=5, ref_len=4, alt_len=1)
    assert total[0] == (2 + 3 + 4 + 5) + (6 + 7 + 8) == 35
    mapped, pooled, anchor, delta = seqedits.map_reference_intervals([(2, 12)], 5, 4, 1)
    assert mapped == [(2, 6), (6, 9)] and pooled == 0 and anchor == 5 and delta == -3


def test_insertion_alignment_max_pools_anchor():
    total = seqedits.aligned_integrate(RAMP, [(2, 12)], 0, 1, start=5, ref_len=1, alt_len=4)
    assert total[0] == (2 + 3 + 4) + sum(range(9, 15)) + 8 == 86


def test_mask_outside_deletion_is_shifted():
    # Mask entirely downstream of a 3 bp net deletion shifts left by 3.
    total = seqedits.aligned_integrate(RAMP, [(12, 15)], 0, 1, start=5, ref_len=4, alt_len=1)
    assert total[0] == 9 + 10 + 11


def test_reverse_complement_restoration():
    stored = np.array([[1, 10], [2, 20], [3, 30]], dtype=float)
    restored = seqedits.restore_reverse_complement(stored, [1, 0])
    np.testing.assert_array_equal(restored, [[30, 3], [20, 2], [10, 1]])
    assert seqedits.strand_pair_columns([148, 421], {148: 421, 421: 148}) == [1, 0]
    assert seqedits.strand_pair_columns([560, 41, 312], {560: 560, 41: 312, 312: 41}) == [0, 2, 1]


def test_borzoi_inverse():
    values = np.array([[400.0, 4.8], [10.0, 0.3]])
    out = seqedits.inverse_borzoi(values, scale=[1.0, 0.3], clip_soft=[384, 384], power=[1.0, 0.75])
    np.testing.assert_allclose(out[:, 0], [640.0, 10.0])
    np.testing.assert_allclose(out[:, 1], [16 ** (4 / 3), 1.0])


def test_cerberus_inverse_ignores_hard_clip():
    targets = pd.DataFrame({"clip": [500, 500], "scale": [1.0, 0.3], "sum_stat": ["sum_sqrt", "sum_sqrt"]})
    out = seqedits.inverse_cerberus(np.array([[3.0, 3.0], [600.0, 0.0]]), targets)
    np.testing.assert_allclose(out, [[15.0, 50.0], [601**2 - 1, 0.0]])


def test_members_averaged_before_ratio():
    members = pd.DataFrame({
        "study": "swap", "model": "ag", "genome": "hg38", "allele_id": "a", "edit_id": "e",
        "readout": "cage", "checkpoint": 0, "orientation": ["forward", "reverse_complement"],
        "reference_sum": [1.0, 3.0], "alternate_sum": [2.0, 2.0], "reference_mask_bp": 768,
        "eligible": True, "observed_construct": True, "tss_deleted": False})
    out = seqedits.construct_effects(members, {"ag": 2}, {"cage": 0.0})
    assert out.ln_fc.iloc[0] == 0.0 and out.predicted_percent.iloc[0] == 0.0
    with pytest.raises(ValueError):
        seqedits.construct_effects(members, {"ag": 4}, {"cage": 0.0})


def test_pseudocount_and_zero_signal():
    assert seqedits.log_ratio(0.0, 0.0, 2671, 0.001) == 0.0
    assert seqedits.log_ratio(2.671, 0.0, 2671, 0.001) == pytest.approx(np.log(0.5))
    assert seqedits.log_ratio(5.0, 0.0, 768, 0.0) == -np.inf
    assert 100 * np.expm1(-np.inf) == -100.0


@pytest.mark.parametrize("column,value", [("reference_sum", np.nan), ("alternate_sum", np.inf),
    ("reference_mask_bp", 10), ("observed_construct", False), ("tss_deleted", True)])
def test_member_corruption_fails(column, value):
    members = pd.DataFrame({"study": "swap", "model": "ag", "genome": "hg38",
        "allele_id": "a", "edit_id": "e", "readout": "cage", "checkpoint": 0,
        "orientation": ["forward", "reverse_complement"], "reference_sum": [1., 3.],
        "alternate_sum": [2., 2.], "reference_mask_bp": 768, "eligible": True,
        "observed_construct": True, "tss_deleted": False})
    members.loc[0, column] = value
    with pytest.raises(ValueError, match="Nonfinite|Inconsistent"):
        seqedits.construct_effects(members, {"ag": 2}, {"cage": 0.})
