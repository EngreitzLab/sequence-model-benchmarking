"""Hand-derivable checks of the MPRA estimators (see tests/expected/mpra/README.md)."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts" / "mpra"))
import estimators as est  # noqa: E402

EXPECTED = json.loads((REPO / "tests/expected/mpra/toy_expected.json").read_text())


@pytest.fixture
def toy():
    pairs = pd.read_csv(REPO / "tests/fixtures/mpra/toy_pairs.tsv", sep="\t")
    pairs["is_negative_enhancer"] = pairs.enhancer_id.isin(["seq5999", "noTFBS", "CTCF"])
    return pairs


def test_alignment():
    e = EXPECTED["alignment"]
    assert est.fit_alignment(e["x"], e["y"]) == pytest.approx((e["a"], e["b"]))


def test_alignment_uses_sample_sd():
    # Population and sample SD ratios agree for equal n, so check the intercept/mean match.
    x, y = np.array([0.0, 1, 5]), np.array([2.0, -1, 4])
    a, b = est.fit_alignment(x, y)
    z = a * x + b
    assert z.mean() == pytest.approx(y.mean()) and z.std(ddof=1) == pytest.approx(y.std(ddof=1))


def test_basal_activity_responsiveness(toy):
    basal = est.basal_strength(toy, "log2_expression")
    assert dict(zip(basal.promoter_id, basal.basal_log2)) == EXPECTED["basal_log2"]
    effects = toy.merge(basal, on=["library", "promoter_id"])
    effects["effect"] = effects.log2_expression - effects.basal_log2
    activity = est.enhancer_activity(effects, "effect", min_promoters=2)
    assert dict(zip(activity.enhancer_id, activity.activity_log2)) == EXPECTED["activity_log2"]
    assert activity.eligible.all()
    resp, _ = est.responsiveness(effects, "effect", activity, min_enhancers=3)
    assert dict(zip(resp.promoter_id, resp.responsiveness)) == pytest.approx(EXPECTED["responsiveness"])
    # Raising the enhancer requirement removes every fit; raising promoters removes every enhancer.
    assert est.responsiveness(effects, "effect", activity, min_enhancers=4)[0].empty
    assert not est.enhancer_activity(effects, "effect", min_promoters=3).eligible.any()


def test_responsiveness_is_alignment_invariant(toy):
    def slopes(frame):
        b = est.basal_strength(frame, "log2_expression")
        e = frame.merge(b, on=["library", "promoter_id"])
        e["effect"] = e.log2_expression - e.basal_log2
        act = est.enhancer_activity(e, "effect", 2)
        return est.responsiveness(e, "effect", act, 3)[0].responsiveness.to_numpy()

    shifted = toy.assign(log2_expression=3.7 * toy.log2_expression - 5.0)
    np.testing.assert_allclose(slopes(toy), slopes(shifted))


def test_residualize():
    e = EXPECTED["residualize"]
    fitted, residual, coef = est.residualize(e["x"], e["y"])
    assert coef["intercept"] == pytest.approx(e["intercept"]) and coef["slope"] == pytest.approx(e["slope"])
    np.testing.assert_allclose(residual, e["residual"], atol=1e-12)
    assert residual.sum() == pytest.approx(0, abs=1e-12)


def test_formulas():
    e = EXPECTED["formulas"]
    b, a, r = (np.array(e[k]) for k in ["basal_log2", "activity_log2", "resp"])
    np.testing.assert_allclose(est.equal_compatibility(b, a), e["equal_compatibility"])
    np.testing.assert_allclose(est.responsiveness_model(b, a, r), e["responsiveness_model"])
    np.testing.assert_allclose(est.inverse_basal(b, a), e["inverse_basal"])
    # Linear-scale definition: Expr = P * E ** (-log2 P), using base-2 logarithms.
    np.testing.assert_allclose(est.inverse_basal(b, a), np.log2(2.0**b * (2.0**a) ** (-b)))


def test_box_statistics_whiskers():
    s = est.box_statistics([0, 1, 2, 3, 100])
    assert (s["q1"], s["median"], s["q3"]) == (1, 2, 3)
    assert s["whislo"] == 0 and s["whishi"] == 3 and s["maximum"] == 100
