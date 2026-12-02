"""Version agreement retains shared eligibility and original numerical scores."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sequence_edits import version_agreement


@pytest.fixture
def paired():
    n = 6183
    links = pd.DataFrame({"name": [f"link{i}" for i in range(n)],
        "chrom": "chr1", "chromStart": np.arange(n) * 500,
        "chromEnd": np.arange(n) * 500 + 100, "measuredGeneEnsemblId": "ENSG1",
        "distance_abs": np.arange(n) * 1000,
        "Regulated": np.arange(n) < 418, "imputed__other": np.arange(n) == n - 1})
    for name in [*version_agreement.SCORES["S5a"], *version_agreement.SCORES["S5b"]]:
        links["score__" + name] = np.arange(n, dtype=float) - 3000
    edits = pd.DataFrame({"study": ["ve"] * 222 + ["swap"] * 102,
        "edit_id": [f"edit{i}" for i in range(324)], "distance_bp": np.arange(324),
        "distance_group": ["Proximal"] * 157 + ["Distal"] * 167,
        "figure_included": True, "shared_all": True})
    for name in [*version_agreement.SCORES["S5c"], *version_agreement.SCORES["S5d"]]:
        edits[name] = np.arange(324, dtype=float) - 300
        edits[name + "_eligible"] = True
    return links, edits


def test_correlations_use_original_scores_and_all_flags(paired):
    panels = version_agreement.comparisons(*paired)
    assert panels["S5a"][1].n.iat[0] == 6182
    assert panels["S5a"][1].spearman_rho.iat[0] == pytest.approx(1)
    assert panels["S5b"][0].ag_permutation_midpoint.min() == -3000
    assert panels["S5c"][1].pearson_r.iat[0] == pytest.approx(1)
    assert panels["S5d"][1].n.iat[0] == 324
    assert panels["S5a"][0].loc[1, ["start", "end", "gene_id", "distance_bp"]].tolist() == [500, 600, "ENSG1", 1000]


def test_rejects_wrong_intersection(paired):
    links, edits = paired
    links["imputed__other"] = False
    with pytest.raises(ValueError, match="6,182"):
        version_agreement.comparisons(links, edits)


@pytest.mark.requires_data
def test_configured_version_agreement(results_dir):
    source = Path(__file__).resolve().parents[2] / "figures/supplementary/figure_s5/source_data"
    for panel, scores in version_agreement.SCORES.items():
        for kind in ("source_data", "statistics"):
            path = results_dir / "agreement" / f"{panel}_{kind}.tsv"
            assert path.is_file(), f"Configured agreement output is missing: {path}"
            mine = pd.read_csv(path, sep="\t", float_precision="round_trip")
            frozen = pd.read_csv(source / f"{panel}_{kind}.tsv", sep="\t", float_precision="round_trip")
            assert len(mine) == len(frozen)
            columns = list(scores) if kind == "source_data" else frozen.columns
            np.testing.assert_allclose(mine[columns], frozen[columns], rtol=0, atol=1e-12)
            if kind == "source_data":
                assert mine.distance_bp.notna().all()
                key = "name" if panel in ("S5a", "S5b") else "edit_id"
                assert mine[key].tolist() == frozen[key].tolist()
