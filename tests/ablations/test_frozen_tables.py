"""Compare regenerated ablation statistics with the frozen publication tables.

Run after ``snakemake ... paper_statistics`` (or the commands in
docs/benchmarks/ablations.md). Tests skip when staged data are absent; missing configured outputs fail.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
F2 = REPO / "figures/figure_2/source_data"
S2 = REPO / "figures/supplementary/figure_s2/source_data"
ATOL = 1e-10

pytestmark = pytest.mark.requires_data


def read(path):
    if not path.is_file():
        pytest.fail(f"Required validation table missing: {path}; regenerate configured paper outputs")
    return pd.read_csv(path, sep="\t", float_precision="round_trip")


def compare(new, frozen, keys, columns=None, rename=None):
    new, frozen = read(new), read(frozen)
    if rename:
        new = new.rename(columns=rename)
    new = new.sort_values(keys).reset_index(drop=True)
    frozen = frozen.sort_values(keys).reset_index(drop=True)
    assert len(new) == len(frozen)
    for key in keys:
        assert (new[key].astype(str) == frozen[key].astype(str)).all(), key
    columns = columns or [c for c in frozen if c not in keys and c in new and np.issubdtype(frozen[c].dtype, np.number)]
    assert columns
    for column in columns:
        np.testing.assert_allclose(new[column], frozen[column], atol=ATOL, rtol=0, err_msg=column)


def test_fig2d_replicates(results_dir):
    compare(results_dir / "ablations" / "regional/fig2d_replicates.tsv", F2 / "2d_replicates.tsv", ["region", "replicate"])


def test_fig2d_summary(results_dir):
    compare(results_dir / "ablations" / "regional/fig2d_summary.tsv", F2 / "2d_statistics.tsv", ["region"])
    summary = read(results_dir / "ablations" / "regional/fig2d_summary.tsv")
    assert summary.native_auprc.iloc[0] == pytest.approx(0.6866487416036849, abs=1e-14)
    assert set(summary.n_pairs) == {9512} and set(summary.n_positive) == {387}


def test_s2b(results_dir):
    compare(results_dir / "ablations" / "regional/s2b_statistics.tsv", S2 / "s2b_statistics.tsv", ["region", "class"])
    compare(results_dir / "ablations" / "regional/s2b_plotted.tsv", S2 / "s2b_plotted_data.tsv", ["region"])


def test_s2c(results_dir):
    compare(results_dir / "ablations" / "regional/s2c_spearman.tsv", S2 / "s2c_statistics.tsv", ["region", "readout"])


def test_s2d_contributors_and_means(results_dir):
    compare(results_dir / "ablations" / "feature/s2d_contributors.tsv", S2 / "s2d_contributors.tsv", ["combo", "replicate"])
    compare(results_dir / "ablations" / "feature/s2d_means.tsv", S2 / "s2d_bar_summaries.tsv", ["combo"])
    counts = read(results_dir / "ablations" / "feature/cohort/cohort_counts.tsv")
    assert counts.n.min() == 5447 and counts.n.max() == 9321
    assert counts.n_positive.min() == 112 and counts.n_positive.max() == 398


def test_s2d_bootstrap_statistics(results_dir):
    compare(results_dir / "ablations" / "feature/s2d_bootstrap_statistics.tsv", S2 / "s2d_statistics.tsv", ["combo", "statistic"])


def test_s2e(results_dir):
    compare(results_dir / "ablations" / "feature/s2e_spearman.tsv", S2 / "s2e_statistics.tsv", ["condition", "readout"],
            columns=["spearman_all", "n_all", "n_positive", "n_negative"])


def test_s2f(results_dir):
    compare(results_dir / "ablations" / "composition/s2f_statistics.tsv", S2 / "s2f_statistics.tsv",
            ["layout", "style", "metric", "fraction"])


def test_s2g(results_dir):
    compare(results_dir / "ablations" / "composition/s2g_spearman.tsv", S2 / "s2g_statistics.tsv", ["condition", "readout"],
            columns=["spearman_all", "n_all", "n_positive", "n_negative"])
