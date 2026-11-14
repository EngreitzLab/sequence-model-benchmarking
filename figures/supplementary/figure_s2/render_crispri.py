#!/usr/bin/env python3
"""Render Supplementary Fig. S2a: Cliff's delta for AlphaGenome permutation vs
ENCODE-rE2G Extended calls at 70% recall. Asterisks mark features whose
pointwise 95% gene-bootstrap interval for delta_AG - delta_rE2G excludes zero
(no multiplicity correction)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "figures" / "_shared"))
sys.path.insert(0, str(REPO / "figures" / "figure_2"))
import style  # noqa: E402
import render_crispri as fig2  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", default=str(REPO / "results"), type=Path)
    parser.add_argument("--outdir", default=str(REPO / "results/figures/figure_s2"), type=Path)
    parser.add_argument("--benchmark-config", type=Path, help="Benchmark YAML; defaults to configured benchmarks.crispri")
    args = parser.parse_args()
    style.apply()
    args.benchmark_config = fig2.lib.benchmark_path(args.benchmark_config)
    cfg = fig2.config(args.benchmark_config)
    table = fig2.families_table()
    table = table.loc[table.analysis.eq("s2a")]
    fig = fig2.cliffs_panel(args.results / "crispri/feature_separation/s2a", cfg,
                            labels=dict(zip(table.feature, table.label)),
                            families=dict(zip(table.feature, table.family)),
                            comparator_label=r"ENCODE-rE2G$^{\mathrm{Extended}}$", width_mm=52,
                            stars_from="intervals", center_mm=26)
    style.save(fig, args.outdir / "s2a")
    plt.close(fig)
    print(args.outdir / "s2a")
    fig2.lib.record_render(args.outdir, args.benchmark_config, ["s2a"], __file__)


if __name__ == "__main__":
    main()
