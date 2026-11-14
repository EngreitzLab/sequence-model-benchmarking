#!/usr/bin/env python3
"""Figure 2b: Spearman correlations between enhancer-gene predictors.

All ten comparisons among the five configured predictors use the same cohort
(K562 `shared_seven`: ValidConnection and eligible scores for all seven
benchmarking predictors; 9,053 links). They are not pairwise intersections
and not the nine-predictor Figure 1 cohort. Correlations use the oriented
scores of all cohort links (positives and negatives) with average ranks for
ties. Upper triangle only (model_x precedes model_y in the configured order).
"""

from __future__ import annotations

import argparse
import itertools
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import crispri_lib as lib  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--observations", required=True, type=Path, help="K562 cohort observations.tsv.gz")
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()
    cfg = lib.load_yaml(args.config)["model_agreement"]
    obs = lib.read_tsv(args.observations)
    cohort = obs.loc[lib.boolean(obs[f"cohort__{cfg['cohort']}"])]
    rows = []
    for x, y in itertools.combinations(cfg["predictors"], 2):
        rho = spearmanr(cohort[f"score__{x}"], cohort[f"score__{y}"]).statistic
        regulated = lib.boolean(cohort.Regulated)
        rows.append(dict(model_x=x, model_y=y, n_pairs=len(cohort), n_positive=int(regulated.sum()),
                         n_negative=int((~regulated).sum()), spearman_rho=float(rho)))
    args.outdir.mkdir(parents=True, exist_ok=True)
    path = args.outdir / "statistics.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    provenance.write(args.outdir, step="crispri_model_agreement",
                     inputs={"observations": args.observations, "config": args.config},
                     outputs={"statistics": path}, parameters=cfg,
                     code=[__file__, HERE / "crispri_lib.py"], data_dir=args.data_dir)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
