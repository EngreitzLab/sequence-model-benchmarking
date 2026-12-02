#!/usr/bin/env python3
"""Recompute S5a-d agreement on the shared eligible link and edit cohorts."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance

SCORES = {
    "S5a": ("ag_rna_gradient_dual", "ag2_rna_gradient"),
    "S5b": ("ag_permutation_midpoint", "ag2_permutation"),
    "S5c": ("ag_cage", "ag2_cage"),
    "S5d": ("ag_rna", "ag2_rna"),
}


def comparisons(links, edits):
    flags = links.filter(regex=r"^imputed__")
    if flags.empty or not flags.dtypes.eq(bool).all() or flags.isna().any().any():
        raise ValueError("Boolean per-predictor imputation flags are required")
    links = links.loc[~flags.any(axis=1)].copy()
    links = links.rename(columns={source: target for source, target in {
        "chromStart": "start", "chromEnd": "end",
        "measuredGeneEnsemblId": "gene_id", "distance_abs": "distance_bp",
    }.items() if target not in links.columns})
    if len(links) != 6182 or links.name.nunique() != 6182 or links.Regulated.sum() != 418:
        raise ValueError("S5 links must be the 6,182-link/418-positive shared eligible cohort")
    if (len(edits) != 324 or edits.duplicated(["study", "edit_id"]).any()
            or edits.study.value_counts().to_dict() != {"ve": 222, "swap": 102}
            or edits.distance_group.value_counts().to_dict() != {"Distal": 167, "Proximal": 157}
            or not edits.figure_included.all() or not edits.shared_all.all()):
        raise ValueError("S5 edits must retain the shared 324-edit Figure 1 cohort")
    panels = {}
    for panel, (ag1, ag2) in SCORES.items():
        if panel in ("S5a", "S5b"):
            columns = ["name", "chrom", "start", "end", "gene_id", "distance_bp", "Regulated"]
            data = links[columns + ["score__" + ag1, "score__" + ag2]].rename(
                columns={"score__" + ag1: ag1, "score__" + ag2: ag2})
            metric, correlate = "spearman_rho", spearmanr
        else:
            if not edits[[ag1 + "_eligible", ag2 + "_eligible"]].all().all():
                raise ValueError("Ineligible edit in the shared cohort")
            data = edits[["study", "edit_id", "distance_bp", "distance_group", ag1, ag2]]
            metric, correlate = "pearson_r", pearsonr
        if not np.isfinite(data[[ag1, ag2]]).all().all():
            raise ValueError("Nonfinite agreement scores")
        if not np.isfinite(data.distance_bp).all() or (data.distance_bp < 0).any():
            raise ValueError("Missing or invalid agreement distances")
        panels[panel] = (data.reset_index(drop=True), pd.DataFrame([
            {"n": len(data), metric: correlate(data[ag1], data[ag2]).statistic}]))
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--links", required=True)
    parser.add_argument("--edits", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    links = pd.read_csv(args.links, sep="\t", float_precision="round_trip")
    edits = pd.read_csv(args.edits, sep="\t", float_precision="round_trip")
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    outputs = {}
    for panel, (data, stats) in comparisons(links, edits).items():
        for name, frame in (("source_data", data), ("statistics", stats)):
            path = out / f"{panel}_{name}.tsv"
            frame.to_csv(path, sep="\t", index=False)
            outputs[f"{panel}_{name}"] = path
        print(panel, stats.to_dict("records"))
    provenance.write(out, step="version_agreement", inputs={"links": args.links, "edits": args.edits},
        outputs=outputs, parameters={"link_cohort": "all predictors eligible", "link_n": 6182,
            "edit_n": 324, "correlation_space": "original scores", "scores": SCORES}, code=[__file__])


if __name__ == "__main__":
    main()
