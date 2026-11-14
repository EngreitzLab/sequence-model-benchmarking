#!/usr/bin/env python3
"""Marginal Gaussian densities and shared axis limits for panels 1e and 1f.

Bandwidth: Scott's rule on all pooled observed effects,
sd(observed, ddof=1) * n^(-1/5), shared by every curve. Each curve has unit
area within its distance group; distal curves are offset along the density
axis by half the maximum density across curves.

    python marginal_densities.py --pooled results/sequence_edits/edit_effects/pooled_edits.tsv \
        --config config/benchmarks/sequence_edits.yaml --out-dir results/sequence_edits/marginal_densities
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import seqedits  # noqa: E402

GROUPS = ["Proximal", "Distal"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pooled", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    spec = cfg["marginal_densities"]
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    data = seqedits.read_table(args.pooled)
    series = ["observed_percent", *cfg["scatter_series"]]

    values = np.concatenate([data[s].to_numpy() for s in series])
    limits = (min(-105.0, np.floor(values.min() / 25) * 25 - 5), max(55.0, np.ceil(values.max() / 25) * 25 + 5))
    bandwidth = float(data.observed_percent.std(ddof=1) * len(data) ** (-0.2))
    grid = np.linspace(*limits, spec["grid_points"])
    rows, peak = [], 0.0
    for name in series:
        for group in GROUPS:
            x = data.loc[data.distance_group.eq(group), name].to_numpy()
            z = (grid[:, None] - x[None, :]) / bandwidth
            density = np.exp(-0.5 * z**2).mean(axis=1) / (bandwidth * np.sqrt(2 * np.pi))
            peak = max(peak, float(density.max()))
            rows.append(pd.DataFrame({"series": name, "distance_group": group, "x": grid, "density": density}))
    curves = pd.concat(rows, ignore_index=True)
    offset = spec["offset_fraction_of_maximum"] * peak
    settings = {
        "kernel": "Gaussian", "bandwidth_pp": bandwidth,
        "bandwidth_rule": "Scott bandwidth from all pooled observed effects",
        "normalization": "unit area within each distance group",
        "density_axis_max": float(spec["axis_headroom"] * (peak + offset)),
        "baseline_offsets": {"Proximal": 0.0, "Distal": float(offset)},
        "offset_fraction_of_maximum": spec["offset_fraction_of_maximum"],
        "axis_limits": [float(limits[0]), float(limits[1])],
        "n_edits": int(len(data)),
    }
    outputs = {"curves": out / "density_curves.tsv", "settings": out / "density_settings.json"}
    curves.to_csv(outputs["curves"], sep="\t", index=False)
    outputs["settings"].write_text(json.dumps(settings, indent=2) + "\n")
    print(json.dumps(settings))
    provenance.write(out, step="sequence_edits_marginal_densities",
                     inputs={"pooled": args.pooled, "config": args.config}, outputs=outputs,
                     parameters=settings, code=[__file__])


if __name__ == "__main__":
    main()
