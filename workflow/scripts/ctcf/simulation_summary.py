"""Pool cohesin-bridging trajectories and bootstrap fold changes.

Reads per-trajectory counts (replicate_readouts.tsv) and writes Q and B
fold changes relative to the matched no-cassette geometry with 95%
percentile intervals from 5,000 trajectory resamples (seed 20261105). The
selected configuration for the paper is capture 0.90, processivity 110 kb,
bridging threshold 10 kb, rosette weight 0.20, construct geometry, 500 bp
lattice. Q is the expression proxy; B is the unweighted bridged fraction.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance  # noqa: E402
from ctcf import ctcf_core as core  # noqa: E402


def select(summary: pd.DataFrame, settings: dict) -> pd.DataFrame:
    out = summary.loc[
        summary.processivity_bp.eq(settings["processivity_bp"])
        & np.isclose(summary.capture_probability, settings["capture_probability"])
        & summary.threshold_bp.eq(settings["threshold_bp"])
        & np.isclose(summary.alpha, settings["alpha"])
        & summary.geometry_family.eq(settings["geometry_family"])
        & summary.lattice_bp.eq(settings["lattice_bp"])
    ].copy()
    out["sim_architecture"] = out.architecture
    out["architecture"] = out.architecture.str.replace("_", "+", regex=False)
    order = {a: i for i, a in enumerate(core.ARCH_ORDER)}
    out["_order"] = out.architecture.map(order)
    return out.sort_values(["locus_id", "_order"]).drop(columns="_order")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--simulation-dir", type=Path, required=True, help="ctcf_cohesin_simulation_v1 directory")
    parser.add_argument("--config", type=Path, required=True, help="config/benchmarks/ctcf.yaml")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=None)
    args = parser.parse_args(argv)
    cfg = yaml.safe_load(args.config.read_text())["simulation"]
    args.out_dir.mkdir(parents=True, exist_ok=True)
    frames, inputs = [], {}
    for prefix in ["car2", "human"]:
        path = args.simulation_dir / f"{prefix}_replicate_readouts.tsv"
        inputs[path.name] = path
        frames.append(core.coerce_readouts(pd.read_csv(path, sep="\t")))
    readouts = pd.concat(frames, ignore_index=True)
    summary = core.summarize_simulation(readouts, n_boot=cfg["bootstrap_draws"], seed=cfg["bootstrap_seed"])
    settings = cfg["selected"]
    selected = select(summary, settings)
    car2 = selected.loc[selected.locus_id.eq("car2")]
    human = selected.loc[selected.locus_id.ne("car2")]
    if len(car2) != 8 or len(human) != 80 or not selected.n_seeds.eq(5).all():
        raise ValueError("Unexpected selected simulation rows")
    if not (selected.loc[selected.architecture.eq("baseline"), ["Q_fc", "B_fc"]] == 1).all().all():
        raise ValueError("Baseline fold changes must equal 1")
    outputs = {"all_parameters": args.out_dir / "normalized_readouts_all_parameters.tsv",
               "car2": args.out_dir / "car2_selected.tsv", "human": args.out_dir / "human_selected.tsv"}
    summary.to_csv(outputs["all_parameters"], sep="\t", index=False)
    car2.to_csv(outputs["car2"], sep="\t", index=False)
    human.to_csv(outputs["human"], sep="\t", index=False)
    provenance.write(args.out_dir, step="ctcf_simulation_summary", inputs={**inputs, "config": args.config},
                     outputs=outputs, parameters=cfg, code=[__file__, core.__file__], data_dir=args.data_dir,
                     notes="Q and B fold changes are Monte Carlo summaries of the 1D model; intervals "
                           "resample the five trajectories of each condition and reuse each baseline "
                           "resample across comparisons.")


if __name__ == "__main__":
    main()
