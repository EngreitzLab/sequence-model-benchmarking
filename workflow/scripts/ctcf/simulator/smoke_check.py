"""Smoke test: rerun the first measurement block of released trajectories.

Runs the named production trajectories for one block (100,000 equivalent
steps = 200,000 updates at 500 bp, after the full 2,000-update burn-in) and
requires the bridged-step counts to equal block 0 of the released
``*_block_summaries.parquet`` exactly. This checks the migrated driver,
seeding and engine binary in seconds without rerunning the 12 million-update
trajectories.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_trajectories  # noqa: E402

DEFAULT_RUNS = {"car2": ["car2__P_E_I__a500:0.9:0"], "human": ["k562_lr_ccnd2__P_E_I__a500:0.9:0"]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine-dir", type=Path, required=True)
    parser.add_argument("--simulation-dir", type=Path, required=True, help="ctcf_cohesin_simulation_v1")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--runs", nargs="+", help="prefix:geometry_id:capture:replicate (default: one each)")
    args = parser.parse_args(argv)
    wanted = args.runs or [f"{p}:{r}" for p, rs in DEFAULT_RUNS.items() for r in rs]
    checks = []
    for item in wanted:
        prefix, geometry_id, capture, replicate = item.split(":")
        d = args.simulation_dir
        config = json.loads((d / f"{prefix}_parameters.json").read_text())
        geometries = {g["geometry_id"]: g for g in json.loads((d / f"{prefix}_geometries.json").read_text())}
        runs = run_trajectories.read_tsv(d / f"{prefix}_physical_runs.tsv")
        run = next(r for r in runs if r["geometry_id"] == geometry_id and float(r["capture_probability"]) == float(capture)
                   and r["replicate"] == replicate and r["stage"] == "production"
                   and int(r["processivity_bp"]) == config["primary_processivity_bp"])
        start = time.monotonic()
        status = run_trajectories.execute(run, geometries[geometry_id], config, args.out_dir / prefix,
                                          args.engine_dir, equivalent_steps=config["block_equivalent_steps"])
        result = json.loads(run_trajectories.output_path(args.out_dir / prefix, run).read_text())
        released = pd.read_parquet(d / f"{prefix}_block_summaries.parquet")
        released = released.loc[released.run_id.eq(run["run_id"]) & released.block_index.eq(0)].set_index("threshold_bp")
        block = result["blocks"][0]
        for t, threshold in enumerate(config["thresholds_bp"]):
            ref = released.loc[threshold]
            new = (block["counts"][t][0], block["counts"][t][1], block["bridge_onsets_with_block_boundary"][t])
            old = (int(ref.n_ordinary_bridged_steps), int(ref.n_rosette_bridged_steps),
                   int(ref.bridge_onsets_with_block_boundary))
            checks.append(dict(run_id=run["run_id"], geometry_id=geometry_id, seed=run["seed"], threshold_bp=threshold,
                               updates=status.get("updates"), seconds=round(time.monotonic() - start, 3),
                               rerun=list(new), released=list(old), passed=new == old))
    out = {"checks": checks, "passed": all(c["passed"] for c in checks)}
    (args.out_dir / "smoke.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    if not out["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
