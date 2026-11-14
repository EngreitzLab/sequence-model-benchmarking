"""Verify completed trajectories and concatenate per-trajectory counts.

Writes ``replicate_readouts.tsv`` (one row per trajectory x threshold x
rosette weight, the format of the released ``*_replicate_readouts.tsv``) and
``block_summaries.parquet``. No aggregation across trajectories is done here;
see ``workflow/scripts/ctcf/simulation_summary.py``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_trajectories import json_digest, output_path, read_tsv  # noqa: E402

DEFINITION_KEYS = ["run", "geometry", "config", "measurement_equivalent_steps", "engine_binary_sha256",
                   "engine_pyx_sha256", "upstream_pyx_sha256", "adapter_py_sha256", "runner_py_sha256"]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--run-manifest", type=Path, required=True)
    parser.add_argument("--parameters", type=Path, required=True)
    parser.add_argument("--geometries", type=Path, required=True)
    parser.add_argument("--run-ids", nargs="+", help="collect only these runs")
    parser.add_argument("--allow-short", action="store_true", help="accept runs shorter than configured")
    args = parser.parse_args(argv)
    config = json.loads(args.parameters.read_text())
    geometries = {g["geometry_id"]: g for g in json.loads(args.geometries.read_text())}
    runs = read_tsv(args.run_manifest)
    if args.run_ids:
        runs = [r for r in runs if r["run_id"] in args.run_ids]
    readouts, blocks, missing = [], [], []
    for run in runs:
        path = output_path(args.output_root, run)
        if not path.exists():
            missing.append(run["run_id"])
            continue
        result = json.loads(path.read_text())
        assert result["complete"]
        assert result["definition_sha256"] == json_digest({k: result[k] for k in DEFINITION_KEYS})
        assert result["run"] == run and result["geometry"] == geometries[run["geometry_id"]]
        assert result["config"] == config
        if not args.allow_short:
            assert result["measurement_equivalent_steps"] == config["measurement_equivalent_steps_per_seed"]
        n = result["n_measured_steps"]
        assert sum(b["n_steps"] for b in result["blocks"]) == n
        final = [x for pair in result["final_anchors"] for x in pair]
        assert len(final) == len(set(final))
        geometry = result["geometry"]
        locus_key, _, grid_key = geometry["geometry_id"].rsplit("__", 2)
        metadata = {**run, "locus_id": geometry["locus_id"],
                    "baseline_geometry_id": f"{locus_key}__baseline__{grid_key}",
                    "architecture": geometry["architecture"], "geometry_family": geometry["geometry_family"],
                    "lattice_bp": geometry["lattice_bp"], "definition_sha256": result["definition_sha256"],
                    "elapsed_seconds": result["elapsed_seconds"], "max_rss_kb": result["max_rss_kb"]}
        for row in result["readouts"]:
            t = config["thresholds_bp"].index(row["threshold_bp"])
            assert sum(b["counts"][t][0] for b in result["blocks"]) == row["n_ordinary_bridged_steps"]
            assert sum(b["counts"][t][1] for b in result["blocks"]) == row["n_rosette_bridged_steps"]
            readouts.append({**metadata, **row})
        for index, block in enumerate(result["blocks"]):
            for t, threshold_bp in enumerate(config["thresholds_bp"]):
                blocks.append({**metadata, "block_index": index, "threshold_bp": threshold_bp,
                               "first_measured_update": block["first_measured_update"], "n_steps": block["n_steps"],
                               "n_ordinary_bridged_steps": block["counts"][t][0],
                               "n_rosette_bridged_steps": block["counts"][t][1],
                               "bridge_onsets_with_block_boundary": block["bridge_onsets_with_block_boundary"][t],
                               "left_bridge_length": block["left_bridge_lengths"][t],
                               "right_bridge_length": block["right_bridge_lengths"][t]})
    if readouts:
        pd.DataFrame(readouts).to_csv(args.output_root / "replicate_readouts.tsv", sep="\t", index=False)
        pd.DataFrame(blocks).to_parquet(args.output_root / "block_summaries.parquet", index=False)
    summary = {"expected_runs": len(runs), "collected": len(runs) - len(missing), "missing": missing}
    (args.output_root / "collection.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "missing"}))
    if missing:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
