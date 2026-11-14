"""Run seeded 1D cohesin-bridging trajectories (expensive; explicit target only).

Each physical run (geometry, processivity, capture probability, seed) is
simulated for ``burnin_equivalent_steps`` x (1000 / lattice) burn-in updates
and ``measurement_equivalent_steps_per_seed`` x (1000 / lattice) measured
updates (2,000 + 12,000,000 at 500 bp), in blocks of
``block_equivalent_steps`` x (1000 / lattice). For every update the shortest
enhancer-promoter path through at most four cohesin loops is measured; a
bridge is counted when it is within each threshold, separately for ordinary
and rosette (I-cassette) paths. One JSON file is written per trajectory.

Full production: 1,100 human + 1,100 Car2-run trajectories, about 16 s each
on one core (see docs/benchmarks/ctcf.md).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import multiprocessing
import os
import platform
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import engine as engine_module  # noqa: E402


def read_tsv(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def json_digest(value) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def atomic_json(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def output_path(root: Path, run: dict) -> Path:
    return Path(root) / "trajectories" / run["geometry_id"] / f"{run['run_id']}.json"


def execute(run, geometry, config, output_root, engine_dir, equivalent_steps=None, resume=False):
    engine = engine_module.load(engine_dir)
    measured_eq = equivalent_steps or config["measurement_equivalent_steps_per_seed"]
    definition = {
        "run": run, "geometry": geometry, "config": config, "measurement_equivalent_steps": measured_eq,
        "engine_binary_sha256": engine_module.file_sha256(engine.binary_path),
        **{f"{k}_sha256": engine_module.file_sha256(p) for k, p in engine_module.SOURCES.items()},
        "runner_py_sha256": engine_module.file_sha256(__file__),
    }
    run_digest = json_digest(definition)
    destination = output_path(output_root, run)
    if destination.exists():
        prior = json.loads(destination.read_text())
        if resume and prior.get("definition_sha256") == run_digest and prior.get("complete"):
            return {"run_id": run["run_id"], "status": "already_complete"}
        raise RuntimeError(f"Existing output has a different definition: {destination}")
    start = time.monotonic()
    a = geometry["lattice_bp"]
    scale = 1000 // a
    sim, mask = engine_module.simulator(engine, geometry, run, config)
    burnin = config["burnin_equivalent_steps"] * scale
    sim.steps(0, burnin)
    thresholds = [x / a for x in config["thresholds_bp"]]
    blocks, done, total = [], 0, measured_eq * scale
    counts = np.zeros((len(thresholds), 2), dtype=np.int64)
    onsets = np.zeros(len(thresholds), dtype=np.int64)
    previous_right = np.zeros(len(thresholds), dtype=np.int64)
    loop_counts = np.zeros(5, dtype=np.int64)
    while done < total:
        amount = min(config["block_equivalent_steps"] * scale, total - done)
        block = engine.measure_block(sim, amount, geometry["promoter_site"], geometry["enhancer_start_site"],
                                     geometry["enhancer_end_site"], thresholds, mask)
        block["first_measured_update"] = done
        counts += np.asarray(block["counts"], dtype=np.int64)
        increments = np.asarray(block["bridge_onsets_with_block_boundary"], dtype=np.int64)
        if blocks:
            increments -= (previous_right > 0) & (np.asarray(block["left_bridge_lengths"]) > 0)
        onsets += increments
        previous_right = np.asarray(block["right_bridge_lengths"], dtype=np.int64)
        loop_counts += np.asarray(block["loop_counts_at_max_threshold"], dtype=np.int64)
        blocks.append(block)
        done += amount
    readouts = []
    for index, threshold in enumerate(config["thresholds_bp"]):
        ordinary, rosette = map(int, counts[index])
        for alpha in config["rosette_weights"]:
            readouts.append({
                "threshold_bp": threshold, "alpha": alpha, "n_measured_steps": total,
                "n_ordinary_bridged_steps": ordinary, "n_rosette_bridged_steps": rosette,
                "fraction_time_ordinary": ordinary / total, "fraction_time_rosette": rosette / total,
                "fraction_time_bridged": (ordinary + rosette) / total,
                "Q": (ordinary + alpha * rosette) / total,
                "bridge_onsets_including_initial_censor": int(onsets[index]),
                "left_censored": blocks[0]["left_bridge_lengths"][index] > 0,
                "right_censored": blocks[-1]["right_bridge_lengths"][index] > 0,
                "sampling_flag": "no_observed_bridges" if ordinary + rosette == 0 else (
                    "few_bridge_events" if onsets[index] < 100 else "events_recorded"),
            })
    result = {
        **definition, "definition_sha256": run_digest, "complete": True, "burnin_updates": burnin,
        "n_measured_steps": total, "readouts": readouts, "blocks": blocks,
        "loop_counts_at_max_threshold": loop_counts.tolist(),
        "elapsed_seconds": time.monotonic() - start,
        "max_rss_kb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "final_anchors": sim.get_LEFs().tolist(), "final_statuses": sim.get_statuses().tolist(),
        "python_version": platform.python_version(), "numpy_version": np.__version__,
        "rosette_mask_sites": np.flatnonzero(mask).tolist(),
    }
    assert all(0 <= row["Q"] <= row["fraction_time_bridged"] <= 1 for row in readouts)
    atomic_json(destination, result)
    return {"run_id": run["run_id"], "status": "complete", "elapsed_seconds": result["elapsed_seconds"],
            "updates": burnin + total, "max_rss_kb": result["max_rss_kb"]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--engine-dir", type=Path, required=True)
    parser.add_argument("--parameters", type=Path, required=True)
    parser.add_argument("--geometries", type=Path, required=True)
    parser.add_argument("--run-manifest", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--run-ids", nargs="+")
    parser.add_argument("--task-index", type=int)
    parser.add_argument("--task-count", type=int, default=1)
    parser.add_argument("--equivalent-steps", type=int, help="override measured steps (smoke tests)")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args(argv)
    config = json.loads(args.parameters.read_text())
    geometries = {g["geometry_id"]: g for g in json.loads(args.geometries.read_text())}
    runs = read_tsv(args.run_manifest)
    if args.run_ids:
        runs = [r for r in runs if r["run_id"] in args.run_ids]
        if len(runs) != len(args.run_ids):
            raise SystemExit("Some run IDs are not in the manifest")
    elif args.task_index is not None:
        runs = [r for i, r in enumerate(runs) if i % args.task_count == args.task_index]
    jobs = [(r, geometries[r["geometry_id"]], config, args.output_root, args.engine_dir,
             args.equivalent_steps, args.resume) for r in runs]
    if args.workers == 1:
        for job in jobs:
            print(json.dumps(execute(*job)), flush=True)
    else:
        context = multiprocessing.get_context("spawn")
        with concurrent.futures.ProcessPoolExecutor(args.workers, mp_context=context) as pool:
            for future in concurrent.futures.as_completed([pool.submit(execute, *job) for job in jobs]):
                print(json.dumps(future.result()), flush=True)


if __name__ == "__main__":
    main()
