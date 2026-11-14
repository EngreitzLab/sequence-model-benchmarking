"""Load the compiled cohesin engine and construct simulators from geometries.

The engine (``cohesin_engine.pyx``) wraps the vendored mirnylab
``lefs_cython`` translocator (``vendor/``, MIT, revision in
``vendor/UPSTREAM_REVISION``) without modifying it. It is compiled by
``build_engine.py`` into a directory that is passed explicitly here; nothing
is imported from the current working directory.
"""

from __future__ import annotations

import hashlib
import importlib.machinery
import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCES = {
    "engine_pyx": HERE / "cohesin_engine.pyx",
    "upstream_pyx": HERE / "vendor/lefs_cython/simple.pyx",
    "adapter_py": HERE / "engine.py",
}


def file_sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def find_binary(engine_dir: Path) -> Path:
    matches = sorted(Path(engine_dir).glob("cohesin_engine*.so"))
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected one cohesin_engine*.so in {engine_dir}, found {len(matches)}")
    return matches[0]


def load(engine_dir: Path):
    """Import the compiled extension from an explicit path."""
    binary = find_binary(engine_dir)
    loader = importlib.machinery.ExtensionFileLoader("cohesin_engine", str(binary))
    spec = importlib.util.spec_from_file_location("cohesin_engine", str(binary), loader=loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    module.binary_path = binary
    return module


def simulator(engine, geometry: dict, run: dict, config: dict):
    """Build a seeded LEF simulator for one geometry and physical run.

    Inserted barriers capture with the run's capture probability; the
    endogenous Car2 weak site captures with probability 0.20. Barrier sites
    are unloadable. Cohesins: domain / cohesin spacing (2 Mb / 150 kb -> 13).
    One active leg (move_policy=1) switches with probability
    lattice / switch distance per update; unloading probability per update is
    lattice / processivity.
    """
    a = geometry["lattice_bp"]
    n = config["domain_bp"] // a
    engine.seed_streams(int(run["seed"]))
    load = np.ones(n, dtype=np.float32)
    capture = np.zeros((n, 2), dtype=np.float32)
    mask = np.zeros(n, dtype=np.int32)
    intervening = []
    for barrier in geometry["barriers"]:
        site = barrier["site"]
        probability = 0.2 if barrier["origin"] == "endogenous_car2" else float(run["capture_probability"])
        capture[site, barrier["captured_leg"]] = probability
        load[site] = 0
        if barrier["kind"] == "I":
            intervening.append(site)
    if intervening:
        lo = max(0, min(intervening) - config["rosette_mask_padding_sites"])
        hi = min(n, max(intervening) + config["rosette_mask_padding_sites"] + 1)
        mask[lo:hi] = 1
    unload = np.full((n, 5), a / float(run["processivity_bp"]), dtype=np.float32)
    sim = engine.LEFSimulator(
        config["domain_bp"] // config["cohesin_spacing_bp"], n, load, unload, capture,
        np.zeros(n, np.float32), np.zeros(n, np.float32), move_policy=1,
        alternate_prob=a / config["switch_distance_bp"],
    )
    return sim, mask
