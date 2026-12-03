#!/usr/bin/env python3
"""AlphaGenome 2 sequence-edit profiles: one ``predict_sequence`` call per input and orientation.

    python ag2_profiles.py --manifest prepared/manifest.json --label cd14 \
        --api-key-file key.txt --output-dir profiles/
    python ag2_profiles.py --manifest prepared/manifest.json --label cond_rna \
        --conditioning conditioning/cells.h5ad --output-dir profiles/

Port of the research Task 15 driver ``score_task12_profiles_ag2.py``
(execution record ``docs/task15_alphagenome2/fig1_benchmarks/task12_execution.md``)
on the client, key, retry and store code of ``scoring/alphagenome2``. One
condition label of the manifest runs per job: the manuscript labels ``thp1``
(``EFO:0001253``, CAGE) and ``cd14`` (``UBERON:0000178_CL:0001054``, RNA_SEQ,
plus DNASE for Variant-EFFECTS), or a user arm ``proxy_rna``
(``condition=``) or ``cond_rna`` (``cell_conditioning=``,
``cell_condition_name=``). Every request is

    predict_sequence(sequence=<1,048,576 bp input or its reverse complement>,
        organism=HOMO_SAPIENS, requested_outputs=<the label's heads>, <conditioning>)

with the pinned ``ALL_FOLDS`` model. Each response keeps, per head, the
manifest's tracks matched by name and strand (exactly one response track
each; reference-condition tracks must be ``observed``) at 1 bp, saved as
float32 ``profiles/<label>/<orientation>/<id[:2]>/<id>.npz`` with the research
provenance record. The first input's forward call is repeated before the
bulk calls (rtol 1e-5, atol 1e-6, fatal on failure) and after them
(recorded). Calls go through ``KeyPool`` (at most 5 in flight per key, every
configured key), ``call_with_retry`` (``GRADIENT_POLICY``: the research Task
12 retry rule, 8 attempts) and the checkpointed ``CallStore``
(``calls_<label>.sqlite``); a resume repeats only uncommitted calls. Exit
codes: 0 done, 2 configuration error (no key), 75 stopped or node stall, 1
other failure.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from native_sequence import reverse_complement  # noqa: E402
from scoring.alphagenome2 import arms as arms_mod  # noqa: E402
from scoring.alphagenome2.calls import (EXIT_STOPPED, GRADIENT_POLICY, ApiFailure, KeyPool,  # noqa: E402
                                        MAX_IN_FLIGHT_PER_KEY, log_json, utc_now)
from scoring.alphagenome2.client import (CLIENT_VERSION, MODEL_VERSION, Api,  # noqa: E402
                                         ClientUnavailable, KeyConfigError, Redactor, create_client,
                                         load_keys, require_client)
from scoring.alphagenome2.runner import (STOP, install_signal_handlers, make_work,  # noqa: E402
                                         run_calls, write_progress)
from scoring.alphagenome2.store import (CallStore, StoreMismatch, atomic_json, read_store,  # noqa: E402
                                        sha256_file, sha256_json)

PACKAGE = HERE.parent / "scoring/alphagenome2"
CALL_CODE = [Path(__file__), HERE / "native_sequence.py",
             *[PACKAGE / f for f in ("arms.py", "calls.py", "client.py", "runner.py", "store.py")]]
TOLERANCE = {"rtol": 1e-5, "atol": 1e-6}
FORWARD = "forward"
PURPOSES = {"profile": "", "identity": ".identity", "identity_end": ".identity_end"}


class IdentityFailure(RuntimeError):
    pass


def profile_path(out: Path, label: str, orientation: str, uid: str, purpose: str) -> Path:
    return out / "profiles" / label / orientation / uid[:2] / f"{uid}{PURPOSES[purpose]}.npz"


def save_profile(path: Path, arrays: dict, metadata: dict) -> None:
    """Atomic deflate archive of float32 arrays plus JSON metadata (research ``save_profile``)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.partial-{os.getpid()}-{os.urandom(4).hex()}")
    with ZipFile(tmp, "w", compression=ZIP_DEFLATED, compresslevel=1, allowZip64=True) as z:
        for key, value in {**arrays, "metadata": np.asarray(json.dumps(metadata, sort_keys=True,
                                                                       default=str))}.items():
            with z.open(key + ".npy", "w", force_zip64=True) as member:
                np.lib.format.write_array(member, value, allow_pickle=False)
    os.replace(tmp, path)


def read_profile(path: Path) -> tuple[dict, dict]:
    with np.load(path, allow_pickle=False) as f:
        metadata = json.loads(str(f["metadata"]))
        arrays = {k: f[k] for k in f.files if k != "metadata"}
    return metadata, arrays


def select_tracks(output, heads: list[str], tracks: dict, bins: int, conditioned: bool) -> tuple[dict, dict]:
    """The manifest tracks of each head at 1 bp (research ``select_tracks``)."""
    arrays, detail = {}, {}
    for head in heads:
        td = getattr(output, head.lower(), None)
        if td is None:
            raise ValueError(f"Response has no {head} output")
        if int(td.resolution) != 1:
            raise ValueError(f"{head} resolution {td.resolution} != 1")
        meta = td.metadata.reset_index(drop=True)
        columns, modes = [], []
        for track in tracks[head]:
            name, strand = track.rsplit("|", 1)
            hit = np.flatnonzero((meta["name"].astype(str) == name).to_numpy()
                                 & (meta["strand"].astype(str) == strand).to_numpy())
            if len(hit) != 1:
                raise ValueError(f"{head} track {name!r} strand {strand} matched {len(hit)} response "
                                 f"tracks: {sorted(set(meta['name'].astype(str)))}")
            mode = meta.loc[hit[0], "imputation_mode"] if "imputation_mode" in meta.columns else "observed"
            if conditioned and (mode is None or str(mode).strip() in ("", "nan", "None")):
                mode = "observed"  # conditioned tracks carry no imputation mode (aim 1 rule)
            if str(mode) != "observed":
                raise ValueError(f"{head} track {name!r} strand {strand} is {mode}, not observed")
            columns.append(int(hit[0]))
            modes.append("none (cell conditioning)" if conditioned else str(mode))
        values = np.asarray(td.values)
        if values.shape[0] != bins:
            raise ValueError(f"{head} has {values.shape[0]} positions, expected {bins}")
        arrays[head.lower()] = np.ascontiguousarray(values[:, columns], dtype=np.float32)
        if not np.isfinite(arrays[head.lower()]).all():
            raise ValueError(f"{head} has non-finite values")
        detail[head] = {"response_columns": columns, "n_response_tracks": int(values.shape[1]),
                        "imputation_mode": modes}
    return arrays, detail


def compare_identity(a: dict, b: dict) -> dict:
    heads, passed = {}, set(a) == set(b)
    for head in sorted(set(a) & set(b)):
        x, y = a[head], b[head]
        same = x.shape == y.shape
        ok = same and bool(np.allclose(x, y, **TOLERANCE))
        heads[head] = {"identical": bool(same and np.array_equal(x, y)),
                       "max_abs_diff": float(np.abs(x.astype(np.float64) - y).max()) if same else float("inf"),
                       "within_tolerance": ok}
        passed &= ok
    return {"passed": bool(passed), "heads": heads, **TOLERANCE}


def load_cells(path: Path | None, sha: str | None):
    if path is None:
        raise KeyConfigError("A conditioned label needs --conditioning (the prepared cells.h5ad)")
    import anndata as ad

    from scoring.alphagenome2.conditioning import check_for_calls

    adata = ad.read_h5ad(path)
    check_for_calls(adata, sha, sha256_file(path))
    return adata


def tasks_for(manifest: dict, label: str) -> tuple[list[dict], list[dict], dict]:
    """Start-repeat, bulk and end-repeat tasks of one label, in the research order."""
    sequences = manifest["sequences"]
    first = sequences[0]

    def task(row, orientation, purpose):
        return {"task_id": f"{label}|{orientation}|{row['sequence_id']}|{purpose}", "label": label,
                "orientation": orientation, "purpose": purpose, "sequence_id": row["sequence_id"],
                "path": row["path"]}

    start = [task(first, FORWARD, "profile"), task(first, FORWARD, "identity")]
    bulk = [task(row, o, "profile") for row in sequences for o in manifest["orientations"]
            if not (row is first and o == FORWARD)]
    return start, bulk, task(first, FORWARD, "identity_end")


def run_label(args, client_factory=None, api=None) -> int:
    keys = load_keys(args.api_key_file)
    redact = Redactor(keys)
    log = log_json(redact)
    manifest = json.loads(args.manifest.read_text())
    if manifest.get("model") != "ag2":
        raise KeyConfigError(f"{args.manifest} is not an AG2 manifest")
    label = args.label
    if label not in manifest["conditions"]:
        raise KeyConfigError(f"Label {label} is not among {sorted(manifest['conditions'])}")
    spec = manifest["conditions"][label]
    conditioned = bool(spec.get("conditioned", False))
    heads, tracks = spec["heads"], spec["tracks"]
    bins = int(manifest["output_bins"])
    length = int(manifest["input_length"])
    manifest_sha = sha256_file(args.manifest)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    conditioning_sha = sha256_file(args.conditioning) if conditioned and args.conditioning else None
    fingerprint = {"label": label, "manifest_sha256": manifest_sha, "condition": spec.get("condition"),
                   "conditioning_name": spec.get("conditioning_name"), "conditioning_sha256": conditioning_sha,
                   "heads": heads, "tracks": tracks, "client_version": CLIENT_VERSION,
                   "model_version": MODEL_VERSION,
                   "code_sha256": {f.name: sha256_file(f) for f in CALL_CODE}}
    fp_sha = sha256_json(fingerprint)
    complete = out / f"complete_{label}.json"
    if complete.exists() and json.loads(complete.read_text()).get("fingerprint_sha256") == fp_sha:
        log({"event": "label_already_complete", "label": label})
        return 0
    if client_factory is None:
        require_client()
        api = Api()
        clients = {i: create_client(keys.values[i]) for i in range(len(keys))}
    else:
        api = api or Api(plain=True)
        clients = {i: client_factory(i) for i in range(len(keys))}
    if conditioned:
        arm = arms_mod.ARMS["cond_rna"]
        kwargs = arms_mod.condition_kwargs(arm, None, load_cells(args.conditioning, conditioning_sha),
                                           spec["conditioning_name"])
    else:
        kwargs = {"condition": spec["condition"]}
    atomic_json(out / f"run_{label}.json", {**fingerprint, "keys": len(keys), "key_source": keys.source,
                                            "calls_in_flight_per_key": MAX_IN_FLIGHT_PER_KEY})
    base = args.manifest.parent

    def provenance_record(task):
        return {"study": manifest["study"], "manifest_sha256": manifest_sha, "condition_label": label,
                "condition": spec.get("condition") or f"cells:{spec.get('conditioning_name')}",
                "sequence_id": task["sequence_id"], "orientation": task["orientation"],
                "purpose": task["purpose"], "output_resolution": int(manifest["output_resolution"]),
                "tracks": tracks}

    def build(task):
        path = Path(task["path"])
        path = path if path.is_absolute() else base / path
        with gzip.open(path, "rt") as handle:
            sequence = handle.read()
        if len(sequence) != length or hashlib.sha256(sequence.encode()).hexdigest() != task["sequence_id"]:
            raise ValueError(f"Input integrity failure: {path}")
        if task["orientation"] == "reverse_complement":
            sequence = reverse_complement(sequence)
        outputs = [api.output_type(h) for h in heads]
        organism = api.organism()
        request = {"method": "predict_sequence", "task_id": task["task_id"], "sequence_id": task["sequence_id"],
                   "orientation": task["orientation"], "purpose": task["purpose"], "requested_outputs": heads,
                   "organism": "HOMO_SAPIENS", "sequence_length": len(sequence),
                   "condition": kwargs.get("condition"), "conditioning_name": kwargs.get("cell_condition_name"),
                   "conditioning_sha256": conditioning_sha}
        return (lambda client: client.predict_sequence(sequence, organism=organism, requested_outputs=outputs,
                                                       **kwargs)), request

    def reduce(task, result):
        arrays, detail = select_tracks(result, heads, tracks, bins, conditioned)
        path = profile_path(out, label, task["orientation"], task["sequence_id"], task["purpose"])
        save_profile(path, arrays, {"provenance": provenance_record(task)})
        return {"path": str(path.relative_to(out)), "sha256": sha256_file(path),
                "bytes": path.stat().st_size}, detail, None

    def load(task, stored):
        entry = stored[task["task_id"]]["vals"]
        path = out / entry["path"]
        if not path.exists() or sha256_file(path) != entry["sha256"]:
            raise StoreMismatch(f"{path} is missing or differs from its stored SHA-256; use a new output "
                                "directory")
        metadata, arrays = read_profile(path)
        if metadata["provenance"] != provenance_record(task):
            raise StoreMismatch(f"Checkpoint provenance mismatch: {path}")
        return arrays

    work = make_work(build, reduce, GRADIENT_POLICY, log)
    store = CallStore(out / f"calls_{label}.sqlite", fingerprint)
    start, bulk, end = tasks_for(manifest, label)
    progress = write_progress(out / f"progress_{label}.json")
    try:
        pool = KeyPool(clients, MAX_IN_FLIGHT_PER_KEY, STOP, log)
        for phase in (start, bulk, [end]):
            code = run_calls(tasks=phase, store=store, pool=pool, work=work, log=log, redact=redact,
                             progress=progress)
            if code:
                return code
            _, stored = read_store(out / f"calls_{label}.sqlite")
            if phase is start:
                result = compare_identity(load(start[1], stored), load(start[0], stored))
                atomic_json(out / f"identity_{label}.json", {**result, "sequence_id": start[0]["sequence_id"],
                                                             "condition_label": label, "purpose": "identity"})
                if not result["passed"]:
                    raise IdentityFailure(f"{label} start identity repeat failed: {result}")
        end_result = compare_identity(load(end, stored), load(start[0], stored))
        atomic_json(out / f"identity_end_{label}.json", {**end_result, "sequence_id": end["sequence_id"],
                                                         "condition_label": label, "purpose": "identity_end"})
        everything = [*start, *bulk, end]
        for task in everything:
            load(task, stored)
        retries = sum(int(e["record"]["attempts"]) - 1 for e in stored.values())
    finally:
        store.close()
    if len(stored) != len(everything) or len(everything) != len(manifest["sequences"]) * len(
            manifest["orientations"]) + 2:
        raise RuntimeError(f"{len(stored)} stored calls, expected {len(everything)}")
    atomic_json(complete, {"fingerprint_sha256": fp_sha, "label": label, "complete": len(stored),
                           "expected": len(everything), "manifest_sha256": manifest_sha,
                           "identity_start": True, "identity_end": end_result["passed"],
                           "calls_with_retries": sum(int(e["record"]["attempts"]) > 1 for e in stored.values()),
                           "retries": retries, "keys": len(keys), "utc": utc_now(),
                           "technical_checks": "Every profile readable; finite float32 arrays of the "
                                               "manifest shape; provenance matched; start identity repeat passed"})
    log({"event": "label_complete", "label": label, "calls": len(stored), "retries": retries,
         "identity_end_passed": end_result["passed"]})
    return 0


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("--manifest", type=Path, required=True, help="AG2 manifest of prepare_inference.py")
    p.add_argument("--label", required=True, help="Condition label: thp1, cd14, proxy_rna or cond_rna")
    p.add_argument("--conditioning", type=Path, default=None, help="Prepared cells.h5ad (cond_rna)")
    p.add_argument("--api-key-file", action="append", default=None,
                   help="File holding one API key (repeat for several keys)")
    p.add_argument("--output-dir", type=Path, required=True)
    return p


def main(argv=None, client_factory=None, api=None) -> int:
    args = parser().parse_args(argv)
    try:
        return run_label(args, client_factory, api)
    except (KeyConfigError, ClientUnavailable, StoreMismatch) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    except ApiFailure as error:
        if error.kind != "node_stall":
            raise
        print(f"node stall: {error}; rerun to resume", file=sys.stderr)
        return EXIT_STOPPED


if __name__ == "__main__":
    install_signal_handlers(log_json(str))
    code = main()
    sys.stdout.flush()
    sys.stderr.flush()
    sys.exit(code)
