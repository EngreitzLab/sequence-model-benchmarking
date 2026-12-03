#!/usr/bin/env python
"""AlphaGenome 2 permutation scoring: plan (CPU), call (API) and reduce (CPU).

    # CPU: AG1 geometry and seed replay, AG2 windows, one task table per call set.
    python alphagenome2_permutation.py plan --pairs pairs.tsv --fasta hg38.fa \
        --annotation gencode.v46.annotation.parquet --settings '<ag2 JSON>' --output-dir plan/
    # API: one shard of one call set (keys from --api-key-file or SMB_ALPHAGENOME2_API_KEYS).
    python alphagenome2_permutation.py call --plan-dir plan/ --callset proxy_rna --shard 0 \
        --fasta hg38.fa --api-key-file key.txt --output-dir calls/proxy_rna/shard_0
    # CPU: pair scores of one arm from all shards of its call set.
    python alphagenome2_permutation.py reduce --plan-dir plan/ --pairs pairs.tsv \
        --calls-dir calls/ --arm proxy_rna --cell-type K562 --output proxy_rna/scores.tsv

``--settings`` is the cohort ``ag2`` section as JSON
(``scoring.cohorts.Ag2Settings.as_dict``). The method is described in
``scoring/alphagenome2/permutation.py`` and ``docs/scoring_new_data.md``.
Exit codes: 0 done, 2 configuration error (for example no API key), 75
stopped or node stall (rerun to resume), 1 other failure.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import provenance  # noqa: E402
from scoring.alphagenome2 import arms as arms_mod  # noqa: E402
from scoring.alphagenome2 import permutation as perm  # noqa: E402
from scoring.alphagenome2.calls import (EXIT_STOPPED, PERMUTATION_POLICY, ApiFailure,  # noqa: E402
                                        KeyPool, log_json, shard_keys, utc_now)
from scoring.alphagenome2.client import (CLIENT_VERSION, MODEL_VERSION, Api,  # noqa: E402
                                         ClientUnavailable, KeyConfigError, Redactor, create_client,
                                         load_keys, require_client)
from scoring.alphagenome2.runner import (STOP, install_signal_handlers, make_work,  # noqa: E402
                                         run_calls, write_progress)
from scoring.alphagenome2.store import (CallStore, StoreMismatch, atomic_json, read_store,  # noqa: E402
                                        sha256_file, sha256_json)
from scoring.annotation import load_genes  # noqa: E402
from scoring.sequence import IndexedFasta  # noqa: E402

HERE = Path(__file__).resolve().parent
PACKAGE = HERE / "alphagenome2"
CALL_CODE = [Path(__file__), *sorted(PACKAGE.glob("*.py"))]
PLAN_CODE = [Path(__file__), PACKAGE / "permutation.py", PACKAGE / "arms.py",
             HERE / "permutation_groups.py", HERE / "geometry.py", HERE / "shuffle.py",
             HERE / "annotation.py", HERE / "sequence.py"]
TOLERANCE = {"rtol": 1e-5, "atol": 1e-6}


def code_hashes(files) -> dict:
    return {f.name: provenance.sha256(f) for f in files}


# --------------------------------------------------------------------------- plan


def cmd_plan(args) -> int:
    settings = json.loads(args.settings)
    n_shards = int(settings.get("shards", 1))
    table = pd.read_csv(args.pairs, sep="\t", low_memory=False)
    genes = load_genes(args.annotation, table["gene_id"].astype(str))
    with IndexedFasta(args.fasta) as fasta:
        rows = perm.plan_pairs(table, genes, fasta)
    tasks = perm.plan_tasks(rows, settings, n_shards)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    pairs = perm.pairs_frame(rows)
    pairs.to_parquet(out / "pairs.parquet", index=False)
    files = {"pairs": out / "pairs.parquet"}
    for callset, frame in tasks.items():
        path = out / f"tasks_{callset}.parquet"
        frame.to_parquet(path, index=False)
        files[f"tasks_{callset}"] = path
    scored = pairs[pairs["is_within_context"]]
    summary = {
        "settings": settings, "n_shards": n_shards, "rows": int(len(pairs)),
        "scoreable": int(len(scored)),
        "failure_reason": {k: int(v) for k, v in pairs["failure_reason"].value_counts().items()},
        "context_windows": {str(int(k)): int(v) for k, v in
                            scored["context_window"].value_counts().sort_index().items()},
        "ag1_to_ag2_context": {f"{int(a)}->{int(b)}": int(n) for (a, b), n in
                               scored.groupby(["ag1_context_window", "context_window"]).size().items()},
        "edge_window_pairs": int(scored["edge_window"].astype(bool).sum()),
        "tasks": {c: {"n": int(len(f)), "kinds": {k: int(v) for k, v in f["kind"].value_counts().items()}
                      if len(f) else {}} for c, f in tasks.items()},
        "method": {"center": perm.CENTER, "n_permutations": perm.N_PERMUTATIONS,
                   "permute_width": perm.PERMUTE_WIDTH, "seed": perm.SEED,
                   "seed_policy": "legacy-sequential replay of the AG1 stream, one per pairs table",
                   "ag1_tiers": list(perm.AG1_TIERS), "ag2_tiers": list(perm.AG2_TIERS)},
        "inputs_sha256": {"pairs": sha256_file(args.pairs), "annotation": sha256_file(args.annotation),
                          "fasta_index": sha256_file(str(args.fasta) + ".fai")},
        "tasks_sha256": {c: sha256_file(out / f"tasks_{c}.parquet") for c in tasks},
    }
    atomic_json(out / "plan.json", summary)
    print(json.dumps({k: summary[k] for k in ("rows", "scoreable", "failure_reason", "tasks")}))
    provenance.write(out, step="scoring.alphagenome2_permutation.plan",
                     inputs={"pairs": args.pairs, "annotation": args.annotation},
                     outputs={**files, "plan": out / "plan.json"},
                     parameters={**summary, "fasta": args.fasta.name}, code=PLAN_CODE,
                     packages=("numpy", "pandas", "pyarrow"))
    return 0


# --------------------------------------------------------------------------- call


def load_cells(arm, path, sha):
    if not arm.conditioned:
        return None
    if path is None:
        raise KeyConfigError(f"{arm.name} needs --conditioning (the prepared cells.h5ad)")
    import anndata as ad

    from scoring.alphagenome2.conditioning import check_for_calls

    adata = ad.read_h5ad(path)
    check_for_calls(adata, sha, sha256_file(path))
    return adata


def compare_values(first: dict, repeat: dict) -> dict:
    numeric = sorted(k for k, v in first.items() if isinstance(v, (int, float)))
    diffs = {k: abs(float(repeat.get(k, np.nan)) - float(first[k])) for k in numeric}
    same = set(first) == set(repeat) and all(
        np.allclose(first[k], repeat[k], equal_nan=True, **TOLERANCE) for k in numeric)
    return {"passed": bool(same), "identical": bool(first == repeat), "max_abs_diff": diffs,
            **TOLERANCE}


def cmd_call(args, client_factory=None, api=None) -> int:
    keys = load_keys(args.api_key_file)
    redact = Redactor(keys)
    log = log_json(redact)
    plan = json.loads((args.plan_dir / "plan.json").read_text())
    settings = plan["settings"]
    callset = args.callset
    if callset not in arms_mod.callsets(settings["arms"]):
        raise KeyConfigError(f"Call set {callset} is not needed by arms {settings['arms']}")
    arm = arms_mod.callset_arm(callset)
    n_shards = int(plan["n_shards"])
    key_indices, per_key = shard_keys(args.shard, n_shards, len(keys))
    tasks_path = args.plan_dir / f"tasks_{callset}.parquet"
    if plan["tasks_sha256"][callset] != sha256_file(tasks_path):
        raise StoreMismatch(f"{tasks_path} differs from plan.json")
    frame = pd.read_parquet(tasks_path)
    tasks = frame[frame["shard"] == args.shard].to_dict("records")
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    conditioning_sha = sha256_file(args.conditioning) if arm.conditioned and args.conditioning else None
    fingerprint = {
        "callset": callset, "shard": args.shard, "n_shards": n_shards,
        "tasks_sha256": plan["tasks_sha256"][callset], "settings_sha256": sha256_json(settings),
        "conditioning_sha256": conditioning_sha, "client_version": CLIENT_VERSION,
        "model_version": MODEL_VERSION, "code_sha256": code_hashes(CALL_CODE),
    }
    fp_sha = sha256_json(fingerprint)
    complete = out / "complete.json"
    if complete.exists() and json.loads(complete.read_text()).get("fingerprint_sha256") == fp_sha:
        log({"event": "shard_already_complete", "callset": callset, "shard": args.shard})
        return 0
    if not tasks:
        atomic_json(complete, {"fingerprint_sha256": fp_sha, "tasks": 0, "utc": utc_now()})
        return 0
    if client_factory is None:
        require_client()
        api = Api()
        clients = {i: create_client(keys.values[i]) for i in key_indices}
    else:
        api = api or Api(plain=True)
        clients = {i: client_factory(i) for i in key_indices}
    cells = load_cells(arm, args.conditioning, conditioning_sha)
    condition = settings.get("condition")
    name = settings.get("conditioning_name")
    kwargs = arms_mod.condition_kwargs(arm, condition, cells, name)
    source = perm.SequenceSource(args.fasta)
    atomic_json(out / "run.json", {**fingerprint, "keys": len(keys), "key_source": keys.source,
                                   "key_indices": key_indices, "calls_in_flight_per_key": per_key})

    def build(task):
        fn, request = perm.build_request(task, api, source, kwargs)
        if arm.conditioned:
            request["conditioning_sha256"] = conditioning_sha
        return fn, request

    def reduce(task, result):
        vals, detail = perm.reduce_response(result, task, arm.conditioned, condition, name)
        return vals, detail, None

    work = make_work(build, reduce, PERMUTATION_POLICY, log)
    store = CallStore(out / "calls.sqlite", fingerprint)
    try:
        pool = KeyPool(clients, per_key, STOP, log)
        code = run_calls(tasks=tasks, store=store, pool=pool, work=work, log=log, redact=redact,
                         progress=write_progress(out / "progress.json"))
        if code:
            return code
        repeat = list(KeyPool(clients, 1, STOP, log).run([tasks[0]], work))[0]
        if repeat.error is not None:
            raise RuntimeError(redact(f"end repeat failed: {repeat.error}")) from None
        _, stored = read_store(out / "calls.sqlite")
        end = compare_values(stored[tasks[0]["task_id"]]["vals"], repeat.result[0])
        retries = sum(int(e["record"]["attempts"]) - 1 for e in stored.values())
    finally:
        store.close()
    atomic_json(complete, {"fingerprint_sha256": fp_sha, "callset": callset, "shard": args.shard,
                           "tasks": len(stored), "retries": retries, "end_repeat": end,
                           "keys": len(keys), "calls_in_flight_per_key": per_key,
                           "utc": utc_now()})
    log({"event": "shard_complete", "callset": callset, "shard": args.shard, "tasks": len(stored),
         "retries": retries, "end_repeat_passed": end["passed"]})
    return 0


# --------------------------------------------------------------------------- reduce


def merged_values(calls_dir: Path, callset: str, n_shards: int, tasks_sha: str) -> dict[str, dict]:
    values = {}
    for shard in range(n_shards):
        d = calls_dir / callset / f"shard_{shard}"
        if not (d / "complete.json").exists():
            raise RuntimeError(f"{d} is not complete")
        if not (d / "calls.sqlite").exists():
            continue  # a shard without tasks
        fingerprint, entries = read_store(d / "calls.sqlite")
        if fingerprint.get("tasks_sha256") != tasks_sha:
            raise StoreMismatch(f"{d} was called on another plan")
        values.update({t: e["vals"] for t, e in entries.items()})
    return values


def cmd_reduce(args) -> int:
    plan = json.loads((args.plan_dir / "plan.json").read_text())
    settings = plan["settings"]
    if args.arm not in settings["arms"]:
        raise KeyConfigError(f"Arm {args.arm} is not among {settings['arms']}")
    arm = arms_mod.ARMS[args.arm]
    values = merged_values(args.calls_dir, arm.callset, int(plan["n_shards"]),
                           plan["tasks_sha256"][arm.callset])
    pairs = pd.read_parquet(args.plan_dir / "pairs.parquet")
    inputs = pd.read_csv(args.pairs, sep="\t", low_memory=False)
    if len(inputs) != len(pairs):
        raise ValueError("The pairs table does not match the plan")
    table = perm.score_arm(pairs, values, args.arm, settings, args.cell_type, inputs)
    scored = table[table["failure_reason"].eq("scored")]
    if not (scored["n_permutations"].eq(perm.N_PERMUTATIONS).all()
            and np.isfinite(scored["mean_lfc"]).all()):
        raise ValueError("Scored rows lack ten finite permutations")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.output.with_name(args.output.name + ".partial")
    table.to_csv(tmp, sep="\t", index=False)
    tmp.replace(args.output)
    summary = {"rows": int(len(table)), "scored": int(len(scored)),
               "failure_reason": {k: int(v) for k, v in table["failure_reason"].value_counts().items()}}
    print(json.dumps(summary))
    provenance.write(args.output.parent, step="scoring.alphagenome2_permutation.reduce",
                     inputs={"pairs": args.pairs, "plan": args.plan_dir / "plan.json"},
                     outputs={"scores": args.output},
                     parameters={"arm": args.arm, "settings": settings, "cell_type": args.cell_type,
                                 "summary": summary},
                     code=[Path(__file__), PACKAGE / "permutation.py", PACKAGE / "arms.py"],
                     packages=("numpy", "pandas"))
    return 0


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    plan = sub.add_parser("plan")
    plan.add_argument("--pairs", type=Path, required=True)
    plan.add_argument("--fasta", type=Path, required=True)
    plan.add_argument("--annotation", type=Path, required=True)
    plan.add_argument("--settings", required=True, help="Cohort ag2 section as JSON")
    plan.add_argument("--output-dir", type=Path, required=True)
    call = sub.add_parser("call")
    call.add_argument("--plan-dir", type=Path, required=True)
    call.add_argument("--callset", choices=arms_mod.CALLSETS, required=True)
    call.add_argument("--shard", type=int, default=0)
    call.add_argument("--fasta", type=Path, required=True)
    call.add_argument("--conditioning", type=Path, default=None, help="Prepared cells.h5ad")
    call.add_argument("--api-key-file", action="append", default=None,
                      help="File holding one API key (repeat for several keys)")
    call.add_argument("--output-dir", type=Path, required=True)
    reduce = sub.add_parser("reduce")
    reduce.add_argument("--plan-dir", type=Path, required=True)
    reduce.add_argument("--pairs", type=Path, required=True)
    reduce.add_argument("--calls-dir", type=Path, required=True)
    reduce.add_argument("--arm", choices=arms_mod.ARM_NAMES, required=True)
    reduce.add_argument("--cell-type", required=True)
    reduce.add_argument("--output", type=Path, required=True)
    return p


def main(argv=None, client_factory=None, api=None) -> int:
    args = parser().parse_args(argv)
    try:
        if args.command == "plan":
            return cmd_plan(args)
        if args.command == "reduce":
            return cmd_reduce(args)
        return cmd_call(args, client_factory, api)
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
