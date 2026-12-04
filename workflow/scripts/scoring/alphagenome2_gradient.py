#!/usr/bin/env python
"""AlphaGenome 2 RNA-gradient scoring: call (API) and reduce (CPU).

    # API: one predict_interval_gradients call per gene for one arm.
    python alphagenome2_gradient.py call --pairs pairs.tsv --fasta hg38.fa --arm proxy_rna \
        --settings '<ag2 JSON>' --api-key-file key.txt --output-dir calls/proxy_rna
    # CPU: pair scores from the stored calls.
    python alphagenome2_gradient.py reduce --pairs pairs.tsv --fasta hg38.fa --arm proxy_rna \
        --settings '<ag2 JSON>' --calls-dir calls/proxy_rna --cell-type K562 \
        --output proxy_rna/scores.tsv

Only the FASTA index (chromosome sizes) is read. Every key in the pairs
table's ``gene_id`` column is sent, also genes absent from GENCODE v46; the
server's gene annotation decides (unresolved genes get ``failure_reason =
gene_not_in_server_annotation``). The method is described in
``scoring/alphagenome2/gradient.py`` and ``docs/scoring_new_data.md``.
Exit codes: 0 done, 2 configuration error (for example no API key), 75
stopped or node stall (rerun to resume), 1 other failure.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import pandas as pd  # noqa: E402

from common import provenance  # noqa: E402
from scoring.alphagenome2 import arms as arms_mod  # noqa: E402
from scoring.alphagenome2 import gradient as grad  # noqa: E402
from scoring.alphagenome2.calls import (EXIT_STOPPED, GENE_RESOLUTION_FAILURE,  # noqa: E402
                                        GRADIENT_POLICY, MAX_IN_FLIGHT_PER_KEY, ApiFailure,
                                        KeyPool, log_json, utc_now)
from scoring.alphagenome2.client import (CLIENT_VERSION, MODEL_VERSION, Api,  # noqa: E402
                                         ClientUnavailable, KeyConfigError, Redactor, create_client,
                                         load_keys, require_client)
from scoring.alphagenome2.runner import (STOP, install_signal_handlers, make_work,  # noqa: E402
                                         run_calls, write_progress)
from scoring.alphagenome2.store import (CallStore, StoreMismatch, atomic_json, read_store,  # noqa: E402
                                        sha256_file, sha256_json)

HERE = Path(__file__).resolve().parent
PACKAGE = HERE / "alphagenome2"
CALL_CODE = [Path(__file__), *sorted(PACKAGE.glob("*.py"))]


def chrom_sizes(fasta: Path) -> dict[str, int]:
    sizes = {}
    with open(str(fasta) + ".fai") as handle:
        for line in handle:
            name, size = line.split("\t")[:2]
            sizes[name] = int(size)
    return sizes


def read_pairs(path: Path) -> pd.DataFrame:
    pairs = pd.read_csv(path, sep="\t", low_memory=False)
    pairs["gene_id"] = pairs["gene_id"].astype(str)
    return pairs


def cmd_call(args, client_factory=None, api=None) -> int:
    keys = load_keys(args.api_key_file)
    redact = Redactor(keys)
    log = log_json(redact)
    settings = json.loads(args.settings)
    if args.arm not in settings["arms"]:
        raise KeyConfigError(f"Arm {args.arm} is not among {settings['arms']}")
    arm = arms_mod.ARMS[args.arm]
    pairs = read_pairs(args.pairs)
    centers = grad.elements_by_gene(pairs)
    tasks = [{"task_id": g, "gene_id": g, "centers": c} for g, c in centers.items()]
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    conditioning_sha = sha256_file(args.conditioning) if arm.conditioned and args.conditioning else None
    fingerprint = {
        "arm": arm.name, "pairs_sha256": sha256_file(args.pairs),
        "fasta_index_sha256": sha256_file(str(args.fasta) + ".fai"),
        "settings_sha256": sha256_json({k: settings.get(k) for k in ("condition", "conditioning_name")}),
        "conditioning_sha256": conditioning_sha, "sequence_length": grad.SEQUENCE_LENGTH,
        "client_version": CLIENT_VERSION, "model_version": MODEL_VERSION,
        "code_sha256": {f.name: provenance.sha256(f) for f in CALL_CODE},
    }
    fp_sha = sha256_json(fingerprint)
    complete = out / "complete.json"
    if complete.exists() and json.loads(complete.read_text()).get("fingerprint_sha256") == fp_sha:
        log({"event": "arm_already_complete", "arm": arm.name})
        return 0
    key_indices = list(range(len(keys)))
    if client_factory is None:
        require_client()
        api = Api()
        clients = {i: create_client(keys.values[i]) for i in key_indices}
    else:
        api = api or Api(plain=True)
        clients = {i: client_factory(i) for i in key_indices}
    cells = None
    if arm.conditioned:
        if args.conditioning is None:
            raise KeyConfigError(f"{arm.name} needs --conditioning (the prepared cells.h5ad)")
        import anndata as ad

        from scoring.alphagenome2.conditioning import check_for_calls

        cells = ad.read_h5ad(args.conditioning)
        check_for_calls(cells, conditioning_sha, sha256_file(args.conditioning))
    condition, name = settings.get("condition"), settings.get("conditioning_name")
    kwargs = arms_mod.condition_kwargs(arm, condition, cells, name)
    output_type = api.output_type(arm.readout)
    organism = api.organism()
    atomic_json(out / "run.json", {**fingerprint, "keys": len(keys), "key_source": keys.source,
                                   "calls_in_flight_per_key": MAX_IN_FLIGHT_PER_KEY})

    def build(task):
        request = {"method": "predict_interval_gradients", "gene_id": task["gene_id"],
                   "requested_output": arm.readout, "organism": "HOMO_SAPIENS",
                   "sequence_length": grad.SEQUENCE_LENGTH, "condition": kwargs.get("condition"),
                   "conditioning_name": kwargs.get("cell_condition_name"),
                   "conditioning_sha256": conditioning_sha}
        return (lambda client: client.predict_interval_gradients(
            task["gene_id"], organism=organism, requested_output=output_type,
            sequence_length=grad.SEQUENCE_LENGTH, **kwargs)), request

    def reduce(task, result):
        record, blob = grad.reduce_response(result, task["centers"])
        return {"status": "ok", "failure_reason": "", **record}, {}, blob

    def unresolved(task, error):
        vals = {"status": "failed", "failure_reason": GENE_RESOLUTION_FAILURE,
                "error_status": error.status, "error_details": redact(error.details)}
        return vals, {"attempts": error.attempts, "latency_seconds": round(error.latency, 4),
                      "utc_end": utc_now()}

    work = make_work(build, reduce, GRADIENT_POLICY, log, resolve_genes=True)
    store = CallStore(out / "calls.sqlite", fingerprint)
    try:
        pool = KeyPool(clients, MAX_IN_FLIGHT_PER_KEY, STOP, log)
        code = run_calls(tasks=tasks, store=store, pool=pool, work=work, log=log, redact=redact,
                         progress=write_progress(out / "progress.json"), on_unresolved=unresolved)
        if code:
            return code
        _, stored = read_store(out / "calls.sqlite", blobs=True)
        first = next((t for t in tasks if stored[t["task_id"]]["vals"]["status"] == "ok"), None)
        if first is None:
            end = {"passed": False, "reason": "no resolved gene"}
        else:
            repeat = list(KeyPool(clients, 1, STOP, log).run([first], work))[0]
            if repeat.error is not None:
                raise RuntimeError(redact(f"end repeat failed: {repeat.error}")) from None
            entry = stored[first["task_id"]]
            end = {"gene_id": first["gene_id"],
                   **grad.compare_repeat(entry["vals"], grad.unpack(entry["blob"]),
                                         repeat.result[0], grad.unpack(repeat.result[2]))}
        counts = {"ok": sum(e["vals"]["status"] == "ok" for e in stored.values()),
                  "failed": sum(e["vals"]["status"] != "ok" for e in stored.values())}
    finally:
        store.close()
    atomic_json(complete, {"fingerprint_sha256": fp_sha, "arm": arm.name, "genes": len(tasks),
                           "genes_status": counts, "end_repeat": end, "keys": len(keys),
                           "utc": utc_now()})
    log({"event": "arm_complete", "arm": arm.name, "genes": len(tasks), **counts,
         "end_repeat_passed": end["passed"]})
    return 0


def cmd_reduce(args) -> int:
    settings = json.loads(args.settings)
    if args.arm not in settings["arms"]:
        raise KeyConfigError(f"Arm {args.arm} is not among {settings['arms']}")
    if not (args.calls_dir / "complete.json").exists():
        raise RuntimeError(f"{args.calls_dir} is not complete")
    fingerprint, entries = read_store(args.calls_dir / "calls.sqlite", blobs=True)
    if fingerprint.get("pairs_sha256") != sha256_file(args.pairs):
        raise StoreMismatch(f"{args.calls_dir} was called on another pairs table")
    pairs = read_pairs(args.pairs)
    table = grad.score_arm(pairs, entries, args.arm, settings, args.cell_type,
                           chrom_sizes(args.fasta))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.output.with_name(args.output.name + ".partial")
    table.to_csv(tmp, sep="\t", index=False)
    tmp.replace(args.output)
    genes = pd.DataFrame([{"gene_id": g, **e["vals"], **{k: e["record"].get(k) for k in
                           ("attempts", "latency_seconds", "utc_end", "key_index")}}
                          for g, e in entries.items()])
    for column in genes.columns:
        genes[column] = genes[column].map(lambda v: json.dumps(v) if isinstance(v, list) else v)
    genes.to_csv(args.output.with_name("genes.tsv"), sep="\t", index=False)
    summary = grad.summary(table)
    print(json.dumps(summary))
    provenance.write(args.output.parent, step="scoring.alphagenome2_gradient.reduce",
                     inputs={"pairs": args.pairs, "calls": args.calls_dir / "calls.sqlite"},
                     outputs={"scores": args.output, "genes": args.output.with_name("genes.tsv")},
                     parameters={"arm": args.arm, "settings": settings, "cell_type": args.cell_type,
                                 "summary": summary},
                     code=[Path(__file__), PACKAGE / "gradient.py", PACKAGE / "arms.py"],
                     packages=("numpy", "pandas"))
    return 0


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    for name in ("call", "reduce"):
        s = sub.add_parser(name)
        s.add_argument("--pairs", type=Path, required=True)
        s.add_argument("--fasta", type=Path, required=True, help="FASTA; only its .fai is read")
        s.add_argument("--arm", choices=arms_mod.ARM_NAMES, required=True)
        s.add_argument("--settings", required=True, help="Cohort ag2 section as JSON")
        if name == "call":
            s.add_argument("--conditioning", type=Path, default=None, help="Prepared cells.h5ad")
            s.add_argument("--api-key-file", action="append", default=None,
                           help="File holding one API key (repeat for several keys)")
            s.add_argument("--output-dir", type=Path, required=True)
        else:
            s.add_argument("--calls-dir", type=Path, required=True)
            s.add_argument("--cell-type", required=True)
            s.add_argument("--output", type=Path, required=True)
    return p


def main(argv=None, client_factory=None, api=None) -> int:
    args = parser().parse_args(argv)
    try:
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
