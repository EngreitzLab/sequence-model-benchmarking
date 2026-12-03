"""Call-stage loop shared by the permutation and gradient CLIs.

Pending tasks (those not yet in the store) are dispatched through the
``KeyPool``. Each worker builds and verifies its request, makes the call
under the retry policy and reduces the response; the main thread commits the
reduced values in batches. SIGTERM or SIGINT stops new calls, commits the
calls in flight and returns ``EXIT_STOPPED`` (75); rerunning the same command
resumes. A node stall also returns 75 after committing; any other failure
commits what finished and raises.
"""

from __future__ import annotations

import os
import signal
import socket
import threading
import time
from typing import Callable

from .calls import (EXIT_STOPPED, ApiFailure, GeneResolutionError, Interrupted, KeyPool,
                    RetryPolicy, call_with_retry, utc_now)
from .client import CLIENT_VERSION, MODEL_VERSION
from .store import COMMIT_EVERY, COMMIT_SECONDS, CallStore, atomic_json

STOP = threading.Event()


def install_signal_handlers(log: Callable[[dict], None]) -> None:
    def stop(signum, frame):  # noqa: ARG001
        STOP.set()
        log({"event": "stop_requested", "signal": signum, "utc": utc_now()})

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)


def call_record(record, key_index: int) -> dict:
    return {**record.as_dict(), "key_index": key_index, "client_version": CLIENT_VERSION,
            "model_version": MODEL_VERSION, "host": socket.gethostname(),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID")}


def make_work(build: Callable, reduce: Callable, policy: RetryPolicy, log, resolve_genes=False,
              stop: threading.Event = STOP):
    """``work(client, monitor, task)`` for ``KeyPool``: request, call, reduce."""

    def work(client, monitor, task):
        fn, request = build(task)
        result, record = call_with_retry(lambda: fn(client), policy=policy, request=request,
                                         stop_event=stop, monitor=monitor,
                                         resolve_genes=resolve_genes, log=log)
        payload = reduce(task, result)
        del result
        return payload, record

    return work


def run_calls(*, tasks: list[dict], store: CallStore, pool: KeyPool, work: Callable,
              log: Callable[[dict], None], redact: Callable[[str], str], progress: Callable,
              on_unresolved: Callable | None = None) -> int:
    """Run every task not yet in the store. Returns 0, or 75 when stopped or stalled."""
    done = store.done()
    pending = [t for t in tasks if t["task_id"] not in done]
    log({"event": "calls_start", "tasks": len(tasks), "pending": len(pending),
         "keys": len(pool.clients), "calls_in_flight_per_key": pool.per_key, "utc": utc_now()})
    buffer, last, committed, fatal = [], time.monotonic(), len(done), None

    def flush(force=False):
        nonlocal buffer, last
        if buffer and (force or len(buffer) >= COMMIT_EVERY or time.monotonic() - last > COMMIT_SECONDS):
            store.commit(buffer)
            buffer, last = [], time.monotonic()
            progress({"complete": committed, "expected": len(tasks), "utc": utc_now()})

    try:
        for outcome in pool.run(pending, work):
            task = outcome.task
            if outcome.error is None:
                (vals, detail, blob), record = outcome.result, outcome.record
                buffer.append((task["task_id"], vals,
                               {**call_record(record, outcome.key_index), "detail": detail}, blob))
                committed += 1
            elif isinstance(outcome.error, GeneResolutionError) and on_unresolved is not None:
                buffer.append((task["task_id"], *on_unresolved(task, outcome.error), None))
                committed += 1
            elif not isinstance(outcome.error, Interrupted) and fatal is None:
                fatal = outcome.error
            flush()
    finally:
        flush(force=True)
    log({"event": "calls_end", "committed": committed, "expected": len(tasks),
         "peak_calls_in_flight": pool.peak, "utc": utc_now()})
    if fatal is not None:
        if isinstance(fatal, ApiFailure) and fatal.kind == "node_stall":
            log({"event": "node_stall", "host": socket.gethostname(), "error": redact(fatal),
                 "action": "exit 75; rerun (on another node) to resume", "utc": utc_now()})
            return EXIT_STOPPED
        raise RuntimeError(redact(f"{type(fatal).__name__}: {fatal}")) from None
    if STOP.is_set() or committed < len(tasks):
        return EXIT_STOPPED
    return 0


def write_progress(path):
    return lambda value: atomic_json(path, value)
