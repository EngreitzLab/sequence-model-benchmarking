"""Retry, stall and quota policy and the per-key call pool (research ``common/ag2_api.py``).

Per call (``call_with_retry``):

- ``RESOURCE_EXHAUSTED``, ``UNAVAILABLE`` and ``DEADLINE_EXCEEDED`` are retried
  with exponential backoff from 15 s, doubling, capped at 600 s, for at most
  8 attempts; then the call fails (``retries_exhausted``).
- Permutation calls stop after 3 consecutive ``DEADLINE_EXCEEDED`` (``node_stall``,
  the research Task 16 driver rule for nodes whose link stalls); gradient
  calls keep the 8-attempt rule, as in the research gradient driver.
- Gradient calls whose status matches a gene-resolution rule
  (``INVALID_ARGUMENT`` with "not found in the gene annotation") are recorded
  as unresolved genes; every other status stops the job (``fatal_status``).

Per key (``KeyPool``): at most 5 calls in flight. Three consecutive
``RESOURCE_EXHAUSTED`` errors on a key drop that key to 1 call in flight for
the rest of the run. Completed calls are handed to the calling thread, which
alone writes the store. A stop request (SIGTERM) or a failure stops new calls;
calls already in flight finish and are committed, so a resume repeats none of
them.
"""

from __future__ import annotations

import json
import re
import threading
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from typing import Callable, Iterable, Iterator

MAX_IN_FLIGHT_PER_KEY = 5
RETRY_STATUSES = frozenset({"RESOURCE_EXHAUSTED", "UNAVAILABLE", "DEADLINE_EXCEEDED"})
QUOTA_STATUS = "RESOURCE_EXHAUSTED"
QUOTA_ERRORS_BEFORE_SINGLE_CALL = 3
GENE_RESOLUTION_RULES = ({"status": "INVALID_ARGUMENT", "message_regex": "not found in the gene annotation"},)
GENE_RESOLUTION_FAILURE = "gene_not_in_server_annotation"
EXIT_STOPPED = 75


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def status_of(exc: BaseException) -> tuple[str | None, str]:
    """``(gRPC status name, details)`` of an RPC error, else ``(None, repr)``."""
    code = getattr(exc, "code", None)
    if callable(code):
        try:
            value = code()
        except Exception:  # noqa: BLE001 - not an RPC error after all
            value = None
        name = getattr(value, "name", None)
        if name:
            details = exc.details() if callable(getattr(exc, "details", None)) else ""
            return str(name), str(details or "")
    return None, f"{type(exc).__name__}: {exc}"


class ApiFailure(RuntimeError):
    """A call that stops the job (retries exhausted, node stall or fatal status)."""

    def __init__(self, status: str, details: str, attempts: int, kind: str):
        super().__init__(f"{kind}: {status} after {attempts} attempt(s): {details}")
        self.status, self.details, self.attempts, self.kind = status, details, attempts, kind


class GeneResolutionError(RuntimeError):
    """The server could not resolve the requested gene; recorded, the job continues."""

    def __init__(self, status: str, details: str, attempts: int, latency: float):
        super().__init__(f"{status}: {details}")
        self.status, self.details, self.attempts, self.latency = status, details, attempts, latency


class Interrupted(RuntimeError):
    """A stop was requested while a call waited to retry."""


@dataclass(frozen=True)
class RetryPolicy:
    initial_seconds: float = 15.0
    max_seconds: float = 600.0
    multiplier: float = 2.0
    max_attempts: int = 8
    stall_attempts: int | None = None


PERMUTATION_POLICY = RetryPolicy(stall_attempts=3)
GRADIENT_POLICY = RetryPolicy()


def gene_resolution_error(status: str, details: str) -> bool:
    return any(rule["status"] == status and re.search(rule["message_regex"], details or "")
               for rule in GENE_RESOLUTION_RULES)


class QuotaMonitor:
    """Consecutive quota errors of one key; three make the key single-call."""

    def __init__(self, threshold: int = QUOTA_ERRORS_BEFORE_SINGLE_CALL):
        self.threshold = threshold
        self._lock = threading.Lock()
        self.consecutive = 0
        self.total = 0
        self.sustained = False

    def quota_error(self) -> None:
        with self._lock:
            self.consecutive += 1
            self.total += 1
            if self.consecutive >= self.threshold:
                self.sustained = True

    def success(self) -> None:
        with self._lock:
            self.consecutive = 0


@dataclass
class CallRecord:
    request: dict
    attempts: int
    latency_seconds: float
    total_seconds: float
    utc_start: str
    utc_end: str
    retried_statuses: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return asdict(self)


def call_with_retry(fn: Callable[[], object], *, policy: RetryPolicy, request: dict,
                    stop_event: threading.Event | None = None,
                    monitor: QuotaMonitor | None = None, resolve_genes: bool = False,
                    log: Callable[[dict], None] = lambda event: None,
                    sleep: Callable[[float], None] = time.sleep):
    """Run one call under the policy; return ``(result, CallRecord)``."""
    attempts, deadlines, delay, retried = 0, 0, policy.initial_seconds, []
    start_wall, utc_start = time.monotonic(), utc_now()
    while True:
        attempts += 1
        t0 = time.monotonic()
        try:
            result = fn()
        except Exception as exc:  # noqa: BLE001 - classified below
            latency = time.monotonic() - t0
            status, details = status_of(exc)
            if status is None:
                raise
            if resolve_genes and gene_resolution_error(status, details):
                raise GeneResolutionError(status, details, attempts, latency) from None
            if status not in RETRY_STATUSES:
                raise ApiFailure(status, details, attempts, "fatal_status") from None
            if monitor is not None and status == QUOTA_STATUS:
                monitor.quota_error()
            retried.append(status)
            deadlines = deadlines + 1 if status == "DEADLINE_EXCEEDED" else 0
            if policy.stall_attempts and deadlines >= policy.stall_attempts:
                raise ApiFailure(status, details, attempts, "node_stall") from None
            if attempts >= policy.max_attempts:
                raise ApiFailure(status, details, attempts, "retries_exhausted") from None
            log({"event": "retry", "status": status, "attempt": attempts,
                 "sleep_seconds": delay, "request": request, "utc": utc_now()})
            if stop_event is not None:
                if stop_event.wait(delay):
                    raise Interrupted("stop requested during retry backoff") from None
            else:
                sleep(delay)
            delay = min(delay * policy.multiplier, policy.max_seconds)
            continue
        if monitor is not None:
            monitor.success()
        record = CallRecord(request=request, attempts=attempts,
                            latency_seconds=round(time.monotonic() - t0, 4),
                            total_seconds=round(time.monotonic() - start_wall, 4),
                            utc_start=utc_start, utc_end=utc_now(), retried_statuses=retried)
        return result, record


@dataclass
class Outcome:
    task: object
    key_index: int
    result: object = None
    record: CallRecord | None = None
    error: BaseException | None = None


def shard_keys(shard: int, n_shards: int, n_keys: int) -> tuple[list[int], int]:
    """Key indices and calls in flight per key for one shard.

    With no more shards than keys, shard ``k`` uses keys ``k, k + n_shards, ...``
    at 5 calls each. With more shards than keys, shard ``k`` uses key
    ``k % n_keys`` and the 5 calls of a key are split over the shards that
    share it (``5 // ceil(n_shards / n_keys)``), so concurrent shards never
    exceed 5 calls per key.
    """
    if not 0 <= shard < n_shards or n_keys < 1:
        raise ValueError(f"shard {shard} of {n_shards} with {n_keys} keys")
    if n_shards <= n_keys:
        return [i for i in range(n_keys) if i % n_shards == shard], MAX_IN_FLIGHT_PER_KEY
    sharing = -(-n_shards // n_keys)
    if sharing > MAX_IN_FLIGHT_PER_KEY:
        raise ValueError(f"{n_shards} shards over {n_keys} keys would put more than "
                         f"{MAX_IN_FLIGHT_PER_KEY} calls in flight on a key; use at most "
                         f"{MAX_IN_FLIGHT_PER_KEY * n_keys} shards")
    return [shard % n_keys], MAX_IN_FLIGHT_PER_KEY // sharing


class KeyPool:
    """Thread pool over one client per key, at most ``per_key`` calls in flight per key.

    ``work(client, monitor, task)`` returns ``(result, record)``. Outcomes are
    yielded in completion order on the calling thread.
    """

    def __init__(self, clients: dict[int, object], per_key: int, stop_event: threading.Event,
                 log: Callable[[dict], None] = lambda event: None):
        if not 1 <= per_key <= MAX_IN_FLIGHT_PER_KEY:
            raise ValueError(f"per_key must be 1 to {MAX_IN_FLIGHT_PER_KEY}")
        self.clients = dict(clients)
        self.per_key = per_key
        self.stop_event = stop_event
        self.log = log
        self.monitors = {k: QuotaMonitor() for k in self.clients}
        self.peak = {k: 0 for k in self.clients}

    def limit(self, key: int) -> int:
        return 1 if self.monitors[key].sustained else self.per_key

    def run(self, tasks: Iterable, work: Callable) -> Iterator[Outcome]:
        pending = list(tasks)
        pending.reverse()
        executor = ThreadPoolExecutor(max_workers=self.per_key * len(self.clients))
        inflight: dict = {}
        load = {k: 0 for k in self.clients}
        failed = False
        try:
            while pending or inflight:
                while pending and not self.stop_event.is_set() and not failed:
                    free = [k for k in self.clients if load[k] < self.limit(k)]
                    if not free:
                        break
                    key = min(free, key=lambda k: (load[k], k))
                    task = pending.pop()
                    load[key] += 1
                    self.peak[key] = max(self.peak[key], load[key])
                    future = executor.submit(work, self.clients[key], self.monitors[key], task)
                    inflight[future] = (task, key)
                if not inflight:
                    break
                done, _ = wait(list(inflight), timeout=1.0, return_when=FIRST_COMPLETED)
                for future in done:
                    task, key = inflight.pop(future)
                    load[key] -= 1
                    try:
                        result, record = future.result()
                        outcome = Outcome(task, key, result, record)
                    except Exception as exc:  # noqa: BLE001 - the caller decides
                        outcome = Outcome(task, key, error=exc)
                        if not isinstance(exc, (GeneResolutionError, Interrupted)):
                            failed = True
                    yield outcome
        finally:
            executor.shutdown(wait=True, cancel_futures=True)


def log_json(redact: Callable[[str], str]) -> Callable[[dict], None]:
    """JSON-lines logger on stdout that redacts every message."""
    lock = threading.Lock()

    def log(event: dict) -> None:
        with lock:
            print(redact(json.dumps(event, default=str)), flush=True)

    return log
