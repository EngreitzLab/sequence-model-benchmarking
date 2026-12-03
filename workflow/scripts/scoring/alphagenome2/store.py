"""Checkpointed raw-call store: one SQLite file per call set and shard.

Rows are ``(task_id, seq, vals, record, blob)``: the reduced values of one
response (JSON), its call record (JSON, no key material) and an optional
binary payload (gradient contribution crops). Rows are committed in
transactions of up to 50 calls or 15 s, so preemption loses at most the
uncommitted calls, which a resume repeats. The store's fingerprint binds it
to the plan or pairs, settings, conditioning set, client and model versions
and code; a resume with a different fingerprint is refused.
"""

from __future__ import annotations

import hashlib
import json
import os
import sqlite3
from pathlib import Path

COMMIT_EVERY, COMMIT_SECONDS = 50, 15.0


class StoreMismatch(RuntimeError):
    pass


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_json(value) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def atomic_json(path: str | Path, value) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.partial-{os.getpid()}")
    tmp.write_text(json.dumps(value, sort_keys=True, indent=2, default=str) + "\n")
    os.replace(tmp, path)


class CallStore:
    def __init__(self, path: str | Path, fingerprint: dict):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(self.path, isolation_level=None, timeout=60)
        self.db.execute("PRAGMA journal_mode=DELETE")
        self.db.execute("PRAGMA synchronous=FULL")
        self.db.execute("CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT)")
        self.db.execute("CREATE TABLE IF NOT EXISTS calls (task_id TEXT PRIMARY KEY, seq INTEGER NOT NULL,"
                        " vals TEXT NOT NULL, record TEXT NOT NULL, blob BLOB)")
        encoded = json.dumps(fingerprint, sort_keys=True, default=str)
        existing = self.get_meta("fingerprint")
        if existing is None:
            if self.db.execute("SELECT COUNT(*) FROM calls").fetchone()[0]:
                raise StoreMismatch(f"{self.path} holds calls but no fingerprint")
            self.set_meta("fingerprint", encoded)
        elif existing != encoded:
            old = json.loads(existing)
            diff = sorted(k for k in set(old) | set(fingerprint) if old.get(k) != fingerprint.get(k))
            raise StoreMismatch(f"{self.path} was written with different inputs, settings or code: "
                                f"{diff}; use a new output directory")

    def get_meta(self, key: str):
        row = self.db.execute("SELECT value FROM meta WHERE key = ?", (key,)).fetchone()
        return None if row is None else row[0]

    def set_meta(self, key: str, value: str) -> None:
        self.db.execute("INSERT OR REPLACE INTO meta VALUES (?, ?)", (key, value))

    def done(self) -> set[str]:
        return {r[0] for r in self.db.execute("SELECT task_id FROM calls")}

    def commit(self, rows: list[tuple[str, dict, dict, bytes | None]]) -> None:
        if not rows:
            return
        self.db.execute("BEGIN IMMEDIATE")
        try:
            n = self.db.execute("SELECT COUNT(*) FROM calls").fetchone()[0]
            self.db.executemany(
                "INSERT INTO calls VALUES (?, ?, ?, ?, ?)",
                [(t, n + i, json.dumps(v), json.dumps(r, default=str), b)
                 for i, (t, v, r, b) in enumerate(rows)])
            self.db.execute("COMMIT")
        except BaseException:
            self.db.execute("ROLLBACK")
            raise

    def close(self) -> None:
        self.db.close()


def read_store(path: str | Path, blobs: bool = False) -> tuple[dict, dict[str, dict]]:
    """``(fingerprint, {task_id: {"vals", "record"[, "blob"]}})`` read-only."""
    db = sqlite3.connect(f"file:{Path(path)}?mode=ro", uri=True, timeout=60)
    try:
        row = db.execute("SELECT value FROM meta WHERE key = 'fingerprint'").fetchone()
        fingerprint = json.loads(row[0]) if row else {}
        columns = "task_id, vals, record" + (", blob" if blobs else "")
        out = {}
        for item in db.execute(f"SELECT {columns} FROM calls ORDER BY seq"):
            entry = {"vals": json.loads(item[1]), "record": json.loads(item[2])}
            if blobs:
                entry["blob"] = item[3]
            out[item[0]] = entry
        return fingerprint, out
    finally:
        db.close()
