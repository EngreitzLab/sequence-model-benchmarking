"""Checksums and provenance records for analysis outputs.

Every analysis step writes ``provenance.json`` next to its outputs with the
input and output checksums, parameters, code checksums and software versions.
Paths are recorded relative to the repository root or the data directory so
that records do not depend on a personal checkout location.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from typing import Iterable, Mapping

from .config import REPO_ROOT


def sha256(path: str | os.PathLike, chunk: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def _display(path: Path, roots: Iterable[Path]) -> str:
    path = Path(path).resolve()
    for label, root in roots:
        try:
            return f"{label}/{path.relative_to(root)}"
        except ValueError:
            continue
    return path.name


def _git_revision() -> str | None:
    try:
        rev = subprocess.run(["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"],
                             capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(REPO_ROOT), "status", "--porcelain"],
                               capture_output=True, text=True, check=True).stdout.strip()
        return rev + ("-dirty" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return None


def _versions(packages: Iterable[str]) -> dict[str, str]:
    out = {"python": platform.python_version()}
    for name in packages:
        try:
            module = __import__(name)
            out[name] = getattr(module, "__version__", "unknown")
        except ImportError:
            out[name] = "absent"
    return out


def write(output_dir: str | os.PathLike, *, step: str,
          inputs: Mapping[str, str | os.PathLike],
          outputs: Mapping[str, str | os.PathLike],
          parameters: Mapping | None = None,
          code: Iterable[str | os.PathLike] = (),
          data_dir: str | os.PathLike | None = None,
          packages: Iterable[str] = ("numpy", "pandas", "scipy"),
          notes: str | None = None,
          filename: str = "provenance.json") -> Path:
    """Write ``<output_dir>/provenance.json`` and return its path."""
    output_dir = Path(output_dir)
    roots = [("repo", REPO_ROOT.resolve())]
    if data_dir is not None:
        roots.insert(0, ("data", Path(data_dir).resolve()))

    def files(mapping):
        return {key: {"path": _display(Path(p), roots), "sha256": sha256(p),
                      "bytes": Path(p).stat().st_size}
                for key, p in mapping.items()}

    record = {
        "step": step,
        "created": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "repository_revision": _git_revision(),
        "command": [Path(sys.argv[0]).name, *sys.argv[1:]],
        "parameters": dict(parameters or {}),
        "inputs": files(inputs),
        "outputs": files(outputs),
        "code": {_display(Path(p), roots): sha256(p) for p in code},
        "software": _versions(packages),
    }
    if notes:
        record["notes"] = notes
    path = output_dir / filename
    path.write_text(json.dumps(record, indent=2, default=str) + "\n")
    return path
