"""Configuration loading and artifact path resolution.

``config/config.yaml`` holds tracked defaults. An optional untracked
``config/local.yaml`` (or the file named by ``SMB_LOCAL_CONFIG``) is merged
on top. Released artifacts live at ``<data_dir>/<artifact_id>/<file>``;
``artifact_overrides`` in the local file can point an artifact ID at another
directory.
"""

from __future__ import annotations

import copy
import os
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parents[3]


def _merge(base: dict, update: dict) -> dict:
    out = copy.deepcopy(base)
    for key, value in (update or {}).items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def load(config_path: str | os.PathLike | None = None,
         local_path: str | os.PathLike | None = None) -> dict[str, Any]:
    """Return the merged configuration with repository-relative paths resolved."""
    config_path = Path(config_path or REPO_ROOT / "config" / "config.yaml")
    with open(config_path) as handle:
        cfg = yaml.safe_load(handle) or {}
    if local_path is None:
        local_path = os.environ.get("SMB_LOCAL_CONFIG", REPO_ROOT / "config" / "local.yaml")
    local_path = Path(local_path)
    if local_path.exists():
        with open(local_path) as handle:
            cfg = _merge(cfg, yaml.safe_load(handle) or {})
    for key in ("data_dir", "results_dir", "reference_dir"):
        if key in cfg:
            cfg[key] = str(resolve(cfg[key]))
    return cfg


def resolve(path: str | os.PathLike) -> Path:
    """Resolve a path relative to the repository root unless it is absolute."""
    path = Path(os.path.expandvars(os.path.expanduser(str(path))))
    return path if path.is_absolute() else (REPO_ROOT / path).resolve()


def artifact_dir(cfg: dict, artifact_id: str) -> Path:
    overrides = cfg.get("artifact_overrides") or {}
    if artifact_id in overrides:
        return resolve(overrides[artifact_id])
    return Path(cfg["data_dir"]) / artifact_id


def artifact_path(cfg: dict, artifact_id: str, filename: str) -> Path:
    return artifact_dir(cfg, artifact_id) / filename


def benchmark_config(cfg: dict, area: str) -> dict:
    """Load ``config/benchmarks/<area>.yaml`` (or the path named in config)."""
    path = resolve((cfg.get("benchmarks") or {}).get(area, f"config/benchmarks/{area}.yaml"))
    with open(path) as handle:
        return yaml.safe_load(handle) or {}
