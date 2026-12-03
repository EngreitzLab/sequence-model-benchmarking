"""AG2 client access: guarded import, API keys and redaction.

The ``alphagenome`` client is imported only inside the call stage, so plans,
reducers and tests run in environments without it (``workflow/envs/analysis.yaml``).

API keys are the user's own. They come from, in order:

1. ``--api-key-file`` arguments (Snakemake passes ``alphagenome2.api_key_files``
   from ``config/local.yaml``); each file holds one key;
2. the environment variable ``SMB_ALPHAGENOME2_API_KEYS`` (one key, or several
   separated by commas).

Without a key the call stage stops before any request. Keys are held in
memory only: they are never printed, logged, hashed or written, and every
error text that leaves the call stage passes through ``Redactor``. Records
name keys by index (0, 1, ...) and count only.
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass, field
from pathlib import Path

from .calls import ApiFailure

CLIENT_VERSION = "2.0.0"
MODEL_VERSION = "ALL_FOLDS"
ORGANISM = "HOMO_SAPIENS"
KEY_ENV = "SMB_ALPHAGENOME2_API_KEYS"
CHANNEL_TIMEOUT_SECONDS = 120
NO_KEY_MESSAGE = (
    "No AlphaGenome 2 API key is configured. List your key files under "
    "alphagenome2.api_key_files in config/local.yaml (one key per file), or set "
    f"{KEY_ENV} (keys separated by commas). See docs/scoring_new_data.md."
)


class KeyConfigError(RuntimeError):
    """Missing, empty or duplicated API keys (the message never holds a key)."""


class ClientUnavailable(RuntimeError):
    """The ``alphagenome`` client cannot be imported or has the wrong version."""


@dataclass(frozen=True)
class ApiKeys:
    """API keys and where they came from. ``repr`` never shows a key."""

    values: tuple[str, ...] = field(repr=False)
    source: str

    def __len__(self) -> int:
        return len(self.values)

    def __repr__(self) -> str:
        return f"ApiKeys(count={len(self.values)}, source={self.source!r})"


def load_keys(key_files: list[str | Path] | None = None, environ=None) -> ApiKeys:
    """Keys from files, else from ``SMB_ALPHAGENOME2_API_KEYS``; else refuse."""
    environ = os.environ if environ is None else environ
    if key_files:
        values = []
        for index, path in enumerate(key_files):
            path = Path(os.path.expanduser(str(path)))
            if not path.is_file():
                raise KeyConfigError(f"API key file {index} does not exist: {path}")
            text = path.read_text().strip()
            if not text or any(c.isspace() for c in text):
                raise KeyConfigError(f"API key file {index} must hold exactly one key: {path}")
            values.append(text)
        source = "files"
    else:
        raw = environ.get(KEY_ENV, "")
        values = [v.strip() for v in raw.split(",") if v.strip()]
        source = "environment"
    if not values:
        raise KeyConfigError(NO_KEY_MESSAGE)
    if len(set(values)) != len(values):
        raise KeyConfigError(f"The configured API keys ({source}) contain the same key twice; "
                             "each key may carry at most 5 calls in flight")
    return ApiKeys(tuple(values), source)


class Redactor:
    """Replace every configured key in a text with ``<redacted>``."""

    def __init__(self, keys: ApiKeys | None):
        self._keys = sorted(keys.values if keys else (), key=len, reverse=True)

    def __call__(self, text) -> str:
        text = str(text)
        for key in self._keys:
            text = text.replace(key, "<redacted>")
        return text


def client_version() -> str:
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("alphagenome")
    except PackageNotFoundError:
        return "not-installed"


def require_client() -> None:
    """Fail clearly unless ``alphagenome`` 2.0.0 is importable."""
    try:
        from alphagenome.models.v2 import dna_client  # noqa: F401
    except ImportError as error:
        raise ClientUnavailable(
            f"The AlphaGenome 2 client is not importable from {sys.executable} ({error}). "
            "Create workflow/envs/alphagenome2.yaml and set software.alphagenome2_python."
        ) from None
    found = client_version()
    if found != CLIENT_VERSION:
        raise ClientUnavailable(f"alphagenome {found} is installed; the scorer is pinned to "
                                f"{CLIENT_VERSION}")


def create_client(key: str, timeout: float = CHANNEL_TIMEOUT_SECONDS):
    """One client with the pinned model version.

    A channel that is not ready within ``timeout`` is a node stall
    (``ApiFailure`` kind ``node_stall``), as in the research driver.
    """
    import grpc
    from alphagenome.models.v2 import dna_client

    try:
        return dna_client.create(key, model_version=dna_client.ModelVersion[MODEL_VERSION],
                                 timeout=timeout)
    except grpc.FutureTimeoutError:
        raise ApiFailure("CHANNEL_TIMEOUT", f"channel not ready within {timeout} s", 1,
                         "node_stall") from None


class Api:
    """Client enums and genome types; ``plain=True`` gives strings and tuples for fakes."""

    def __init__(self, plain: bool = False):
        self.plain = plain
        if plain:
            return
        from alphagenome.data import genome
        from alphagenome.models.v2 import dna_client, dna_output

        self._output = dna_output.OutputType
        self._organism = dna_client.Organism
        self._genome = genome

    def output_type(self, name: str):
        return name if self.plain else self._output[name]

    def organism(self, name: str = ORGANISM):
        return name if self.plain else self._organism[name]

    def interval(self, chrom: str, start: int, end: int):
        return ("interval", chrom, start, end) if self.plain else self._genome.Interval(chrom, start, end)

    def variant(self, chrom: str, position: int, reference: str, alternate: str):
        if self.plain:
            return ("variant", chrom, position, reference, alternate)
        return self._genome.Variant(chrom, position, reference, alternate)
