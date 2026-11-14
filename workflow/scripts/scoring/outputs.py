"""Checkpoint, run-settings and output helpers shared by the scorer CLIs.

Checkpoints are ``<output>.checkpoint.tsv`` (rows appended per flushed batch of
complete groups or genes) plus ``<output>.run.json`` holding the run-defining
settings. A resume with different settings is refused; the checkpoint is
never deleted automatically. A successful run writes the final table and
removes the checkpoint.
"""

from __future__ import annotations

import json
import hashlib
from pathlib import Path

import pandas as pd

KEY = ["chr", "start", "end", "TargetGeneEnsemblID"]


def check_run_settings(output: Path, settings: dict) -> None:
    sidecar = Path(str(output) + ".run.json")
    checkpoint = Path(str(output) + ".checkpoint.tsv")
    if checkpoint.exists():
        if not sidecar.exists():
            raise SystemExit(f"{checkpoint} exists without {sidecar}; refusing to resume")
        previous = json.loads(sidecar.read_text())
        diff = {k: (previous.get(k), v) for k, v in settings.items() if previous.get(k) != v}
        if diff:
            raise SystemExit(f"Checkpoint settings differ {diff}; use a new output path")
    else:
        sidecar.parent.mkdir(parents=True, exist_ok=True)
        sidecar.write_text(json.dumps(settings, indent=2, sort_keys=True) + "\n")


def read_checkpoint(output: Path) -> pd.DataFrame | None:
    checkpoint = Path(str(output) + ".checkpoint.tsv")
    if not checkpoint.exists() or checkpoint.stat().st_size == 0:
        return None
    return pd.read_csv(checkpoint, sep="\t")


def append_checkpoint(output: Path, frame: pd.DataFrame) -> None:
    checkpoint = Path(str(output) + ".checkpoint.tsv")
    header = not checkpoint.exists() or checkpoint.stat().st_size == 0
    with checkpoint.open("a") as handle:
        frame.to_csv(handle, sep="\t", index=False, header=header)
        handle.flush()


def merge_input_metadata(scores: pd.DataFrame, pairs_file: Path) -> pd.DataFrame:
    """Attach the non-scorer input columns (first row per element-gene key)."""
    pairs = pd.read_csv(pairs_file, sep="\t")
    reserved = {"element_chr", "element_start", "element_end", "element_id", "gene_id"}
    extra = [c for c in pairs.columns if c not in reserved and c not in scores.columns]
    if not extra:
        return scores
    meta = (
        pairs[["element_chr", "element_start", "element_end", "gene_id"] + extra]
        .rename(columns={"element_chr": "chr", "element_start": "start",
                         "element_end": "end", "gene_id": "TargetGeneEnsemblID"})
        .drop_duplicates(subset=KEY)
    )
    return scores.merge(meta, on=KEY, how="left")


def finalize(output: Path, frame: pd.DataFrame) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(str(output) + ".partial")
    frame.to_csv(temporary, sep="\t", index=False)
    temporary.replace(output)
    checkpoint = Path(str(output) + ".checkpoint.tsv")
    if checkpoint.exists():
        checkpoint.unlink()


def input_identity(*, pairs: Path, annotation: Path, metadata: Path, fasta: Path,
                   checkpoint: Path, expected_checkpoint: str | None = None) -> dict:
    """Bind a resumed run to input bytes and its reference/checkpoint identity.

    The FASTA is identified by its index bytes, size, and mtime; hashing the
    complete genome on every restart is avoided. The weights are hashed.
    """
    def digest(path):
        h = hashlib.sha256()
        with Path(path).open("rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                h.update(block)
        return h.hexdigest()
    weight_hash = digest(checkpoint)
    if expected_checkpoint and weight_hash != expected_checkpoint:
        raise ValueError("Checkpoint checksum differs from --checkpoint-sha256")
    return {"pairs_sha256": digest(pairs), "annotation_sha256": digest(annotation),
            "metadata_sha256": digest(metadata), "fasta_index_sha256": digest(str(fasta) + ".fai"),
            "fasta_size": fasta.stat().st_size, "fasta_mtime_ns": fasta.stat().st_mtime_ns,
            "checkpoint_sha256": weight_hash}
