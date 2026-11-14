#!/usr/bin/env python3
"""Score fixed-length explicit DNA sequences with selected AlphaGenome tracks."""

from __future__ import annotations

import argparse
import gc
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance
from scoring.explicit_sequences import (
    intervals_to_bins,
    parse_track_config,
    sha256_file,
    validate_track_selection,
)


EPS = 1e-8
_TORCH = None
_ALPHAGENOME = None
_SEQUENCE_TO_ONEHOT_TENSOR = None


def require_alphagenome_deps():
    global _TORCH, _ALPHAGENOME, _SEQUENCE_TO_ONEHOT_TENSOR
    if _TORCH is None or _ALPHAGENOME is None or _SEQUENCE_TO_ONEHOT_TENSOR is None:
        try:
            import torch  # type: ignore[import-not-found]
            from alphagenome_pytorch import AlphaGenome  # type: ignore[import-not-found]
            from alphagenome_pytorch.utils.sequence import (  # type: ignore[import-not-found]
                sequence_to_onehot_tensor,
            )
        except ModuleNotFoundError as exc:
            raise RuntimeError(
                "Full scoring requires the AlphaGenome environment. "
                "Use --prepare-only for manifest and track validation."
            ) from exc
        _TORCH = torch
        _ALPHAGENOME = AlphaGenome
        _SEQUENCE_TO_ONEHOT_TENSOR = sequence_to_onehot_tensor
    return _TORCH, _ALPHAGENOME, _SEQUENCE_TO_ONEHOT_TENSOR


def read_table(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    if path.suffix.lower() in {".tsv", ".txt"}:
        return pd.read_csv(path, sep="\t")
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_parquet(path)


def write_table(frame: pd.DataFrame, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix.lower() in {".tsv", ".txt"}:
        frame.to_csv(path, sep="\t", index=False)
    elif path.suffix.lower() == ".csv":
        frame.to_csv(path, index=False)
    else:
        frame.to_parquet(path, index=False)


def read_fasta(path: str | Path) -> dict[str, str]:
    """Read FASTA records in large blocks.

    Phase 2 explicit-sequence FASTAs contain tens of millions of wrapped
    sequence lines.  Text iteration made every restart spend minutes in
    Python line handling, so records are split on headers in buffered binary
    chunks and whitespace is removed in C via ``bytes.translate``.
    """
    records: dict[str, str] = {}

    def consume(block: bytes) -> None:
        if not block:
            return
        newline = block.find(b"\n")
        if newline < 0:
            raise ValueError(f"FASTA record without sequence in {path}")
        name = block[:newline].strip().split()[0].decode("ascii")
        if not name:
            raise ValueError(f"Empty FASTA record name in {path}")
        if name in records:
            raise ValueError(f"Duplicate FASTA record {name!r} in {path}")
        sequence = block[newline + 1 :].translate(None, b"\r\n\t ").upper()
        if not sequence:
            raise ValueError(f"Empty FASTA sequence for {name!r} in {path}")
        records[name] = sequence.decode("ascii")

    with Path(path).open("rb") as handle:
        if handle.read(1) != b">":
            raise ValueError(f"Sequence found before FASTA header in {path}")
        pending = b""
        while True:
            chunk = handle.read(16 * 1024 * 1024)
            if not chunk:
                break
            blocks = (pending + chunk).split(b">")
            for block in blocks[:-1]:
                consume(block)
            pending = blocks[-1]
        consume(pending)
    return records


def load_sequences(manifest: pd.DataFrame, base_dir: Path = Path(".")) -> dict[str, str]:
    required = {
        "sequence_id",
        "fasta_path",
        "fasta_record",
        "sequence_length",
        "organism_index",
    }
    missing = required - set(manifest.columns)
    if missing:
        raise ValueError(f"Sequence manifest missing columns: {sorted(missing)}")
    cache: dict[str, dict[str, str]] = {}
    sequences: dict[str, str] = {}
    for row in manifest.itertuples(index=False):
        path = Path(row.fasta_path)
        fasta_path = str((path if path.is_absolute() else base_dir / path).resolve())
        if fasta_path not in cache:
            cache[fasta_path] = read_fasta(fasta_path)
        record = str(row.fasta_record)
        if record not in cache[fasta_path]:
            raise ValueError(f"FASTA record {record!r} not found in {fasta_path}")
        sequence = cache[fasta_path][record]
        if "sequence_sha256" in manifest.columns and sha256_sequence(sequence) != row.sequence_sha256:
            raise ValueError(f"Sequence hash differs from manifest for {row.sequence_id}")
        if len(sequence) != int(row.sequence_length):
            raise ValueError(
                f"{row.sequence_id} length {len(sequence)} != manifest "
                f"{int(row.sequence_length)}"
            )
        if str(row.sequence_id) in sequences:
            raise ValueError(f"Duplicate sequence_id {row.sequence_id!r}")
        sequences[str(row.sequence_id)] = sequence
    lengths = {len(sequence) for sequence in sequences.values()}
    if len(lengths) != 1:
        raise ValueError(f"All sequences in one run must have equal length; found {sorted(lengths)}")
    return sequences


def sha256_sequence(sequence: str) -> str:
    import hashlib
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def load_regions(path: str | Path, sequence_lengths: dict[str, int]) -> dict[str, dict[str, dict[str, object]]]:
    frame = read_table(path)
    required = {"sequence_id", "region_name", "start", "end"}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"Region manifest missing columns: {sorted(missing)}")
    regions: dict[str, dict[str, dict[str, object]]] = {}
    has_interval_index = "interval_index" in frame.columns
    has_basis = "basis" in frame.columns
    for row_number, row in enumerate(frame.itertuples(index=False)):
        sequence_id = str(row.sequence_id)
        if sequence_id not in sequence_lengths:
            continue
        region_name = str(row.region_name)
        start, end = int(row.start), int(row.end)
        if start < 0 or start >= end or end > sequence_lengths[sequence_id]:
            raise ValueError(
                f"Invalid region {sequence_id}:{region_name}:{start}-{end} "
                f"for length {sequence_lengths[sequence_id]}"
            )
        sequence_regions = regions.setdefault(sequence_id, {})
        spec = sequence_regions.setdefault(
            region_name,
            {
                "_indexed_intervals": [],
                "basis": (
                    str(row.basis)
                    if has_basis
                    else "sequence_manifest_0based_half_open"
                ),
            },
        )
        interval_index = (
            int(row.interval_index) if has_interval_index else row_number
        )
        spec["_indexed_intervals"].append((interval_index, start, end))
    for sequence_regions in regions.values():
        for spec in sequence_regions.values():
            indexed = spec.pop("_indexed_intervals")
            indexed.sort(key=lambda value: value[0])
            spec["intervals"] = [
                (start, end) for _, start, end in indexed
            ]
    missing_sequences = set(sequence_lengths) - set(regions)
    if missing_sequences:
        raise ValueError(f"Sequences without any regions: {sorted(missing_sequences)}")
    return regions


def onehot_batch(sequences: list[str], device):
    torch, _, sequence_to_onehot_tensor = require_alphagenome_deps()
    return torch.stack(
        [
            sequence_to_onehot_tensor(sequence, dtype=torch.float32, device=device)
            for sequence in sequences
        ],
        dim=0,
    )


def run_forward(model, sequences: list[str], heads: tuple[str, ...], resolution: int, organism_index: int, device):
    torch, _, _ = require_alphagenome_deps()
    with torch.no_grad():
        onehot = onehot_batch(sequences, device)
        organism = torch.full(
            (len(sequences),), organism_index, dtype=torch.long, device=device
        )
        outputs = model(
            onehot,
            organism,
            resolutions=(resolution,),
            heads=heads,
        )
    return {head: outputs[head][resolution] for head in heads}


def score_batch(
    model,
    batch_manifest: pd.DataFrame,
    sequences: dict[str, str],
    regions: dict[str, dict[str, dict[str, object]]],
    track_config: dict[str, list[int]],
    track_report: pd.DataFrame,
    resolution: int,
    organism_index: int,
    device,
    profile_dir: Path | None,
) -> pd.DataFrame:
    torch, _, _ = require_alphagenome_deps()
    sequence_ids = batch_manifest["sequence_id"].astype(str).tolist()
    batch_sequences = [sequences[sequence_id] for sequence_id in sequence_ids]
    sequence_length = len(batch_sequences[0])
    outputs = run_forward(
        model,
        batch_sequences,
        tuple(track_config),
        resolution,
        organism_index,
        device,
    )
    track_lookup = {
        (str(row.head), int(row.track_index)): row
        for row in track_report.itertuples(index=False)
    }
    rows: list[dict[str, object]] = []
    profiles: dict[str, dict[str, object]] = {sequence_id: {} for sequence_id in sequence_ids}
    manifest_lookup = {
        str(row.sequence_id): row._asdict()
        for row in batch_manifest.itertuples(index=False)
    }
    expected_output_length = sequence_length // resolution
    for head, prediction in outputs.items():
        if prediction.shape[1] != expected_output_length:
            raise RuntimeError(
                f"Unexpected {head} output length {prediction.shape[1]}; "
                f"expected {expected_output_length}"
            )
        for track_index in track_config[head]:
            metadata = track_lookup[(head, track_index)]
            values_by_sequence = prediction[:, :, track_index]
            for batch_index, sequence_id in enumerate(sequence_ids):
                track_values = values_by_sequence[batch_index]
                if profile_dir is not None:
                    profiles[sequence_id][f"{head}__{track_index}"] = (
                        track_values.detach().float().cpu().numpy()
                    )
                for region_name, spec in regions[sequence_id].items():
                    intervals = spec["intervals"]
                    bin_intervals = intervals_to_bins(intervals, resolution, sequence_length)
                    pieces = [track_values[start:end] for start, end in bin_intervals]
                    values = torch.cat(pieces)
                    score_sum = float(values.sum().item())
                    row = {
                        **manifest_lookup[sequence_id],
                        "head": head,
                        "track_index": int(track_index),
                        "track_name": getattr(metadata, "track_name"),
                        "track_assay_title": getattr(metadata, "assay_title"),
                        "track_ontology_curie": getattr(metadata, "ontology_curie"),
                        "track_biosample_name": getattr(metadata, "biosample_name"),
                        "track_strand": getattr(metadata, "strand"),
                        "track_data_source": getattr(metadata, "data_source"),
                        "resolution": resolution,
                        "region_name": region_name,
                        "region_basis": spec["basis"],
                        "region_intervals_0based": json.dumps(intervals, separators=(",", ":")),
                        "region_output_bin_intervals": json.dumps(
                            bin_intervals, separators=(",", ":")
                        ),
                        "region_bp": sum(end - start for start, end in intervals),
                        "region_output_bins": sum(end - start for start, end in bin_intervals),
                        "score_sum": score_sum,
                        "score_mean": float(values.mean().item()),
                        "score_max": float(values.max().item()),
                        "score_log2_sum": (
                            math.log2(score_sum + EPS)
                            if score_sum + EPS > 0
                            else float("nan")
                        ),
                    }
                    rows.append(row)
    if profile_dir is not None:
        import numpy as np

        profile_dir.mkdir(parents=True, exist_ok=True)
        for sequence_id, profile in profiles.items():
            np.savez_compressed(profile_dir / f"{sequence_id}.npz", **profile)
    del outputs
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return pd.DataFrame(rows)


def load_completed(checkpoint_dir: Path) -> set[str]:
    completed: set[str] = set()
    for part in sorted(checkpoint_dir.glob("scores_part_*.parquet")):
        frame = pd.read_parquet(part, columns=["sequence_id"])
        completed.update(frame["sequence_id"].astype(str).unique())
    return completed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--regions", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--track-config", required=True)
    parser.add_argument("--resolution", type=int, choices=(1, 128), required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--checkpoint-sha256", default=None)
    parser.add_argument("--device", default="cuda")
    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument(
        "--checkpoint-every",
        type=int,
        default=1,
        help=(
            "Write one atomic checkpoint shard after this many scored sequences. "
            "Inference batch size remains controlled by --batch-size."
        ),
    )
    parser.add_argument("--expected-organism", default=None)
    parser.add_argument("--expected-biosample", default=None)
    parser.add_argument("--expected-ontology", default=None)
    parser.add_argument("--expected-strand", default=None)
    parser.add_argument("--organism-index", type=int, default=None)
    parser.add_argument("--checkpoint-dir", type=Path, default=None)
    parser.add_argument("--track-report-output", type=Path, default=None)
    parser.add_argument("--run-metadata-output", type=Path, default=None)
    parser.add_argument("--profile-dir", type=Path, default=None)
    parser.add_argument(
        "--conditions",
        default=None,
        help="Optional comma-separated condition values to retain from the manifest.",
    )
    parser.add_argument(
        "--sequence-ids",
        default=None,
        help="Optional comma-separated sequence_id values to retain from the manifest.",
    )
    parser.add_argument("--max-sequences", type=int, default=None)
    parser.add_argument("--prepare-only", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.batch_size <= 0:
        raise ValueError("--batch-size must be positive")
    if args.checkpoint_every <= 0:
        raise ValueError("--checkpoint-every must be positive")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.checkpoint_dir is None:
        args.checkpoint_dir = Path(str(args.output) + ".checkpoint")
    if args.track_report_output is None:
        args.track_report_output = args.output.parent / f"{args.output.stem}.tracks.tsv"
    if args.run_metadata_output is None:
        args.run_metadata_output = args.output.parent / f"{args.output.stem}.run.json"

    manifest = read_table(args.manifest)
    if args.conditions is not None:
        if "condition" not in manifest.columns:
            raise ValueError("--conditions requires a condition column in the manifest")
        conditions = {value.strip() for value in args.conditions.split(",") if value.strip()}
        manifest = manifest[manifest["condition"].astype(str).isin(conditions)].copy()
    if args.sequence_ids is not None:
        sequence_ids = {
            value.strip() for value in args.sequence_ids.split(",") if value.strip()
        }
        manifest = manifest[manifest["sequence_id"].astype(str).isin(sequence_ids)].copy()
    if args.max_sequences is not None:
        manifest = manifest.head(args.max_sequences).copy()
    if manifest.empty:
        raise ValueError("Sequence manifest is empty after requested filters")
    sequences = load_sequences(manifest, args.manifest.parent)
    sequence_lengths = {sequence_id: len(sequence) for sequence_id, sequence in sequences.items()}
    regions = load_regions(args.regions, sequence_lengths)
    organism_indices = set(manifest["organism_index"].astype(int))
    if args.organism_index is not None:
        organism_indices.add(args.organism_index)
    if len(organism_indices) != 1:
        raise ValueError(f"One organism_index is required per run; found {sorted(organism_indices)}")
    organism_index = organism_indices.pop()
    expected_organism = args.expected_organism
    if expected_organism is None and "organism" in manifest.columns:
        manifest_organisms = set(manifest["organism"].dropna().astype(str))
        if len(manifest_organisms) == 1:
            expected_organism = manifest_organisms.pop()
    organism_names = {0: "human", 1: "mouse"}
    organism_aliases = {"0": "human", "human": "human", "1": "mouse", "mouse": "mouse"}
    if expected_organism is not None:
        expected_organism = organism_aliases.get(
            expected_organism.lower(), expected_organism.lower()
        )
    if (
        expected_organism is not None
        and organism_index in organism_names
        and expected_organism != organism_names[organism_index]
    ):
        raise ValueError(
            f"Manifest organism={expected_organism!r} is inconsistent with "
            f"organism_index={organism_index}"
        )

    track_config = parse_track_config(args.track_config)
    track_report = validate_track_selection(
        args.metadata,
        track_config,
        args.resolution,
        expected_organism=expected_organism,
    )
    for column, expected in (("biosample_name", args.expected_biosample),
                             ("ontology_curie", args.expected_ontology),
                             ("strand", args.expected_strand)):
        if expected is not None and not track_report[column].eq(expected).all():
            raise ValueError(f"Selected tracks do not match expected {column}={expected!r}")
    write_table(track_report, args.track_report_output)
    model_sha256 = None if args.prepare_only else sha256_file(args.model)
    if args.checkpoint_sha256 and model_sha256 and model_sha256 != args.checkpoint_sha256:
        raise ValueError("Model checkpoint SHA-256 differs from the requested checkpoint")
    run_metadata = {
        "manifest": str(args.manifest.resolve()),
        "manifest_sha256": sha256_file(args.manifest),
        "regions": str(args.regions.resolve()),
        "regions_sha256": sha256_file(args.regions),
        "metadata": str(args.metadata.resolve()),
        "metadata_sha256": sha256_file(args.metadata),
        "model": str(args.model.resolve()),
        "model_size": args.model.stat().st_size if args.model.exists() else None,
        "model_mtime_ns": args.model.stat().st_mtime_ns if args.model.exists() else None,
        "model_sha256": model_sha256,
        "expected_checkpoint_sha256": args.checkpoint_sha256,
        "code_sha256": {Path(p).name: sha256_file(p) for p in
                        [__file__, Path(__file__).with_name("explicit_sequences.py")]},
        "track_config": track_config,
        "resolution": args.resolution,
        "organism_index": organism_index,
        "expected_organism": expected_organism,
        "sequence_ids": manifest["sequence_id"].astype(str).tolist(),
    }
    args.run_metadata_output.write_text(json.dumps(run_metadata, indent=2, sort_keys=True) + "\n")
    print(f"Validated {len(manifest)} sequences and {len(track_report)} tracks")
    provenance_inputs = {"manifest": args.manifest, "regions": args.regions, "metadata": args.metadata}
    if Path(args.track_config).is_file():
        provenance_inputs["tracks"] = args.track_config
    if args.prepare_only:
        provenance.write(args.output.parent, step="explicit_forward_prepare", inputs=provenance_inputs,
                         outputs={"tracks": args.track_report_output, "run": args.run_metadata_output},
                         parameters={"track_config": track_config, "resolution": args.resolution,
                                     "organism_index": organism_index, "sequences": len(manifest)},
                         code=[__file__, Path(__file__).with_name("explicit_sequences.py")])
        return

    args.checkpoint_dir.mkdir(parents=True, exist_ok=True)
    checkpoint_metadata = args.checkpoint_dir / "run.json"
    if checkpoint_metadata.exists():
        prior = json.loads(checkpoint_metadata.read_text())
        if prior != run_metadata:
            raise ValueError(
                f"Checkpoint settings differ from current run: {checkpoint_metadata}. "
                "Use a new output/checkpoint directory."
            )
    else:
        checkpoint_metadata.write_text(json.dumps(run_metadata, indent=2, sort_keys=True) + "\n")

    completed = load_completed(args.checkpoint_dir)
    remaining = manifest[~manifest["sequence_id"].astype(str).isin(completed)].copy()
    torch, AlphaGenome, _ = require_alphagenome_deps()
    device = torch.device(args.device)
    model = AlphaGenome.from_pretrained(str(args.model), device=device)
    model.eval()
    part_index = len(list(args.checkpoint_dir.glob("scores_part_*.parquet")))
    pending_parts: list[pd.DataFrame] = []
    pending_sequences = 0
    for start in range(0, len(remaining), args.batch_size):
        batch = remaining.iloc[start : start + args.batch_size].copy()
        scores = score_batch(
            model,
            batch,
            sequences,
            regions,
            track_config,
            track_report,
            args.resolution,
            organism_index,
            device,
            args.profile_dir,
        )
        pending_parts.append(scores)
        pending_sequences += len(batch)
        completed_count = min(start + len(batch), len(remaining))
        if (
            pending_sequences >= args.checkpoint_every
            or completed_count == len(remaining)
        ):
            part_path = (
                args.checkpoint_dir / f"scores_part_{part_index:06d}.parquet"
            )
            temporary_path = part_path.with_name(part_path.name + ".tmp")
            pd.concat(pending_parts, ignore_index=True).to_parquet(
                temporary_path, index=False
            )
            temporary_path.replace(part_path)
            pending_parts.clear()
            pending_sequences = 0
            part_index += 1
            print(
                f"Completed {completed_count}/{len(remaining)} remaining sequences"
            )

    parts = sorted(args.checkpoint_dir.glob("scores_part_*.parquet"))
    if not parts:
        raise RuntimeError("No checkpoint score shards were produced")
    final = pd.concat([pd.read_parquet(part) for part in parts], ignore_index=True)
    write_table(final, args.output)
    provenance.write(args.output.parent, step="explicit_forward", inputs=provenance_inputs,
                     outputs={"scores": args.output, "tracks": args.track_report_output,
                              "run": args.run_metadata_output}, parameters=run_metadata,
                     code=[__file__, Path(__file__).with_name("explicit_sequences.py")])
    print(f"Wrote {len(final)} score rows to {args.output}")


if __name__ == "__main__":
    main()
