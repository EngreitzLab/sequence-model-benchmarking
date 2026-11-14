#!/usr/bin/env python3
"""Score AlphaGenome contact maps for fixed-length explicit DNA sequences."""

from __future__ import annotations

import argparse
import gc
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import provenance
from scoring.explicit_sequences import (
    ORGANISM_ALIASES,
    intervals_to_bins,
    parse_track_config,
    sha256_file,
)
from scoring.explicit_forward import (
    load_completed,
    load_regions,
    load_sequences,
    onehot_batch,
    read_table,
    write_table,
)


CONTACT_BIN_SIZE = 2048
_TORCH = None
_ALPHAGENOME = None


def require_alphagenome_deps():
    global _TORCH, _ALPHAGENOME
    if _TORCH is None or _ALPHAGENOME is None:
        try:
            import torch  # type: ignore[import-not-found]
            from alphagenome_pytorch import AlphaGenome  # type: ignore[import-not-found]
        except ModuleNotFoundError as exc:
            raise RuntimeError(
                "Full contact-map scoring requires the AlphaGenome environment. "
                "Use --prepare-only for manifest and track validation."
            ) from exc
        _TORCH = torch
        _ALPHAGENOME = AlphaGenome
    return _TORCH, _ALPHAGENOME


def validate_contact_track_selection(
    metadata_path: str | Path,
    track_config: dict[str, list[int]],
    expected_organism: str | None = None,
) -> pd.DataFrame:
    if set(track_config) != {"contact_maps"}:
        raise ValueError("Contact-map scorer requires tracks {'contact_maps': [...]} only")
    metadata = pd.read_parquet(metadata_path)
    rows: list[dict[str, object]] = []
    for track_index in track_config["contact_maps"]:
        matches = metadata[
            metadata["output_type"].eq("contact_maps")
            & metadata["track_index"].eq(track_index)
        ]
        if matches.empty:
            raise ValueError(f"Track contact_maps:{track_index} not found in {metadata_path}")
        row = matches.iloc[0]
        if str(row.get("track_name", "")).lower() == "padding":
            raise ValueError(f"Track contact_maps:{track_index} is a padding channel")
        organism = str(row.get("organism", ""))
        if expected_organism is not None:
            expected = expected_organism.lower()
            allowed = ORGANISM_ALIASES.get(expected, {expected})
            if organism.lower() not in allowed:
                raise ValueError(
                    f"Track contact_maps:{track_index} organism={organism!r}, "
                    f"expected {expected_organism!r}"
                )
        rows.append(
            {
                "head": "contact_maps",
                "track_index": int(track_index),
                **{
                    column: row.get(column, "")
                    for column in (
                        "track_name",
                        "organism",
                        "assay_title",
                        "ontology_curie",
                        "biosample_name",
                        "strand",
                        "data_source",
                    )
                },
            }
        )
    return pd.DataFrame(rows)


def expected_organism_from_manifest(manifest: pd.DataFrame, explicit: str | None) -> str | None:
    if explicit is not None:
        aliases = {"0": "human", "human": "human", "1": "mouse", "mouse": "mouse"}
        return aliases.get(explicit.lower(), explicit.lower())
    if "organism" not in manifest.columns:
        return None
    values = set(manifest["organism"].dropna().astype(str))
    return values.pop() if len(values) == 1 else None


def organism_index_from_manifest(manifest: pd.DataFrame, explicit: int | None) -> int:
    organism_indices = set(manifest["organism_index"].astype(int))
    if explicit is not None:
        organism_indices.add(explicit)
    if len(organism_indices) != 1:
        raise ValueError(f"One organism_index is required per run; found {sorted(organism_indices)}")
    return organism_indices.pop()


def region_matches(region_name: str, selectors: tuple[str, ...]) -> bool:
    return any(
        region_name.startswith(selector[:-1])
        if selector.endswith("*")
        else region_name == selector
        for selector in selectors
    )


def selected_region_bins(
    sequence_regions: dict[str, dict[str, object]],
    sequence_length: int,
    selectors: tuple[str, ...],
) -> dict[str, list[tuple[int, int]]]:
    out: dict[str, list[tuple[int, int]]] = {}
    for region_name, spec in sequence_regions.items():
        if not region_matches(region_name, selectors):
            continue
        intervals = spec["intervals"]
        out[region_name] = intervals_to_bins(intervals, CONTACT_BIN_SIZE, sequence_length)
    return out


def summarize_contact_map(
    matrix: np.ndarray,
    region_bins: dict[str, list[tuple[int, int]]],
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    names = sorted(region_bins)
    for i, region_a in enumerate(names):
        for region_b in names[i:]:
            pieces = []
            for a_start, a_end in region_bins[region_a]:
                for b_start, b_end in region_bins[region_b]:
                    pieces.append(matrix[a_start:a_end, b_start:b_end].reshape(-1))
            if not pieces:
                continue
            values = np.concatenate(pieces)
            rows.append(
                {
                    "region_a": region_a,
                    "region_b": region_b,
                    "region_a_contact_bin_intervals": json.dumps(
                        region_bins[region_a], separators=(",", ":")
                    ),
                    "region_b_contact_bin_intervals": json.dumps(
                        region_bins[region_b], separators=(",", ":")
                    ),
                    "contact_bins": int(values.size),
                    "score_sum": float(values.sum()),
                    "score_mean": float(values.mean()),
                    "score_max": float(values.max()),
                }
            )
    rows.append(
        {
            "region_a": "__whole_map__",
            "region_b": "__whole_map__",
            "region_a_contact_bin_intervals": "",
            "region_b_contact_bin_intervals": "",
            "contact_bins": int(matrix.size),
            "score_sum": float(matrix.sum()),
            "score_mean": float(matrix.mean()),
            "score_max": float(matrix.max()),
        }
    )
    return rows


def run_forward_contact_maps(model, sequences: list[str], organism_index: int, device):
    torch, _ = require_alphagenome_deps()
    with torch.no_grad():
        onehot = onehot_batch(sequences, device)
        organism = torch.full(
            (len(sequences),), organism_index, dtype=torch.long, device=device
        )
        outputs = model(
            onehot,
            organism,
            resolutions=(128,),
            heads=("contact_maps",),
        )
    return outputs["contact_maps"]


def score_batch(
    model,
    batch_manifest: pd.DataFrame,
    sequences: dict[str, str],
    regions: dict[str, dict[str, dict[str, object]]],
    track_report: pd.DataFrame,
    track_indices: list[int],
    organism_index: int,
    device,
    matrix_dir: Path,
    region_selectors: tuple[str, ...],
) -> pd.DataFrame:
    torch, _ = require_alphagenome_deps()
    sequence_ids = batch_manifest["sequence_id"].astype(str).tolist()
    batch_sequences = [sequences[sequence_id] for sequence_id in sequence_ids]
    sequence_length = len(batch_sequences[0])
    expected_bins = sequence_length // CONTACT_BIN_SIZE
    outputs = run_forward_contact_maps(model, batch_sequences, organism_index, device)
    if tuple(outputs.shape[1:3]) != (expected_bins, expected_bins):
        raise RuntimeError(
            f"Unexpected contact-map shape {tuple(outputs.shape)}; "
            f"expected bins {expected_bins} x {expected_bins}"
        )
    metadata_lookup = {
        int(row.track_index): row._asdict()
        for row in track_report.itertuples(index=False)
    }
    manifest_lookup = {
        str(row.sequence_id): row._asdict()
        for row in batch_manifest.itertuples(index=False)
    }
    rows: list[dict[str, object]] = []
    matrix_dir.mkdir(parents=True, exist_ok=True)
    for batch_index, sequence_id in enumerate(sequence_ids):
        profile: dict[str, np.ndarray] = {}
        region_bins = selected_region_bins(
            regions[sequence_id],
            sequence_length,
            region_selectors,
        )
        for track_index in track_indices:
            matrix = outputs[batch_index, :, :, track_index].detach().float().cpu().numpy()
            profile[f"contact_maps__{track_index}"] = matrix
            metadata = metadata_lookup[track_index]
            for summary in summarize_contact_map(matrix, region_bins):
                rows.append(
                    {
                        **manifest_lookup[sequence_id],
                        "head": "contact_maps",
                        "track_index": int(track_index),
                        "track_name": metadata.get("track_name", ""),
                        "track_assay_title": metadata.get("assay_title", ""),
                        "track_ontology_curie": metadata.get("ontology_curie", ""),
                        "track_biosample_name": metadata.get("biosample_name", ""),
                        "track_strand": metadata.get("strand", ""),
                        "track_data_source": metadata.get("data_source", ""),
                        "contact_bin_size": CONTACT_BIN_SIZE,
                        "contact_map_bins": expected_bins,
                        **summary,
                    }
                )
        np.savez_compressed(matrix_dir / f"{sequence_id}.npz", **profile)
    del outputs
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return pd.DataFrame(rows)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--regions", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--track-config", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--matrix-dir", type=Path, default=None)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--checkpoint-sha256", default=None)
    parser.add_argument("--device", default="cuda")
    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument("--expected-organism", default=None)
    parser.add_argument("--organism-index", type=int, default=None)
    parser.add_argument("--checkpoint-dir", type=Path, default=None)
    parser.add_argument("--track-report-output", type=Path, default=None)
    parser.add_argument("--run-metadata-output", type=Path, default=None)
    parser.add_argument(
        "--region-selectors",
        default="Car2_TSS_1kb,CE2,insert_*",
        help="Comma-separated exact region names or prefix selectors ending in '*'.",
    )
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
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.matrix_dir is None:
        args.matrix_dir = args.output.parent / f"{args.output.stem}.matrices"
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
    if any(length % CONTACT_BIN_SIZE for length in sequence_lengths.values()):
        raise ValueError(f"All sequence lengths must be divisible by {CONTACT_BIN_SIZE}")
    regions = load_regions(args.regions, sequence_lengths)
    organism_index = organism_index_from_manifest(manifest, args.organism_index)
    expected_organism = expected_organism_from_manifest(manifest, args.expected_organism)
    organism_names = {0: "human", 1: "mouse"}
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
    track_report = validate_contact_track_selection(
        args.metadata,
        track_config,
        expected_organism=expected_organism,
    )
    write_table(track_report, args.track_report_output)
    region_selectors = tuple(
        value.strip() for value in args.region_selectors.split(",") if value.strip()
    )
    checkpoint_hash = sha256_file(args.model) if not args.prepare_only else None
    if checkpoint_hash is not None and args.checkpoint_sha256 and checkpoint_hash != args.checkpoint_sha256:
        raise ValueError("Checkpoint checksum differs from --checkpoint-sha256")
    run_metadata = {"checkpoint_sha256": checkpoint_hash,
        "expected_checkpoint_sha256": args.checkpoint_sha256,
        "code_sha256": sha256_file(__file__),
        "manifest": str(args.manifest.resolve()),
        "manifest_sha256": sha256_file(args.manifest),
        "regions": str(args.regions.resolve()),
        "regions_sha256": sha256_file(args.regions),
        "metadata": str(args.metadata.resolve()),
        "metadata_sha256": sha256_file(args.metadata),
        "model": str(args.model.resolve()),
        "model_size": args.model.stat().st_size if args.model.exists() else None,
        "model_mtime_ns": args.model.stat().st_mtime_ns if args.model.exists() else None,
        "track_config": track_config,
        "organism_index": organism_index,
        "expected_organism": expected_organism,
        "contact_bin_size": CONTACT_BIN_SIZE,
        "region_selectors": list(region_selectors),
        "sequence_ids": manifest["sequence_id"].astype(str).tolist(),
    }
    args.run_metadata_output.write_text(json.dumps(run_metadata, indent=2, sort_keys=True) + "\n")
    print(f"Validated {len(manifest)} sequences and {len(track_report)} contact-map tracks")
    provenance_inputs = {"manifest": args.manifest,"regions":args.regions,"metadata":args.metadata}
    if args.prepare_only:
        provenance.write(args.output.parent,step="ctcf_contact_prepare",inputs=provenance_inputs,
                         outputs={"tracks":args.track_report_output,"run":args.run_metadata_output},
                         parameters=run_metadata,code=[__file__])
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
    torch, AlphaGenome = require_alphagenome_deps()
    device = torch.device(args.device)
    model = AlphaGenome.from_pretrained(str(args.model), device=device)
    model.eval()
    part_index = len(list(args.checkpoint_dir.glob("scores_part_*.parquet")))
    track_indices = track_config["contact_maps"]
    for start in range(0, len(remaining), args.batch_size):
        batch = remaining.iloc[start : start + args.batch_size].copy()
        scores = score_batch(
            model,
            batch,
            sequences,
            regions,
            track_report,
            track_indices,
            organism_index,
            device,
            args.matrix_dir,
            region_selectors,
        )
        shard = args.checkpoint_dir / f"scores_part_{part_index:06d}.parquet"
        temporary = shard.with_suffix(".tmp")
        scores.to_parquet(temporary, index=False)
        temporary.replace(shard)
        part_index += 1
        print(f"Completed {min(start + len(batch), len(remaining))}/{len(remaining)} remaining sequences")

    parts = sorted(args.checkpoint_dir.glob("scores_part_*.parquet"))
    if not parts:
        raise RuntimeError("No checkpoint score shards were produced")
    final = pd.concat([pd.read_parquet(part) for part in parts], ignore_index=True)
    write_table(final, args.output)
    provenance.write(args.output.parent,step="ctcf_contact_inference",inputs=provenance_inputs,
                     outputs={"scores":args.output,"tracks":args.track_report_output},
                     parameters=run_metadata,code=[__file__],packages=("numpy","pandas","torch","alphagenome_pytorch"))
    print(f"Wrote {len(final)} contact summary rows to {args.output}")
    print(f"Wrote contact matrices to {args.matrix_dir}")


if __name__ == "__main__":
    main()
