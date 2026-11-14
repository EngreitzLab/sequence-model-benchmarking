"""Checkpoint metadata validation helpers for AlphaGenome scorers."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Literal

import pandas as pd


CenterStrategy = Literal["midpoint", "element"]
ShuffleMode = Literal["dinucleotide", "random"]

_SIDECAR_OPTIONAL_DEFAULTS = {
    "seed_policy": "legacy-sequential",
    "shuffle_engine": "auto",
    "perturbation_as_reference": False,
    "score_reference_only": False,
    "target_mode": "rna-exons",
    "target_head": "rna_seq",
    "target_resolution": 1,
    "target_aggregation": "exon_sum",
    "target_transform": "log2",
    "target_epsilon": 1e-8,
    "target_track": None,
    "target_track_index": None,
    "promoter_upstream_bp": None,
    "promoter_downstream_bp": None,
    "tss_source": "gencode_gene_feature",
}


def build_run_metadata(
    *,
    track_config: str,
    center_strategy: CenterStrategy,
    shuffle_mode: ShuffleMode,
    n_permutations: int,
    permute_width: int,
    seed: int,
    fixed_context: int | None,
    seed_policy: str = "legacy-sequential",
    shuffle_engine: str = "auto",
    perturbation_intervals_path: str | None = None,
    perturbation_condition: str | None = None,
    perturbation_manifest_sha256: str | None = None,
    perturbation_as_reference: bool = False,
    score_reference_only: bool = False,
    compact_perturbation_spec_path: str | None = None,
    compact_perturbation_spec_sha256: str | None = None,
    compact_perturbation_engine_version: str | None = None,
    target_metadata: dict[str, object] | None = None,
) -> dict[str, object]:
    """Run-defining settings used to validate permutation checkpoints."""
    metadata = {
        "track_config": track_config,
        "center_strategy": center_strategy,
        "shuffle_mode": shuffle_mode,
        "n_permutations": n_permutations,
        "permute_width": permute_width,
        "seed": seed,
        "seed_policy": seed_policy,
        "shuffle_engine": shuffle_engine,
        "fixed_context": fixed_context,
        "perturbation_intervals_path": perturbation_intervals_path,
        "perturbation_condition": perturbation_condition,
        "perturbation_manifest_sha256": perturbation_manifest_sha256,
        "perturbation_as_reference": perturbation_as_reference,
        "score_reference_only": score_reference_only,
        "compact_perturbation_spec_path": compact_perturbation_spec_path,
        "compact_perturbation_spec_sha256": compact_perturbation_spec_sha256,
        "compact_perturbation_engine_version": compact_perturbation_engine_version,
    }
    if target_metadata is not None:
        metadata.update(target_metadata)
    return metadata


def write_run_metadata(path: Path, metadata: dict[str, object]) -> None:
    path.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")


def _normalize_optional_int(value) -> int | None:
    if pd.isna(value) or str(value).strip() == "":
        return None
    return int(value)


def checkpoint_mismatches_from_dataframe(
    checkpoint_df: pd.DataFrame,
    current: dict[str, object],
) -> list[str]:
    """Compare legacy TSV checkpoint metadata against current settings."""
    if checkpoint_df.empty:
        return []

    sample = checkpoint_df.iloc[0]
    mismatches: list[str] = []

    if "track_config" in checkpoint_df.columns:
        ckpt_tc = str(sample["track_config"])
        if ckpt_tc != current["track_config"]:
            mismatches.append(f"track_config: checkpoint={ckpt_tc}, current={current['track_config']}")
    elif "track_index" in checkpoint_df.columns:
        mismatches.append(
            f"track_config: checkpoint has legacy track_index={sample['track_index']}, "
            f"current={current['track_config']}"
        )

    for key in ("center_strategy", "shuffle_mode"):
        if str(sample.get(key, "")) != current[key]:
            mismatches.append(f"{key}: checkpoint={sample.get(key)}, current={current[key]}")

    for key in ("seed_policy", "shuffle_engine"):
        current_value = current.get(key, _SIDECAR_OPTIONAL_DEFAULTS[key])
        if key not in checkpoint_df.columns:
            if current_value != _SIDECAR_OPTIONAL_DEFAULTS[key]:
                mismatches.append(
                    f"{key}: checkpoint missing column, current={current_value}"
                )
            continue
        checkpoint_value = str(sample.get(key))
        if checkpoint_value != current_value:
            mismatches.append(
                f"{key}: checkpoint={checkpoint_value}, current={current_value}"
            )

    if "n_permutations" in checkpoint_df.columns:
        ckpt_nperm = checkpoint_df.loc[checkpoint_df["n_permutations"] > 0, "n_permutations"]
        if not ckpt_nperm.empty and int(ckpt_nperm.iloc[0]) != current["n_permutations"]:
            mismatches.append(
                f"n_permutations: checkpoint={int(ckpt_nperm.iloc[0])}, "
                f"current={current['n_permutations']}"
            )

    for key in ("permute_width", "seed"):
        if key in checkpoint_df.columns:
            ckpt_value = int(sample[key])
            if ckpt_value != current[key]:
                mismatches.append(f"{key}: checkpoint={ckpt_value}, current={current[key]}")

    if "fixed_context" in checkpoint_df.columns:
        ckpt_fc = _normalize_optional_int(sample["fixed_context"])
        if ckpt_fc != current["fixed_context"]:
            mismatches.append(f"fixed_context: checkpoint={ckpt_fc}, current={current['fixed_context']}")
    elif current["fixed_context"] is not None:
        mismatches.append(
            f"fixed_context: checkpoint missing column, current={current['fixed_context']}"
        )

    for key in ("perturbation_condition",):
        current_value = current.get(key)
        if current_value is None:
            continue
        if key not in checkpoint_df.columns:
            mismatches.append(f"{key}: checkpoint missing column, current={current_value}")
            continue
        ckpt_value = sample.get(key)
        if pd.isna(ckpt_value) or str(ckpt_value).strip() == "":
            ckpt_value = None
        else:
            ckpt_value = str(ckpt_value)
        if ckpt_value != current_value:
            mismatches.append(f"{key}: checkpoint={ckpt_value}, current={current_value}")

    target_mode = current.get("target_mode", "rna-exons")
    target_fields = (
        "target_mode",
        "target_head",
        "target_resolution",
        "target_aggregation",
        "target_transform",
        "target_epsilon",
        "target_track_index",
        "promoter_upstream_bp",
        "promoter_downstream_bp",
        "tss_source",
    )
    for key in target_fields:
        current_value = current.get(key)
        if key not in checkpoint_df.columns:
            if target_mode != "rna-exons" and current_value is not None:
                mismatches.append(f"{key}: checkpoint missing column, current={current_value}")
            continue
        ckpt_value = sample.get(key)
        if pd.isna(ckpt_value) or str(ckpt_value).strip() == "":
            ckpt_value = None
        elif isinstance(current_value, bool):
            ckpt_value = str(ckpt_value).lower() == "true"
        elif isinstance(current_value, int):
            ckpt_value = int(ckpt_value)
        elif isinstance(current_value, float):
            ckpt_value = float(ckpt_value)
        else:
            ckpt_value = str(ckpt_value)
        if ckpt_value != current_value:
            mismatches.append(f"{key}: checkpoint={ckpt_value}, current={current_value}")

    return mismatches


def checkpoint_mismatches_from_sidecar(
    sidecar_path: Path,
    current: dict[str, object],
) -> list[str]:
    """Compare JSON run sidecar metadata against current settings."""
    try:
        checkpoint = json.loads(sidecar_path.read_text())
    except json.JSONDecodeError as exc:
        return [f"run_json: could not parse {sidecar_path.name}: {exc}"]

    mismatches: list[str] = []
    for key, current_value in current.items():
        checkpoint_value = checkpoint.get(key, _SIDECAR_OPTIONAL_DEFAULTS.get(key))
        if checkpoint_value != current_value:
            mismatches.append(
                f"{key}: sidecar={checkpoint_value}, current={current_value}"
            )
    return mismatches
