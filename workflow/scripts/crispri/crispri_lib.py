"""Shared helpers for the CRISPRi analyses (prediction matching and eligibility).

Status codes recorded per link and predictor:

    eligible                 score usable
    source_row_missing       no scorer row for the link
    out_of_context           scorer marked the link outside its input context
    failed                   failure_reason is not "scored"
    incomplete_permutations  fewer than the required permutations
    incomplete_checkpoints   fewer than the required checkpoints (Cerberus)
    prediction_missing       comparator has no prediction for the link
    nonfinite_score          score is NaN or infinite
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import yaml


def read_tsv(path, **kwargs) -> pd.DataFrame:
    """Read a release TSV with exact float round-tripping."""
    return pd.read_csv(path, sep="\t", float_precision="round_trip", low_memory=False, **kwargs)


def load_yaml(path) -> dict:
    path = Path(path)
    try:
        with path.open() as handle:
            cfg = yaml.safe_load(handle)
    except yaml.YAMLError as error:
        raise ValueError(f"Invalid CRISPRi benchmark config {path}: {error}") from error
    if not isinstance(cfg, dict) or not cfg:
        raise ValueError(f"CRISPRi benchmark config {path} must contain a nonempty mapping")
    return cfg


def benchmark_path(path=None) -> Path:
    """Use an explicit CLI path, or resolve the configured workflow benchmark."""
    if path is not None:
        return Path(path).resolve()
    from common import config

    cfg = config.load()
    return config.resolve((cfg.get("benchmarks") or {}).get("crispri", "config/benchmarks/crispri.yaml"))


def record_render(output_dir, config_path, panels, renderer):
    """Record the selected display definition alongside rendered panel files."""
    from common import provenance

    outputs = {f"{panel}_{ext}": Path(output_dir) / f"{panel}.{ext}"
               for panel in panels for ext in ["svg", "png"]}
    return provenance.write(output_dir, step="crispri_render",
                            inputs={"benchmark_config": config_path}, outputs=outputs,
                            parameters={"panels": panels}, code=[renderer, __file__],
                            filename="crispri_render_provenance.json")


def boolean(series: pd.Series) -> pd.Series:
    mapped = series.astype(str).str.upper().map(
        {"TRUE": True, "FALSE": False, "1": True, "0": False, "1.0": True, "0.0": False}
    )
    if mapped.isna().any():
        raise ValueError(f"Invalid boolean values in {series.name}")
    return mapped.astype(bool)


def require_unique(frame: pd.DataFrame, keys: list[str], label: str) -> None:
    if frame[keys].isna().any().any():
        raise ValueError(f"Missing join key in {label}")
    if frame.duplicated(keys).any():
        raise ValueError(f"Duplicated join key in {label}")


def strip_version(series: pd.Series) -> pd.Series:
    return series.astype(str).str.split(".").str[0]


def left_join(universe: pd.DataFrame, source: pd.DataFrame, keys: list[str], label: str) -> pd.DataFrame:
    """One-to-one left join that fails on duplicated keys in either table."""
    require_unique(universe, keys, "universe")
    require_unique(source, keys, label)
    joined = universe[keys].merge(source, on=keys, how="left", validate="one_to_one", indicator=True)
    assert len(joined) == len(universe)
    joined["source_row_present"] = joined.pop("_merge").eq("both")
    return joined.reset_index(drop=True)


def status_from_rules(joined: pd.DataFrame, rules: list[str], score: pd.Series,
                      n_permutations: int | None = None, n_checkpoints: int | None = None) -> np.ndarray:
    present = joined["source_row_present"].to_numpy()
    conditions, labels = [~present], ["source_row_missing"]
    for rule in rules:
        if rule == "source_row_present":
            continue
        if rule == "is_within_context":
            within = joined["is_within_context"].astype(str).str.upper().eq("TRUE").to_numpy()
            conditions.append(~within)
            labels.append("out_of_context")
        elif rule == "failure_reason_scored":
            conditions.append(~joined["failure_reason"].eq("scored").to_numpy())
            labels.append("failed")
        elif rule == "n_permutations":
            conditions.append(~pd.to_numeric(joined["n_permutations"]).eq(n_permutations).to_numpy())
            labels.append("incomplete_permutations")
        elif rule == "n_checkpoints":
            conditions.append(~pd.to_numeric(joined["n_checkpoints"]).eq(n_checkpoints).to_numpy())
            labels.append("incomplete_checkpoints")
        elif rule == "finite_score":
            conditions.append(~np.isfinite(score.to_numpy(dtype=float)))
            labels.append("nonfinite_score")
        else:
            raise ValueError(f"Unknown eligibility rule {rule}")
    return np.select(conditions, labels, default="eligible")


def oriented(values, orientation: int) -> pd.Series:
    if isinstance(orientation, bool) or orientation not in (-1, 1):
        raise ValueError(f"Score orientation must be +1 or -1; got {orientation!r}")
    out = pd.to_numeric(values, errors="raise").astype(float) * orientation
    # -0.0 and 0.0 rank identically; keep genuine zeros as zero.
    return out + 0.0


def distance_groups(distance_abs: pd.Series, groups: dict) -> dict[str, np.ndarray]:
    out = {}
    for name, (lower, upper) in groups.items():
        mask = distance_abs.ge(lower)
        if upper is not None:
            mask &= distance_abs.lt(upper)
        out[name] = mask.to_numpy()
    return out


def exclusion_reasons(frame: pd.DataFrame, predictors: list[str], require_valid: bool) -> list[str]:
    reasons = []
    for row in frame.to_dict("records"):
        parts = [] if (row["ValidConnection"] or not require_valid) else ["invalid_connection"]
        parts += [f"{p}:{row[f'status__{p}']}" for p in predictors if row[f"status__{p}"] != "eligible"]
        reasons.append(";".join(parts))
    return reasons


def coverage_table(frame: pd.DataFrame, predictors: list[str]) -> pd.DataFrame:
    rows = []
    for predictor in predictors:
        for status, count in frame[f"status__{predictor}"].value_counts().sort_index().items():
            rows.append(dict(model_id=predictor, status=status, n_pairs=int(count)))
    return pd.DataFrame(rows)


def check_expected(label: str, n_pairs: int, n_positive: int, expected: dict | None) -> None:
    if not expected:
        return
    observed = {"n_pairs": n_pairs, "n_positive": n_positive}
    for key, value in expected.items():
        if observed.get(key) != value:
            raise ValueError(f"{label}: expected {key}={value}, observed {observed.get(key)}")


def match_ag2(universe, path, spec, heldout=False):
    """Join saved AG2 predictions by element coordinates and the target gene."""
    raw = read_tsv(path)
    raw["chrom"] = raw["chr"]
    raw["chromStart"] = raw["start"]
    raw["chromEnd"] = raw["end"]
    keys = ["chrom", "chromStart", "chromEnd"]
    frame = universe.copy()
    if heldout:
        raw["ExperimentCellType"] = raw["CellType"]
        keys += ["ExperimentCellType", "measuredGeneSymbol"]
    else:
        frame["gene_id"] = strip_version(frame.measuredGeneEnsemblId)
        raw["gene_id"] = strip_version(raw.TargetGeneEnsemblID)
        keys += ["gene_id"]
    joined = left_join(frame, raw, keys, str(path))
    score = oriented(joined[spec["column"]], spec["orientation"])
    status = status_from_rules(joined, spec["eligibility"], score, spec.get("n_permutations"))
    return score, status


def cohort_mask(observations, spec, require_valid=True):
    """Select valid links, intersecting eligibility only for legacy cohorts."""
    policy = spec.get("missing_predictions", "exclude")
    if policy not in {"zero", "exclude"}:
        raise ValueError(f"Unknown missing_predictions policy: {policy}")
    mask = np.ones(len(observations), dtype=bool)
    if policy == "exclude":
        mask &= np.logical_and.reduce([
            observations[f"status__{m}"].eq("eligible") for m in spec["predictors"]])
    if require_valid:
        mask &= observations.ValidConnection.to_numpy()
    return mask


def metric_frame(selected, spec, weighted=False):
    """Build finite estimator inputs while retaining raw scores in observations."""
    members = spec["predictors"]
    columns = ["name", "Regulated"] + (["weight"] if weighted else [])
    frame = selected[columns].copy()
    for model in members:
        scores = selected[f"score__{model}"]
        if spec.get("missing_predictions", "exclude") == "zero":
            scores = scores.where(selected[f"status__{model}"].eq("eligible"), 0.0)
        if not np.isfinite(scores.to_numpy()).all():
            raise ValueError(f"Non-finite metric input for {model}")
        frame[model] = scores
    frame["Regulated"] = frame.Regulated.map({True: "TRUE", False: "FALSE"})
    return frame
