"""Export provenance-checked CRISPRi inputs and draws for tables S4/S5."""

import argparse
import json
from pathlib import Path
import shutil
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.provenance import sha256


COHORTS = [
    ("k562", "k562_figure1", "figure1", ["all", "0_20kb", "20_100kb", "100kb_plus"]),
    ("heldout", "heldout_figure1d", "figure1d", ["all"]),
]


def checked_hash(path, records, key):
    actual = sha256(path)
    if records.get(key, {}).get("sha256") != actual:
        raise ValueError(f"Analysis provenance checksum mismatch: {path}")
    return actual


def load_inputs(results):
    """Validate every source before creating or replacing exported files."""
    root = results / "crispri"
    bundles, inputs, provenance = [], {}, {}
    for cohort, branch, prefix, groups in COHORTS:
        base = root / "auprc" / branch
        record_path = base / "provenance.json"
        record = json.loads(record_path.read_text())
        parameters = record.get("parameters", {})
        if (record.get("step") != f"crispri_auprc_{prefix}"
                or parameters.get("seed") != 42
                or parameters.get("iterations") != 10000
                or parameters.get("cohort") != prefix
                or not set(groups) <= set(parameters.get("groups", []))):
            raise ValueError(
                f"Table reproduction requires companion provenance for 10,000 draws with seed 42: {base}"
            )
        provenance[branch] = record
        inputs[str(record_path.relative_to(results))] = sha256(record_path)
        for group in groups:
            metrics = root / "cohorts" / cohort / "metric_inputs" / f"{prefix}_{group}.tsv"
            estimates = base / group
            paths = {"statistics.tsv": estimates / "statistics.tsv",
                     "bootstrap_draws.tsv.gz": estimates / "bootstrap_draws.tsv.gz"}
            if group in {"all", "100kb_plus"}:
                paths["pvalues.tsv"] = estimates / "pvalues.tsv"
            inputs[str(metrics.relative_to(results))] = checked_hash(
                metrics, record.get("inputs", {}), f"{group}_metric_input"
            )
            for name, path in paths.items():
                inputs[str(path.relative_to(results))] = checked_hash(
                    path, record.get("outputs", {}), f"{group}/{name}"
                )
            stats = pd.read_csv(paths["statistics.tsv"], sep="\t")
            draws = pd.read_csv(paths["bootstrap_draws.tsv.gz"], sep="\t")
            if stats.empty or not stats.iterations.eq(10000).all() or len(draws) != 10000:
                raise ValueError(f"Table reproduction requires 10,000 draws: {estimates}")
            if "seed" not in stats or not stats.seed.eq(42).all():
                raise ValueError(f"Table reproduction requires statistics with seed 42: {estimates}")
            models = stats.model_id.tolist()
            if (len(set(models)) != len(models)
                    or set(draws.columns) != {*models, "replicate"}
                    or draws.replicate.tolist() != list(range(1, 10001))):
                raise ValueError(f"Unexpected bootstrap model columns or replicate IDs: {estimates}")
            values = draws[models].to_numpy(dtype=float)
            if not np.isfinite(values).all() or not ((values >= 0) & (values <= 1)).all():
                raise ValueError(f"Invalid bootstrap AUPRC values: {estimates}")
            bundles.append((cohort, group, metrics, paths, stats, draws))
    return bundles, inputs, provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True, help="Configured results directory")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    bundles, inputs, provenance = load_inputs(args.results)
    outputs = {}
    for cohort, group, metrics, paths, stats, draws in bundles:
        dest = args.out / cohort / group
        dest.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(metrics, dest / "metric_input.tsv")
        stats = stats.rename(columns={
            "model_id": "id", "auprc": "full", "ci_lower": "lower", "ci_upper": "upper",
        })
        stats.to_csv(dest / "statistics.tsv", sep="\t", index=False, float_format="%.17g")
        draws.drop(columns=["replicate"]).to_csv(
            dest / "auprc_draws.tsv", sep="\t", index=False, float_format="%.17g"
        )
        if "pvalues.tsv" in paths:
            shutil.copyfile(paths["pvalues.tsv"], dest / "pvalues.tsv")
        for path in dest.glob("*.tsv"):
            outputs[str(path.relative_to(args.out))] = sha256(path)
    record = {
        "bootstrap": {"iterations": 10000, "seed": 42, "unit": "paired links"},
        "input_sha256": inputs, "output_sha256": outputs,
        "analysis_provenance": provenance,
        "note": "Exported inputs and draws match the recorded companion analysis checksums and seed.",
    }
    (args.out / "manifest.json").write_text(json.dumps(record, indent=2) + "\n")
    print(args.out)


if __name__ == "__main__":
    main()
