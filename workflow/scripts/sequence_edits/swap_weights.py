#!/usr/bin/env python3
"""SWAP-seq construct weights that reproduce the experimental edit effects.

Derives one weight per (edit, construct) from the barcode-by-replicate
measurement table (excluded replicates removed, design groups with too few
barcodes removed, equal weight per retained replicate and per design group
within it). Verifies that the weights reconstruct every published
full-precision edit effect from the barcode percent effects.

    python swap_weights.py --measurements swap_seq_barcode_measurements.tsv.gz \
        --edit-effects swap_seq_edit_effects.tsv --model-table swap_seq_model_table.tsv \
        --config config/benchmarks/sequence_edits.yaml --out-dir results/sequence_edits/swap_weights
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import seqedits  # noqa: E402


def read_text(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--measurements", required=True)
    parser.add_argument("--edit-effects", required=True)
    parser.add_argument("--model-table", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    policy = cfg["swap_seq"]
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    measurements = read_text(args.measurements)
    effects = read_text(args.edit_effects).set_index("Swap-seq edit name (per edit)")
    edits = read_text(args.model_table)["Swap-seq edit name"].tolist()
    weights, rows = seqedits.experimental_weights(measurements, edits, policy)

    all_rows = measurements[measurements["Swap-seq edit name (per edit)"].isin(edits)]
    measured = set(all_rows["Deletion Pair Name (per barcode)"])
    dropped = sorted(measured - set(weights.allele_id))
    if weights.edit_id.nunique() != len(edits):
        raise ValueError("Some edits lost every construct")
    if len(weights) != policy["expected_retained_constructs"] or dropped != sorted(policy["expected_excluded_constructs"]):
        raise ValueError(f"Unexpected construct set: {len(weights)} retained, dropped {dropped}")

    rows["percent"] = rows["Swap-seq final effect size percent"].astype(float)
    verification = (rows.assign(weighted=rows.weight * rows.percent).groupby("edit_id", sort=False)
                    .weighted.sum().rename("reconstructed_observed_percent").reset_index())
    verification["observed_percent"] = verification.edit_id.map(effects.mean_effect_percent.astype(float))
    verification["n_retained_replicates"] = verification.edit_id.map(
        rows[["edit_id", "BioRep", "FFRep"]].drop_duplicates().groupby("edit_id").size())
    verification["source_n_replicates"] = verification.edit_id.map(effects.n_replicates.astype(int))
    verification["difference_pp"] = verification.reconstructed_observed_percent - verification.observed_percent
    max_error = float(verification.difference_pp.abs().max())
    if max_error > policy["endpoint_tolerance_pp"]:
        raise ValueError(f"Weights do not reproduce experimental effects: {max_error}")
    if not verification.n_retained_replicates.eq(verification.source_n_replicates).all():
        raise ValueError("Retained replicate counts differ from the source n_replicates")

    outputs = {
        "construct_weights": out / "construct_weights.tsv",
        "measurement_weights": out / "measurement_weights.tsv",
        "endpoint_verification": out / "endpoint_verification.tsv",
    }
    weights.to_csv(outputs["construct_weights"], sep="\t", index=False)
    rows[["edit_id", "allele_id", "design_group", "BioRep", "FFRep", "barcodes_in_group",
          "groups_in_replicate", "replicates_in_edit", "weight"]].to_csv(
        outputs["measurement_weights"], sep="\t", index=False)
    verification.to_csv(outputs["endpoint_verification"], sep="\t", index=False)
    print(f"{len(weights)} constructs across {weights.edit_id.nunique()} edits; dropped {dropped}; "
          f"max endpoint error {max_error:.3g} pp")
    provenance.write(out, step="sequence_edits_swap_weights",
                     inputs={"measurements": args.measurements, "edit_effects": args.edit_effects,
                             "model_table": args.model_table, "config": args.config},
                     outputs=outputs,
                     parameters={k: policy[k] for k in ["excluded_replicates", "minimum_barcodes_per_design_group",
                                                         "new_overlap_groups_exempt_from_minimum"]}
                     | {"max_endpoint_error_pp": max_error, "constructs_dropped": dropped},
                     code=[__file__, HERE / "seqedits.py"], data_dir=args.data_dir)


if __name__ == "__main__":
    main()
