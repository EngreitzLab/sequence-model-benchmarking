#!/usr/bin/env python3
"""Construct-level predicted effects from released per-member masked sums.

For every study, model, construct and readout: average the reference and
alternate masked sums over checkpoints and orientations (zero shift), add the
readout pseudocount (0.001 per reference exon base for RNA; none for CAGE),
take the natural log ratio and convert to percent change.

    python construct_effects.py --member-sums member_sums.tsv.gz \
        --config config/benchmarks/sequence_edits.yaml --out-dir results/sequence_edits/construct_effects
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import seqedits  # noqa: E402


def read_member_sums(path) -> pd.DataFrame:
    frame = pd.read_parquet(path) if Path(path).suffix == ".parquet" else seqedits.read_table(path, dtype={"allele_id": str, "edit_id": str,
                                               "reference_sequence_id": str, "alternate_sequence_id": str})
    for column in ["eligible", "observed_construct", "tss_deleted"]:
        if frame[column].dtype != bool:
            frame[column] = frame[column].map({"True": True, "False": False})
    return frame


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--member-sums", required=True, nargs="+")
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--data-dir", default=None, help="Release directory, for provenance paths")
    args = parser.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    members = pd.concat([read_member_sums(path) for path in args.member_sums], ignore_index=True)
    if not (members["shift"].eq(cfg["shift_bp"]).all() and members.genome.eq(cfg["genome"]).all()):
        raise ValueError("Unexpected shift or genome in member sums")
    cage = cfg["readouts"]["cage"]["interval"]
    checks = {
        "cage_mask_bp": int(members[members.readout.eq("cage")].reference_mask_bp.eq(cage[2] - cage[1]).all()),
        "rna_mask_bp": int(members[members.readout.eq("rna")].reference_mask_bp.eq(cfg["readouts"]["rna"]["mask_bp"]).all()),
    }
    if not all(checks.values()):
        raise ValueError(f"Mask lengths differ from configuration: {checks}")
    pseudocounts = {name: spec["pseudocount_per_reference_base"] for name, spec in cfg["readouts"].items()}
    effects = seqedits.construct_effects(members, cfg["members"], pseudocounts)
    path = out / "construct_effects.tsv"
    effects.to_csv(path, sep="\t", index=False)
    summary = effects.groupby(["study", "model", "readout"]).agg(
        constructs=("allele_id", "size"), eligible=("eligible", "sum"), observed=("observed_construct", "sum"))
    print(summary.to_string())
    provenance.write(out, step="sequence_edits_construct_effects",
                     inputs={**{f"member_sums_{i}": p for i, p in enumerate(args.member_sums)}, "config": args.config},
                     outputs={"construct_effects": path},
                     parameters={"members": cfg["members"], "pseudocounts": pseudocounts,
                                 "shift_bp": cfg["shift_bp"]},
                     code=[__file__, HERE / "seqedits.py"], data_dir=args.data_dir)


if __name__ == "__main__":
    main()
