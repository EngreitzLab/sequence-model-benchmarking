#!/usr/bin/env python3
"""Verify all four models' representative input hashes against saved inputs."""

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance
from prepare_inference import build


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["observations", "predictions", "crops", "fasta", "annotation", "out-dir"]:
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    expected = pd.read_csv(args.predictions / "associations.tsv.gz", sep="\t").set_index(["dataset", "allele_id"])
    chosen = json.loads((args.crops / "selected_constructs.json").read_text())
    comparisons = []
    for study in ["ve", "swap"]:
        for model in ["ag", "cerberus", "borzoi", "enformer"]:
            dataset = study + "_" + model
            rows = build(args.observations, args.predictions / "inference_runs.json", args.annotation,
                args.fasta, dataset, args.out_dir / dataset, allele_ids=chosen[study])
            for row in rows:
                saved = expected.loc[(dataset, row["allele_id"])]
                for column in ["reference_start", "reference_sequence_id", "alternate_sequence_id",
                               "edit_in_effective_context", "edit_in_wrapper_input", "tss_deleted"]:
                    if row[column] != saved[column]:
                        raise ValueError(f"Saved input differs: {dataset}, {row['allele_id']}, {column}")
                comparisons.append(dict(dataset=dataset, allele_id=row["allele_id"], status="pass"))
    output = args.out_dir / "comparison.tsv"
    pd.DataFrame(comparisons).to_csv(output, sep="\t", index=False)
    provenance.write(args.out_dir, step="sequence_edits_verify_inference_inputs",
        inputs={"associations": args.predictions / "associations.tsv.gz", "selected_constructs": args.crops / "selected_constructs.json"},
        outputs={"comparison": output}, parameters={"n_construct_model_comparisons": len(comparisons)},
        code=[__file__, HERE / "prepare_inference.py", HERE / "native_sequence.py"])
    print(f"Exact saved sequence hashes and geometry: {len(comparisons)} construct/model comparisons passed")


if __name__ == "__main__":
    main()
