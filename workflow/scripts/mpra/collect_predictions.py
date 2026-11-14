#!/usr/bin/env python3
"""Collect newly scored endogenous inputs into the downstream artifact schema."""

import argparse
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, nargs="+", required=True)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    frames = [pd.read_parquet(path) for path in args.scores]
    scores = pd.concat(frames, ignore_index=True)
    assert scores["head"].eq("rna_seq").all() and scores.track_index.eq(571).all()
    assert scores.resolution.eq(1).all() and scores.region_name.eq("target_exon_union").all()
    assert scores.sequence_id.is_unique and np.isfinite(scores.score_sum).all() and scores.score_sum.ge(0).all()
    links = pd.read_csv(args.design / "pair_replicates.tsv.gz", sep="\t")
    expected = set(links.focal_sequence_id) | set(links.background_sequence_id)
    assert set(scores.sequence_id) == expected
    args.out.mkdir(parents=True, exist_ok=True)
    outputs = {"scores": args.out / "sequence_scores.tsv.gz"}
    scores.to_csv(outputs["scores"], sep="\t", index=False,
                  compression={"method": "gzip", "mtime": 0})
    inputs = {f"scores_{i}": path for i, path in enumerate(args.scores)}
    for name in ("pair_inventory.tsv.gz", "pair_replicates.tsv.gz", "hosts.tsv", "shuffle_blocks.tsv.gz", "build_report.json"):
        inputs[name] = args.design / name
        outputs[name] = args.out / name
        shutil.copyfile(inputs[name], outputs[name])
    provenance.write(args.out, step="mpra_collect_endogenous", inputs=inputs, outputs=outputs,
                     parameters={"sequences": len(scores), "score_reuse": False}, code=[__file__])


if __name__ == "__main__":
    main()
