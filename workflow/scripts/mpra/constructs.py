#!/usr/bin/env python3
"""Rebuild reporter construct and 16,384 bp model-input sequences from the release.

Follows score_mpra_constructs.py: inserts replace the template enhancer
(1937-2200), promoter (2278-2541) and barcode (2834-2849) features (1-based,
inclusive); the construct is placed at offset 6,212 between the shuffled
flanks. ``--check`` compares construct SHA-256 values with the scorer's
construct manifest for the full_construct condition.

    python workflow/scripts/mpra/constructs.py --constructs-dir <artifact> --check
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

FEATURES = {"enhancer": (1937, 2200), "promoter": (2278, 2541), "BC": (2834, 2849)}


def template_sequence(path) -> str:
    lines = Path(path).read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("ORIGIN"))
    seq = "".join(re.sub(r"[^A-Za-z]", "", line) for line in lines[start + 1:] if not line.startswith("//"))
    return seq.upper()


def assemble(template: str, enhancer: str, promoter: str, barcode: str) -> str:
    (es, ee), (ps, pe), (bs, be) = (FEATURES[k] for k in ["enhancer", "promoter", "BC"])
    return (template[: es - 1] + enhancer + template[ee: ps - 1] + promoter + template[pe: bs - 1]
            + barcode + template[be:]).upper()


def read_flanks(path) -> dict[str, str]:
    records, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = ""
        else:
            records[name] += line.strip()
    return records


def model_sequence(construct: str, flanks: dict, offset: int, length: int) -> str:
    right = length - offset - len(construct)
    seq = flanks["left_flank"][:offset] + construct + flanks["right_flank"][:right]
    assert len(seq) == length
    return seq


def build(constructs_dir, pairs):
    d = Path(constructs_dir)
    geometry = json.loads((d / "geometry.json").read_text())
    template = template_sequence(d / "construct_template.gb")
    inserts = pd.read_csv(d / "inserts.tsv.gz", sep="\t", dtype={"insert_id": str})
    lookup = {(r.library, r.role, r.insert_id): r.sequence for r in inserts.itertuples()}
    out = []
    for r in pairs.itertuples():
        construct = assemble(template, lookup[(r.library, "enhancer", r.enhancer_id)],
                             lookup[(r.library, "promoter", r.promoter_id)], geometry["barcode_seq"])
        out.append(dict(pair_uid=r.pair_uid, construct_length=len(construct),
                        construct_sha256=hashlib.sha256(construct.encode()).hexdigest()))
    return pd.DataFrame(out), template, geometry


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--constructs-dir", required=True)
    parser.add_argument("--pairs", required=True, help="mpra_reporter_observations_v1/pairs.tsv.gz")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    pairs = pd.read_csv(args.pairs, sep="\t", dtype={"promoter_id": str, "enhancer_id": str})
    built, _, _ = build(args.constructs_dir, pairs)
    if args.check:
        manifest = pd.read_parquet(Path(args.constructs_dir) / "construct_manifest.parquet")
        full = manifest.loc[manifest.construct_condition.eq("full_construct")]
        merged = built.merge(full[["pair_uid", "construct_sha256"]], on="pair_uid", suffixes=("", "_scored"),
                             validate="one_to_one")
        ok = len(merged) == len(pairs) and (merged.construct_sha256 == merged.construct_sha256_scored).all()
        print(f"{len(merged)} constructs; all SHA-256 equal to scorer manifest: {ok}")
        raise SystemExit(0 if ok else 1)
    print(built.to_csv(sep="\t", index=False))


if __name__ == "__main__":
    main()
