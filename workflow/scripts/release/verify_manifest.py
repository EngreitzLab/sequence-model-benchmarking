"""Verify staged release files against the tracked SHA-256 manifest."""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import config
from common.provenance import sha256


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=config.REPO_ROOT / "resources/manifest.tsv")
    parser.add_argument("--artifact", action="append", help="Verify only this artifact (repeatable)")
    parser.add_argument("--data-dir", type=Path, help="Verify this explicit artifact root instead of local configuration")
    parser.add_argument("--deposited-only", action="store_true", help="Verify the files supplied by the configured data deposit")
    args = parser.parse_args()
    cfg = config.load()
    deposited = None
    if args.deposited_only:
        with (config.REPO_ROOT / "resources/deposit_manifest.tsv").open() as handle:
            deposited = {(r["artifact_id"], r["file"]) for r in csv.DictReader(handle, delimiter="\t")}
    errors, count = [], 0
    with args.manifest.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if args.artifact and row["artifact_id"] not in args.artifact:
                continue
            if deposited is not None and (row["artifact_id"], row["file"]) not in deposited:
                continue
            count += 1
            path = (args.data_dir / row["artifact_id"] / row["file"] if args.data_dir is not None
                    else config.artifact_path(cfg, row["artifact_id"], row["file"]))
            if not path.is_file():
                errors.append(f"missing: {path}")
            elif path.stat().st_size != int(row["bytes"]) or sha256(path) != row["sha256"]:
                errors.append(f"checksum/size mismatch: {path}")
    if not count:
        errors.append("no matching manifest records")
    if errors:
        raise SystemExit("\n".join(errors))
    print(f"Verified {count} release files")


if __name__ == "__main__":
    main()
