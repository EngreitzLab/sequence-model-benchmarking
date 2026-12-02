"""Verify a deposited package and prepare the companion's artifact directories."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys

import yaml

REPO = Path(__file__).resolve().parents[3]


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024**2), b""):
            h.update(block)
    return h.hexdigest()


def inside(root, name):
    relative = PurePosixPath(name)
    if relative.is_absolute() or ".." in relative.parts:
        raise ValueError(f"Unsafe package path: {name}")
    path = (root / relative).resolve()
    if not path.is_relative_to(root.resolve()):
        raise ValueError(f"Path escapes package: {name}")
    return path


def verify_package(package, expected_manifest):
    manifest = package / "MANIFEST.tsv"
    if digest(manifest) != expected_manifest:
        raise ValueError("Package manifest differs from the configured release")
    records = {}
    with manifest.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            path = inside(package, row["file"])
            if row["file"] in records:
                raise ValueError(f"Duplicate package file: {row['file']}")
            if not path.is_file() or path.stat().st_size != int(row["bytes"]):
                raise ValueError(f"Missing file or size mismatch: {row['file']}")
            if digest(path) != row["sha256"]:
                raise ValueError(f"Checksum mismatch: {row['file']}")
            records[row["file"]] = row
    return records


def import_legacy(package, output, verified):
    with (package / "inference_setup/artifact_locations.tsv").open() as handle:
        locations = list(csv.DictReader(handle, delimiter="\t"))
    planned = []
    for row in locations:
        if row["original_file"] == row["package_file"]:
            continue
        source = inside(package, row["package_file"])
        target = inside(output, row["artifact_id"] + "/" + row["original_file"])
        if row["package_file"] not in verified:
            raise ValueError(f"Unmanifested artifact: {row['package_file']}")
        if verified[row["package_file"]]["sha256"] != row["packaged_sha256"]:
            raise ValueError(f"Artifact map checksum mismatch: {row['package_file']}")
        if target.exists() and digest(target) != row["packaged_sha256"]:
            raise FileExistsError(f"Different existing artifact; use a new output directory: {target}")
        planned.append((source, target, row))
    for source, target, row in planned:
        if not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
    return [row for _, _, row in planned]


def prepare_ag2(package, output, metadata):
    scripts = REPO / "workflow/scripts/release"
    commands = [
        [sys.executable, str(scripts / "stage_ag2_crispri.py"),
         "--package-root", str(package), "--data-dir", str(output),
         "--fragment", str(metadata / "crispri_ag2.tsv")],
        [sys.executable, str(scripts / "stage_sequence_edits.py"),
         "--package", str(package), "--only", "ag2_prime_editing_v1",
         "--data-dir", str(output), "--fragment", str(metadata / "sequence_edits_ag2.tsv")],
    ]
    for area in ("mpra", "ctcf"):
        commands.append([
            sys.executable, str(scripts / "stage_mechanistic_ag2.py"),
            "--package", str(package), "--area", area, "--out", str(output),
            "--fragment", str(metadata / (area + "_ag2.tsv")),
        ])
    for command in commands:
        subprocess.run(command, check=True, cwd=REPO)


def check_ag2_destinations(output):
    """Reject divergent AG2 files before any staging command can overwrite them."""
    artifacts = {"alphagenome2_crispri_scores_v1", "ag2_prime_editing_v1",
                 "mpra_reporter_alphagenome2_v1", "ctcf_alphagenome2_v1"}
    checked = set()
    for fragment in sorted((REPO / "resources/manifest_fragments").glob("*.tsv")):
        with fragment.open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["artifact_id"] not in artifacts:
                    continue
                checked.add(row["artifact_id"])
                target = inside(output, row["artifact_id"] + "/" + row["file"])
                if target.exists() and digest(target) != row["sha256"]:
                    raise FileExistsError(f"Different existing AG2 artifact; use a new output directory: {target}")
    if checked != artifacts:
        raise ValueError(f"Missing AG2 manifest records: {sorted(artifacts - checked)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--release-config", type=Path, default=REPO / "config/release/zenodo.yaml")
    parser.add_argument("--legacy-only", action="store_true")
    args = parser.parse_args()
    package, output = args.package.resolve(), args.output.resolve()
    if output == package or output.is_relative_to(package):
        parser.error("Choose an output directory outside the source package")
    cfg = yaml.safe_load(args.release_config.read_text())
    verified = verify_package(package, cfg["manifest_sha256"])
    if not args.legacy_only:
        check_ag2_destinations(output)
    imported = import_legacy(package, output, verified)
    metadata = output / ".import"
    metadata.mkdir(parents=True, exist_ok=True)
    if not args.legacy_only:
        prepare_ag2(package, output, metadata)
    report = {
        "doi": cfg["doi"], "manifest_sha256": cfg["manifest_sha256"],
        "verified_package_files": len(verified), "legacy_artifact_files": len(imported),
        "ag2_prepared": not args.legacy_only,
        "note": "Excluded ablation, ChIP, simulation and optional profile inputs are not supplied by this deposit.",
        "legacy_files": [{k: r[k] for k in ("artifact_id", "original_file", "package_file", "packaged_sha256")} for r in imported],
    }
    (metadata / "provenance.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"Verified {len(verified)} package files; imported {len(imported)} legacy artifact files into {output}")
    print(report["note"])


if __name__ == "__main__":
    main()
