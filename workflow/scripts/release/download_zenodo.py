"""Download and verify the configured Zenodo archive using record API links."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import sys
import tarfile
import urllib.error
import urllib.request

import yaml

REPO = Path(__file__).resolve().parents[3]


def checksum(path, algorithm):
    h = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024**2), b""):
            h.update(block)
    return h.hexdigest()


def unpack(archive, output, package_name):
    with tarfile.open(archive) as handle:
        members = handle.getmembers()
        for member in members:
            path = PurePosixPath(member.name)
            if path.is_absolute() or ".." in path.parts or not path.parts or path.parts[0] != package_name:
                raise ValueError(f"Unsafe archive path: {member.name}")
            if not (member.isfile() or member.isdir()):
                raise ValueError(f"Unsupported archive member: {member.name}")
        target = output / package_name
        if target.exists():
            raise FileExistsError(f"Extraction destination exists: {target}")
        handle.extractall(output, members=members, filter="data")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--release-config", type=Path, default=REPO / "config/release/zenodo.yaml")
    parser.add_argument("--extract", action="store_true")
    args = parser.parse_args()
    cfg = yaml.safe_load(args.release_config.read_text())
    api_url = f"https://zenodo.org/api/records/{int(cfg['record_id'])}"
    try:
        with urllib.request.urlopen(api_url, timeout=60) as response:
            record = json.load(response)
    except urllib.error.HTTPError as error:
        raise SystemExit(f"Zenodo record returned HTTP {error.code}. Confirm that {cfg['doi']} is published and accessible.") from error
    if record.get("doi") != cfg["doi"]:
        raise SystemExit("Zenodo returned a different DOI")
    matches = [f for f in record["files"] if f["key"] == cfg["archive"]]
    if len(matches) != 1:
        raise SystemExit(f"Expected exactly one file named {cfg['archive']} in the record")
    item = matches[0]
    url = item["links"]["self"]
    if not url.startswith("https://zenodo.org/"):
        raise SystemExit("Unexpected archive download host")
    args.output.mkdir(parents=True, exist_ok=True)
    archive = args.output / cfg["archive"]
    if archive.exists():
        if checksum(archive, "sha256") != cfg["archive_sha256"]:
            raise FileExistsError(f"Different existing archive: {archive}")
    else:
        partial = archive.with_name(archive.name + ".partial")
        with urllib.request.urlopen(url, timeout=120) as response, partial.open("wb") as out:
            for block in iter(lambda: response.read(8 * 1024**2), b""):
                out.write(block)
        algorithm, expected = item["checksum"].split(":", 1)
        if partial.stat().st_size != int(item["size"]) or checksum(partial, algorithm) != expected:
            raise ValueError("Downloaded archive differs from Zenodo's checksum or size")
        if checksum(partial, "sha256") != cfg["archive_sha256"]:
            raise ValueError("Downloaded archive differs from this companion's release SHA256")
        partial.rename(archive)
    (args.output / "zenodo_record.json").write_text(json.dumps(record, indent=2) + "\n")
    if args.extract:
        unpack(archive, args.output, cfg["package_directory"])
    print(archive)


if __name__ == "__main__":
    main()
