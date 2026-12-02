"""Stage AG2 reporter and cassette predictions from the deposited package."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import shutil
import sys

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from common import config


def package_files(area):
    if area == "mpra":
        files = {"reporter_exon_sums.parquet": "predictions/ag2_mpra/reporter_exon_sums.parquet"}
        groups = ["mpra"]
    else:
        files = {f: f"predictions/ag2_ctcf/{f}" for f in [
            "car2_rna_exon_sums.parquet", "human_rna_exon_sums.parquet", "contact_pixels.parquet"]}
        groups = ["car2", "ten_loci"]
    for group in groups:
        for name in ["build.json", "complete.json", "run.json", "selected_tracks.tsv",
                     "sequence_manifest.parquet", "region_manifest.parquet"]:
            target = name if area == "mpra" else f"{group}_{name}"
            files[target] = f"inference_setup/alphagenome2/{group}/{name}"
    if area == "mpra":
        files["parameter_configuration.json"] = "inference_setup/alphagenome2/mpra/parameter_configuration.json"
    return files


def stage(package, out, area, fragment):
    artifact = "mpra_reporter_alphagenome2_v1" if area == "mpra" else "ctcf_alphagenome2_v1"
    manifest = pd.read_csv(package / "MANIFEST.tsv", sep="\t").set_index("file")
    rows = []
    for target, source in package_files(area).items():
        src = package / source
        digest = hashlib.sha256(src.read_bytes()).hexdigest()
        if digest != manifest.loc[source, "sha256"]:
            raise ValueError(f"Deposited checksum mismatch: {source}")
        dest = out / artifact / target
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dest)
        rows.append(dict(artifact_id=artifact, version="v1", file=target,
                         kind="prediction" if source.startswith("predictions/") else "reference",
                         sha256=digest, bytes=src.stat().st_size,
                         description=f"AG2 {area}: {target}; raw predictions or preparation provenance",
                         staging_source=source, release_location="UNRESOLVED"))
    if fragment is None:
        return rows
    fragment.parent.mkdir(parents=True, exist_ok=True)
    old = pd.read_csv(fragment, sep="\t") if fragment.exists() else pd.DataFrame()
    if len(old):
        old = old.loc[old.artifact_id.ne(artifact)]
    pd.concat([old, pd.DataFrame(rows)], ignore_index=True).to_csv(fragment, sep="\t", index=False)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package", type=Path, required=True)
    p.add_argument("--area", choices=["mpra", "ctcf"], required=True)
    p.add_argument("--out", "--data-dir", dest="out", type=Path)
    p.add_argument("--fragment", type=Path)
    p.add_argument("--no-manifest", action="store_true")
    a = p.parse_args()
    cfg = config.load()
    rows = stage(a.package, a.out or Path(cfg["data_dir"]), a.area,
                 None if a.no_manifest else (a.fragment or REPO / f"resources/manifest_fragments/{a.area}.tsv"))
    print(f"Staged {len(rows)} files for {a.area}")


if __name__ == "__main__":
    main()
