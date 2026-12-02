#!/usr/bin/env python3
"""Convert released AG2 CRISPRi parquet predictions to the analysis artifact contract."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd
import yaml

from stage_crispri import MANIFEST_COLUMNS, REPO, parquet_as_text, sha256, write_tsv_gz

ARTIFACT = "alphagenome2_crispri_scores_v1"


def stage(package_root, data_dir, fragment):
    package_root, data_dir, fragment = map(Path, (package_root, data_dir, fragment))
    definition = yaml.safe_load((REPO / "config/release/crispri.yaml").read_text())["artifacts"][ARTIFACT]
    manifest = pd.read_csv(package_root / "MANIFEST.tsv", sep="\t").set_index("file")
    target = data_dir / ARTIFACT
    target.mkdir(parents=True, exist_ok=True)
    records, rows = {}, []
    for filename, spec in definition["files"].items():
        cohort, method = filename.removesuffix(".tsv.gz").split("_", 1)
        cells = ["k562"] if cohort == "k562" else ["GM12878", "HCT116", "Jurkat", "WTC11"]
        paths = [f"predictions/ag2_e2g/gradient/{cell}_scores.parquet" if method == "rna_gradient"
                 else f"predictions/ag2_e2g/permutation/{'primary_K562' if cell == 'k562' else 'heldout_' + cell}.parquet"
                 for cell in cells]
        frames, sources = [], {}
        for relative in paths:
            path = package_root / relative
            digest = sha256(path)
            if relative not in manifest.index or digest != manifest.loc[relative, "sha256"]:
                raise ValueError(f"Package checksum mismatch: {relative}")
            frames.append(parquet_as_text(path, spec["columns"]))
            sources[relative] = digest
        out = target / filename
        write_tsv_gz(pd.concat(frames, ignore_index=True), out)
        records[filename] = {"sources": sources, "sha256": sha256(out), "rows": sum(map(len, frames))}
        rows.append(dict(artifact_id=ARTIFACT, version="v1", file=filename, kind="prediction",
                         sha256=sha256(out), bytes=out.stat().st_size,
                         description=" ".join(definition["description"].split()),
                         staging_source=";".join(paths), release_location="zenodo:10.5281/zenodo.24738764"))
    fragment.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=MANIFEST_COLUMNS).to_csv(fragment, sep="\t", index=False)
    (target / "package_provenance.json").write_text(json.dumps(records, indent=2) + "\n")
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-root", required=True, type=Path)
    parser.add_argument("--data-dir", required=True, type=Path)
    parser.add_argument("--fragment", default=REPO / "resources/manifest_fragments/crispri_ag2.tsv", type=Path)
    args = parser.parse_args()
    print(json.dumps(stage(args.package_root, args.data_dir, args.fragment), indent=2))


if __name__ == "__main__":
    main()
