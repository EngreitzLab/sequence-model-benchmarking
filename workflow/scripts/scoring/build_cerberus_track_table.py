#!/usr/bin/env python
"""Build the shipped table of Cerberus human ENCODE RNA-seq tracks (author-side; network).

    python workflow/scripts/scoring/build_cerberus_track_table.py \
        --targets cerberus_r1/targets_human.txt --cache-dir /tmp/encode_cache \
        --output resources/reference/scoring/cerberus_rna_tracks.tsv

Rows are every target of ``targets_human.txt`` with assay ``rna`` and an
ENCODE file identifier (group ``encode-rna``), annotated with ENCODE file and
experiment metadata by ``cerberus.prepare.fetch_track_metadata`` (ENCODE
REST API; raw records cached in ``--cache-dir``). Library flags are
experiment-level: any library fractionated, treated or genetically modified.
Other Cerberus RNA heads (recount3/GTEx, Tabula Sapiens and the ``rna3``
single-cell heads) have no ENCODE library metadata and are not listed.

The targets file must match the checksum in
``resources/reference/scoring/cerberus_download_manifest.json``. The output
TSV gets a sibling ``<name>.provenance.json`` with the targets checksum, the
fetch date, the row counts and the code checksums; it records no local paths.
Tests never call this script.
"""

from __future__ import annotations

import argparse
import datetime
import json
import sys
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import pandas as pd  # noqa: E402

from common.provenance import sha256  # noqa: E402
from scoring.cerberus.prepare import (  # noqa: E402
    TRACK_TABLE_COLUMNS,
    fetch_track_metadata,
    library_flags,
)

REFERENCE = Path(__file__).resolve().parents[3] / "resources/reference/scoring"
ENCODE = "https://www.encodeproject.org"


def build(targets_path: Path, cache_dir: Path, workers: int, pause: float) -> pd.DataFrame:
    targets = pd.read_csv(targets_path, sep="\t", index_col=0)
    encode = targets.loc[targets.assay.eq("rna") & targets.identifier.str.startswith("ENCFF")]
    if not encode.group.eq("encode-rna").all():
        raise ValueError("Unexpected group for ENCODE RNA targets")
    descriptions = {d: d for d in sorted(set(encode.description))}
    rows, experiments = fetch_track_metadata(targets_path, cache_dir, descriptions, workers, pause)
    if set(rows.index) != set(encode.index):
        raise ValueError("A description is shared by ENCODE and non-ENCODE RNA targets")
    if not rows.file_assembly.eq("GRCh38").all():
        bad = rows.loc[rows.file_assembly.ne("GRCh38"), ["identifier", "file_assembly"]]
        raise ValueError(f"Files outside GRCh38:\n{bad}")
    flags = pd.DataFrame([library_flags(experiments[e]) for e in rows.experiment], index=rows.index)
    table = rows.join(flags)[TRACK_TABLE_COLUMNS].sort_index()
    table.index.name = "track_index"
    return table


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--targets", type=Path, required=True, help="Cerberus targets_human.txt")
    p.add_argument("--cache-dir", type=Path, required=True, help="Raw ENCODE record cache")
    p.add_argument("--output", type=Path, default=REFERENCE / "cerberus_rna_tracks.tsv")
    p.add_argument("--workers", type=int, default=1, help="Concurrent ENCODE requests")
    p.add_argument("--pause", type=float, default=0.5, help="Seconds after each ENCODE request")
    args = p.parse_args(argv)

    manifest = json.loads((REFERENCE / "cerberus_download_manifest.json").read_text())
    expected = {row["path"]: row for row in manifest["files"]}["targets_human.txt"]
    observed = sha256(args.targets)
    if observed != expected["sha256"]:
        p.error(f"{args.targets.name} sha256 {observed} differs from the download manifest")

    fetched = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    table = build(args.targets, args.cache_dir, args.workers, args.pause)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t")
    code = [Path(__file__), Path(__file__).parent / "cerberus/prepare.py"]
    record = {
        "step": "scoring.build_cerberus_track_table",
        "fetched_utc": fetched,
        "source": {
            "targets": "targets_human.txt",
            "targets_sha256": observed,
            "targets_url": expected["url"],
            "baskerville_commit": manifest["source_commit"],
            "metadata": f"{ENCODE} REST API (/files/<accession>, /experiments/<accession>)",
        },
        "selection": "assay == 'rna' and identifier starts with 'ENCFF' (group encode-rna)",
        "output": {"file": args.output.name, "sha256": sha256(args.output),
                   "bytes": args.output.stat().st_size, "rows": len(table),
                   "descriptions": int(table.description.nunique()),
                   "experiments": int(table.experiment.nunique()),
                   "files": int(table.file_accession.nunique())},
        "counts": {
            "file_status": table.drop_duplicates("file_accession").file_status.value_counts().to_dict(),
            "assay_title": table.assay_title.value_counts().to_dict(),
            "perturbed_experiments": int(table.loc[table.fractionated | table.treated | table.modified]
                                         .experiment.nunique()),
        },
        "code_sha256": {f"workflow/scripts/scoring/{p.relative_to(Path(__file__).parent)}": sha256(p)
                        for p in code},
        "python": sys.version.split()[0],
        "pandas": pd.__version__,
    }
    path = args.output.with_name(args.output.stem + ".provenance.json")
    path.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record["output"]))


if __name__ == "__main__":
    main()
