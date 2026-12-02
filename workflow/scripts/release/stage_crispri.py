#!/usr/bin/env python3
"""Stage the CRISPRi release artifacts from the research workspace.

Author-side only. Reads the source map ``config/release/crispri.yaml`` (paths
relative to ``research_root``), verifies source checksums, writes
``<data_dir>/<artifact_id>/<file>`` and the manifest fragment
``resources/manifest_fragments/crispri.tsv``.

Staging selects rows, columns and formats only. Delimited text sources are
read as text and written unchanged cell by cell; parquet sources are written
with shortest round-trip float formatting, so every value reads back
identically. Gzip outputs use mtime 0 so that checksums are reproducible.

    python workflow/scripts/release/stage_crispri.py [--only ARTIFACT_ID ...]
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import yaml

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
from common import config, provenance  # noqa: E402

REPO = config.REPO_ROOT
MANIFEST_COLUMNS = [
    "artifact_id",
    "version",
    "file",
    "kind",
    "sha256",
    "bytes",
    "description",
    "staging_source",
    "release_location",
]


def sha256(path: Path) -> str:
    return provenance.sha256(path)


def check_source(path: Path, expected: str | None) -> str:
    if not path.exists():
        raise FileNotFoundError(path)
    digest = sha256(path)
    if expected and digest != expected:
        raise ValueError(f"Checksum mismatch for {path}: {digest} != {expected}")
    return digest


def read_text_table(path: Path) -> pd.DataFrame:
    """Read a delimited table as text so values are written back unchanged."""
    return pd.read_csv(
        path, sep="\t", dtype=str, keep_default_na=False, na_filter=False
    )


def write_tsv_gz(frame: pd.DataFrame, path: Path) -> None:
    buffer = io.BytesIO()
    with gzip.GzipFile(fileobj=buffer, mode="wb", mtime=0, filename="") as handle:
        handle.write(frame.to_csv(sep="\t", index=False, lineterminator="\n").encode())
    content = buffer.getvalue()
    if not path.exists() or path.read_bytes() != content:
        path.write_bytes(content)


def parquet_as_text(path: Path, columns: list[str]) -> pd.DataFrame:
    frame = pd.read_parquet(path, columns=columns)
    out = pd.DataFrame(index=frame.index)
    for column in columns:
        values = frame[column]
        if pd.api.types.is_float_dtype(values):
            out[column] = [("" if np.isnan(v) else repr(float(v))) for v in values]
        else:
            out[column] = ["" if pd.isna(v) else str(v) for v in values]
    return out


def stage_table(spec: dict, root: Path, out: Path, record: dict) -> list[str]:
    frames, sources = [], []
    for source in spec["sources"]:
        path = (root / source["path"]).resolve()
        digest = check_source(path, source.get("sha256"))
        if "complete_marker" in source:
            marker = json.loads((root / source["complete_marker"]).read_text())
            if marker["scores_sha256"] != digest:
                raise ValueError(f"{path} does not match its completion marker")
            record.setdefault("completion_markers", {})[source["path"]] = marker
        columns = spec["columns"]
        if path.suffix == ".parquet":
            if "re2g_aggregation" in source:
                metadata = pq.read_schema(path).metadata or {}
                policy = json.loads(metadata.get(b"encode_re2g_aggregation", b"{}"))
                if policy.get("models") != source["re2g_aggregation"]:
                    raise ValueError(f"Unexpected ENCODE-rE2G aggregation in {path}")
                record["re2g_aggregation"] = policy["models"]
            frame = parquet_as_text(path, columns)
        else:
            frame = read_text_table(path)
            if columns != "all":
                missing = [c for c in columns if c not in frame and c not in source.get("add", {})]
                if missing:
                    raise ValueError(f"{path} lacks columns {missing}")
        for key, value in (source.get("add") or {}).items():
            frame.insert(0, key, value)
        if columns != "all":
            frame = frame[columns]
        frames.append(frame)
        sources.append(source["path"])
        record["sources"][source["path"]] = digest
    if columns == "all" and len({tuple(f.columns) for f in frames}) != 1:
        raise ValueError("Concatenated sources have different columns")
    write_tsv_gz(pd.concat(frames, ignore_index=True), out)
    return sources


def stage_abc_candidates(spec: dict, root: Path, out: Path, record: dict) -> list[str]:
    path = (root / spec["source"]).resolve()
    record["sources"][spec["source"]] = check_source(path, spec.get("sha256"))
    bench_path = root / spec["benchmark"]
    record["sources"][spec["benchmark"]] = sha256(bench_path)
    bench = pd.read_csv(bench_path, sep="\t")
    bench["gene"] = bench.measuredGeneEnsemblId.astype(str).str.split(".").str[0]
    elements = {
        key: (group.chromStart.to_numpy(), group.chromEnd.to_numpy())
        for key, group in bench.groupby(["chrom", "gene"])
    }
    columns = spec["columns"]
    parts = []
    reader = pd.read_csv(
        path,
        sep="\t",
        usecols=columns,
        dtype=str,
        keep_default_na=False,
        na_filter=False,
        chunksize=250_000,
    )
    for chunk in reader:
        gene = chunk.TargetGeneEnsemblID.str.split(".").str[0]
        keep = np.zeros(len(chunk), dtype=bool)
        mask = (
            chunk.CellType.eq("K562")
            & gene.isin(bench.gene)
            & chunk["#chr"].isin(bench.chrom)
        ).to_numpy()
        starts = pd.to_numeric(chunk.start).to_numpy()
        ends = pd.to_numeric(chunk.end).to_numpy()
        for i in np.flatnonzero(mask):
            hit = elements.get((chunk["#chr"].iat[i], gene.iat[i]))
            if hit is not None and np.any((starts[i] < hit[1]) & (ends[i] > hit[0])):
                keep[i] = True
        if keep.any():
            parts.append(chunk.loc[keep, columns])
    write_tsv_gz(pd.concat(parts, ignore_index=True), out)
    return [spec["source"]]


def stage_source_data(source_map_path) -> None:
    """Copy frozen figure tables (text) into figures/<figure>/source_data/."""
    cfg = config.load()
    root = Path(cfg["research_root"])
    entries = yaml.safe_load(Path(source_map_path).read_text())["source_data"]
    rows = []
    for target, spec in entries.items():
        source = root / spec["source"]
        if "columns" in spec:
            frame = read_text_table(source)[spec["columns"]]
            content = frame.to_csv(sep="\t", index=False, lineterminator="\n").encode()
        else:
            content = source.read_bytes()
        out = REPO / target
        out.parent.mkdir(parents=True, exist_ok=True)
        if not out.exists() or out.read_bytes() != content:
            out.write_bytes(content)
        rows.append(dict(file=target, source=spec["source"], source_sha256=sha256(source),
                         columns="all" if "columns" not in spec else ",".join(spec["columns"]),
                         sha256=sha256(out), source_bytes=source.stat().st_size, bytes=out.stat().st_size))
        print(target)
    index = Path(cfg["results_dir"]) / "crispri" / "staging" / "source_data_index.tsv"
    index.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(index, sep="\t", index=False)


HANDLERS = {"table": stage_table, "abc_dnase_candidates": stage_abc_candidates}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source-map", default=str(REPO / "config/release/crispri.yaml"))
    parser.add_argument("--fragment", default=str(REPO / "resources/manifest_fragments/crispri.tsv"))
    parser.add_argument("--only", nargs="*", help="Restage these artifact IDs or artifact_id/filename paths")
    parser.add_argument("--source-data", action="store_true",
                        help="Copy the frozen publication tables listed under `source_data` and exit")
    args = parser.parse_args()
    if args.source_data:
        stage_source_data(args.source_map)
        return

    cfg = config.load()
    root = Path(cfg["research_root"])
    data_dir = Path(cfg["data_dir"])
    source_map = yaml.safe_load(Path(args.source_map).read_text())
    fragment = Path(args.fragment)
    previous = (
        pd.read_csv(fragment, sep="\t", dtype=str, keep_default_na=False)
        if fragment.exists()
        else pd.DataFrame(columns=MANIFEST_COLUMNS)
    )
    ag2_fragment = fragment.with_name("crispri_ag2.tsv")
    if ag2_fragment.exists() and ag2_fragment != fragment:
        previous = pd.concat([previous, pd.read_csv(ag2_fragment, sep="\t", dtype=str,
                                                    keep_default_na=False)], ignore_index=True)
    previous = previous.drop_duplicates(["artifact_id", "file"], keep="last")
    record_dir = Path(cfg["results_dir"]) / "crispri" / "staging"
    record_path = record_dir / "staging_record.json"
    records = json.loads(record_path.read_text()) if args.only and record_path.exists() else {}
    selected = set(args.only or [])
    known = set(source_map["artifacts"])
    known.update(f"{aid}/{name}" for aid, artifact in source_map["artifacts"].items()
                 for name in artifact["files"])
    if selected - known:
        parser.error(f"Unknown artifact or file: {sorted(selected - known)}")
    rows = []
    for artifact_id, artifact in source_map["artifacts"].items():
        target = data_dir / artifact_id
        version = artifact_id.rsplit("_", 1)[-1]
        description = " ".join(artifact["description"].split())
        for filename, spec in artifact["files"].items():
            entry = f"{artifact_id}/{filename}"
            selection = " ".join(spec["selection"].split())
            if selected and not ({artifact_id, entry} & selected):
                old = previous.loc[previous.artifact_id.eq(artifact_id) & previous.file.eq(filename)]
                rows.extend(old.assign(description=description).to_dict("records"))
                if entry in records:
                    records[entry]["selection"] = selection
                continue
            target.mkdir(parents=True, exist_ok=True)
            out = target / filename
            record = {"sources": {}, "selection": selection}
            print(f"Staging {artifact_id}/{filename}", flush=True)
            if spec["handler"] == "copy":
                src = (root / spec["source"]).resolve()
                record["sources"][spec["source"]] = check_source(src, spec.get("sha256"))
                shutil.copyfile(src, out)
                sources = [spec["source"]]
            else:
                sources = HANDLERS[spec["handler"]](spec, root, out, record)
            records[f"{artifact_id}/{filename}"] = record
            rows.append(
                dict(
                    artifact_id=artifact_id,
                    version=version,
                    file=filename,
                    kind=artifact["kind"],
                    sha256=sha256(out),
                    bytes=out.stat().st_size,
                    description=description,
                    staging_source=";".join(sources),
                    release_location="UNRESOLVED",
                )
            )
    fragment.parent.mkdir(parents=True, exist_ok=True)
    manifest = pd.DataFrame(rows, columns=MANIFEST_COLUMNS)
    ag2_rows = manifest.artifact_id.eq("alphagenome2_crispri_scores_v1")
    manifest.loc[~ag2_rows].to_csv(fragment, sep="\t", index=False)
    if ag2_rows.any():
        manifest.loc[ag2_rows].to_csv(ag2_fragment, sep="\t", index=False)
    record_dir.mkdir(parents=True, exist_ok=True)
    record_path.write_text(json.dumps(records, indent=2) + "\n")
    outputs = {f"{r['artifact_id']}/{r['file']}": data_dir / r["artifact_id"] / r["file"] for r in rows}
    provenance.write(
        record_dir,
        step="crispri_stage_release",
        inputs={"source_map": args.source_map},
        outputs={**outputs, "staging_record": record_dir / "staging_record.json"},
        parameters={"research_root": "research_root (config/local.yaml)", "only": args.only},
        code=[__file__],
        data_dir=data_dir,
    )
    print(pd.DataFrame(rows)[["artifact_id", "file", "bytes"]].to_string(index=False))


if __name__ == "__main__":
    main()
