#!/usr/bin/env python3
"""Stage the sequence-edit (Figure 1e-i) release artifacts.

Author-side only. Reads the source map ``config/release/sequence_edits.yaml``
(paths relative to ``research_root``) and writes

* ``sequence_edits_observations_v1``: Variant-EFFECTS Table S3 rows, IGVF
  measurement records and allele definitions; SWAP-seq edit effects,
  barcode-by-replicate measurements, the supplementary model table and the
  464 construct definitions.
* ``sequence_edits_predictions_v1``: per-member (checkpoint x orientation)
  reference and alternate masked sums for every construct, model and readout;
  hg38 zero-shift association records; inference-run metadata.
* ``sequence_edits_profile_crops_v1`` (``--profile-crops``): raw saved
  profiles for a few constructs, cropped to the readout masks, so the
  reduction step can be re-run.

Staging selects rows, columns and formats only. Text cells are written
unchanged; parquet floats are written with shortest round-trip formatting.
Gzip outputs use mtime 0 so checksums are reproducible.

    python workflow/scripts/release/stage_sequence_edits.py [--profile-crops]
"""

from __future__ import annotations

import argparse
import gzip
import io
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import yaml

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
from common import config, provenance  # noqa: E402

REPO = config.REPO_ROOT
OBS = "sequence_edits_observations_v1"
PRED = "sequence_edits_predictions_v1"
CROPS = "sequence_edits_profile_crops_v1"
AG2 = "ag2_prime_editing_v1"
DATASETS = ["ve_ag", "ve_cerberus", "ve_borzoi", "ve_enformer",
            "swap_ag", "swap_cerberus", "swap_borzoi", "swap_enformer"]
MANIFEST_COLUMNS = ["artifact_id", "version", "file", "kind", "sha256", "bytes",
                    "description", "staging_source", "release_location"]
MEMBER_COLUMNS = ["study", "model", "genome", "allele_id", "edit_id", "shift", "checkpoint",
                  "orientation", "readout", "reference_sum", "alternate_sum",
                  "reference_mask_bp", "reference_tss", "eligible", "observed_construct",
                  "tss_deleted", "reference_sequence_id", "alternate_sequence_id"]


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    text = frame.to_csv(sep="\t", index=False, lineterminator="\n")
    if path.suffix == ".gz":
        with open(path, "wb") as raw:
            with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as handle:
                handle.write(text.encode())
    else:
        path.write_text(text)


def as_text(frame: pd.DataFrame) -> pd.DataFrame:
    """Format every cell as text; floats use shortest round-trip repr."""
    out = pd.DataFrame(index=frame.index)
    for column in frame.columns:
        values = frame[column]
        if pd.api.types.is_float_dtype(values):
            out[column] = ["" if np.isnan(v) else repr(float(v)) for v in values]
        elif pd.api.types.is_bool_dtype(values):
            out[column] = ["True" if v else "False" for v in values]
        else:
            out[column] = ["" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v)
                           for v in values]
    return out


def read_xlsx(path: Path, sheet_name: str, header_row: int) -> list[dict]:
    """Read cell text from one worksheet (no formulas evaluated)."""
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    rel = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
    with ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            shared = ["".join(t.itertext())
                      for t in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("s:si", ns)]
        rels = {x.get("Id"): x.get("Target")
                for x in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        sheets = ET.fromstring(z.read("xl/workbook.xml")).findall("s:sheets/s:sheet", ns)
        target = rels[next(s for s in sheets if s.get("name") == sheet_name).get(rel)]
        target = target.lstrip("/") if target.startswith("/") else "xl/" + target
        rows = []
        for row in ET.fromstring(z.read(target)).findall("s:sheetData/s:row", ns):
            if int(row.get("r")) < header_row:
                continue
            values = {}
            for cell in row:
                column = "".join(c for c in cell.get("r") if c.isalpha())
                value = cell.find("s:v", ns)
                value = value.text if value is not None else "".join(
                    t.text or "" for t in cell.findall("s:is/s:t", ns))
                if cell.get("t") == "s":
                    value = shared[int(value)]
                values[column] = value
            rows.append(values)
    header = rows[0]
    columns = sorted(header, key=lambda c: (len(c), c))
    return [{header[c]: r.get(c, "") for c in columns} for r in rows[1:]]


def load_json(path: Path):
    return json.loads(path.read_text())


def stage_observations(src: dict, root: Path, out: Path, notes: dict) -> dict[str, list[str]]:
    sources = {}
    # Variant-EFFECTS Table S3: the 219 variant rows (VariantID starts with chr).
    rows = read_xlsx(root / src["variant_effects_table_s3"], "Sheet1", 5)
    table = pd.DataFrame(rows)
    table = table[table.VariantID.str.startswith("chr")]
    assert len(table) == 219, len(table)
    write_tsv(table, out / "variant_effects_table_s3.tsv")
    sources["variant_effects_table_s3.tsv"] = [src["variant_effects_table_s3"]]
    notes["variant_effects_table_s3.tsv"] = "Sheet1 (header row 5), rows whose VariantID starts with 'chr'; all columns as cell text"

    measurements = pd.DataFrame(load_json(root / src["variant_effects_measurements"]))
    assert len(measurements) == 224
    write_tsv(as_text(measurements), out / "variant_effects_igvf_measurements.tsv")
    sources["variant_effects_igvf_measurements.tsv"] = [src["variant_effects_measurements"]]

    alleles = load_json(root / src["variant_effects_alleles"])
    frame = pd.DataFrame([{
        "allele_id": a["id"], "edit_id": a["edit_id"], "kind": a["kind"],
        "hg19_start": a["hg19"][0], "hg19_ref": a["hg19"][1], "hg19_alt": a["hg19"][2],
        "hg38_start": a["hg38"][0], "hg38_ref": a["hg38"][1], "hg38_alt": a["hg38"][2],
        "anchor_hg19": a["anchors"]["hg19"], "anchor_hg38": a["anchors"]["hg38"],
    } for a in alleles])
    assert len(frame) == 222
    write_tsv(frame, out / "variant_effects_alleles.tsv")
    sources["variant_effects_alleles.tsv"] = [src["variant_effects_alleles"]]

    effects = pd.DataFrame(load_json(root / src["swap_seq_edit_effects"]))
    write_tsv(as_text(effects), out / "swap_seq_edit_effects.tsv")
    sources["swap_seq_edit_effects.tsv"] = [src["swap_seq_edit_effects"]]

    barcodes = pd.DataFrame(load_json(root / src["swap_seq_measurements"]))
    assert len(barcodes) == 7117
    write_tsv(as_text(barcodes), out / "swap_seq_barcode_measurements.tsv.gz")
    sources["swap_seq_barcode_measurements.tsv.gz"] = [src["swap_seq_measurements"]]

    model_table = pd.DataFrame(load_json(root / src["swap_seq_model_table"]))
    assert len(model_table) == 109
    write_tsv(as_text(model_table), out / "swap_seq_model_table.tsv")
    sources["swap_seq_model_table.tsv"] = [src["swap_seq_model_table"]]

    junctions = {j["id"]: j for j in load_json(root / src["swap_seq_junction_checks"])}
    constructs = []
    for a in load_json(root / src["swap_seq_alleles"]):
        j = junctions[a["id"]]
        assert j["cassette"] == a["hg38"][2] == a["hg19"][2]
        constructs.append({
            "allele_id": a["id"], "edit_id": a["edit_id"], "observed": a["observed"],
            "hg19_start": a["hg19"][0], "hg19_ref": a["hg19"][1],
            "hg38_start": a["hg38"][0], "hg38_ref": a["hg38"][1], "cassette": a["hg38"][2],
            "source_cut_left": a["source_cut_positions"][0],
            "source_cut_right": a["source_cut_positions"][1],
            "hg19_deletion_start": j["hg19_deletion"][0], "hg19_deletion_end": j["hg19_deletion"][1],
            "hg38_deletion_start": j["hg38_deletion"][0], "hg38_deletion_end": j["hg38_deletion"][1],
            "anchor_hg19": a["anchors"]["hg19"], "anchor_hg38": a["anchors"]["hg38"],
        })
    constructs = pd.DataFrame(constructs)
    assert len(constructs) == 464 and constructs.observed.sum() == 453
    write_tsv(constructs, out / "swap_seq_constructs.tsv")
    sources["swap_seq_constructs.tsv"] = [src["swap_seq_alleles"], src["swap_seq_junction_checks"]]
    notes["swap_seq_constructs.tsv"] = "One row per designed construct; cassette = 71 bp alternate allele (identical in hg19/hg38 and to the junction-check record)"
    return sources


def prepared_dir(spec: dict, root: Path, dataset: str) -> Path:
    return root / (spec["prepared_cerberus"] if dataset.endswith("cerberus") else spec["prepared"]) / dataset


def run_dir(spec: dict, root: Path, dataset: str) -> Path:
    key = "cerberus" if dataset.endswith("cerberus") else "original"
    return root / spec["inference_runs"][key] / dataset


def stage_predictions(spec: dict, root: Path, out: Path, notes: dict) -> dict[str, list[str]]:
    sources = {}
    frames = []
    for dataset in DATASETS:
        frame = pd.read_parquet(root / spec["member_sums"][dataset])
        assert list(frame.columns) == MEMBER_COLUMNS, dataset
        assert frame["shift"].eq(0).all() and frame.genome.eq("hg38").all()
        frame.insert(0, "dataset", dataset)
        frames.append(frame)
    members = pd.concat(frames, ignore_index=True)
    write_tsv(as_text(members), out / "member_sums.tsv.gz")
    sources["member_sums.tsv.gz"] = [spec["member_sums"][d] for d in DATASETS]
    notes["member_sums.tsv.gz"] = "Concatenation of eight member-sum parquets, rows in source order, with a dataset column"

    rows, runs = [], {}
    for dataset in DATASETS:
        prep = prepared_dir(spec, root, dataset)
        manifest = load_json(prep / "manifest.json")
        with open(prep / "associations.jsonl") as handle:
            for line in handle:
                a = json.loads(line)
                if a["genome"] != "hg38" or a["shift"] != 0:
                    continue
                m = a["input_mapping"]
                rows.append({
                    "dataset": dataset, "allele_id": a["allele_id"], "edit_id": a["edit_id"],
                    "reference_start": a["reference_start"], "reference_end": m["reference_end"],
                    "reference_sequence_id": a["reference_sequence_id"],
                    "alternate_sequence_id": a["alternate_sequence_id"],
                    "edit_in_effective_context": a["edit_in_effective_context"],
                    "edit_in_wrapper_input": a["edit_in_wrapper_input"],
                    "profile_is_reference_only": a["profile_is_reference_only"],
                    "edit_delta": m["edit_delta"],
                    "deleted_reference": json.dumps(m["deleted_reference"]),
                    "inserted_sequence": json.dumps(m["inserted_sequence"]),
                    "segments": json.dumps(m["segments"]),
                    "tss_deleted": a["tss_deleted"], "observed": a["observed"],
                })
        run = run_dir(spec, root, dataset)
        complete = load_json(run / "complete.json")
        profiles = load_json(root / spec["profiles_read"][dataset])
        record = {key: manifest[key] for key in [
            "model", "study", "input_length", "effective_input_length", "output_bins",
            "output_crop_bp", "bin_width", "orientations", "shifts", "tracks", "float_dtype",
            "native_units", "profile_orientation"] if key in manifest}
        record["checkpoints"] = [str(Path(p).relative_to(root)) if str(p).startswith(str(root)) else p
                                 for p in manifest["checkpoints"]]
        for key in ["source_commit", "backend_sha256", "runner_sha256", "inference_dtype", "track_notes"]:
            if key in manifest:
                record[key] = manifest[key]
        record["manifest_sha256"] = provenance.sha256(prep / "manifest.json")
        record["associations_sha256"] = provenance.sha256(prep / "associations.jsonl")
        record["completion"] = {k: complete[k] for k in ["complete", "expected", "manifest_sha256"] if k in complete}
        record["profiles_used"] = {"files": len(profiles), "bytes": int(sum(profiles.values()))}
        selected = run / "selected_tracks.tsv"
        if selected.exists():
            record["selected_tracks"] = pd.read_csv(selected, sep="\t", dtype=str, keep_default_na=False).to_dict("records")
        runs[dataset] = record
    assoc = pd.DataFrame(rows)
    write_tsv(as_text(assoc), out / "associations.tsv.gz")
    sources["associations.tsv.gz"] = [str((prepared_dir(spec, root, d) / "associations.jsonl").relative_to(root)) for d in DATASETS]
    notes["associations.tsv.gz"] = "hg38, zero-shift association records; input_mapping fields flattened (JSON strings for interval lists)"

    commits = load_json(root / spec["inference_runs"]["original"] / "qc/source_commits.json")
    (out / "inference_runs.json").write_text(json.dumps({"source_commits": commits, "runs": runs}, indent=2) + "\n")
    sources["inference_runs.json"] = [str((prepared_dir(spec, root, d) / "manifest.json").relative_to(root)) for d in DATASETS]
    notes["inference_runs.json"] = "Manifest geometry, tracks, checkpoints, completion records and selected-track metadata; per-sequence paths omitted"

    env_dir = out / "environments"
    env_dir.mkdir(exist_ok=True)
    for name, key in [("ag", "original"), ("borzoi", "original"), ("enformer", "original"), ("cerberus", "cerberus")]:
        source = Path(spec["inference_runs"][key]) / "qc" / f"{name}_pip_freeze.txt"
        (env_dir / f"{name}_pip_freeze.txt").write_bytes((root / source).read_bytes())
        sources[f"environments/{name}_pip_freeze.txt"] = [str(source)]
    return sources


def stage_ag2_package(package: Path, out: Path, notes: dict) -> dict[str, list[str]]:
    """Copy native member sums and hosted API records without changing identities."""
    package = package.resolve()
    sources = {}
    for study in ("ve", "swap"):
        filename = f"{study}_member_sums.parquet"
        source = package / "predictions/ag2_prime_editing" / filename
        frame = pd.read_parquet(source)
        if list(frame.columns) != MEMBER_COLUMNS or not frame.model.eq("ag2").all():
            raise ValueError(f"Unexpected AG2 member schema: {source}")
        (out / filename).write_bytes(source.read_bytes())
        sources[filename] = [str(source)]
        notes[filename] = "Native per-orientation sums; checkpoint=0 is a positional member index, not a weights identifier"
        for suffix in ("complete.json", "manifest.json", "provenance.json", "selected_tracks.tsv"):
            filename = f"{study}_{suffix}"
            source = package / "inference_setup/alphagenome2/prime_editing" / filename
            (out / filename).write_bytes(source.read_bytes())
            sources[filename] = [str(source)]
    return sources


# ---------------------------------------------------------------- profile crops

def mask_intervals(annotation: dict, cage: list[int]) -> list[tuple[int, int]]:
    return [tuple(cage)] + [tuple(x) for x in annotation["hg38_exon_union"]]


def choose_crop_constructs(root: Path, spec: dict, members: pd.DataFrame, annotation: dict) -> dict[str, list[str]]:
    crop = spec["profile_crops"]
    ve = pd.DataFrame(load_json(root / spec["observations"]["variant_effects_alleles"]))
    chosen_ve = list(crop["constructs"]["ve"])
    sub = ve[(ve.kind == "promoter")]
    lengths = sub.hg38.map(lambda x: len(x[2]) - len(x[1]))
    chosen_ve.append(sub[lengths.eq(0)].id.iloc[0])
    chosen_ve.append(sub[lengths.gt(0)].id.iloc[0])
    sw = pd.DataFrame(load_json(root / spec["observations"]["swap_seq_alleles"]))
    eligible = members[members.study.eq("swap")].groupby("allele_id").eligible.all()
    sw = sw[sw.observed & sw.id.map(eligible).fillna(False).astype(bool)].copy()
    start, end = sw.hg38.str[0], sw.hg38.str[0] + sw.hg38.str[1].str.len()
    masks = mask_intervals(annotation, [79347084, 79347852])
    overlap = [any(max(s, a) < min(e, b) for a, b in masks) for s, e in zip(start, end)]
    sw["overlap"] = overlap
    chosen_swap = sw[sw.overlap].id.head(crop["constructs"]["swap_overlapping_masks"]).tolist()
    chosen_swap += sw[~sw.overlap].id.tail(crop["constructs"]["swap_distal"]).tolist()
    return {"ve": chosen_ve, "swap": chosen_swap}


def stage_profile_crops(spec: dict, root: Path, out: Path, notes: dict) -> dict[str, list[str]]:
    annotation = load_json(REPO / "resources/reference/sequence_edits_ppif_annotation.json")
    members = pd.concat([pd.read_parquet(root / spec["member_sums"][d]) for d in DATASETS])
    chosen = choose_crop_constructs(root, spec, members, annotation)
    margin = spec["profile_crops"]["margin_bp"]
    masks = mask_intervals(annotation, [79347084, 79347852])
    lo_ref, hi_ref = min(a for a, _ in masks), max(b for _, b in masks)
    arrays, index = {}, []
    for dataset in DATASETS:
        study = dataset.split("_")[0]
        prep = prepared_dir(spec, root, dataset)
        manifest = load_json(prep / "manifest.json")
        crop_bp, width, n_bins = manifest["output_crop_bp"], manifest["bin_width"], manifest["output_bins"]
        assocs = {}
        with open(prep / "associations.jsonl") as handle:
            for line in handle:
                a = json.loads(line)
                if a["genome"] == "hg38" and a["shift"] == 0 and a["allele_id"] in chosen[study]:
                    assocs[a["allele_id"]] = a
        assert set(assocs) == set(chosen[study]), (dataset, set(chosen[study]) - set(assocs))
        run = run_dir(spec, root, dataset)
        for allele_id, a in assocs.items():
            delta = a["input_mapping"]["edit_delta"]
            start = lo_ref - a["reference_start"] - margin - abs(delta)
            end = hi_ref - a["reference_start"] + margin + abs(delta)
            lo = max(0, (start - crop_bp) // width)
            hi = min(n_bins, -(-(end - crop_bp) // width))
            for checkpoint in range(len(manifest["checkpoints"])):
                for orientation in manifest["orientations"]:
                    for role in ["reference", "alternate"]:
                        uid = a[role + "_sequence_id"]
                        path = run / "profiles" / str(checkpoint) / orientation / uid[:2] / f"{uid}.npz"
                        with np.load(path, allow_pickle=False) as data:
                            for head in manifest["tracks"]:
                                if head == "dnase":
                                    continue
                                full = data[head]
                                assert full.shape[0] == n_bins
                                # Stored reverse-complement arrays are in native
                                # (reversed) order; keep them raw.
                                if orientation == "reverse_complement":
                                    piece = full[n_bins - hi:n_bins - lo]
                                else:
                                    piece = full[lo:hi]
                                key = f"{dataset}/{checkpoint}/{orientation}/{uid}/{lo}-{hi}/{head}"
                                if key not in arrays:
                                    arrays[key] = np.ascontiguousarray(piece)
                        index.append({"dataset": dataset, "allele_id": allele_id, "edit_id": a["edit_id"],
                                      "checkpoint": checkpoint, "orientation": orientation, "role": role,
                                      "sequence_id": uid, "bin_lo": lo, "bin_hi": hi,
                                      "output_bins": n_bins, "output_crop_bp": crop_bp, "bin_width": width,
                                      "reference_start": a["reference_start"]})
            print(dataset, allele_id, flush=True)
    np.savez_compressed(out / "profile_crops.npz", **arrays)
    write_tsv(pd.DataFrame(index), out / "profile_crops_index.tsv")
    (out / "selected_constructs.json").write_text(json.dumps(chosen, indent=2) + "\n")
    notes["profile_crops.npz"] = (f"Raw float32 saved profiles (native orientation; reverse-complement arrays unreversed), "
                                  f"bins covering the CAGE window and PPIF exon union plus {margin} bp and the edit length change")
    return {"profile_crops.npz": [spec["inference_runs"]["original"] + "/<dataset>/profiles",
                                  spec["inference_runs"]["cerberus"] + "/<dataset>/profiles"],
            "profile_crops_index.tsv": [spec["prepared"] + "/<dataset>/associations.jsonl"],
            "selected_constructs.json": ["selection rule in config/release/sequence_edits.yaml"]}


DESCRIPTIONS = {
    AG2: ("prediction", "AG2 hosted ALL_FOLDS per-orientation masked sums and original API request/completion/track provenance"),
    OBS: ("observation", "PPIF sequence-edit observations: Variant-EFFECTS Table S3 rows, IGVF records and alleles; "
          "SWAP-seq edit effects, barcode-by-replicate measurements, model table and 464 construct definitions"),
    PRED: ("prediction", "Per-member (checkpoint x orientation, zero shift) reference/alternate masked sums for "
           "AlphaGenome, Cerberus, Borzoi and Enformer CAGE/RNA readouts of every construct; association records; run metadata"),
    CROPS: ("prediction", "Raw saved profiles cropped to the PPIF readout masks for a few constructs, to re-run the reduction"),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source-map", default=str(REPO / "config/release/sequence_edits.yaml"))
    parser.add_argument("--fragment", default=str(REPO / "resources/manifest_fragments/sequence_edits.tsv"))
    parser.add_argument("--data-dir", type=Path, help="Artifact output directory override")
    parser.add_argument("--package", type=Path, help="Unpacked publication package; stage AG2 sums and original API metadata")
    parser.add_argument("--profile-crops", action="store_true", help="Also stage the profile-crop artifact")
    parser.add_argument("--only", nargs="*", help="Restage only these artifact IDs")
    args = parser.parse_args()

    cfg = config.load()
    root = Path(cfg.get("research_root", REPO))
    data_dir = args.data_dir or Path(cfg["data_dir"])
    spec = yaml.safe_load(Path(args.source_map).read_text())
    fragment = Path(args.fragment)
    previous = (pd.read_csv(fragment, sep="\t", dtype=str, keep_default_na=False)
                if fragment.exists() else pd.DataFrame(columns=MANIFEST_COLUMNS))
    stages = {OBS: lambda out, notes: stage_observations(spec["observations"], root, out, notes),
              PRED: lambda out, notes: stage_predictions(spec, root, out, notes)}
    if args.package:
        stages[AG2] = lambda out, notes: stage_ag2_package(args.package, out, notes)
    if args.profile_crops or (data_dir / CROPS).exists():
        stages[CROPS] = lambda out, notes: stage_profile_crops(spec, root, out, notes)
    rows, records = [], {}
    for artifact_id, stage in stages.items():
        if args.only and artifact_id not in args.only:
            rows.extend(previous.loc[previous.artifact_id.eq(artifact_id)].to_dict("records"))
            continue
        out = data_dir / artifact_id
        out.mkdir(parents=True, exist_ok=True)
        notes: dict[str, str] = {}
        print("Staging", artifact_id, flush=True)
        sources = stage(out, notes)
        kind, description = DESCRIPTIONS[artifact_id]
        for filename, srcs in sources.items():
            path = out / filename
            source_hashes = {}
            for s in srcs:
                p = root / s
                if p.is_file():
                    source_hashes[s] = provenance.sha256(p)
            records[f"{artifact_id}/{filename}"] = {"sources": source_hashes or srcs, "selection": notes.get(filename, "all rows and columns")}
            manifest_sources = srcs
            if artifact_id == AG2:
                manifest_sources = [Path(source).relative_to(args.package.resolve()).as_posix() for source in srcs]
            rows.append(dict(artifact_id=artifact_id, version="v1", file=filename, kind=kind,
                             sha256=provenance.sha256(path), bytes=path.stat().st_size,
                             description=description, staging_source=";".join(manifest_sources),
                             release_location="UNRESOLVED"))
    rows.extend(previous.loc[~previous.artifact_id.isin(stages)].to_dict("records"))
    fragment.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=MANIFEST_COLUMNS).to_csv(fragment, sep="\t", index=False)
    record_dir = (data_dir / ".import/sequence_edits_staging" if args.data_dir
                  else Path(cfg["results_dir"]) / "sequence_edits" / "staging")
    record_dir.mkdir(parents=True, exist_ok=True)
    (record_dir / "staging_record.json").write_text(json.dumps(records, indent=2) + "\n")
    outputs = {f"{r['artifact_id']}/{r['file']}": data_dir / r["artifact_id"] / r["file"] for r in rows}
    provenance.write(record_dir, step="sequence_edits_stage_release",
                     inputs={"source_map": args.source_map},
                     outputs={**outputs, "staging_record": record_dir / "staging_record.json"},
                     parameters={"research_root": "research_root (config/local.yaml)",
                                 "profile_crops": args.profile_crops, "only": args.only},
                     code=[__file__], data_dir=data_dir)
    print(pd.DataFrame(rows)[["artifact_id", "file", "bytes"]].to_string(index=False))


if __name__ == "__main__":
    main()
