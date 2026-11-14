"""Stage the CTCF-architecture release artifacts from the research workspace.

Author-side only. Reads ``research_root`` (``config/local.yaml``) and the
source map ``config/release/ctcf.yaml`` and writes ``<out>/<artifact_id>/``.
Staging selects rows, columns and array slices. It never recomputes a
scientific value; float32 arrays stay float32 (``.npz``) and text columns
use the shortest round-trip representation of the stored value.

Artifacts
---------
ctcf_car2_observed_v1
    foldes_fig5b_observed.tsv   digitized Foldes Fig. 5B experimental bars
ctcf_car2_alphagenome_v1
    sequences.tsv, edits.tsv, regions.tsv, cassettes.tsv
    rna_scores.tsv              scorer rows, track 26, Car2 exon union
    rna_exon_values.npz         1 bp track-26 values over each exon mask
    contact_scores.tsv          scorer rows, track 3, CE2 x Car2_TSS_1kb
    contact_pixels.tsv          track-3 pixels around the CE2 x TSS block
    chip_profiles.npz           track-96 128 bp CTCF ChIP profiles
    run_metadata.json
ctcf_human_alphagenome_v1
    sequences.tsv, edits.tsv, regions.tsv, cassettes.tsv
    promoter_exon_masks.tsv, promoter_transcripts.tsv
    gencode_v46_target_genes.tsv  gene/transcript/exon rows for the 10 genes
    rna_scores.tsv              promoter-exon scorer rows (tracks 119/390)
    rna_exon_values.npz         1 bp strand-matched values over each mask
    contact_pixels.tsv          track-2 pixels around each E x P block
    upstream_architecture_qc.tsv
    run_metadata.json
ctcf_cohesin_simulation_v1
    {car2,human}_parameters.json, _geometries.json, _physical_runs.tsv,
    _source_aliases.tsv, _scoring_grid.tsv, _barriers.tsv,
    _replicate_readouts.tsv, _block_summaries.parquet, run_metadata.json

Usage::

    python workflow/scripts/release/stage_ctcf.py --out results/release
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))
from common import config as smb_config, provenance  # noqa: E402

PIXEL_MARGIN = 2  # extra bins staged on each side of the E x P block
FLANK_BP = 30  # bases staged on each side of an inserted cassette


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def read_fasta(path: Path, wanted: set[str]) -> dict[str, str]:
    records, name, chunks = {}, None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name in wanted:
                    records[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name in wanted:
        records[name] = "".join(chunks)
    missing = wanted - set(records)
    if missing:
        raise ValueError(f"FASTA {path} lacks records {sorted(missing)}")
    return records


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)


def float64_column(values) -> list[float]:
    """Exact float64 copies of float32 values (text round-trips exactly)."""
    return [float(v) for v in np.asarray(values)]


def bins(start: int, end: int, size: int) -> tuple[int, int]:
    return start // size, math.ceil(end / size)


def cassette_rows(records, edits, sequences):
    rows = []
    inserts = edits.loc[edits.edit_id.str.startswith("insert_")]
    for edit in inserts.itertuples(index=False):
        sequence = records[edit.sequence_id]
        start, end = int(edit.sequence_start), int(edit.sequence_end)
        block = sequence[start:end]
        if len(block) != int(edit.alt_length) or sha256_text(block) != edit.alt_sha256:
            raise ValueError(f"Inserted block mismatch: {edit.sequence_id} {edit.edit_id}")
        rows.append(dict(
            sequence_id=edit.sequence_id, condition=edit.condition, edit_id=edit.edit_id,
            sequence_start=start, sequence_end=end, alt_length=int(edit.alt_length),
            alt_sha256=edit.alt_sha256, alt_sha256_verified=True,
            inserted_sequence=block,
            left_flank=sequence[max(0, start - FLANK_BP):start],
            right_flank=sequence[end:end + FLANK_BP],
        ))
    return pd.DataFrame(rows)


def verify_hashes(records, sequences):
    for row in sequences.itertuples(index=False):
        if sha256_text(records[row.sequence_id]) != row.sequence_sha256:
            raise ValueError(f"Sequence hash mismatch: {row.sequence_id}")
        if len(records[row.sequence_id]) != 1048576:
            raise ValueError(f"Unexpected sequence length: {row.sequence_id}")


def pixel_rows(matrix, sequence_id, row_bins, col_bins, n_bins):
    lo_r = max(0, min(a for a, _ in row_bins) - PIXEL_MARGIN)
    hi_r = min(n_bins, max(b for _, b in row_bins) + PIXEL_MARGIN)
    lo_c = max(0, min(a for a, _ in col_bins) - PIXEL_MARGIN)
    hi_c = min(n_bins, max(b for _, b in col_bins) + PIXEL_MARGIN)
    block = matrix[lo_r:hi_r, lo_c:hi_c]
    rr, cc = np.meshgrid(np.arange(lo_r, hi_r), np.arange(lo_c, hi_c), indexing="ij")
    return pd.DataFrame(dict(
        sequence_id=sequence_id, row_bin=rr.ravel(), col_bin=cc.ravel(),
        value=float64_column(block.ravel()),
    ))



def alternate_rows(records, edits):
    rows = {}
    for row in edits.itertuples(index=False):
        if not int(row.alt_length):
            continue
        sequence = records[row.sequence_id][int(row.sequence_start):int(row.sequence_end)]
        if len(sequence) != int(row.alt_length) or sha256_text(sequence) != row.alt_sha256:
            raise ValueError(f"Alternate sequence checksum differs: {row.sequence_id}/{row.edit_id}")
        if row.alt_sha256 in rows and rows[row.alt_sha256] != sequence:
            raise ValueError("Alternate hash collision")
        rows[row.alt_sha256] = sequence
    return pd.DataFrame([dict(alt_sha256=k, alternate_sequence=v) for k,v in sorted(rows.items())])

def stage_observed(cfg, root, out, record):
    spec = cfg["car2_observed"]
    target = out / spec["artifact_id"]
    target.mkdir(parents=True, exist_ok=True)
    source = root / spec["digitized"]
    shutil.copyfile(source, target / "foldes_fig5b_observed.tsv")
    record[spec["artifact_id"]] = {"foldes_fig5b_observed.tsv": {
        "source": spec["digitized"], "sha256": sha256_file(source), "selection": "verbatim copy"}}


def stage_car2(cfg, root, out, record, upstream):
    spec = cfg["car2_alphagenome"]
    base = root / spec["root"]
    target = out / spec["artifact_id"]
    target.mkdir(parents=True, exist_ok=True)
    conditions = list(spec["conditions"])
    sequences = pd.read_csv(base / spec["build"] / "sequence_manifest.tsv", sep="\t")
    sequences = sequences.loc[sequences.condition.isin(conditions + ["native"])].copy()
    if len(sequences) != 9:
        raise ValueError("Expected nine Car2 sequences")
    ids = set(sequences.sequence_id)
    records = read_fasta(base / spec["fasta"], ids)
    verify_hashes(records, sequences)
    edits = pd.read_csv(base / spec["build"] / "edit_manifest.tsv", sep="\t")
    edits = edits.loc[edits.sequence_id.isin(ids)].copy()
    regions = pd.read_csv(base / spec["build"] / "region_manifest.tsv", sep="\t")
    regions = regions.loc[regions.sequence_id.isin(ids)].copy()
    cassettes = cassette_rows(records, edits, sequences)
    write_tsv(alternate_rows(records, edits), target / "alternate_sequences.tsv")
    write_tsv(sequences.drop(columns=["fasta_path"]).assign(sequence_sha256_verified=True),
              target / "sequences.tsv")
    write_tsv(edits, target / "edits.tsv")
    write_tsv(regions, target / "regions.tsv")
    write_tsv(cassettes, target / "cassettes.tsv")

    scores = pd.read_parquet(base / spec["rna_scores"])
    rna = scores.loc[scores["head"].eq("rna_seq") & scores.track_index.eq(spec["rna_track"])
                     & scores.region_name.eq(spec["rna_region"]) & scores.resolution.eq(1)
                     & scores.sequence_id.isin(ids)].drop(columns=["fasta_path"])
    if len(rna) != 9:
        raise ValueError("Expected nine Car2 RNA score rows")
    arrays = {}
    for row in rna.itertuples(index=False):
        intervals = json.loads(row.region_intervals_0based)
        with np.load(base / spec["rna_profiles"] / f"{row.sequence_id}.npz") as payload:
            values = payload[f"rna_seq__{spec['rna_track']}"]
        arrays[row.sequence_id] = np.concatenate([values[a:b] for a, b in intervals])
        if arrays[row.sequence_id].dtype != np.float32 or len(arrays[row.sequence_id]) != row.region_bp:
            raise ValueError(f"Unexpected exon values: {row.sequence_id}")
    write_tsv(rna, target / "rna_scores.tsv")
    np.savez_compressed(target / "rna_exon_values.npz", **arrays)

    with np.load(base / spec["chip_profiles"] / "Car2_deltaCE1.npz") as payload:
        key = f"chip_tf__{spec['chip_track']}"
        if key not in payload.files:
            raise ValueError("ChIP track missing")
    chip = {}
    for sequence_id in sorted(ids):
        with np.load(base / spec["chip_profiles"] / f"{sequence_id}.npz") as payload:
            chip[sequence_id] = payload[key].copy()
    np.savez_compressed(target / "chip_profiles.npz", **chip)

    contact = pd.read_parquet(base / spec["contact_scores"])
    a, b = spec["contact_regions"]
    pair = ((contact.region_a.eq(a) & contact.region_b.eq(b))
            | (contact.region_a.eq(b) & contact.region_b.eq(a)))
    contact = contact.loc[pair & contact.track_index.eq(spec["contact_track"])
                          & contact.sequence_id.isin(ids)].drop(columns=["fasta_path"])
    if len(contact) != 9:
        raise ValueError("Expected nine Car2 contact rows")
    pixels, symmetry = [], {}
    for row in contact.itertuples(index=False):
        with np.load(base / spec["contact_matrices"] / f"{row.sequence_id}.npz") as payload:
            matrix = payload[f"contact_maps__{spec['contact_track']}"]
        symmetry[row.sequence_id] = float(np.abs(matrix - matrix.T).max())
        pixels.append(pixel_rows(matrix, row.sequence_id,
                                 json.loads(row.region_a_contact_bin_intervals),
                                 json.loads(row.region_b_contact_bin_intervals), matrix.shape[0]))
    write_tsv(contact, target / "contact_scores.tsv")
    write_tsv(pd.concat(pixels, ignore_index=True), target / "contact_pixels.tsv")

    runs = {name: json.loads((base / spec[name]).read_text())
            for name in ["rna_run", "chip_run", "contact_run"]}
    meta = {
        "assembly": "mm10",
        "build_metadata": json.loads((base / spec["build"] / "run_metadata.json").read_text()),
        "source_manifest": pd.read_csv(base / spec["build"] / "source_manifest.tsv", sep="\t")
        .drop(columns=["source_file"]).to_dict(orient="records"),
        "scorer_runs": {k: {key: v for key, v in run.items() if key != "sequence_ids"}
                        for k, run in runs.items()},
        "contact_matrix_max_asymmetry": symmetry,
        "pixel_margin_bins": PIXEL_MARGIN,
        "selection": "Eight Foldes Fig. 5B architectures plus the unedited native window",
        "upstream_code_sha256": upstream,
    }
    (target / "run_metadata.json").write_text(json.dumps(meta, indent=2, default=str) + "\n")
    record[spec["artifact_id"]] = {"root": spec["root"]}


def stage_human(cfg, root, out, record, upstream):
    spec = cfg["human_alphagenome"]
    base = root / spec["root"]
    exons_root = root / spec["promoter_exons"]
    target = out / spec["artifact_id"]
    target.mkdir(parents=True, exist_ok=True)
    seq_frames, edit_frames, region_frames, cassette_frames = [], [], [], []
    rna_frames, pixel_frames, arrays, symmetry = [], [], {}, {}
    alternate_frames = []
    rna_exons = {}
    for background, conditions in spec["conditions"].items():
        for locus in spec["loci"]:
            locus_id = f"k562_lr_{locus}"
            build = base / background / locus_id / "build_1Mb"
            sequences = pd.read_csv(build / "sequence_manifest.tsv", sep="\t")
            sequences = sequences.loc[sequences.condition.isin(conditions)].copy()
            if len(sequences) != 8:
                raise ValueError(f"Expected eight sequences: {background} {locus_id}")
            ids = set(sequences.sequence_id)
            records = read_fasta(build / "explicit_sequences.fa", ids)
            verify_hashes(records, sequences)
            edits = pd.read_csv(build / "edit_manifest.tsv", sep="\t")
            edits = edits.loc[edits.sequence_id.isin(ids)]
            regions = pd.read_csv(build / "region_manifest.tsv", sep="\t")
            regions = regions.loc[regions.sequence_id.isin(ids)]
            # The manifest 'background' column is a builder label ('native' or
            # 'E1'); release_background names the released batch.
            seq_frames.append(sequences.drop(columns=["fasta_path", "legacy_manifest"])
                              .assign(release_background=background))
            edit_frames.append(edits)
            alternate_frames.append(alternate_rows(records, edits))
            region_frames.append(regions)
            cassette_frames.append(cassette_rows(records, edits, sequences)
                                   .assign(locus_id=locus_id, background=background))

            scores = pd.read_parquet(exons_root / background / locus_id / "scores_1Mb_1bp.parquet")
            scores = scores.loc[scores.region_name.eq("target_promoter_exon_union")
                                & scores.sequence_id.isin(ids)]
            if len(scores) != 8 or scores.track_index.nunique() != 1:
                raise ValueError(f"Unexpected promoter-exon rows: {background} {locus_id}")
            track = int(scores.track_index.iloc[0])
            for row in scores.itertuples(index=False):
                intervals = json.loads(row.region_intervals_0based)
                profile = base / background / locus_id / "profiles_1Mb_1bp" / f"{row.sequence_id}.npz"
                with np.load(profile) as payload:
                    values = payload[f"rna_seq__{track}"]
                arrays[row.sequence_id] = np.concatenate([values[a:b] for a, b in intervals])
                if len(arrays[row.sequence_id]) != row.region_bp:
                    raise ValueError(f"Mask length mismatch: {row.sequence_id}")
            keep = [c for c in scores.columns if c not in ("fasta_path", "source_profile")]
            rna_frames.append(scores[keep].assign(locus_id=locus_id, release_background=background))

            size = 2048
            for sequence in sequences.itertuples(index=False):
                sub = regions.loc[regions.sequence_id.eq(sequence.sequence_id)]
                enhancer = sub.loc[sub.region_name.isin(["target_enhancer_domain"])
                                   | sub.region_name.str.startswith("target_enhancer_E")]
                promoter = sub.loc[sub.region_name.eq("target_promoter_1kb")]
                if enhancer.empty or promoter.empty:
                    raise ValueError(f"Missing E/P regions: {sequence.sequence_id}")
                matrix_path = (base / background / locus_id / "contact/matrices_1Mb_contact_maps"
                               / f"{sequence.sequence_id}.npz")
                with np.load(matrix_path) as payload:
                    matrix = payload[f"contact_maps__{spec['contact_track']}"]
                symmetry[sequence.sequence_id] = float(np.abs(matrix - matrix.T).max())
                pixel_frames.append(pixel_rows(
                    matrix, sequence.sequence_id,
                    [bins(int(r.start), int(r.end), size) for r in enhancer.itertuples()],
                    [bins(int(r.start), int(r.end), size) for r in promoter.itertuples()],
                    matrix.shape[0]))
            print(f"staged {background} {locus_id}", flush=True)

    sequences = pd.concat(seq_frames, ignore_index=True)
    if len(sequences) != 160 or sequences.sequence_id.duplicated().any():
        raise ValueError("Expected 160 unique human sequences")
    write_tsv(sequences.assign(sequence_sha256_verified=True), target / "sequences.tsv")
    write_tsv(pd.concat(edit_frames, ignore_index=True), target / "edits.tsv")
    write_tsv(pd.concat(region_frames, ignore_index=True), target / "regions.tsv")
    write_tsv(pd.concat(cassette_frames, ignore_index=True), target / "cassettes.tsv")
    write_tsv(pd.concat(alternate_frames, ignore_index=True).drop_duplicates("alt_sha256"), target / "alternate_sequences.tsv")
    write_tsv(pd.concat(rna_frames, ignore_index=True), target / "rna_scores.tsv")
    np.savez_compressed(target / "rna_exon_values.npz", **arrays)
    write_tsv(pd.concat(pixel_frames, ignore_index=True), target / "contact_pixels.tsv")
    for name, out_name in [("region_manifest.tsv", "promoter_exon_masks.tsv"),
                           ("promoter_transcripts.tsv", "promoter_transcripts.tsv")]:
        shutil.copyfile(exons_root / name, target / out_name)
    annotation = pd.read_parquet(root / spec["annotation"], filters=[("gene_name", "in", spec["genes"])])
    annotation = annotation.loc[annotation.Feature.isin(["gene", "transcript", "exon"]),
                                ["Chromosome", "Feature", "Start", "End", "Strand", "gene_id",
                                 "gene_name", "gene_type", "transcript_id", "transcript_type",
                                 "transcript_name", "tag", "exon_number"]]
    write_tsv(annotation, target / "gencode_v46_target_genes.tsv")
    qc = pd.read_csv(base / "qc/ctcf_architecture.tsv", sep="\t")
    write_tsv(qc.loc[qc.sequence_id.isin(sequences.sequence_id)], target / "upstream_architecture_qc.tsv")
    run_jsons = {}
    for background in spec["conditions"]:
        for locus in spec["loci"]:
            folder = base / background / f"k562_lr_{locus}"
            for name, path in [("rna", folder / "scores_1Mb_1bp.run.json"),
                               ("contact", folder / "contact/scores_1Mb_contact_maps.run.json")]:
                run = json.loads(path.read_text())
                run_jsons[f"{background}/k562_lr_{locus}/{name}"] = {
                    k: v for k, v in run.items() if k != "sequence_ids"}
    frozen = json.loads((base / "inputs/frozen_experiment.json").read_text())
    validation = json.loads((base / "qc/architecture_validation.json").read_text())
    exon_manifest = json.loads((exons_root / "manifest.json").read_text())
    meta = {
        "assembly": "hg38",
        "annotation": {"name": "GENCODE v46", "path": spec["annotation"],
                       "sha256": exon_manifest["input_sha256"].get(
                           str(root / spec["annotation"]), None)},
        "model": frozen["model"], "track_metadata": frozen["metadata"],
        "scorer_runs": run_jsons,
        "upstream_architecture_validation": {k: v for k, v in validation.items()
                                             if k != "sequence_sha256"},
        "promoter_exon_reaggregation": {k: v for k, v in exon_manifest.items()
                                        if k not in ("input_sha256", "output_sha256")},
        "contact_matrix_max_asymmetry": symmetry,
        "pixel_margin_bins": PIXEL_MARGIN,
        "selection": "160 sequences: 10 loci x {native, scrubbed} x 8 architectures",
        "upstream_code_sha256": upstream,
    }
    (target / "run_metadata.json").write_text(json.dumps(meta, indent=2, default=str) + "\n")
    record[spec["artifact_id"]] = {"root": spec["root"], "promoter_exons": spec["promoter_exons"]}


def stage_simulation(cfg, root, out, record, upstream):
    spec = cfg["simulation"]
    target = out / spec["artifact_id"]
    target.mkdir(parents=True, exist_ok=True)
    sources = {}
    for prefix, run_root in [("car2", root / spec["car2_root"]), ("human", root / spec["human_root"])]:
        geometries = json.loads((run_root / "inputs/geometries.json").read_text())
        if prefix == "car2":
            geometries = [g for g in geometries if g["locus_id"] == "car2"]
            parameters = json.loads((root / spec["car2_parameters"]).read_text())
        else:
            parameters = json.loads((run_root / "inputs/parameters.json").read_text())
        keep = {g["geometry_id"] for g in geometries}
        (target / f"{prefix}_geometries.json").write_text(json.dumps(geometries, indent=2) + "\n")
        (target / f"{prefix}_parameters.json").write_text(json.dumps(parameters, indent=2, sort_keys=True) + "\n")
        for name in ["physical_runs.tsv", "source_aliases.tsv", "barriers.tsv"]:
            frame = pd.read_csv(run_root / "inputs" / name, sep="\t", dtype=str, keep_default_na=False)
            write_tsv(frame.loc[frame.geometry_id.isin(keep)], target / f"{prefix}_{name}")
        shutil.copyfile(run_root / "inputs/scoring_grid.tsv", target / f"{prefix}_scoring_grid.tsv")
        readouts = pd.read_csv(run_root / "production/replicate_readouts.tsv", sep="\t",
                               dtype=str, keep_default_na=False)
        write_tsv(readouts.loc[readouts.geometry_id.isin(keep)], target / f"{prefix}_replicate_readouts.tsv")
        blocks = pd.read_parquet(run_root / "production/block_summaries.parquet")
        blocks.loc[blocks.geometry_id.isin(keep)].to_parquet(
            target / f"{prefix}_block_summaries.parquet", index=False)
        sources[prefix] = {
            "root": str(run_root.relative_to(root)),
            "replicate_readouts_sha256": sha256_file(run_root / "production/replicate_readouts.tsv"),
            "geometries_sha256": sha256_file(run_root / "inputs/geometries.json"),
            "geometries_selected": len(geometries),
        }
    engine = root / spec["engine_dir"]
    meta = {
        "sources": sources,
        "engine_sha256": {name: sha256_file(engine / name) for name in [
            "cohesin_engine.pyx", "vendor/lefs_cython/simple.pyx", "common.py", "run_panel.py",
            "check_outputs.py", "cohesin_engine.cpython-312-x86_64-linux-gnu.so"]},
        "upstream_revision": (engine / "vendor/UPSTREAM_REVISION").read_text().strip(),
        "selection": "Car2 geometries from the first run; all corrected inward human geometries",
        "upstream_code_sha256": upstream,
    }
    (target / "run_metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    record[spec["artifact_id"]] = sources



def stage_references(cfg, root):
    """Freeze selected figure tables solely for downstream comparison."""
    records = []
    for destination, source in cfg.get("figure_references", {}).items():
        path, target = root / source, REPO / destination
        target.parent.mkdir(parents=True, exist_ok=True)
        if path.suffix == ".npz":
            with np.load(path) as payload:
                np.savez_compressed(target, **{k: payload[k] for k in
                    ["values", "raw_values", "aligned_values", "edges_kb", "conditions"]})
            selection = "Selected named arrays; values and dtypes unchanged"
        else:
            frame = pd.read_csv(path, sep="\t")
            frame = frame.drop(columns=[c for c in frame if c.endswith(("_file", "_source", "_path"))])
            write_tsv(frame, target)
            selection = "All rows; path-bearing source columns removed; scientific values unchanged"
        records.append(dict(file=destination, staging_source=source,
                            source_sha256=sha256_file(path), sha256=sha256_file(target),
                            selection=selection))
    target = REPO / "figures/supplementary/figure_s4/source_data/reference_manifest.json"
    target.write_text(json.dumps(records, indent=2) + "\n")


def write_manifest(cfg, out):
    rows = []
    for section, spec in cfg.items():
        if not isinstance(spec, dict) or "artifact_id" not in spec:
            continue
        directory = out / spec["artifact_id"]
        if not directory.exists():
            continue
        source = spec.get("root", spec.get("digitized", spec.get("human_root", "UNRESOLVED")))
        for path in sorted(directory.iterdir()):
            if not path.is_file():
                continue
            kind = ("observation" if section == "car2_observed" else
                    "intermediate" if section == "simulation" else "prediction")
            if path.suffix == ".json" or path.name in {
                "alternate_sequences.tsv", "cassettes.tsv", "edits.tsv", "regions.tsv",
                "sequences.tsv", "promoter_exon_masks.tsv", "promoter_transcripts.tsv",
                "gencode_v46_target_genes.tsv", "upstream_architecture_qc.tsv"}:
                kind = "reference"
            rows.append(dict(artifact_id=spec["artifact_id"],version=1,file=path.name,
                             kind=kind,sha256=sha256_file(path),bytes=path.stat().st_size,
                             description=f"CTCF {section}: {path.name}",staging_source=source,
                             release_location="UNRESOLVED"))
    fragment = REPO / "resources/manifest_fragments/ctcf.tsv"
    write_tsv(pd.DataFrame(rows), fragment)

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--source-map", type=Path, default=REPO / "config/release/ctcf.yaml")
    parser.add_argument("--out", type=Path, default=None, help="release directory (default: data_dir)")
    parser.add_argument("--only", nargs="+", choices=["observed", "car2", "human", "simulation", "references"])
    args = parser.parse_args(argv)
    cfg_all = smb_config.load()
    root = Path(cfg_all["research_root"])
    out = args.out or Path(cfg_all["data_dir"])
    cfg = yaml.safe_load(args.source_map.read_text())
    upstream = {p: sha256_file(root / p) for p in cfg["upstream_code"] if (root / p).exists()}
    record = {}
    steps = args.only or ["observed", "car2", "human", "simulation"]
    if "observed" in steps:
        stage_observed(cfg, root, out, record)
    if "car2" in steps:
        stage_car2(cfg, root, out, record, upstream)
    if "human" in steps:
        stage_human(cfg, root, out, record, upstream)
    if "simulation" in steps:
        stage_simulation(cfg, root, out, record, upstream)
    if "references" in steps:
        stage_references(cfg, root)
    write_manifest(cfg, out)
    staged = {f"{spec['artifact_id']}/{path.name}": path
              for spec in cfg.values() if isinstance(spec, dict) and "artifact_id" in spec
              for path in (out / spec["artifact_id"]).glob("*") if path.is_file()}
    staged["manifest_fragment"] = REPO / "resources/manifest_fragments/ctcf.tsv"
    staging_dir = Path(cfg_all["results_dir"]) / "ctcf/staging"
    staging_dir.mkdir(parents=True, exist_ok=True)
    provenance.write(staging_dir, step="ctcf_stage_release",
                     inputs={"source_map": args.source_map}, outputs=staged,
                     parameters={"selected_steps": steps, "sources": record},
                     code=[__file__], data_dir=out,
                     notes="Author-side staging only; scientific values are unchanged. Per-run source metadata retains historical checksums.")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
