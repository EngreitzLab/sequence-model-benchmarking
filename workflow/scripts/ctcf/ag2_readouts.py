"""Recompute S5m-q from deposited AG2 exon sums and linear O/E pixels."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance
from ctcf import ctcf_core as core


def contact_statistics(values):
    pixels = np.asarray(values, dtype=np.float64)
    if not np.isfinite(pixels).all() or not (pixels > 0).all():
        raise ValueError("AG2 contact pixels must be positive finite linear O/E")
    return float(np.log(pixels).mean()), float(pixels.mean())


def normalize_rna(raw, human=False, cfg=None):
    d = raw.copy()
    cfg = cfg or {}
    if not d.sequence_id.is_unique or not d.imputation_mode.eq("observed").all():
        raise ValueError("Expected unique observed RNA predictions")
    if not d['head'].eq('rna_seq').all() or not d.resolution.eq(1).all():
        raise ValueError("Expected one-base RNA predictions")
    if human:
        expected_track = d.gene_strand.map(cfg.get("human", {}).get("rna", {}).get("tracks_by_strand", {"+": 119, "-": 390}))
        if not d.track_index.eq(expected_track).all():
            raise ValueError("Human RNA is not strand matched")
        conditions = core.HUMAN_CONDITIONS["Native"]
        lookup = dict(zip(conditions, core.ARCH_ORDER))
        d["architecture"] = d.condition.map(lookup)
        d["series"] = d["background"] = "Native"
        baseline = cfg.get("human", {}).get("backgrounds", {}).get("Native", {}).get("baseline_condition", "native")
        d["baseline_condition"] = baseline
        d["baseline_sequence_id"] = d.locus_id + "__" + baseline
    else:
        rna_cfg = cfg.get("car2", {}).get("rna", {})
        if not d.track_index.eq(rna_cfg.get("track_index", 26)).all() or not d.region_name.eq(rna_cfg.get("region", "Car2_exon_union")).all():
            raise ValueError("Expected Car2 track 26 exon-union sums")
        d["architecture"] = d.condition.map(dict(zip(core.CAR2_CONDITIONS, core.ARCH_ORDER)))
        baseline = cfg.get("car2", {}).get("baseline_condition", "deltaCE1")
        d["baseline_condition"] = baseline
        d["baseline_sequence_id"] = "Car2_" + baseline
    if d.architecture.isna().any():
        raise ValueError("Unrecognized cassette condition")
    d["raw_value"] = d.score_sum.astype(float)
    d["baseline_value"] = d.baseline_sequence_id.map(d.set_index("sequence_id").raw_value)
    if not np.isfinite(d.raw_value).all() or not d.baseline_value.gt(0).all():
        raise ValueError("Invalid RNA sums or baseline")
    d["plot_value"] = d.raw_value / d.baseline_value
    return d


def contacts(pixels, frame, run, condition, bin_bp=2048, scale="linear_OE"):
    selected = pixels.loc[pixels.run.eq(run) & pixels.condition.eq(condition)]
    if not selected.scale.eq(scale).all() or not selected.bin_width_bp.eq(bin_bp).all():
        raise ValueError("AG2 contact scale or resolution mismatch")
    if selected.duplicated(["sequence_id", "row_bin", "column_bin"]).any():
        raise ValueError("Duplicate selected contact pixels")
    groups = selected.groupby("sequence_id", sort=False)
    if set(groups.groups) != set(frame.sequence_id):
        raise ValueError("Contact/RNA sequence IDs differ")
    records = []
    for sid, group in groups:
        log_mean, mean = contact_statistics(group.value)
        records.append(dict(sequence_id=sid, raw_value=log_mean, linear_enrichment_value=mean,
                            contact_pixels=len(group)))
    keep = [c for c in ["series", "background", "locus_id", "gene", "architecture", "condition",
                       "sequence_id", "sequence_sha256", "baseline_condition", "baseline_sequence_id"] if c in frame]
    d = frame[keep].merge(pd.DataFrame(records), on="sequence_id", validate="one_to_one")
    by = d.set_index("sequence_id")
    d["baseline_value"] = d.baseline_sequence_id.map(by.raw_value)
    d["linear_enrichment_baseline"] = d.baseline_sequence_id.map(by.linear_enrichment_value)
    d["log_enrichment_change"] = d.raw_value - d.baseline_value
    d["geometric_mean_fold_change"] = np.exp(d.log_enrichment_change)
    d["plot_value"] = (d.geometric_mean_fold_change if run == "car2" else
                       d.linear_enrichment_value / d.linear_enrichment_baseline)
    d["contact_biosample"] = {"es_e14": "ES-E14 (imputed)", "hct116": "HCT116", "k562": "K562"}[condition]
    d["contact_scale"] = "linear_OE"
    return d



def verify_geometry(pixels, regions, sequences, run, names, bin_bp=2048):
    """Require every expected interval-overlap pixel and matching DNA hashes."""
    manifest = sequences.set_index("sequence_id")
    for sid, group in pixels.loc[pixels.run.eq(run)].groupby("sequence_id"):
        if sid not in manifest.index:
            raise ValueError(f"Contact sequence absent from preparation manifest: {sid}")
        sub = regions.loc[regions.sequence_id.eq(sid)]
        bins = []
        for name in names:
            selected = sub.loc[sub.region_name.eq(name)]
            if selected.empty:
                raise ValueError(f"Contact region absent: {sid} {name}")
            bins.append([core.overlapped_bins(int(r.start), int(r.end), bin_bp) for r in selected.itertuples()])
        expected = {(i,j) for a,b in bins[0] for c,d in bins[1]
                    for i in range(a,b) for j in range(c,d)}
        for _, cell in group.groupby("condition"):
            actual = set(cell[["row_bin", "column_bin"]].itertuples(index=False, name=None))
            if actual != expected:
                raise ValueError(f"Selected contact pixels differ from interval overlap: {sid}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input-dir", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[3] / "config/benchmarks/ctcf.yaml")
    a = p.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    cfg = yaml.safe_load(a.config.read_text())
    ag2 = cfg["alphagenome2"]
    if ag2["contact_scale"] != "linear_OE":
        raise ValueError("AG2 inputs require linear O/E contact scale")
    inputs = {n: a.input_dir / f"{n}.parquet" for n in ["car2_rna_exon_sums", "human_rna_exon_sums", "contact_pixels"]}
    raw = {n: pd.read_parquet(path) for n, path in inputs.items()}
    for prefix, raw_name, run, names in [
        ("car2", "car2_rna_exon_sums", "car2", ["CE2", "Car2_TSS_1kb"]),
        ("ten_loci", "human_rna_exon_sums", "ten_loci", ["target_enhancer_domain", "target_promoter_1kb"])]:
        inputs[f"{prefix}_regions"] = a.input_dir / f"{prefix}_region_manifest.parquet"
        inputs[f"{prefix}_sequences"] = a.input_dir / f"{prefix}_sequence_manifest.parquet"
        regions, sequences = [pd.read_parquet(inputs[f"{prefix}_{key}"]) for key in ["regions", "sequences"]]
        verify_geometry(raw["contact_pixels"], regions, sequences, run, names,
                        cfg["car2" if prefix == "car2" else "human"]["contact"]["bin_bp"])
        scores = raw[raw_name]
        expected_hash = scores.sequence_id.map(sequences.set_index("sequence_id").sequence_sha256)
        if not scores.sequence_sha256.eq(expected_hash).all():
            raise ValueError(f"RNA prediction/manifest sequence hash mismatch: {prefix}")
        if not scores.model.eq(ag2["model"]).all() or not scores.model_version.eq(ag2["model_version"]).all():
            raise ValueError("Unexpected AG2 model/version")
    car = normalize_rna(raw["car2_rna_exon_sums"], cfg=cfg)
    human = normalize_rna(raw["human_rna_exon_sums"], human=True, cfg=cfg)
    tables = dict(car2_rna=car, car2_contact=contacts(raw["contact_pixels"], car, "car2", ag2["car2_contact_condition"],
                                                cfg["car2"]["contact"]["bin_bp"], ag2["contact_scale"]),
                  ag2_native=human)
    for cell in ag2["human_contact_conditions"]:
        tables[f"ag2_{cell}_native"] = contacts(raw["contact_pixels"], human, "ten_loci", cell,
                                                   cfg["human"]["contact"]["bin_bp"], ag2["contact_scale"])
    for name, expected in [("car2_rna", 8), ("car2_contact", 8), ("ag2_native", 80),
                           ("ag2_hct116_native", 80), ("ag2_k562_native", 80)]:
        d = tables[name]
        if len(d) != expected or not d.loc[d.architecture.eq("baseline"), "plot_value"].eq(1).all():
            raise ValueError(f"Invalid cassette cohort: {name}")
    tables["native_summary"] = pd.concat([
        core.summarize_loci(tables[name], "plot_value", ["series", "architecture"]).assign(
            model=name.removesuffix("_native"), readout="rna_ratio" if name == "ag2_native" else "contact_fold_change")
        for name in ["ag2_native", "ag2_hct116_native", "ag2_k562_native"]], ignore_index=True)
    inputs["benchmark_config"] = a.config
    outputs = {}
    for name, d in tables.items():
        outputs[name] = a.out_dir / f"{name}.tsv"
        d.to_csv(outputs[name], sep="\t", index=False)
    provenance.write(a.out_dir, step="ag2_cassette_readouts", inputs=inputs, outputs=outputs,
                     parameters={"human_contact": "arithmetic mean linear O/E ratio", "car2_contact": "geometric mean ratio",
                                 "car2_track_caveat": "AG2 imputed ES-E14 versus AG1 mESC; model and track confounded"},
                     code=[__file__, core.__file__])


if __name__ == "__main__":
    main()
