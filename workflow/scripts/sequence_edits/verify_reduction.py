#!/usr/bin/env python3
"""Re-run the profile reduction on released profile crops.

For each cropped construct, checkpoint and orientation: restore
reverse-complement profiles (reverse bins, exchange strand-paired tracks),
apply the model inverse transform (Borzoi original recipe; Cerberus
Baskerville ``untransform_preds``), integrate the reference CAGE window and
PPIF exon union with fractional native bins, aligning the alternate profile
to reference coordinates, and sum the selected tracks. Compares the result
with the released member sums.

    python verify_reduction.py --crops <release>/sequence_edits_profile_crops_v1 \
        --predictions <release>/sequence_edits_predictions_v1 \
        --observations <release>/sequence_edits_observations_v1 \
        --annotation resources/reference/sequence_edits_ppif_annotation.json \
        --config config/benchmarks/sequence_edits.yaml --out-dir results/sequence_edits/reduction_check
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance  # noqa: E402
import seqedits  # noqa: E402


def track_metadata(run: dict) -> pd.DataFrame:
    meta = pd.DataFrame(run["selected_tracks"])
    for column in ["track_index", "Unnamed: 0", "index"]:
        if column in meta:
            meta = meta.rename(columns={column: "track"})
            break
    meta["track"] = meta.track.astype(int)
    return meta


def head_transforms(model: str, head: str, tracks: list[int], meta: pd.DataFrame):
    """Reverse-complement column map and inverse transform for one output head."""
    if model == "ag":
        rows = meta[meta.output_type.eq(head)].set_index("track").loc[tracks]
        pair = {}
        for t, row in rows.iterrows():
            if row.strand == ".":
                pair[t] = t
            else:
                other = rows[(rows.track_name == row.track_name) & (rows.biosample_name == row.biosample_name)
                             & (rows.strand == ("-" if row.strand == "+" else "+"))]
                pair[t] = int(other.index[0])
        return seqedits.strand_pair_columns(tracks, pair), None
    if model == "enformer":
        return None, None
    rows = meta.set_index("track").loc[tracks]
    columns = seqedits.strand_pair_columns(tracks, rows.strand_pair.astype(int).to_dict())
    if model == "borzoi":
        scale = rows.scale.astype(float).to_numpy()
        clip_soft = rows.clip_soft.astype(float).to_numpy()
        power = np.where(rows.sum_stat.str.contains("sqrt"), 0.75, 1.0)
        return columns, lambda v: seqedits.inverse_borzoi(v, scale, clip_soft, power)
    targets = rows[[c for c in ["clip_soft", "scale", "sum_stat"] if c in rows]].copy()
    targets["scale"] = targets.scale.astype(float)
    return columns, lambda v: seqedits.inverse_cerberus(v, targets)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for name in ["crops", "predictions", "observations", "annotation", "config", "out-dir"]:
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--tolerance", type=float, default=1e-9, help="Relative tolerance")
    args = parser.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    annotation = json.loads(Path(args.annotation).read_text())
    crops_dir, pred, obs, out = map(Path, [args.crops, args.predictions, args.observations, args.out_dir])
    out.mkdir(parents=True, exist_ok=True)
    runs = json.loads((pred / "inference_runs.json").read_text())["runs"]
    index = pd.read_csv(crops_dir / "profile_crops_index.tsv", sep="\t")
    arrays = np.load(crops_dir / "profile_crops.npz")
    members = seqedits.read_table(pred / "member_sums.tsv.gz")
    assoc = pd.read_csv(pred / "associations.tsv.gz", sep="\t").set_index(["dataset", "allele_id"])
    alleles = pd.concat([
        pd.read_csv(obs / "variant_effects_alleles.tsv", sep="\t", dtype=str, keep_default_na=False)[["allele_id", "hg38_start", "hg38_ref", "hg38_alt"]],
        pd.read_csv(obs / "swap_seq_constructs.tsv", sep="\t", dtype=str, keep_default_na=False)[["allele_id", "hg38_start", "hg38_ref", "cassette"]]
        .rename(columns={"cassette": "hg38_alt"}),
    ]).drop_duplicates("allele_id").set_index("allele_id")
    tss_ref = annotation["tss"]["hg38"]
    half = (cfg["readouts"]["cage"]["interval"][2] - cfg["readouts"]["cage"]["interval"][1]) // 2

    rows = []
    for (dataset, allele_id, checkpoint, orientation), group in index.groupby(
            ["dataset", "allele_id", "checkpoint", "orientation"], sort=False):
        study, model = dataset.split("_")
        run = runs[dataset]
        meta = track_metadata(run)
        a = assoc.loc[(dataset, allele_id)]
        start = int(alleles.loc[allele_id, "hg38_start"]) - int(a.reference_start)
        ref_len, alt_len = len(alleles.loc[allele_id, "hg38_ref"]), len(alleles.loc[allele_id, "hg38_alt"])
        tss = tss_ref - int(a.reference_start)
        masks = {"cage": [(tss - half, tss + half)]}
        if model != "enformer":
            masks["rna"] = [(s - int(a.reference_start), e - int(a.reference_start)) for s, e in annotation["hg38_exon_union"]]
        sums = {}
        for role, entry in group.set_index("role").iterrows():
            lo, width = int(entry.bin_lo), int(entry.bin_width)
            crop = int(entry.output_crop_bp) + lo * width
            for readout, mask in masks.items():
                head = ("rna_seq" if readout == "rna" else "cage") if model == "ag" else "human"
                tracks = run["tracks"][head]
                values = arrays[f"{dataset}/{checkpoint}/{orientation}/{entry.sequence_id}/{lo}-{int(entry.bin_hi)}/{head}"]
                columns, inverse = head_transforms(model, head, tracks, meta)
                if orientation == "reverse_complement":
                    values = seqedits.restore_reverse_complement(values, columns)
                if inverse is not None:
                    values = inverse(values)
                if role == "alternate" and bool(a.edit_in_wrapper_input):
                    total = seqedits.aligned_integrate(values, mask, crop, width, start, ref_len, alt_len)
                else:
                    total = seqedits.integrate(values, mask, crop, width)
                selected = [tracks.index(t) for t in cfg["readouts"][readout]["tracks"][model]]
                sums[(role, readout)] = float(total[selected].sum())
        for readout in masks:
            saved = members[members.allele_id.eq(allele_id) & members.study.eq(study) & members.model.eq(model)
                            & members.checkpoint.eq(checkpoint) & members.orientation.eq(orientation)
                            & members.readout.eq(readout)]
            if len(saved) != 1:
                raise ValueError(f"No member sum for {dataset} {allele_id} {checkpoint} {orientation} {readout}")
            for role in ["reference", "alternate"]:
                expected = float(saved[role + "_sum"].iloc[0])
                got = sums[(role, readout)]
                rows.append(dict(dataset=dataset, allele_id=allele_id, checkpoint=checkpoint, orientation=orientation,
                                 readout=readout, role=role, released=expected, recomputed=got,
                                 relative_difference=abs(got - expected) / max(abs(expected), 1e-30),
                                 edit_delta=alt_len - ref_len))
    table = pd.DataFrame(rows)
    path = out / "reduction_check.tsv"
    table.to_csv(path, sep="\t", index=False)
    worst = float(table.relative_difference.max())
    summary = table.groupby(["dataset", "readout"]).relative_difference.max()
    print(summary.to_string())
    print(f"{len(table)} sums compared; max relative difference {worst:.3g}")
    provenance.write(out, step="sequence_edits_verify_reduction",
                     inputs={"profile_crops": crops_dir / "profile_crops.npz", "crop_index": crops_dir / "profile_crops_index.tsv",
                             "member_sums": pred / "member_sums.tsv.gz", "config": args.config},
                     outputs={"reduction_check": path}, parameters={"tolerance": args.tolerance, "max_relative_difference": worst},
                     code=[__file__, HERE / "seqedits.py"])
    if worst > args.tolerance:
        raise SystemExit(f"Reduction differs from released member sums: {worst}")


if __name__ == "__main__":
    main()
