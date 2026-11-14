"""Car2 CTCF ChIP-seq difference profiles for Supplementary Figure 4a.

AlphaGenome mouse track 96 (CTCF ChIP-seq, E14TG2a.4 ES cells, 128 bp) for
the eight Car2 architectures. Each profile is mapped onto the common
P_E_I58 allele through the edit manifests (interpolated at common bin
centers; inserted DNA absent from a source allele takes the source value at
the insertion junction) and the deltaCE1 profile is subtracted. Signed
differences are retained; deltaCE1 minus itself is exactly zero.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance  # noqa: E402
from ctcf import ctcf_core as core  # noqa: E402

COMMON = "P_E_I58"
TRACK = 96


def build(car2_dir: Path):
    manifest = pd.read_csv(car2_dir / "sequences.tsv", sep="\t")
    regions = pd.read_csv(car2_dir / "regions.tsv", sep="\t")
    edits = pd.read_csv(car2_dir / "edits.tsv", sep="\t")
    profiles, summaries = [], []
    with np.load(car2_dir / "chip_profiles.npz") as payload:
        for number, condition in enumerate(core.CAR2_CONDITIONS, 1):
            row = manifest.loc[manifest.condition.eq(condition)].iloc[0]
            tss = regions.loc[regions.sequence_id.eq(row.sequence_id)
                              & regions.region_name.eq("Car2_TSS_1kb"), ["start", "end"]]
            if len(tss) != 1:
                raise ValueError(f"Expected one TSS interval: {condition}")
            values = payload[row.sequence_id].copy()
            if values.shape != (8192,) or not np.isfinite(values).all() or (values < 0).any():
                raise ValueError(f"Unexpected ChIP profile: {condition}")
            profiles.append(dict(number=number, condition=condition, sequence_id=row.sequence_id,
                                 sequence_sha256=row.sequence_sha256, values=values,
                                 tss=float(tss.to_numpy().mean())))
    common = manifest.loc[manifest.condition.eq(COMMON)].iloc[0]
    common_edits = edits.loc[edits.sequence_id.eq(common.sequence_id)]
    common_tss = next(p["tss"] for p in profiles if p["condition"] == COMMON)
    edges = (np.arange(8193) * 128 - common_tss) / 1000
    aligned = {}
    for p in profiles:
        source = manifest.loc[manifest.sequence_id.eq(p["sequence_id"])].iloc[0]
        source_edits = edits.loc[edits.sequence_id.eq(p["sequence_id"])]
        aligned[p["condition"]] = core.align_car2_profile(common, common_edits, source, source_edits, p["values"])
    np.testing.assert_array_equal(aligned[COMMON], next(p["values"] for p in profiles if p["condition"] == COMMON))
    baseline = aligned[core.CAR2_BASELINE]
    common_regions = regions.loc[regions.sequence_id.eq(common.sequence_id)]
    enhancer = common_regions.loc[common_regions.region_name.eq("CE2")].iloc[0]
    enhancer_kb = [(float(enhancer.start) - common_tss) / 1000, (float(enhancer.end) - common_tss) / 1000]
    sites = []
    for p in profiles:
        present = set(edits.loc[edits.sequence_id.eq(p["sequence_id"]), "edit_id"])
        for edit in common_edits.itertuples(index=False):
            if not edit.edit_id.startswith("insert_") or edit.edit_id not in present:
                continue
            sites.append(dict(number=p["number"], condition=p["condition"],
                              slot="I" if edit.edit_id == "insert_I58" else edit.edit_id[-1],
                              edit_id=edit.edit_id,
                              center_kb=((edit.sequence_start + edit.sequence_end) / 2 - common_tss) / 1000,
                              start_kb=(edit.sequence_start - common_tss) / 1000,
                              end_kb=(edit.sequence_end - common_tss) / 1000))
        p["aligned"] = aligned[p["condition"]]
        p["difference"] = p["aligned"] - baseline
        local = {}
        for edit in edits.loc[edits.sequence_id.eq(p["sequence_id"]) & edits.edit_id.str.startswith("insert_")].itertuples():
            first = max(0, int(edit.sequence_start) // 128 - 2)
            last = min(8192, int(np.ceil(edit.sequence_end / 128)) + 2)
            local[edit.edit_id] = float(p["values"][first:last].max())
        summaries.append(dict(
            number=p["number"], architecture=core.ARCH_LABELS[p["number"] - 1], condition=p["condition"],
            sequence_id=p["sequence_id"], sequence_sha256=p["sequence_sha256"], tss_in_sequence=p["tss"],
            full_profile_max=float(p["values"].max()), inserted_site_peaks=json.dumps(local, sort_keys=True),
            track_index=TRACK, resolution=128, difference_min=float(p["difference"].min()),
            difference_max=float(p["difference"].max()), baseline_condition=core.CAR2_BASELINE,
            coordinate_allele=COMMON))
        if p["condition"] == core.CAR2_BASELINE and np.count_nonzero(p["difference"]):
            raise ValueError("Baseline difference must be zero")
    return profiles, pd.DataFrame(summaries), pd.DataFrame(sites), edges, enhancer_kb


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--car2-dir", type=Path, required=True, help="ctcf_car2_alphagenome_v1 directory")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=None)
    args = parser.parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    profiles, summary, sites, edges, enhancer_kb = build(args.car2_dir)
    outputs = {"profiles": args.out_dir / "difference_profiles.npz", "summary": args.out_dir / "summary.tsv",
               "sites": args.out_dir / "sites.tsv", "features": args.out_dir / "features.json"}
    np.savez_compressed(
        outputs["profiles"], values=np.stack([p["difference"] for p in profiles]),
        raw_values=np.stack([p["values"] for p in profiles]),
        aligned_values=np.stack([p["aligned"] for p in profiles]),
        edges_kb=edges, conditions=np.array([p["condition"] for p in profiles]),
        sequence_ids=np.array([p["sequence_id"] for p in profiles]))
    summary.to_csv(outputs["summary"], sep="\t", index=False)
    sites.to_csv(outputs["sites"], sep="\t", index=False)
    outputs["features"].write_text(json.dumps({"promoter_center_kb": 0.0, "enhancer_kb": enhancer_kb,
                                               "coordinate_allele": COMMON}, indent=2) + "\n")
    d = args.car2_dir
    provenance.write(args.out_dir, step="ctcf_chip_profiles",
                     inputs={p.name: p for p in [d / "sequences.tsv", d / "regions.tsv", d / "edits.tsv",
                                                 d / "chip_profiles.npz"]},
                     outputs=outputs, parameters={"track_index": TRACK, "resolution_bp": 128,
                                                  "alignment_allele": COMMON, "baseline": core.CAR2_BASELINE},
                     code=[__file__, core.__file__], data_dir=args.data_dir)


if __name__ == "__main__":
    main()
