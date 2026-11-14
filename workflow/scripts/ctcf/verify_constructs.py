"""Independent checks of the reconstructed CTCF constructs and readout masks.

* Cassette orientation from the inserted DNA (JASPAR MA0139.1 scan,
  normalized score >= 0.8): flanking P/E cassettes must face inward (motif
  pointing toward the enhancer-promoter interval) and I must be divergent.
* Cassette placement in reference coordinates.
* Exon masks: Car2 masks are the native mask carried through each allele's
  edits; human promoter-exon masks are rebuilt from GENCODE v46 (transcripts
  of the target gene with TSS within 500 bp of the nominated TSS) and mapped
  through each sequence's edits.
* Contact bins: enhancer and promoter intervals are re-mapped from reference
  coordinates and every overlapped 2,048 bp bin is required.
* Scrubbed backgrounds: scrub counts, location relative to the
  enhancer-promoter interval, consistency across architectures and overlap
  with protected intervals.
* Simulation geometries: barrier legs match the cassette orientations and
  native/scrubbed aliases share one geometry.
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

KIND = {"insert_P": "P", "insert_E": "E", "insert_I": "I", "insert_I58": "I"}


def expected_strands(kind: str, enhancer_right: bool) -> tuple[list[int], list[int]]:
    """(left-half, right-half) motif strands required for the cassette kind."""
    if kind == "P":
        s = 1 if enhancer_right else -1
        return [s], [s]
    if kind == "E":
        s = -1 if enhancer_right else 1
        return [s], [s]
    return [-1], [1]


def orientation_rows(cassettes, centers):
    rows = []
    for row in cassettes.itertuples(index=False):
        kind = KIND[row.edit_id]
        tss, enhancer = centers[row.sequence_id]
        enhancer_right = enhancer > tss
        result = core.cassette_orientation(row.inserted_sequence, end_block_bp=200 if kind == "I" else None)
        left, right = expected_strands(kind, enhancer_right)
        if kind == "I":
            counts_ok = result["n_left"] == 3 and result["n_right"] == 3
        else:
            counts_ok = result["n_hits"] == 3
        passed = counts_ok and result["left_strands"] == left and result["right_strands"] == right
        rows.append(dict(sequence_id=row.sequence_id, condition=row.condition, kind=kind,
                         sequence_start=row.sequence_start, sequence_end=row.sequence_end,
                         enhancer_side="right" if enhancer_right else "left",
                         n_motifs=result["n_hits"], motif_strands=result["strands"],
                         min_motif_score=result["min_score"],
                         left_half_strands=json.dumps(result["left_strands"]),
                         right_half_strands=json.dumps(result["right_strands"]),
                         n_left=result["n_left"], n_right=result["n_right"],
                         spacer_hits_ge_0_8=result["n_spacer_hits"], spacer_hits=result["spacer_hits"],
                         expected_left=json.dumps(left), expected_right=json.dumps(right),
                         orientation="inward" if kind != "I" and passed else
                         ("divergent" if kind == "I" and passed else "FAILED"),
                         passed=bool(passed)))
    return pd.DataFrame(rows)


def car2_checks(d: Path):
    sequences = pd.read_csv(d / "sequences.tsv", sep="\t").set_index("condition")
    regions = pd.read_csv(d / "regions.tsv", sep="\t")
    edits = pd.read_csv(d / "edits.tsv", sep="\t")
    cassettes = pd.read_csv(d / "cassettes.tsv", sep="\t")
    meta = json.loads((d / "run_metadata.json").read_text())["build_metadata"]
    native = sequences.loc["native"]
    centers, mask_rows, placement = {}, [], []
    tss_ref = int(meta["transcript_tss_0based"])
    ce2 = meta["ce2_0based_half_open"]
    for condition in core.CAR2_CONDITIONS:
        seq = sequences.loc[condition]
        sub = regions.loc[regions.sequence_id.eq(seq.sequence_id)]
        tss = sub.loc[sub.region_name.eq("Car2_TSS_1kb"), ["start", "end"]].to_numpy().mean()
        enh = sub.loc[sub.region_name.eq("CE2"), ["start", "end"]].to_numpy().mean()
        centers[seq.sequence_id] = (tss, enh)
        e = edits.loc[edits.sequence_id.eq(seq.sequence_id)]
        for name in ["Car2_exon_union", "CE2", "Car2_TSS_1kb"]:
            native_iv = regions.loc[regions.sequence_id.eq(native.sequence_id) & regions.region_name.eq(name)]
            expected = [core.map_reference_interval(int(r.start) + int(native.reference_start),
                                                    int(r.end) + int(native.reference_start),
                                                    int(seq.reference_start), e)
                        for r in native_iv.sort_values("interval_index").itertuples()]
            observed = [tuple(x) for x in sub.loc[sub.region_name.eq(name)].sort_values("interval_index")[["start", "end"]].astype(int).values]
            mask_rows.append(dict(system="Car2", sequence_id=seq.sequence_id, region=name,
                                  n_intervals=len(observed), passed=expected == observed))
        for row in e.loc[e.edit_id.str.startswith("insert_")].itertuples():
            kind = KIND[row.edit_id]
            ref = int(row.reference_start)
            placement.append(dict(system="Car2", sequence_id=seq.sequence_id, kind=kind, reference_position=ref,
                                  offset_from_tss_bp=ref - tss_ref, offset_from_enhancer_end_bp=ref - ce2[1],
                                  between_promoter_and_enhancer=tss_ref < ref < ce2[0]))
    return cassettes, centers, pd.DataFrame(mask_rows), pd.DataFrame(placement)


def human_checks(d: Path):
    sequences = pd.read_csv(d / "sequences.tsv", sep="\t")
    regions = pd.read_csv(d / "regions.tsv", sep="\t")
    edits = pd.read_csv(d / "edits.tsv", sep="\t").rename(
        columns={"reference_start_0based": "reference_start", "reference_end_0based": "reference_end"})
    cassettes = pd.read_csv(d / "cassettes.tsv", sep="\t")
    masks = pd.read_csv(d / "promoter_exon_masks.tsv", sep="\t")
    staged_tx = pd.read_csv(d / "promoter_transcripts.tsv", sep="\t")
    annotation = pd.read_csv(d / "gencode_v46_target_genes.tsv", sep="\t", low_memory=False)
    tx_table = annotation.loc[annotation.Feature.eq("transcript")].set_index("transcript_id")
    centers, mask_rows, bin_rows, placement, scrub_rows = {}, [], [], [], []
    for locus_id in core.LOCUS_IDS:
        loc = sequences.loc[sequences.locus_id.eq(locus_id)]
        first = loc.iloc[0]
        gene_id = tx_table.loc[first.transcript_id, "gene_id"]
        strand = tx_table.loc[first.transcript_id, "Strand"]
        selected = core.promoter_transcripts(annotation, gene_id, int(first.tss_0based))
        union = core.exon_union(annotation, selected.transcript_id)
        for background in ["native", "scrubbed"]:
            staged = staged_tx.loc[staged_tx.locus_id.eq(locus_id) & staged_tx.background.eq(background)]
            mask_rows.append(dict(system="human", sequence_id=f"{locus_id}/{background}",
                                  region="promoter_transcripts", n_intervals=len(selected),
                                  passed=sorted(staged.transcript_id) == sorted(selected.transcript_id)))
        for seq in loc.itertuples(index=False):
            e = edits.loc[edits.sequence_id.eq(seq.sequence_id)]
            sub = regions.loc[regions.sequence_id.eq(seq.sequence_id)]
            # Promoter-exon mask rebuilt from GENCODE and mapped through the edits.
            try:
                mapped = core.merge_intervals(core.map_reference_interval(a, b, int(seq.reference_start_0based), e)
                                              for a, b in union)
                observed = [tuple(x) for x in masks.loc[masks.sequence_id.eq(seq.sequence_id)]
                            .sort_values("interval_index")[["start", "end"]].astype(int).values]
                ok = mapped == observed
            except ValueError:
                ok = False
            mask_rows.append(dict(system="human", sequence_id=seq.sequence_id, region="promoter_exon_union",
                                  n_intervals=len(union), passed=ok))
            # Enhancer/promoter intervals and every overlapped bin.
            names = set(sub.region_name)
            e_names = (["target_enhancer_domain"] if "target_enhancer_domain" in names
                       else sorted(n for n in names if n.startswith("target_enhancer_E")))
            intervals = {}
            for role, wanted in [("enhancer", e_names), ("promoter", ["target_promoter_1kb"])]:
                rows = sub.loc[sub.region_name.isin(wanted)]
                ivs, ok = [], True
                for r in rows.itertuples():
                    m = core.map_reference_interval(int(r.reference_start_0based), int(r.reference_end_0based),
                                                    int(seq.reference_start_0based), e)
                    ok &= m == (int(r.start), int(r.end))
                    ivs.append((int(r.start), int(r.end)))
                bins = [core.overlapped_bins(a, b) for a, b in ivs]
                every = all(b0 * core.CONTACT_BIN_BP <= a and b1 * core.CONTACT_BIN_BP >= b
                            and (b0 + 1) * core.CONTACT_BIN_BP > a and (b1 - 1) * core.CONTACT_BIN_BP < b
                            for (a, b), (b0, b1) in zip(ivs, bins))
                intervals[role] = ivs
                bin_rows.append(dict(sequence_id=seq.sequence_id, role=role, regions=json.dumps(wanted),
                                     intervals=json.dumps(ivs), bins=json.dumps(bins),
                                     n_bins=sum(b1 - b0 for b0, b1 in bins),
                                     mapping_passed=bool(ok), every_overlapped_bin=bool(every)))
            tss = np.mean(intervals["promoter"][0])
            enh = np.mean([np.mean(iv) for iv in intervals["enhancer"]])
            centers[seq.sequence_id] = (tss, enh)
            enh_ref = sub.loc[sub.region_name.eq("target_enhancer_domain"),
                              ["reference_start_0based", "reference_end_0based"]].astype(int).values[0]
            for row in e.loc[e.edit_class.eq("ctcf_insertion")].itertuples():
                kind = KIND[row.edit_id]
                ref = int(row.reference_start)
                tss_ref = int(seq.tss_0based)
                far = enh_ref[0] if enh_ref[0] < tss_ref else enh_ref[1]
                near = enh_ref[1] if enh_ref[1] < tss_ref else enh_ref[0]
                placement.append(dict(system="human", sequence_id=seq.sequence_id, kind=kind, reference_position=ref,
                                      offset_from_tss_bp=ref - tss_ref,
                                      offset_from_enhancer_end_bp=ref - far,
                                      between_promoter_and_enhancer=min(tss_ref, near) < ref < max(tss_ref, near),
                                      gap_midpoint_offset_bp=ref - (tss_ref + near) / 2))
        # Scrubbed background audit.
        for background in ["native", "scrubbed"]:
            part = loc.loc[loc.release_background.eq(background)]
            part_edits = edits.loc[edits.sequence_id.isin(part.sequence_id)]
            scrubs = part_edits.loc[part_edits.edit_class.str.endswith("_scrub")]
            sets = scrubs.groupby("sequence_id").apply(
                lambda g: tuple(sorted(zip(g.edit_id, g.alt_sha256.astype(str)))), include_groups=False)
            base = part.loc[part.condition.isin(["native", "clean_base"])].iloc[0]
            base_scrubs = scrubs.loc[scrubs.sequence_id.eq(base.sequence_id)]
            tss_ref = int(base.tss_0based)
            sub = regions.loc[regions.sequence_id.eq(base.sequence_id)]
            enh_ref = sub.loc[sub.region_name.eq("target_enhancer_domain"),
                              ["reference_start_0based", "reference_end_0based"]].astype(int).values[0]
            lo, hi = sorted([tss_ref, enh_ref[0] if enh_ref[0] > tss_ref else enh_ref[1]])
            protected = [(int(r.reference_start_0based), int(r.reference_end_0based)) for r in sub.itertuples()
                         if r.region_name in ("target_enhancer_domain", "target_promoter_1kb", "target_exon_union")]
            overlaps = sum(any(s.reference_start < b and s.reference_end > a for a, b in protected)
                           for s in base_scrubs.itertuples())
            scrub_rows.append(dict(
                locus_id=locus_id, background=background, gene_strand=strand,
                ctcf_scrubs=int(base_scrubs.edit_class.eq("ctcf_scrub").sum()),
                enhancer_scrubs=int(base_scrubs.edit_class.eq("enhancer_scrub").sum()),
                ctcf_scrubs_between_E_and_P=int((base_scrubs.edit_class.eq("ctcf_scrub")
                                                 & (base_scrubs.reference_start >= lo)
                                                 & (base_scrubs.reference_end <= hi)).sum()),
                scrubs_overlapping_protected=int(overlaps),
                scrub_sets_identical_across_architectures=bool(sets.nunique() <= 1) if len(sets) else True,
                n_distinct_scrub_sets=int(sets.nunique()) if len(sets) else 0,
                baseline_sequence_sha256=base.sequence_sha256))
    scrub = pd.DataFrame(scrub_rows)
    native_hash = scrub.loc[scrub.background.eq("native")].set_index("locus_id").baseline_sequence_sha256
    scrubbed_hash = scrub.loc[scrub.background.eq("scrubbed")].set_index("locus_id").baseline_sequence_sha256
    scrub["scrubbed_equals_native"] = scrub.locus_id.map(native_hash.eq(scrubbed_hash))
    return cassettes, centers, pd.DataFrame(mask_rows), pd.DataFrame(bin_rows), pd.DataFrame(placement), scrub


def simulation_checks(sim_dir: Path, human_sequences: pd.DataFrame, car2_sequences: pd.DataFrame):
    rows = []
    hashes = dict(zip(human_sequences.sequence_id, human_sequences.sequence_sha256))
    hashes.update(zip(car2_sequences.sequence_id, car2_sequences.sequence_sha256))
    for prefix in ["car2", "human"]:
        geometries = json.loads((sim_dir / f"{prefix}_geometries.json").read_text())
        aliases = pd.read_csv(sim_dir / f"{prefix}_source_aliases.tsv", sep="\t")
        for g in geometries:
            if g["lattice_bp"] != 500 or g["geometry_family"] != "construct":
                continue
            enhancer_right = (g["enhancer_start_site"] + g["enhancer_end_site"]) / 2 > g["promoter_site"]
            inserted = [b for b in g["barriers"] if b["origin"] == "inserted"]
            ok = True
            for b in inserted:
                if b["kind"] in ("P", "E"):
                    left_of_interval = (b["kind"] == "P") == enhancer_right
                    ok &= b["captured_leg"] == (0 if left_of_interval else 1)
            i_blocks = sorted((b for b in inserted if b["kind"] == "I"), key=lambda b: b["site"])
            if i_blocks:
                ok &= [b["captured_leg"] for b in i_blocks] == [1, 0]
            expected = {k: g["architecture"].split("_").count(k) for k in ["P", "E", "I"]} \
                if g["architecture"] != "baseline" else {"P": 0, "E": 0, "I": 0}
            counts = {k: sum(b["kind"] == k for b in inserted) for k in ["P", "E", "I"]}
            ok &= counts == {"P": expected["P"], "E": expected["E"], "I": 2 * expected["I"]}
            alias = aliases.loc[aliases.geometry_id.eq(g["geometry_id"])]
            alias_ok = all(hashes.get(a.sequence_id) == a.sequence_sha256 for a in alias.itertuples())
            weak = [b for b in g["barriers"] if b["origin"] != "inserted"]
            rows.append(dict(geometry_id=g["geometry_id"], locus_id=g["locus_id"], architecture=g["architecture"],
                             n_inserted_barriers=len(inserted), endogenous_barriers=len(weak),
                             endogenous_relative_bp=json.dumps([b["relative_bp"] for b in weak]),
                             enhancer_bp=(g["enhancer_end_site"] - g["enhancer_start_site"]) * g["lattice_bp"],
                             barrier_orientation_passed=bool(ok), n_aliases=len(alias),
                             alias_backgrounds=json.dumps(sorted(alias.background.unique().tolist())),
                             alias_hashes_match=bool(alias_ok)))
    return pd.DataFrame(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--car2-dir", type=Path, required=True)
    parser.add_argument("--human-dir", type=Path, required=True)
    parser.add_argument("--simulation-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=None)
    args = parser.parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    car2_cassettes, car2_centers, car2_masks, car2_place = car2_checks(args.car2_dir)
    car2_cassettes = car2_cassettes.loc[car2_cassettes.condition.isin(core.CAR2_CONDITIONS)]
    h_cassettes, h_centers, h_masks, h_bins, h_place, scrub = human_checks(args.human_dir)
    orientation = pd.concat([orientation_rows(car2_cassettes, car2_centers).assign(system="Car2"),
                             orientation_rows(h_cassettes, h_centers).assign(system="human")], ignore_index=True)
    sim = simulation_checks(args.simulation_dir, pd.read_csv(args.human_dir / "sequences.tsv", sep="\t"),
                            pd.read_csv(args.car2_dir / "sequences.tsv", sep="\t"))
    tables = {"cassette_orientation": orientation, "placement": pd.concat([car2_place, h_place], ignore_index=True),
              "masks": pd.concat([car2_masks, h_masks], ignore_index=True), "contact_bins": h_bins,
              "scrub_summary": scrub, "simulation_barriers": sim}
    outputs = {}
    for name, frame in tables.items():
        outputs[name] = args.out_dir / f"{name}.tsv"
        frame.to_csv(outputs[name], sep="\t", index=False)
    summary = {
        "cassettes_checked": int(len(orientation)), "cassettes_passed": int(orientation.passed.sum()),
        "orientation_counts": orientation.groupby(["system", "kind", "orientation"]).size()
        .rename("n").reset_index().to_dict(orient="records"),
        "mask_checks": int(len(tables["masks"])), "mask_checks_passed": int(tables["masks"].passed.sum()),
        "contact_bin_checks": int(len(h_bins)),
        "contact_bin_mapping_passed": int(h_bins.mapping_passed.sum()),
        "contact_every_overlapped_bin": int(h_bins.every_overlapped_bin.sum()),
        "simulation_geometries": int(len(sim)), "simulation_orientation_passed": int(sim.barrier_orientation_passed.sum()),
        "simulation_alias_hashes_passed": int(sim.alias_hashes_match.sum()),
        "scrubbed_identical_to_native": scrub.loc[scrub.background.eq("scrubbed") & scrub.scrubbed_equals_native,
                                                  "locus_id"].tolist(),
    }
    outputs["summary"] = args.out_dir / "verification.json"
    outputs["summary"].write_text(json.dumps(summary, indent=2) + "\n")
    inputs = {f"car2/{p}": args.car2_dir / p for p in ["sequences.tsv", "regions.tsv", "edits.tsv", "cassettes.tsv"]}
    inputs.update({f"human/{p}": args.human_dir / p for p in [
        "sequences.tsv", "regions.tsv", "edits.tsv", "cassettes.tsv", "promoter_exon_masks.tsv",
        "promoter_transcripts.tsv", "gencode_v46_target_genes.tsv"]})
    provenance.write(args.out_dir, step="ctcf_verify_constructs", inputs=inputs, outputs=outputs,
                     parameters={"pwm": "JASPAR MA0139.1", "pwm_threshold": 0.8, "tss_tolerance_bp": 500},
                     code=[__file__, core.__file__], data_dir=args.data_dir)
    print(json.dumps(summary, indent=2))
    required = [orientation.passed, tables["masks"].passed, h_bins.mapping_passed,
                h_bins.every_overlapped_bin, sim.barrier_orientation_passed,
                sim.alias_hashes_match]
    if not all(bool(check.all()) for check in required):
        raise SystemExit("CTCF construct or geometry verification failed; inspect the output tables")


if __name__ == "__main__":
    main()
