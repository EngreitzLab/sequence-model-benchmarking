"""Ten-locus K562 RNA and contact readouts for Figure 2m/n and S4b.

RNA: strand-matched K562 polyA+ track (119 plus, 390 minus) summed over the
promoter-associated exon mask; each condition is divided by the matched
no-cassette sum of the same locus and background (no pseudocount).
Contact: HCT116 proxy track 2, natural-log enrichment over enhancer-by-promoter
pixels (every 2,048 bp bin overlapped by either interval), exponentiated
in float64 before averaging, then divided by the matched baseline mean.
Across-locus summaries are means with SEM = sample SD / sqrt(10).
"""

from __future__ import annotations

import argparse
from contextlib import nullcontext
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance  # noqa: E402
from ctcf import ctcf_core as core  # noqa: E402

TRACKS = {"+": 119, "-": 390}


def gene_strands(annotation: pd.DataFrame, sequences: pd.DataFrame) -> dict[str, str]:
    tx = annotation.loc[annotation.Feature.eq("transcript")].set_index("transcript_id")
    out = {}
    for locus_id, group in sequences.groupby("locus_id"):
        transcripts = group.transcript_id.unique()
        if len(transcripts) != 1:
            raise ValueError(f"Expected one nominated transcript: {locus_id}")
        out[locus_id] = str(tx.loc[transcripts[0], "Strand"])
    return out


def rna(sequences, scores, masks, values_path, strands):
    rows = []
    with (np.load(values_path) if Path(values_path).exists() else nullcontext(None)) as payload:
        for background, conditions in core.HUMAN_CONDITIONS.items():
            for locus_id in core.LOCUS_IDS:
                sub = scores.loc[scores.locus_id.eq(locus_id) & scores.release_background.eq(background.lower())]
                sub = sub.set_index("condition")
                track = TRACKS[strands[locus_id]]
                sums = {}
                for condition in conditions:
                    row = sub.loc[condition]
                    if int(row.track_index) != track or row.track_strand != strands[locus_id]:
                        raise ValueError(f"Track not strand-matched: {locus_id} {condition}")
                    seq = sequences.loc[row.sequence_id]
                    if row.sequence_sha256 != seq.sequence_sha256:
                        raise ValueError(f"Score/sequence hash mismatch: {row.sequence_id}")
                    intervals = [list(map(int, x)) for x in json.loads(row.region_intervals_0based)]
                    recorded = masks.loc[masks.sequence_id.eq(row.sequence_id)].sort_values("interval_index")
                    if intervals != recorded[["start", "end"]].astype(int).values.tolist():
                        raise ValueError(f"Scored mask differs from staged mask: {row.sequence_id}")
                    # Profiles are an optional diagnostic; the released scorer sum is the readout.
                    if payload is not None:
                        total = float(payload[row.sequence_id].sum(dtype=np.float64))
                        if abs(total - float(row.score_sum)) > 1e-12 * abs(float(row.score_sum)):
                            raise ValueError(f"Exon sum differs from scorer sum: {row.sequence_id}")
                    sums[condition] = float(row.score_sum)
                ratios = core.ratio_to_baseline(sums, conditions[core.BASELINE_INDEX])
                for architecture, condition in zip(core.ARCH_ORDER, conditions):
                    row = sub.loc[condition]
                    rows.append(dict(
                        series=background, background=background, locus_id=locus_id,
                        gene=sequences.loc[row.sequence_id, "gene"], architecture=architecture,
                        display_label=core.ARCH_LABELS[core.ARCH_ORDER.index(architecture)],
                        condition=condition, sequence_id=row.sequence_id,
                        sequence_sha256=row.sequence_sha256,
                        baseline_condition=conditions[core.BASELINE_INDEX],
                        raw_value=sums[condition], baseline_value=sums[conditions[core.BASELINE_INDEX]],
                        plot_value=ratios[condition], track_index=track, gene_strand=strands[locus_id],
                        transcript_id=sequences.loc[row.sequence_id, "transcript_id"],
                        region_bp=int(row.region_bp), promoter_transcript_ids=row.promoter_transcript_ids))
    return pd.DataFrame(rows)


def contact(sequences, regions, pixels):
    rows = []
    for background, conditions in core.HUMAN_CONDITIONS.items():
        for locus_id in core.LOCUS_IDS:
            means, linear, records = {}, {}, {}
            for condition in conditions:
                sequence = sequences.loc[(sequences.locus_id == locus_id)
                                         & (sequences.release_background == background.lower())
                                         & (sequences.condition == condition)].iloc[0]
                sid = sequence.sequence_id
                sub = regions.loc[regions.sequence_id.eq(sid)]
                names = set(sub.region_name)
                enhancer_names = (["target_enhancer_domain"] if "target_enhancer_domain" in names
                                  else sorted(n for n in names if n.startswith("target_enhancer_E")))
                enhancer = sub.loc[sub.region_name.isin(enhancer_names)]
                promoter = sub.loc[sub.region_name.eq("target_promoter_1kb")]
                e_bins = [core.overlapped_bins(int(r.start), int(r.end)) for r in enhancer.itertuples()]
                p_bins = [core.overlapped_bins(int(r.start), int(r.end)) for r in promoter.itertuples()]
                values = core.block_pixels(pixels.loc[pixels.sequence_id.eq(sid)], e_bins, p_bins)
                means[condition] = core.block_mean(values)
                linear[condition] = core.linear_enrichment_mean(values)
                records[condition] = dict(sid=sid, sha=sequence.sequence_sha256, gene=sequence.gene,
                                          e_names=enhancer_names, e_bins=e_bins, p_bins=p_bins,
                                          n=len(values))
            change = core.contact_change(means, conditions[core.BASELINE_INDEX])
            for architecture, condition in zip(core.ARCH_ORDER, conditions):
                r = records[condition]
                rows.append(dict(
                    series=background, background=background, locus_id=locus_id, gene=r["gene"],
                    architecture=architecture,
                    display_label=core.ARCH_LABELS[core.ARCH_ORDER.index(architecture)],
                    condition=condition, sequence_id=r["sid"], sequence_sha256=r["sha"],
                    baseline_condition=conditions[core.BASELINE_INDEX],
                    raw_value=means[condition], baseline_value=means[conditions[core.BASELINE_INDEX]],
                    plot_value=linear[condition] / linear[conditions[core.BASELINE_INDEX]],
                    enrichment_ratio=linear[condition] / linear[conditions[core.BASELINE_INDEX]],
                    linear_enrichment_value=linear[condition],
                    linear_enrichment_baseline=linear[conditions[core.BASELINE_INDEX]],
                    log_enrichment_change=change[condition],
                    geometric_mean_fold_change=float(np.exp(change[condition])),
                    track_index=2, contact_bin_size=core.CONTACT_BIN_BP,
                    enhancer_regions=json.dumps(r["e_names"]), enhancer_bins=json.dumps(r["e_bins"]),
                    promoter_bins=json.dumps(r["p_bins"]), contact_pixels=r["n"]))
    return pd.DataFrame(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--human-dir", type=Path, required=True, help="ctcf_human_alphagenome_v1 directory")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=None)
    args = parser.parse_args(argv)
    d = args.human_dir
    args.out_dir.mkdir(parents=True, exist_ok=True)
    sequences = pd.read_csv(d / "sequences.tsv", sep="\t")
    annotation = pd.read_csv(d / "gencode_v46_target_genes.tsv", sep="\t", low_memory=False)
    strands = gene_strands(annotation, sequences)
    scores = pd.read_csv(d / "rna_scores.tsv", sep="\t")
    masks = pd.read_csv(d / "promoter_exon_masks.tsv", sep="\t")
    regions = pd.read_csv(d / "regions.tsv", sep="\t")
    pixels = pd.read_csv(d / "contact_pixels.tsv", sep="\t")
    rna_rows = rna(sequences.set_index("sequence_id"), scores, masks, d / "rna_exon_values.npz", strands)
    contact_rows = contact(sequences, regions, pixels)
    for frame in [rna_rows, contact_rows]:
        if len(frame) != 160 or frame.duplicated(["background", "locus_id", "architecture"]).any():
            raise ValueError("Expected 160 unique locus/background/architecture rows")
    by = ["series", "architecture"]
    outputs = {
        "rna_per_locus": args.out_dir / "rna_per_locus.tsv",
        "contact_per_locus": args.out_dir / "contact_per_locus.tsv",
        "rna_summary": args.out_dir / "rna_summary.tsv",
        "contact_summary": args.out_dir / "contact_summary.tsv",
    }
    rna_rows.to_csv(outputs["rna_per_locus"], sep="\t", index=False)
    contact_rows.to_csv(outputs["contact_per_locus"], sep="\t", index=False)
    core.summarize_loci(rna_rows, "plot_value", by).to_csv(outputs["rna_summary"], sep="\t", index=False)
    core.summarize_loci(contact_rows, "plot_value", by).to_csv(outputs["contact_summary"], sep="\t", index=False)
    inputs = {p.name: p for p in [d / "sequences.tsv", d / "gencode_v46_target_genes.tsv", d / "rna_scores.tsv",
                                  d / "promoter_exon_masks.tsv", d / "rna_exon_values.npz",
                                  d / "regions.tsv", d / "contact_pixels.tsv"] if p.exists()}
    provenance.write(args.out_dir, step="ctcf_human_readouts", inputs=inputs, outputs=outputs,
                     parameters={"rna_tracks_by_strand": TRACKS, "contact_track": 2,
                                 "contact_bin_bp": core.CONTACT_BIN_BP, "n_loci": 10,
                                 "sem": "sample SD / sqrt(n)",
                                 "contact_reduction": "float64 mean(exp(pixels)) / matched baseline mean",
                                 "rna_profile_crosscheck": (d / "rna_exon_values.npz").exists()},
                     code=[__file__, core.__file__], data_dir=args.data_dir)


if __name__ == "__main__":
    main()
