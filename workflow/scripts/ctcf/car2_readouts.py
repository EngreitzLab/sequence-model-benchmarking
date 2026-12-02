"""Car2 expression and contact readouts for Figure 2k/l.

Expression: AlphaGenome track-26 RNA summed over the Car2 exon union, and the
digitized Foldes Fig. 5B bars, each divided by its own deltaCE1 value.
Contact: mean track-3 log enrichment over CE2 x Car2_TSS_1kb pixels; the
change from deltaCE1 and its exponential (enrichment ratio) are reported as
separate columns.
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


def expression(observed_path, rna_scores_path, exon_values_path, regions_path):
    observed = pd.read_csv(observed_path, sep="\t").set_index("condition")
    scores = pd.read_csv(rna_scores_path, sep="\t").set_index("condition")
    regions = pd.read_csv(regions_path, sep="\t")
    checks = []
    with (np.load(exon_values_path) if Path(exon_values_path).exists() else nullcontext(None)) as payload:
        for condition in core.CAR2_CONDITIONS:
            row = scores.loc[condition]
            recorded = regions.loc[regions.sequence_id.eq(row.sequence_id)
                                   & regions.region_name.eq(row.region_name)].sort_values("interval_index")
            intervals = [list(map(int, x)) for x in json.loads(row.region_intervals_0based)]
            if intervals != recorded[["start", "end"]].astype(int).values.tolist():
                raise ValueError(f"Scored exon mask differs from region manifest: {condition}")
            if payload is None:
                checks.append(dict(condition=condition, score_sum=float(row.score_sum),
                                   float32_sum=np.nan, float64_sum=np.nan,
                                   relative_difference=np.nan, profile_crosscheck=False))
                continue
            values = payload[row.sequence_id]
            if len(values) != sum(b - a for a, b in intervals) or len(values) != row.region_bp:
                raise ValueError(f"Exon value length mismatch: {condition}")
            total32 = float(values.sum(dtype=np.float32))
            total64 = float(values.sum(dtype=np.float64))
            checks.append(dict(condition=condition, score_sum=float(row.score_sum),
                               float32_sum=total32, float64_sum=total64,
                               relative_difference=abs(total64 - row.score_sum) / row.score_sum, profile_crosscheck=True))
    check = pd.DataFrame(checks)
    if check.relative_difference.max() > 1e-6:
        raise ValueError("Exon sums disagree with scorer sums")
    rows = []
    for series, data, column in [("Observed", observed, "normalized_car2_expression"),
                                 ("AlphaGenome", scores, "score_sum")]:
        values = {c: float(data.loc[c, column]) for c in core.CAR2_CONDITIONS}
        ratios = core.ratio_to_baseline(values, core.CAR2_BASELINE)
        for architecture, condition in zip(core.ARCH_ORDER, core.CAR2_CONDITIONS):
            rows.append(dict(series=series, architecture=architecture, condition=condition,
                             baseline_condition=core.CAR2_BASELINE, raw_value=values[condition],
                             baseline_value=values[core.CAR2_BASELINE], plot_value=ratios[condition],
                             quantity=("Digitized reporter expression / deltaCE1" if series == "Observed"
                                       else "Exon-union RNA sum / deltaCE1")))
    return pd.DataFrame(rows), check


def contact(scores_path, pixels_path, regions_path):
    scores = pd.read_csv(scores_path, sep="\t").set_index("condition")
    pixels = pd.read_csv(pixels_path, sep="\t")
    regions = pd.read_csv(regions_path, sep="\t")
    rows, means = [], {}
    for condition in core.CAR2_CONDITIONS:
        row = scores.loc[condition]
        sub = regions.loc[regions.sequence_id.eq(row.sequence_id)]
        bins = {}
        for name in [row.region_a, row.region_b]:
            intervals = sub.loc[sub.region_name.eq(name)].sort_values("interval_index")
            bins[name] = [core.overlapped_bins(int(r.start), int(r.end)) for r in intervals.itertuples()]
        if [list(x) for x in bins[row.region_a]] != json.loads(row.region_a_contact_bin_intervals) \
                or [list(x) for x in bins[row.region_b]] != json.loads(row.region_b_contact_bin_intervals):
            raise ValueError(f"Scorer bins differ from overlapped bins: {condition}")
        values = core.block_pixels(pixels.loc[pixels.sequence_id.eq(row.sequence_id)],
                                   bins[row.region_a], bins[row.region_b])
        if len(values) != row.contact_bins:
            raise ValueError(f"Pixel count mismatch: {condition}")
        mean = core.block_mean(values)
        if abs(mean - float(row.score_mean)) > 1e-12:
            raise ValueError(f"Pixel mean differs from scorer mean: {condition}")
        means[condition] = mean
        rows.append(dict(condition=condition, sequence_id=row.sequence_id,
                         sequence_sha256=row.sequence_sha256, region_a=row.region_a,
                         region_b=row.region_b, region_a_bins=json.dumps(bins[row.region_a]),
                         region_b_bins=json.dumps(bins[row.region_b]), contact_pixels=len(values),
                         mean_log_enrichment=mean, scorer_score_mean=float(row.score_mean)))
    change = core.contact_change(means, core.CAR2_BASELINE)
    frame = pd.DataFrame(rows)
    frame.insert(0, "architecture", core.ARCH_ORDER)
    frame["baseline_value"] = means[core.CAR2_BASELINE]
    frame["log_enrichment_change"] = frame.condition.map(change)
    frame["enrichment_ratio"] = core.enrichment_ratio(frame.log_enrichment_change)
    frame["track_index"] = 3
    frame["quantity"] = "exp(mean log enrichment - deltaCE1 mean); natural log inferred"
    return frame


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observed", type=Path, required=True)
    parser.add_argument("--car2-dir", type=Path, required=True, help="ctcf_car2_alphagenome_v1 directory")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=None)
    args = parser.parse_args(argv)
    d = args.car2_dir
    args.out_dir.mkdir(parents=True, exist_ok=True)
    expr, check = expression(args.observed, d / "rna_scores.tsv", d / "rna_exon_values.npz", d / "regions.tsv")
    cont = contact(d / "contact_scores.tsv", d / "contact_pixels.tsv", d / "regions.tsv")
    outputs = {"expression": args.out_dir / "expression.tsv", "contact": args.out_dir / "contact.tsv",
               "exon_sum_check": args.out_dir / "exon_sum_check.tsv"}
    expr.to_csv(outputs["expression"], sep="\t", index=False)
    cont.to_csv(outputs["contact"], sep="\t", index=False)
    check.to_csv(outputs["exon_sum_check"], sep="\t", index=False)
    inputs = {"observed": args.observed, **{p.name: p for p in [
        d / "rna_scores.tsv", d / "rna_exon_values.npz", d / "regions.tsv",
        d / "contact_scores.tsv", d / "contact_pixels.tsv"] if p.exists()}}
    provenance.write(args.out_dir, step="ctcf_car2_readouts", inputs=inputs, outputs=outputs,
                     parameters={"baseline": core.CAR2_BASELINE, "rna_track": 26, "contact_track": 3,
                                 "contact_bin_bp": core.CONTACT_BIN_BP},
                     code=[__file__, core.__file__], data_dir=args.data_dir)


if __name__ == "__main__":
    main()
