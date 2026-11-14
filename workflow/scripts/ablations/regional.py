"""Regional (exon-protected) sequence ablations: Figure 2d, S2b and S2c.

prepare    Build the fixed 9,512-pair cohort, verify masks and pairing, and
           write the pair table plus the AUPRC input for auprc_bootstrap.R.
summarize  Combine the vendored-R AUPRCs with RNA readouts: 2d replicate and
           mean decreases, S2c native-versus-ablated Spearman agreement and
           S2b class-specific RNA decreases with a paired gene bootstrap.

    python regional.py prepare --scores S --labels L --geometry G --config C --out DIR/cohort
    Rscript auprc_bootstrap.R DIR/cohort/auprc_input.tsv DIR/auprc 0 42
    python regional.py summarize --dir DIR --config C
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import spearmanr

import ablation_io as io
from common import provenance

HERE = Path(__file__).resolve()


def overlap_bp(a, b) -> int:
    a, b = sorted(a), sorted(b)
    i = j = total = 0
    while i < len(a) and j < len(b):
        start, end = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        total += max(0, end - start)
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def check_geometry(geometry: pd.DataFrame, regions) -> dict:
    """Disjoint masks, exon protection and containment within the context."""
    overlaps = exon_overlap = bp_mismatch = outside = 0
    focal = {r: 0 for r in regions}
    for row in geometry.itertuples(index=False):
        edited = {r: json.loads(getattr(row, f"{r}_intervals")) for r in regions}
        original = {r: json.loads(getattr(row, f"{r}_original_intervals")) for r in regions}
        exons = json.loads(row.target_gene_exons)
        for r in regions:
            covered = sum(e - s for s, e in edited[r])
            bp_mismatch += covered != getattr(row, f"{r}_bp")
            bp_mismatch += sum(e - s for s, e in original[r]) - overlap_bp(original[r], exons) != covered
            exon_overlap += overlap_bp(edited[r], exons) > 0
            outside += any(s < row.context_start or e > row.context_end for s, e in original[r])
            focal[r] += overlap_bp(edited[r], [[row.focal_start, row.focal_end]]) > 0
        for i, a in enumerate(regions):
            for b in regions[i + 1:]:
                overlaps += overlap_bp(original[a], original[b]) > 0
    return dict(pairwise_region_overlaps=int(overlaps), masks_overlapping_target_exons=int(exon_overlap),
                mask_bp_mismatches=int(bp_mismatch), masks_outside_context=int(outside),
                min_enhancer_promoter_gap_bp=int(geometry.gap_bp.min()),
                pairs_with_mask_in_focal_window=focal,
                enhancer_flank_bp_in_focal_window_median=float(geometry.enhancer_flanks_focal_overlap_bp.median()))


def prepare(args):
    cfg = yaml.safe_load(Path(args.config).read_text())["regional"]
    regions, reps = cfg["regions"], cfg["reference_shuffles"]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    scores = io.read_scores(args.scores)
    labels = io.read_labels(args.labels)
    geometry = pd.read_csv(args.geometry, sep="\t")
    checks = {}

    def block(condition):
        frame = scores.loc[scores.condition.eq(condition)].set_index("pair_id", verify_integrity=True)
        assert frame.failure_reason.eq("scored").all() and io.boolean(frame.is_within_context).all()
        for column, value in [("n_permutations", cfg["focal_permutations"]), ("track_index", cfg["track_index"]),
                              ("permute_width", cfg["focal_width_bp"])]:
            assert frame[column].eq(value).all(), (condition, column)
        assert np.isfinite(frame[["mean_lfc", "ref_log2_sum", "reference_target_sum"]]).all().all()
        np.testing.assert_allclose(frame.score_oriented, -frame.mean_lfc, atol=1e-10, rtol=0)
        np.testing.assert_allclose(io.perm_mean(frame.perm_mean_lfcs), frame.mean_lfc, atol=5e-6, rtol=0)
        np.testing.assert_allclose(frame.ref_log2_sum, np.log2(frame.reference_target_sum + io.EPS), atol=1e-10)
        return frame

    native = block("native")
    ids = native.index
    assert len(ids) == cfg["n_pairs"]
    lab = labels.loc[ids]
    assert io.boolean(native.Regulated).equals(lab.Regulated)
    assert lab.ValidConnection.all() and lab.Regulated.sum() == cfg["n_positive"]
    assert set(geometry.pair_id) == set(ids)
    checks["geometry"] = check_geometry(geometry, regions)
    g = checks["geometry"]
    assert g["pairwise_region_overlaps"] == 0 and g["masks_overlapping_target_exons"] == 0
    assert g["mask_bp_mismatches"] == 0 and g["masks_outside_context"] == 0
    native_score = -native.mean_lfc
    metric = pd.DataFrame({"pair_id": ids, "gene_id": lab.gene_id.to_numpy(),
                           "Regulated": lab.Regulated.map({True: "TRUE", False: "FALSE"}).to_numpy(),
                           "score__native": native_score.to_numpy()})
    rows, pairing = [], []
    for region in regions:
        data = pd.DataFrame({"pair_id": ids, "gene_id": lab.gene_id.to_numpy(), "Regulated": lab.Regulated.to_numpy(),
                             "region": region, "native_score": native_score.to_numpy(),
                             "native_rna_log2_sum": native.ref_log2_sum.to_numpy(),
                             "native_sum": native.reference_target_sum.to_numpy()})
        for rep in reps:
            condition = f"{region}_b{rep}"
            edited = block(condition)
            assert set(edited.index) == set(ids), condition
            edited = edited.loc[ids]
            same_seeds = edited.focal_permutation_seeds.equals(native.focal_permutation_seeds)
            same_context = edited.context_window.equals(native.context_window)
            assert same_seeds and same_context, condition
            pairing.append(dict(condition=condition, focal_seeds_equal_native=same_seeds,
                                context_equal_native=same_context,
                                empty_masks=int(edited.mask_bp.eq(0).sum()),
                                unchanged_references=int(edited.reference_changed_bp.eq(0).sum()),
                                distinct_reference_seeds=int(edited.reference_shuffle_seed.nunique())))
            data[f"score_b{rep}"] = (-edited.mean_lfc).to_numpy()
            data[f"rna_log2_b{rep}"] = edited.ref_log2_sum.to_numpy()
            data[f"edited_sum_b{rep}"] = edited.reference_target_sum.to_numpy()
            data[f"percent_decrease_b{rep}"] = io.percent_decrease(edited.reference_target_sum, native.reference_target_sum)
            data[f"mask_bp_b{rep}"] = edited.mask_bp.to_numpy()
            metric[f"score__{condition}"] = (-edited.mean_lfc).to_numpy()
        data["ablated_score"] = data[[f"score_b{r}" for r in reps]].mean(axis=1)
        # Log first, then average backgrounds (S2c); percent decreases are averaged in linear space.
        data["ablated_rna_log2_sum"] = data[[f"rna_log2_b{r}" for r in reps]].mean(axis=1)
        data["mean_percent_decrease"] = data[[f"percent_decrease_b{r}" for r in reps]].mean(axis=1)
        rows.append(data)
    checks["pairing"] = pairing
    checks["n_pairs"], checks["n_positive"] = len(ids), int(lab.Regulated.sum())
    checks["n_genes"] = int(lab.gene_id.nunique())
    pd.concat(rows, ignore_index=True).to_csv(out / "pair_table.tsv.gz", sep="\t", index=False,
                                              float_format="%.17g", compression={"method": "gzip", "mtime": 0})
    metric.drop(columns="pair_id").to_csv(out / "auprc_input.tsv", sep="\t", index=False, float_format="%.17g")
    io.write_json(out / "checks.json", checks)
    provenance.write(out, step="ablations_regional_prepare",
                     inputs={"scores": args.scores, "labels": args.labels, "geometry": args.geometry,
                             "config": args.config},
                     outputs={"pair_table": out / "pair_table.tsv.gz", "auprc_input": out / "auprc_input.tsv",
                              "checks": out / "checks.json"},
                     parameters=cfg, code=[HERE, Path(io.__file__)])


def summarize(args):
    cfg = yaml.safe_load(Path(args.config).read_text())["regional"]
    regions, reps = cfg["regions"], cfg["reference_shuffles"]
    out = Path(args.dir)
    pairs = pd.read_csv(out / "cohort/pair_table.tsv.gz", sep="\t", float_precision="round_trip")
    auprc = pd.read_csv(out / "auprc/auprc_points.tsv", sep="\t", float_precision="round_trip")
    auprc = auprc.set_index("series_id").estimate
    native_auprc = float(auprc["score__native"])
    n_pos = int(pairs.loc[pairs.region.eq(regions[0]), "Regulated"].sum())
    replicates, correlations = [], []
    for region in regions:
        data = pairs.loc[pairs.region.eq(region)]
        for rep in reps:
            value = float(auprc[f"score__{region}_b{rep}"])
            delta_log = data[f"rna_log2_b{rep}"] - data.native_rna_log2_sum
            replicates.append(dict(region=region, replicate=rep, auprc=value, native_auprc=native_auprc,
                                   auprc_decrease_percent=float(io.relative_auprc_decrease(native_auprc, value)),
                                   rna_decrease_percent=float(data[f"percent_decrease_b{rep}"].mean()),
                                   rna_mean_log2_change=float(delta_log.mean()),
                                   n_pairs=len(data), n_positive=n_pos))
        for readout, column in [("score", "score"), ("rna", "rna_log2_sum")]:
            rho = float(spearmanr(data[f"native_{column}"], data[f"ablated_{column}"]).statistic)
            correlations.append(dict(region=region, readout=readout, spearman_all=rho, n_all=len(data),
                                     n_positive=n_pos, n_reference_shuffles=len(reps)))
    replicates = pd.DataFrame(replicates)
    summary = replicates.groupby("region", sort=False).agg(
        rna_decrease_percent=("rna_decrease_percent", "mean"),
        auprc_decrease_percent=("auprc_decrease_percent", "mean"),
        mean_auprc=("auprc", "mean"), rna_mean_log2_change=("rna_mean_log2_change", "mean")).reset_index()
    summary["native_auprc"] = native_auprc
    summary["n_pairs"], summary["n_positive"], summary["n_reference_shuffles"] = len(data), n_pos, len(reps)
    replicates.to_csv(out / "fig2d_replicates.tsv", sep="\t", index=False, float_format="%.17g")
    summary.to_csv(out / "fig2d_summary.tsv", sep="\t", index=False, float_format="%.17g")
    pd.DataFrame(correlations).to_csv(out / "s2c_spearman.tsv", sep="\t", index=False, float_format="%.17g")

    # S2b: class means of per-pair linear percent decreases (backgrounds averaged first).
    boot = cfg["s2b_bootstrap"]
    wide = pairs.pivot(index="pair_id", columns="region", values="mean_percent_decrease")[regions]
    meta = pairs.loc[pairs.region.eq(regions[0])].set_index("pair_id").loc[wide.index]
    groups = np.where(meta.Regulated.to_numpy(), 0, 1)
    estimates, draws = io.gene_bootstrap_class_means(wide.to_numpy(), meta.gene_id.to_numpy(), groups,
                                                     boot["iterations"], boot["seed"], boot["batch"])
    low, high = np.quantile(draws, [0.025, 0.975], axis=0)
    stats = []
    for g, label in enumerate(["positive", "negative"]):
        for j, region in enumerate(regions):
            stats.append(dict(region=region, **{"class": label}, estimate=estimates[g, j], ci_lower=low[g, j],
                              ci_upper=high[g, j], n_pairs=int((groups == g).sum()),
                              n_genes=int(meta.gene_id[groups == g].nunique()),
                              n_bootstrap_genes=int(meta.gene_id.nunique()), n_bootstraps=boot["iterations"],
                              n_reference_shuffles=len(reps)))
    pd.DataFrame(stats).to_csv(out / "s2b_statistics.tsv", sep="\t", index=False, float_format="%.17g")
    plotted = pd.DataFrame({"region": regions, "positive_percent": estimates[0], "negative_percent": estimates[1],
                            "positive_ci_lower": low[0], "positive_ci_upper": high[0],
                            "negative_ci_lower": low[1], "negative_ci_upper": high[1],
                            "all_pairs_percent": wide.mean().to_numpy()})
    np.testing.assert_allclose(plotted.all_pairs_percent, summary.rna_decrease_percent, atol=1e-10, rtol=0)
    plotted.to_csv(out / "s2b_plotted.tsv", sep="\t", index=False, float_format="%.17g")
    table = pd.DataFrame(draws.reshape(len(draws), -1),
                         columns=[f"{c}_{r}" for c in ["positive", "negative"] for r in regions])
    table.index.name = "draw"
    table.to_csv(out / "s2b_bootstrap_draws.tsv.gz", sep="\t", float_format="%.17g",
                 compression={"method": "gzip", "mtime": 0})
    outputs = {n: out / n for n in ["fig2d_replicates.tsv", "fig2d_summary.tsv", "s2c_spearman.tsv",
                                    "s2b_statistics.tsv", "s2b_plotted.tsv", "s2b_bootstrap_draws.tsv.gz"]}
    provenance.write(out, step="ablations_regional",
                     inputs={"pair_table": out / "cohort/pair_table.tsv.gz", "auprc_points": out / "auprc/auprc_points.tsv",
                             "config": args.config},
                     outputs=outputs, parameters=cfg, code=[HERE, Path(io.__file__),
                                                            HERE.parent / "auprc_bootstrap.R"],
                     notes="AUPRC from vendored CRISPR_comparison calculate_performance_one_pred. "
                           "RNA decrease = mean over pairs and backgrounds of 100*(1-(edited+1e-8)/(native+1e-8)).")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    for name in ["scores", "labels", "geometry", "config", "out"]:
        p.add_argument(f"--{name}", required=True)
    s = sub.add_parser("summarize")
    s.add_argument("--dir", required=True)
    s.add_argument("--config", required=True)
    args = parser.parse_args()
    {"prepare": prepare, "summarize": summarize}[args.command](args)


if __name__ == "__main__":
    main()
