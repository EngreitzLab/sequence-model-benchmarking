#!/usr/bin/env python3
"""Responsiveness by gene class (S3p) and promoter motif family (S3q).

Gene class: exact gene-symbol join of promoter estimates to the K562
ubiquitousExpressedGene.Feature labels; the cohort is the common set of
eligible estimates in all three assays with a known label.

Motifs: ProCapNet ENCFF070AVM families transferred to each assayed insert
(exact contiguous matches only, from the annotation artifact). Estimates
with exactly one target family (TATA, ETS or YY1) are included; mixed and
unannotated inserts are excluded.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import config, provenance  # noqa: E402
import estimators as est  # noqa: E402

KEYS = ["library", "promoter_id"]
ASSAYS = [("mpra", "mpra_value"), ("ag_mpra", "ag_value"), ("ag_endogenous", "ag_responsiveness")]


def estimates(obs_path, prom_path):
    obs = pd.read_csv(obs_path, sep="\t", dtype={"sequence_id": str})
    rep = obs.loc[obs.parameter.eq("responsiveness") & obs.eligible].rename(columns={"sequence_id": "promoter_id"})
    rep = rep[KEYS + ["gene_name", "mpra_value", "ag_value"]]
    endo = pd.read_csv(prom_path, sep="\t", dtype={"promoter_id": str})
    endo = endo.loc[endo.included, KEYS + ["gene_name", "ag_responsiveness", "observed_presp"]].rename(
        columns={"gene_name": "endogenous_gene_name"})
    data = rep.merge(endo, on=KEYS, how="left", validate="one_to_one")
    named = data.endogenous_gene_name.notna()
    assert (data.loc[named, "endogenous_gene_name"] == data.loc[named, "gene_name"]).all()
    assert np.allclose(data.loc[named, "observed_presp"], data.loc[named, "mpra_value"], rtol=0, atol=1e-12)
    return data


def long_format(frame, positions):
    frames = []
    for assay, column in ASSAYS:
        f = frame.copy()
        f["assay"], f["responsiveness"] = assay, f[column]
        f["box_position"] = positions(assay, f)
        f["x"], f["y"] = f.box_position + f.jitter_offset, f.responsiveness
        frames.append(f)
    return pd.concat(frames, ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reporter-observations", required=True)
    parser.add_argument("--ingenome-promoters", required=True)
    parser.add_argument("--annotations-dir", required=True, help="mpra_promoter_annotations_v1 artifact")
    parser.add_argument("--benchmark-config", default=str(config.REPO_ROOT / "config/benchmarks/mpra.yaml"))
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    bench = config.benchmark_config({"benchmarks": {"mpra": args.benchmark_config}}, "mpra")
    ann = Path(args.annotations_dir)
    paths = {"reporter_observations": Path(args.reporter_observations),
             "ingenome_promoters": Path(args.ingenome_promoters),
             "gene_labels": ann / "gene_class_labels.tsv", "motifs": ann / "promoter_motif_annotations.tsv",
             "benchmark_config": Path(args.benchmark_config)}
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    data = estimates(paths["reporter_observations"], paths["ingenome_promoters"])
    data["jitter_offset"] = [est.jitter(r.library, r.promoter_id) for r in data.itertuples()]
    order = {a: i * 1.15 for i, (a, _) in enumerate(ASSAYS)}

    # Gene class.
    gc = bench["gene_class"]
    genes = pd.read_csv(paths["gene_labels"], sep="\t")
    genes["gene_class"] = genes.ubiquitous_expressed_gene.map({v: k for k, v in gc["classes"].items()})
    audit = data.merge(genes, on="gene_name", how="left", validate="many_to_one")
    audit["in_endogenous_cohort"] = np.isfinite(audit.ag_responsiveness)
    audit["has_gene_label"] = audit.gene_class.notna()
    audit["included"] = audit.in_endogenous_cohort & audit.has_gene_label
    audit["exclusion_reason"] = [";".join(r for r, bad in [
        ("promoter_gene_absent_from_feature_table", not row.has_gene_label),
        ("not_in_common_endogenous_parameter_cohort", not row.in_endogenous_cohort)] if bad)
        for row in audit.itertuples()]
    common = audit.loc[audit.included].copy()
    assert len(common) == gc["expected_estimates_per_assay"]
    assert common.gene_class.value_counts().to_dict() == gc["expected_class_counts"]
    shift = {"housekeeping": -0.18, "non_housekeeping": 0.18}
    gene_obs = long_format(common, lambda a, f: order[a] + f.gene_class.map(shift))
    gene_stats = pd.DataFrame([dict(assay=a, gene_class=k, n_unique_promoters=g.promoter_id.nunique(),
                                    n_genes=g.feature_gene_id.nunique(), **est.box_statistics(g.responsiveness),
                                    mean=float(g.responsiveness.mean()), sd=float(g.responsiveness.std(ddof=1)))
                               for (a, k), g in gene_obs.groupby(["assay", "gene_class"])])

    # Motif families.
    motifs = pd.read_csv(paths["motifs"], sep="\t", dtype={"sequence_id": str}, keep_default_na=False)
    families = set(bench["motifs"]["families"])
    m = data.merge(motifs[["sequence_id", "motif_families", "motif_mapping_status", "motif_coverage",
                           "motif_hit_count"]].rename(columns={"sequence_id": "promoter_id"}),
                   on="promoter_id", how="left", validate="many_to_one", indicator=True)
    assert m._merge.eq("both").all()
    m = m.drop(columns="_merge")
    single = m.motif_families.isin(families)
    m["motif_class_reason"] = np.select(
        [m.motif_families.eq(""), m.motif_families.str.contains(";"), single],
        ["no_target_motif_call", "multiple_target_motif_families", ""], "unexpected_family")
    motif_obs = long_format(m, lambda a, f: order[a] + f.motif_families.map({"TATA": -0.26, "ETS": 0, "YY1": 0.26}))
    motif_obs["included"] = motif_obs.motif_class_reason.eq("") & np.isfinite(motif_obs.responsiveness)
    motif_obs["exclusion_reason"] = np.where(
        motif_obs.motif_class_reason.ne(""), motif_obs.motif_class_reason,
        np.where(motif_obs.included, "", "no_eligible_endogenous_response_fit"))
    counts = motif_obs.loc[motif_obs.included].groupby("assay").size().to_dict()
    assert counts == bench["motifs"]["expected"], counts
    motif_stats = pd.DataFrame([dict(assay=a, motif=k, **est.box_statistics(g.responsiveness))
                                for (a, k), g in motif_obs.loc[motif_obs.included].groupby(["assay", "motif_families"])])

    files = {"gene_class_observations": out / "gene_class_observations.tsv",
             "gene_class_statistics": out / "gene_class_statistics.tsv",
             "gene_class_audit": out / "gene_class_audit.tsv",
             "motif_observations": out / "motif_observations.tsv",
             "motif_statistics": out / "motif_statistics.tsv"}
    gene_obs.to_csv(files["gene_class_observations"], sep="\t", index=False)
    gene_stats.to_csv(files["gene_class_statistics"], sep="\t", index=False)
    audit.to_csv(files["gene_class_audit"], sep="\t", index=False)
    motif_obs.to_csv(files["motif_observations"], sep="\t", index=False)
    motif_stats.to_csv(files["motif_statistics"], sep="\t", index=False)
    provenance.write(out, step="mpra_promoter_classes", inputs=paths, outputs=files,
                     parameters=dict(gene_class=gc, motifs=bench["motifs"]),
                     code=[__file__, Path(__file__).with_name("estimators.py")])
    print(gene_stats[["assay", "gene_class", "n", "n_genes", "median"]].to_string(index=False))
    print(motif_stats[["assay", "motif", "n", "median"]].to_string(index=False))


if __name__ == "__main__":
    main()
