"""Regenerated MPRA results versus frozen publication tables.

Requires staged release data and the outputs of the ``mpra_*`` Snakemake
rules under the configured ``results_dir/mpra``. Missing outputs fail when
release data are staged. Tolerance 1e-9 absolute.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1].parent
F2 = REPO / "figures/figure_2/source_data"
S3 = REPO / "figures/supplementary/figure_s3/source_data"
TOL = 1e-9

pytestmark = pytest.mark.requires_data


def read(path, **kw):
    if not Path(path).is_file():
        pytest.fail(f"Required validation table missing: {path}; regenerate configured paper outputs")
    return pd.read_csv(path, sep="\t", low_memory=False, dtype={"sequence_id": str, "promoter_id": str}, **kw)


def same(new, frozen, keys, columns):
    merged = frozen.merge(new, on=keys, how="left", suffixes=("_frozen", ""), validate="one_to_one")
    assert len(merged) == len(frozen) == len(new), (len(merged), len(frozen), len(new))
    for c in columns:
        a, b = merged[c].astype(float), merged[f"{c}_frozen"].astype(float)
        np.testing.assert_allclose(a, b, rtol=0, atol=TOL, err_msg=c)


def stats_equal(new, frozen, keys):
    same(new, frozen, keys, ["n", "pearson_r", "spearman_rho"])


def test_reporter_parameters_2f_2g(results_dir):
    obs = read(results_dir / "mpra" / "reporter_parameters/observations.tsv")
    obs = obs.loc[obs.eligible]
    for name, parameter in [("2f_enhancer_activity", "enhancer_activity"), ("2g_basal_strength", "basal_strength")]:
        frozen = read(F2 / f"{name}.tsv")
        same(obs.loc[obs.parameter.eq(parameter)], frozen, ["parameter", "library", "sequence_id"],
             ["mpra_value", "ag_value", "ag_raw_value", "n_partners"])
    stats = read(results_dir / "mpra" / "reporter_parameters/statistics.tsv")
    for name in ["2f", "2g"]:
        frozen = read(F2 / f"{name}_statistics.tsv")
        subset = stats.merge(frozen[["parameter", "library", "ag_scale"]], on=["parameter", "library", "ag_scale"])
        stats_equal(subset, frozen, ["parameter", "library", "ag_scale"])
    alignment = json.loads((results_dir / "mpra" / "reporter_parameters/alignment.json").read_text())
    assert alignment["n_pairs"] == 10405
    assert alignment["a"] == pytest.approx(0.5496408892383725, abs=1e-12)
    assert alignment["b"] == pytest.approx(-6.905093159582976, abs=1e-12)


def test_reporter_residuals_2h(results_dir):
    new = read(results_dir / "mpra" / "residuals/residuals.tsv")
    same(new, read(F2 / "2h_residualized_responsiveness.tsv"), ["library", "sequence_id"],
         ["mpra_value_basal", "mpra_value_resp", "ag_value_basal", "ag_value_resp", "mpra_residual", "ag_residual"])
    stats = read(results_dir / "mpra" / "residuals/statistics.tsv")
    same(stats, read(F2 / "2h_statistics.tsv"), ["library"], ["n", "pearson_r", "spearman_rho", "ccc"])
    same(read(results_dir / "mpra" / "residuals/regressions.tsv"), read(F2 / "2h_regressions.tsv"), ["library", "assay"],
         ["n", "intercept", "slope", "r_squared"])


@pytest.mark.parametrize("panel,assay,model", [
    ("S3d_mpra_equal_compatibility", "mpra", "equal_compatibility"),
    ("S3e_mpra_responsiveness", "mpra", "responsiveness_model"),
    ("S3f_mpra_inverse_basal", "mpra", "inverse_basal"),
    ("S3g_ag_equal_compatibility", "ag", "equal_compatibility"),
    ("S3h_ag_responsiveness", "ag", "responsiveness_model"),
    ("S3i_ag_inverse_basal", "ag", "inverse_basal"),
    ("2e_mpra_equal_compatibility", "mpra", "equal_compatibility"),
    ("2i_ag_equal_compatibility", "ag", "equal_compatibility"),
])
def test_reconstructions(panel, assay, model, results_dir):
    table = read(results_dir / "mpra" / f"reconstructions/{assay}_formula_comparisons.tsv.gz")
    frozen = read((F2 if panel.startswith("2") else S3) / f"{panel}.tsv")
    same(table.loc[table.model.eq(model)], frozen, ["pair_uid"], ["x", "y"])
    stats = read(results_dir / "mpra" / "reconstructions/statistics.tsv")
    letter = panel.split("_")[0]
    frozen_stats = read((F2 if panel.startswith("2") else S3) / f"{letter}_statistics.tsv")
    stats = stats.loc[stats.assay.eq(assay) & stats.model.isin(frozen_stats.model)]
    same(stats, frozen_stats, ["assay", "model"], ["n", "pearson_r", "spearman_rho"])
    if "rmse" in frozen_stats:
        same(stats, frozen_stats, ["assay", "model"], ["rmse", "n_outside_display"])


def test_basal_response_s3c(results_dir):
    new = read(results_dir / "mpra" / "basal_response/basal_response.tsv")
    same(new, read(S3 / "S3c_basal_response.tsv"), ["library", "sequence_id", "assay"], ["x_value", "y_value"])
    stats_equal(read(results_dir / "mpra" / "basal_response/statistics.tsv"), read(S3 / "S3c_statistics.tsv"), ["assay"])


def test_expression_s3b(results_dir):
    rep = read(results_dir / "mpra" / "reporter_parameters/expression_records.tsv.gz")
    ig = read(results_dir / "mpra" / "ingenome_parameters/expression_records.tsv.gz")
    new = pd.concat([rep[["context", "pair_uid", "x", "y"]], ig.loc[ig.included, ["context", "pair_uid", "x", "y"]]])
    same(new, read(S3 / "S3b_expression.tsv"), ["context", "pair_uid"], ["x", "y"])


def ingenome_corr(results_dir, panel, subgroup="pooled"):
    c = read(results_dir / "mpra" / "ingenome_parameters/correlations.tsv")
    return c.loc[c.panel.eq(panel) & c.subgroup.eq(subgroup)]


@pytest.mark.parametrize("name,table,keys,xy", [
    ("S3j_enhancer_activity", "enhancer_parameters", ["library", "enhancer_id"], ("mpra_enhancer_log2", "ag_enhancer_log2")),
    ("S3k_host_basal", "host_basal", ["library", "promoter_id", "host_id"], ("mpra_basal_log2", "ag_basal_log2")),
    ("S3n_mean_basal", "mean_basal", ["library", "promoter_id"], ("mpra_basal_log2", "ag_basal_log2")),
])
def test_ingenome_scatters(name, table, keys, xy, results_dir):
    new = read(results_dir / "mpra" / f"ingenome_parameters/{table}.tsv")
    new = new.loc[new.included].assign(x=lambda d: d[xy[0]], y=lambda d: d[xy[1]])
    same(new, read(S3 / f"{name}.tsv"), keys, ["x", "y"])
    panel = {"S3j": "enhancer_activity", "S3k": "host_basal", "S3n": "mean_basal"}[name[:3]]
    frozen = read(S3 / f"{name[:3]}_statistics.tsv")
    frozen = frozen.loc[frozen.subgroup.eq("pooled")]
    np.testing.assert_allclose(ingenome_corr(results_dir, panel)[["n", "pearson_r", "spearman_rho"]].to_numpy(float),
                               frozen[["n", "pearson_r", "spearman_rho"]].to_numpy(float), atol=TOL)


def test_ingenome_residuals_s3l(results_dir):
    new = read(results_dir / "mpra" / "ingenome_parameters/residual_responsiveness.tsv")
    same(new, read(S3 / "S3l_residualized_responsiveness.tsv"), ["library", "promoter_id"],
         ["mpra_basal_log2", "observed_presp", "ag_basal_log2", "ag_responsiveness", "mpra_residual",
          "endogenous_residual"])
    frozen = read(S3 / "S3l_statistics.tsv")
    np.testing.assert_allclose(ingenome_corr(results_dir, "residual_responsiveness")[["pearson_r", "spearman_rho"]].to_numpy(float),
                               frozen.loc[frozen.library.eq("pooled"), ["pearson_r", "spearman_rho"]].to_numpy(float),
                               atol=TOL)
    same(read(results_dir / "mpra" / "ingenome_parameters/residual_regressions.tsv"), read(S3 / "S3l_regressions.tsv"),
         ["library", "assay"], ["n", "intercept", "slope", "r_squared"])


def test_ingenome_basal_response_s3m(results_dir):
    new = read(results_dir / "mpra" / "ingenome_parameters/basal_response.tsv")
    same(new, read(S3 / "S3m_basal_response.tsv"), ["library", "promoter_id", "assay"], ["x", "y"])


def test_gene_class_s3p(results_dir):
    new = read(results_dir / "mpra" / "promoter_classes/gene_class_observations.tsv")
    same(new, read(S3 / "S3p_gene_class.tsv"), ["library", "promoter_id", "assay"], ["responsiveness"])
    frozen = read(S3 / "S3p_statistics.tsv")
    same(read(results_dir / "mpra" / "promoter_classes/gene_class_statistics.tsv"), frozen, ["assay", "gene_class"],
         ["n", "n_genes", "q1", "median", "q3", "whislo", "whishi"])


def test_motif_classes_s3q(results_dir):
    new = read(results_dir / "mpra" / "promoter_classes/motif_observations.tsv").rename(columns={"promoter_id": "sequence_id"})
    frozen = read(S3 / "S3q_motif_class.tsv")
    new = new.loc[new.included].assign(value=lambda d: d.responsiveness)
    merged = frozen.merge(new, on=["library", "sequence_id", "assay"], suffixes=("_frozen", ""), validate="one_to_one")
    assert len(merged) == len(frozen) == len(new)
    assert (merged.motif_families == merged.motif_families_frozen).all()
    np.testing.assert_allclose(merged.value, merged.value_frozen.astype(float), atol=TOL)
    same(read(results_dir / "mpra" / "promoter_classes/motif_statistics.tsv"), read(S3 / "S3q_statistics.tsv"),
         ["assay", "motif"], ["n", "q1", "median", "q3", "whislo", "whishi"])


def test_motif_transfer_is_exact_and_contiguous(release_dir):
    """Every transferred motif lies inside one exact-match mapping block of its insert."""
    ann = release_dir / "mpra_promoter_annotations_v1"
    blocks = pd.read_csv(ann / "promoter_motif_annotations.tsv", sep="\t", dtype={"sequence_id": str},
                         keep_default_na=False).set_index("sequence_id").motif_mapping_blocks.map(json.loads)
    inst = pd.read_csv(ann / "motif_instances.tsv", sep="\t", dtype={"sequence_id": str})
    for row in inst.itertuples():
        inside = [b for b in blocks[row.sequence_id] if b[0] <= row.start and row.end <= b[1]]
        if row.retained_exactly:
            assert len(inside) == 1, row
            g0, _, i0, i1 = inside[0]
            step = 1 if i1 >= i0 else -1
            ends = sorted([i0 + step * (row.start - g0), i0 + step * (row.end - 1 - g0)])
            assert [row.insert_start, row.insert_end - 1] == ends, row
        else:
            assert not inside, row


def test_constructs_rebuild(release_dir):
    sys.path.insert(0, str(REPO / "workflow/scripts/mpra"))
    import constructs

    pairs = pd.read_csv(release_dir / "mpra_reporter_observations_v1/pairs.tsv.gz", sep="\t",
                        dtype={"promoter_id": str}).sample(200, random_state=1)
    built, _, _ = constructs.build(release_dir / "mpra_reporter_constructs_v1", pairs)
    manifest = pd.read_parquet(release_dir / "mpra_reporter_constructs_v1/construct_manifest.parquet")
    full = manifest.loc[manifest.construct_condition.eq("full_construct")].set_index("pair_uid")
    assert (built.set_index("pair_uid").construct_sha256 == full.construct_sha256.reindex(built.pair_uid)).all()
