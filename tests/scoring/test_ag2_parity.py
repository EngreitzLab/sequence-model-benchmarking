"""AG2 reducers and plans against saved manuscript and research calls.

Committed fixtures (``tests/fixtures/scoring/ag2/``) hold a few manuscript
Task 15 K562 calls and the deposited scores of the same pairs. Tests marked
local run only where the research workspace (``research_root`` in
``config/local.yaml``) is readable; Task 16 data are unpublished and are read
in place, never copied.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from common import config
from scoring.alphagenome2 import gradient, permutation
from scoring.annotation import Element, load_genes
from scoring.geometry import gradient_eligible
from scoring.sequence import IndexedFasta

REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "tests/fixtures/scoring/ag2"
RESEARCH = Path(config.load().get("research_root") or "/nonexistent") / "sp_analysis"
HG38_SIZES = {"chr1": 248956422}
local = pytest.mark.skipif(not (RESEARCH / "data/hg38/hg38.fa").exists(),
                           reason="research workspace not available")
SETTINGS_K562 = {"arms": ["proxy_rna"], "condition": "EFO:0002067",
                 "proxy_rna_track": {"protocol": "polyA plus RNA-seq-encode-paired-ended", "strand": "."}}


def fixture_values(frame: pd.DataFrame):
    values = {}
    for r in frame[frame.is_within_context].to_dict("records"):
        values[permutation.ref_task_id("proxy_rna", "EFO:0002067", r)] = {"rna_exon_sum": float(r["ref_value"])}
        for p, v in enumerate(str(r["alt_values"]).split(",")):
            values[permutation.alt_task_id("proxy_rna", "alternate", r, p)] = {"rna_exon_sum": float(v)}
    return values


def test_reducer_reproduces_deposited_k562_permutation_scores():
    frame = pd.read_csv(FIXTURES / "task15_k562_permutation_calls.tsv", sep="\t")
    frame["edge_window"] = False
    table = permutation.score_arm(frame, fixture_values(frame), "proxy_rna", SETTINGS_K562, "K562",
                                  frame[["element_id"]])
    assert table["failure_reason"].replace({"pending": "scored"}).tolist() == \
        frame["deposited_failure_reason"].tolist()
    scored = table["failure_reason"].eq("scored")
    assert scored.sum() == 22 and table.loc[scored, "n_permutations"].eq(10).all()
    diff = (table.loc[scored, "score_oriented"] - frame.loc[scored, "deposited_score_oriented"]).abs()
    assert diff.max() < 1e-14
    assert set(table.loc[scored, "context_window"]) == {131072, 524288, 1048576}


@pytest.mark.requires_data
def test_permutation_fixture_matches_the_deposit(release_dir):
    frame = pd.read_csv(FIXTURES / "task15_k562_permutation_calls.tsv", sep="\t")
    deposit = pd.read_csv(release_dir / "alphagenome2_crispri_scores_v1/k562_permutation.tsv.gz", sep="\t")
    merged = frame.merge(deposit, left_on=["chrom", "start", "end", "gene_id"],
                         right_on=["chr", "start", "end", "TargetGeneEnsemblID"], validate="one_to_one")
    assert len(merged) == len(frame)
    assert merged["failure_reason_y"].tolist() == merged["deposited_failure_reason"].tolist()
    np.testing.assert_array_equal(merged["score_oriented"], merged["deposited_score_oriented"])


def test_gradient_eligibility_and_normalization_reproduce_the_deposit():
    frame = pd.read_csv(FIXTURES / "task15_k562_gradient_geometry.tsv", sep="\t")
    for r in frame.itertuples():
        if r.gene_status != "ok":
            assert r.deposited_failure_reason == "gene_not_in_server_annotation"
            continue
        start = int(r.interval_start)
        assert int(r.interval_end) - start == gradient.SEQUENCE_LENGTH
        eligible = r.chr == r.interval_chr and gradient_eligible(
            Element("", r.chr, r.start, r.end), start, gradient.SEQUENCE_LENGTH, HG38_SIZES[r.chr])
        assert eligible == r.deposited_is_within_context
        if eligible:
            normalized = r.raw_score / (r.mean_abs_gradient + gradient.NORM_EPS)
            assert normalized == pytest.approx(r.deposited_normalized_score, rel=1e-12)
        else:
            assert math.isnan(r.deposited_normalized_score)


# --- research workspace (local only) ---------------------------------------------------------


@local
@pytest.mark.parametrize("cell", ["GM12878", "HCT116", "Jurkat"])
def test_plan_reproduces_task15_heldout_manifest(cell):
    """Windows, hashes, exon unions, seeds and every alternate of the Task 15 r3 build."""
    prep = RESEARCH / "data/task15_alphagenome2/prepared/r3/permutation"
    table = pd.read_csv(RESEARCH / f"data/CRISPRi/heldout/heldout_pairs_{cell}.tsv", sep="\t", low_memory=False)
    genes = load_genes(RESEARCH / "data/hg38/gencode.v46.annotation.parquet", table["gene_id"].astype(str))
    with IndexedFasta(RESEARCH / "data/hg38/hg38.fa") as fasta:
        rows = permutation.plan_pairs(table, genes, fasta)
    research = pd.read_parquet(prep / "pairs.parquet")
    research = research[research.cohort.eq(f"heldout_{cell}")].sort_values("input_row").reset_index(drop=True)
    tasks = pd.read_parquet(prep / "tasks.parquet", columns=["task_id", "mutant_sha256", "intervals",
                                                             "sequence_sha256"]).set_index("task_id")
    assert len(rows) == len(research)
    for mine, theirs in zip(rows, research.itertuples()):
        assert mine["failure_reason"] == theirs.failure_reason
        if not theirs.is_within_context:
            continue
        assert (mine["context_window"], mine["window_start"]) == (theirs.context_window, theirs.window_start)
        assert mine["seeds"] == theirs.seeds and mine["region_sha256"] == theirs.region_sha256
        ref = tasks.loc[theirs.reference_task_id]
        assert mine["intervals"] == ref.intervals and mine["sequence_sha256"] == ref.sequence_sha256
        shas = tasks.loc[json.loads(theirs.alternate_task_ids), "mutant_sha256"].tolist()
        assert [permutation.sha_text(a) for a in mine["alternates"]] == shas


TASK16 = RESEARCH / "sp_AlphaGenome/results/task16_igvf_resubmission/r2_20261124/AG2/permutation"
TASK16_PREP = RESEARCH / "data/task16_igvf_resubmission/prepared"
TELO = {"arms": ["proxy_rna", "cond_rna", "proxy_sc", "cond_sc", "cond_den"],
        "condition": "UBERON:0002257_CL:0002592", "conditioning_name": "teloHCASMC",
        "proxy_rna_track": {"protocol": "total RNA-seq-encode-paired-ended", "strand": "gene"},
        "cond_rna_track": {"protocol": "total RNA-seq-encode-paired-ended", "strand": "."}}


def research_id_to_mine(task_id: str) -> str:
    """Task 16 IDs carry the cohort in alternate IDs; the repository's do not."""
    parts = task_id.split("|")
    if parts[0] == "ref":
        return task_id
    return "|".join([parts[0], parts[1]] + parts[3:])


@pytest.fixture(scope="module")
def telo_plan():
    table = pd.read_csv(TASK16_PREP / "pairs/teloHCASMC_pairs.tsv", sep="\t", low_memory=False)
    genes = load_genes(RESEARCH / "data/hg38/gencode.v46.annotation.parquet", table["gene_id"].astype(str))
    with IndexedFasta(RESEARCH / "data/hg38/hg38.fa") as fasta:
        rows = permutation.plan_pairs(table, genes, fasta)
    return table, rows, permutation.plan_tasks(rows, TELO, 1)


@local
@pytest.mark.skipif(not TASK16.exists(), reason="Task 16 results not available")
def test_plan_reproduces_task16_telohcasmc_manifests(telo_plan):
    _, rows, tasks = telo_plan
    for callset in ("proxy_rna", "cond_rna", "proxy_sc", "cond_sc"):
        theirs = pd.read_parquet(TASK16_PREP / f"ag2/teloHCASMC/tasks_{callset}.parquet")
        theirs = theirs.assign(task_id=theirs.task_id.map(research_id_to_mine)).set_index("task_id")
        mine = tasks[callset].set_index("task_id")
        assert set(mine.index) == set(theirs.index), callset
        columns = ["kind", "length", "window_start", "mutant_lo", "mutant_sha256", "sequence_sha256",
                   "track_name", "track_strand", "intervals", "target_gene_id", "target_gene_strand",
                   "requested_outputs"]
        a = mine.loc[theirs.index, columns].astype(str)
        b = theirs[columns].astype(str).replace({"None": "nan"})
        a = a.replace({"None": "nan"})
        assert (a == b).all().all(), (callset, (a != b).sum().to_dict())


@local
@pytest.mark.skipif(not TASK16.exists(), reason="Task 16 results not available")
def test_reducer_reproduces_task16_telohcasmc_scores(telo_plan):
    table, rows, _ = telo_plan
    pairs = permutation.pairs_frame(rows)
    stores = {"proxy_rna": "proxy_rna", "cond_rna": "cond_rna", "proxy_sc": "proxy_sc",
              "cond_sc": "cond_sc", "cond_den": "cond_sc"}
    for arm, store in stores.items():
        values = pd.read_parquet(TASK16 / store / "teloHCASMC/values.parquet")
        cols = [c for c in values.columns if c in {"rna_exon_sum", "ref_sc_ge", "alt_sc_ge", "ref_sc_den",
                                                    "alt_sc_den"}]
        merged = {research_id_to_mine(t): {c: v for c, v in zip(cols, vals)}
                  for t, *vals in values[["task_id", *cols]].itertuples(index=False)}
        mine = permutation.score_arm(pairs, merged, arm, TELO, "teloHCASMC", table)
        theirs = pd.read_csv(TASK16 / arm / "teloHCASMC/scores.tsv", sep="\t", low_memory=False)
        assert len(mine) == len(theirs)
        assert (mine.failure_reason.to_numpy() == theirs.failure_reason.to_numpy()).all(), arm
        scored = mine.failure_reason.eq("scored").to_numpy()
        assert scored.sum() == 1714
        diff = np.abs(mine.score_oriented.to_numpy()[scored] - theirs.score_oriented.to_numpy()[scored])
        assert diff.max() < 1e-12, arm
        assert (mine.track_name.to_numpy()[scored] == theirs.track_name.to_numpy()[scored]).all(), arm


@local
def test_conditioning_rebuild_matches_task16_cells():
    anndata = pytest.importorskip("anndata")
    import scipy.sparse as sp

    from scoring.alphagenome2 import conditioning as cond

    saved_path = TASK16_PREP / "conditioning/WTC11_EC_d0_cells256.h5ad"
    if not saved_path.exists():
        pytest.skip("Task 16 conditioning sets not available")
    saved = anndata.read_h5ad(saved_path)
    source = Path(saved.uns["source"])
    if not source.exists():
        pytest.skip("Task 16 conditioning source not available")
    adata = anndata.read_h5ad(source)
    selected = cond.select_cells(adata.obs, "all")
    rows = selected[cond.sample_cells(len(selected))]
    bases, names, _ = cond.gencode_genes(RESEARCH / "data/hg38/gencode.v46.annotation.parquet")
    counts, genes, _, _ = cond.build_counts(sp.csr_matrix(adata.layers["counts"][rows]),
                                         adata.var["gene_id_base"].astype(str).to_numpy(), bases, names)
    assert list(adata.obs_names[rows]) == list(saved.obs_names)
    # The research Ensembl-indexed sets kept valid IDs absent from GENCODE v46 (26 genes,
    # 2.3e-5 of the UMIs here); the repository maps every gene to v46.
    in_v46 = saved.var_names.isin(list(bases))
    assert int((~in_v46).sum()) == 26
    assert list(genes) == list(saved.var_names[in_v46])
    assert (counts != sp.csr_matrix(saved.X)[:, in_v46]).nnz == 0
