"""User sequence-edit sets on a toy genome (CPU; no model, network or real key).

Covers the ``edit_cohorts`` schema, edit-table validation and gene
resolution, input assembly and failure reasons on a small geometry, the RNA
reduction (reverse-complement restoration, alignment, member averaging,
pseudocount and effect) with a mock AG1 backend, and the AG2 call stage with
a fake client: request construction, track checks, resume, the identity
repeats and key handling.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import random
import sys
import threading
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import yaml

from scoring import cohorts
from scoring.alphagenome2 import calls, client as ag2_client, runner
from sequence_edits import ag2_profiles, edit_cohorts, prepare_edits, prepare_inference, reduce_profiles
from sequence_edits import score_profiles
from sequence_edits.native_sequence import reverse_complement

REPO = Path(__file__).resolve().parents[2]
FAKE_KEY = "FAKE-ag2-edit-key-0123456789"
AG_GEOMETRY = {"input_length": 64, "effective_input_length": 64, "output_bins": 64,
               "output_crop_bp": 0, "bin_width": 1}
PROTOCOL = "polyA plus RNA-seq-encode-paired-ended"
CONDITION = "CL:0000001"


# --------------------------------------------------------------------------- schema


def edit_file(**overrides):
    body = {"edits": "edits.tsv", "anchor": "edit", "methods": ["ag1_rna", "cerberus_rna", "ag2_rna"],
            "ag1": {"ontology_curie": "CL:0001054", "tracks": "gene_strand"},
            "cerberus": {"description": "RNA:CD14-positive monocyte female", "tracks": [3319]},
            "ag2": {"arms": ["proxy_rna"], "condition": "UBERON:0000178_CL:0001054",
                    "proxy_rna_track": {"protocol": PROTOCOL, "strand": "gene"}}}
    body.update(overrides)
    body = {k: v for k, v in body.items() if v is not None}
    return {"version": 1, "edit_cohorts": {"toy": body}}


def test_valid_edit_set_and_scoring_cohorts_absent():
    data = edit_file()
    assert cohorts.validate(data) == {}
    toy = edit_cohorts.validate(data)["toy"]
    assert toy.anchor == "edit" and toy.models == ["ag1", "cerberus", "ag2"]
    assert toy.ag1 == edit_cohorts.EditAg1("CL:0001054", "gene_strand")
    assert toy.cerberus.tracks == (3319,) and toy.cerberus.biosample() == {
        "description": "RNA:CD14-positive monocyte female"}
    assert toy.ag2.arms == ("proxy_rna",) and toy.ag2.proxy_rna_track == (PROTOCOL, "gene")


def test_example_file_holds_scoring_and_edit_cohorts():
    path = REPO / "config/scoring/cohorts.example.yaml"
    assert cohorts.load(path)
    sets = edit_cohorts.load(path)
    assert sets and all(s.anchor in ("edit", "tss") for s in sets.values())


@pytest.mark.parametrize("overrides, message", [
    ({"anchor": None}, "missing required keys ['anchor']"),
    ({"anchor": "midpoint"}, "there is no default"),
    ({"methods": ["ag1_cage"]}, "unknown ['ag1_cage']"),
    ({"methods": ["ag1_rna"]}, "'cerberus' section given but cerberus_rna is not requested"),
    ({"ag1": None}, "method ag1_rna needs an 'ag1' section"),
    ({"ag1": {"ontology_curie": "CD14", "tracks": "gene_strand"}}, "is not a CURIE"),
    ({"ag1": {"ontology_curie": "CL:0001054"}}, "missing required keys ['tracks']"),
    ({"ag1": {"ontology_curie": "CL:0001054", "tracks": "all"}}, "must be one of"),
    ({"ag1": {"ontology_curie": "CL:0001054", "tracks": [41, 41]}}, "duplicate"),
    ({"ag1": {"ontology_curie": "CL:0001054", "tracks": "gene_strand", "permutation_tracks": [1]}},
     "unknown keys ['permutation_tracks']"),
    ({"cerberus": {"tracks": "gene_strand"}}, "needs 'description'"),
    ({"ag2": {"arms": ["proxy_sc"], "condition": "EFO:0000001"}}, "single-cell arms"),
    ({"ag2": {"arms": ["proxy_rna"], "condition": "EFO:0000001"}}, "needs 'proxy_rna_track'"),
    ({"ag2": {"arms": ["proxy_rna"], "condition": "EFO:0000001", "shards": 2,
              "proxy_rna_track": {"protocol": PROTOCOL, "strand": "."}}}, "unknown keys ['shards']"),
    ({"ag2": {"arms": ["cond_rna"], "cond_rna_track": {"protocol": PROTOCOL, "strand": "."}}},
     "need 'conditioning'"),
    ({"colour": "red"}, "unknown keys ['colour']"),
])
def test_invalid_edit_sets(overrides, message):
    with pytest.raises(cohorts.CohortConfigError) as error:
        edit_cohorts.validate(edit_file(**overrides))
    assert message in str(error.value)


def test_file_needs_cohorts_or_edit_cohorts():
    with pytest.raises(cohorts.CohortConfigError, match=r"missing required keys \['cohorts'\]"):
        cohorts.validate({"version": 1})
    with pytest.raises(cohorts.CohortConfigError, match="'edit_cohorts' must be a non-empty mapping"):
        edit_cohorts.validate({"version": 1, "edit_cohorts": {}})


def test_track_rules():
    rows = [{"index": 1, "strand": "+"}, {"index": 2, "strand": "-"}, {"index": 3, "strand": "."},
            {"index": 4, "strand": "."}]
    assert edit_cohorts.resolve_tracks(rows, "gene_strand") == {"+": [1], "-": [2]}
    unstranded = edit_cohorts.resolve_tracks(rows, "unstranded")
    assert all("2 tracks" in v for v in unstranded.values())
    assert edit_cohorts.resolve_tracks(rows, (3,)) == {"+": [3], "-": [3]}
    with pytest.raises(edit_cohorts.EditTrackError, match="not among"):
        edit_cohorts.resolve_tracks(rows, (9,))
    assert edit_cohorts.output_tracks({"+": [1], "-": [2]}, {1: 2, 2: 1}) == [1, 2]
    with pytest.raises(edit_cohorts.EditTrackError, match="no strand partner"):
        edit_cohorts.output_tracks({"+": [1], "-": "undetermined"}, {})


# --------------------------------------------------------------------------- toy genome


@pytest.fixture
def toy(tmp_path):
    rng = random.Random(7)
    chrom = "".join(rng.choice("ACGT") for _ in range(400))
    fasta = tmp_path / "toy.fa"
    fasta.write_text(">chr1\n" + chrom + "\n>chr2\n" + "A" * 100 + "\n")
    Path(str(fasta) + ".fai").write_text("chr1\t400\t6\t400\t401\nchr2\t100\t413\t100\t101\n")
    gencode = pd.DataFrame([
        ("chr1", "gene", 100, 160, "+", "ENSG00000000001.3", "GENE1"),
        ("chr1", "exon", 100, 110, "+", "ENSG00000000001.3", "GENE1"),
        ("chr1", "exon", 130, 160, "+", "ENSG00000000001.3", "GENE1"),
        ("chr1", "gene", 270, 300, "-", "ENSG00000000002.1", "GENE2"),
        ("chr1", "exon", 272, 280, "-", "ENSG00000000002.1", "GENE2"),
        ("chr1", "exon", 290, 300, "-", "ENSG00000000002.1", "GENE2"),
        ("chr1", "gene", 10, 350, "+", "ENSG00000000003.1", "LONG"),
        ("chr1", "exon", 10, 20, "+", "ENSG00000000003.1", "LONG"),
        ("chr1", "exon", 340, 350, "+", "ENSG00000000003.1", "LONG"),
        ("chr2", "gene", 5, 15, "+", "ENSG00000000004.1", "DUP"),
        ("chr2", "exon", 5, 15, "+", "ENSG00000000004.1", "DUP"),
        ("chr2", "gene", 50, 60, "+", "ENSG00000000005.1", "DUP"),
        ("chr2", "exon", 50, 60, "+", "ENSG00000000005.1", "DUP"),
    ], columns=["Chromosome", "Feature", "Start", "End", "Strand", "gene_id", "gene_name"])
    annotation = tmp_path / "gencode.parquet"
    gencode.to_parquet(annotation)
    return SimpleNamespace(root=tmp_path, fasta=fasta, annotation=annotation, chrom=chrom)


def edit_rows(chrom):
    return pd.DataFrame([
        # substitution in GENE1 exon 2
        dict(edit_id="sub", chrom="chr1", start="132", end="134", ref=chrom[132:134], alt="TT",
             measuredGeneSymbol="GENE1", note="a"),
        # deletion of 5 exonic bases
        dict(edit_id="del", chrom="chr1", start="135", end="140", ref=chrom[135:140], alt="",
             measuredGeneSymbol="GENE1", note="b"),
        # insertion of 4 bases at 145
        dict(edit_id="ins", chrom="chr1", start="145", end="145", ref="", alt="GGGG",
             measuredGeneSymbol="GENE1", note="c"),
        # minus-strand gene
        dict(edit_id="minus", chrom="chr1", start="275", end="276", ref=chrom[275], alt="N",
             measuredGeneSymbol="GENE2", note="d"),
        # exons beyond a 64 bp window
        dict(edit_id="long", chrom="chr1", start="200", end="201", ref=chrom[200], alt="A",
             measuredGeneSymbol="LONG", note="e"),
    ])


def test_prepare_edits_resolves_genes_and_anchors(toy):
    table = edit_rows(toy.chrom)
    table["edit_site"] = ["131", "135", "145", "275", "200"]
    edits, genes, report = prepare_edits.prepare(table, toy.fasta, toy.annotation, "edit")
    assert list(edits.edit_id) == list(table.edit_id) and list(edits.note) == list(table.note)
    assert edits.gene_id.tolist()[:4] == ["ENSG00000000001"] * 3 + ["ENSG00000000002"]
    assert genes["ENSG00000000001"]["tss"] == 100 and genes["ENSG00000000002"]["tss"] == 299
    assert genes["ENSG00000000001"]["exon_union"] == [[100, 110], [130, 160]]
    assert edits.anchor_position.tolist() == [131, 135, 145, 275, 200]
    tss, _, _ = prepare_edits.prepare(edit_rows(toy.chrom), toy.fasta, toy.annotation, "tss")
    assert tss.anchor_position.tolist() == [100, 100, 100, 299, 10]
    assert report["length_changes"] == 2 and report["insertions"] == 1


@pytest.mark.parametrize("change, message", [
    (lambda t: t.assign(ref=["AA"] + list(t.ref[1:])), "ref differs from the hg38 FASTA"),
    (lambda t: t.assign(alt=["tt"] + list(t.alt[1:])), "uppercase"),
    (lambda t: t.assign(end=["140"] + list(t.end[1:])), "ref has 2 bases for a 8 bp interval"),
    (lambda t: t.assign(edit_id=["sub"] * len(t)), "occur more than once"),
    (lambda t: t.assign(measuredGeneSymbol=["DUP"] * len(t)), "name several genes"),
    (lambda t: t.assign(gene_id="x"), "written by preparation"),
    (lambda t: t.drop(columns=["measuredGeneSymbol"]), "Need measuredGeneEnsemblId"),
    (lambda t: t.assign(chrom="chr9"), "not in the FASTA"),
])
def test_prepare_edits_rejects(toy, change, message):
    with pytest.raises(prepare_edits.EditTableError) as error:
        prepare_edits.prepare(change(edit_rows(toy.chrom)), toy.fasta, toy.annotation, "edit")
    assert message in str(error.value)


def test_missing_annotation_is_kept(toy):
    table = edit_rows(toy.chrom).drop(columns=["measuredGeneSymbol"])
    table["measuredGeneEnsemblId"] = ["ENSG00000000001.9", "ENSG00000999999", "ENSG00000000001",
                                      "ENSG00000000002", "ENSG00000000003"]
    edits, _, report = prepare_edits.prepare(table, toy.fasta, toy.annotation, "tss")
    assert edits.failure_reason.tolist() == ["", "missing_annotation", "", "", ""]
    assert report["edits_missing_annotation"] == 1


def ag1_tracks(path: Path, rule="gene_strand"):
    candidates = [
        {"index": 7, "strand": "+", "partner": 8, "track_index": 7, "track_name": "CL:0000001 RNA",
         "output_type": "rna_seq", "biosample_name": "toy", "ontology_curie": CONDITION},
        {"index": 8, "strand": "-", "partner": 7, "track_index": 8, "track_name": "CL:0000001 RNA",
         "output_type": "rna_seq", "biosample_name": "toy", "ontology_curie": CONDITION},
        {"index": 9, "strand": ".", "partner": 9, "track_index": 9, "track_name": "CL:0000001 RNA",
         "output_type": "rna_seq", "biosample_name": "toy", "ontology_curie": CONDITION},
    ]
    sys.path.insert(0, str(REPO / "workflow/scripts/scoring"))
    import importlib
    select = importlib.import_module("select_tracks")
    frame, record = select.edit_selection("ag1", candidates, rule, {"ontology_curie": CONDITION})
    path.write_text(json.dumps(record))
    return frame, record


@pytest.fixture
def prepared(toy):
    edits, genes, _ = prepare_edits.prepare(edit_rows(toy.chrom), toy.fasta, toy.annotation, "tss")
    edits_path, genes_path = toy.root / "edits.tsv", toy.root / "genes.json"
    edits.to_csv(edits_path, sep="\t", index=False)
    genes_path.write_text(json.dumps(genes))
    tracks = toy.root / "tracks.json"
    ag1_tracks(tracks)
    checkpoint = toy.root / "checkpoint.safetensors"
    checkpoint.write_bytes(b"toy weights")
    rows, manifest = prepare_inference.build_user(
        edits_path, genes_path, "ag", tracks, toy.fasta, toy.root / "prepared", "toy", "tss",
        checkpoints=[checkpoint], geometry=AG_GEOMETRY)
    toy.edits, toy.genes, toy.tracks, toy.rows = edits_path, genes_path, tracks, {r["edit_id"]: r for r in rows}
    toy.manifest = manifest
    return toy


def read_sequence(root: Path, uid: str) -> str:
    with gzip.open(root / "prepared/sequences" / uid[:2] / f"{uid}.txt.gz", "rt") as handle:
        return handle.read()


def test_user_preparation_geometry_and_failures(prepared):
    rows, chrom = prepared.rows, prepared.chrom
    # TSS anchor 100: window [68, 132) for GENE1; exons [100,110) and [130,132) are inside,
    # [132,160) is not, so GENE1 edits cannot be read out in a 64 bp window.
    assert rows["sub"]["reference_start"] == 100 - 32
    assert rows["sub"]["failure_reason"] == "readout_outside_input"
    assert rows["minus"]["reference_start"] == 299 - 32 and rows["minus"]["failure_reason"] == "scored"
    assert rows["minus"]["readout_mask"] == [[272, 280], [290, 300]] and rows["minus"]["readout_mask_bp"] == 18
    assert rows["long"]["failure_reason"] == "window_outside_chromosome"
    reference = read_sequence(prepared.root, rows["minus"]["reference_sequence_id"])
    alternate = read_sequence(prepared.root, rows["minus"]["alternate_sequence_id"])
    assert reference == chrom[267:331]
    assert alternate == chrom[267:275] + "N" + chrom[276:331]
    manifest = prepared.manifest
    assert manifest["tracks"] == {"rna_seq": [7, 8]} and manifest["readout_tracks"] == {"+": [7], "-": [8]}
    assert manifest["edit_cohort"]["anchor"] == "tss" and manifest["model"] == "ag"
    assert [s["sequence_id"] for s in manifest["sequences"]][0] == rows["sub"]["reference_sequence_id"]


def test_length_changes_and_out_of_wrapper(toy):
    # Edit anchor 280: window [248, 312) holds the GENE2 exon union.
    rows = [
        dict(edit_id="del", chrom="chr1", start="274", end="278", ref=toy.chrom[274:278], alt="",
             measuredGeneSymbol="GENE2", edit_site="280"),
        dict(edit_id="ins", chrom="chr1", start="274", end="274", ref="", alt="CCCCCC",
             measuredGeneSymbol="GENE2", edit_site="280"),
        dict(edit_id="edge", chrom="chr1", start="309", end="309", ref="", alt="A" * 8,
             measuredGeneSymbol="GENE2", edit_site="280"),
        dict(edit_id="outside", chrom="chr1", start="320", end="321", ref=toy.chrom[320], alt="C",
             measuredGeneSymbol="GENE2", edit_site="280"),
    ]
    edits, genes, _ = prepare_edits.prepare(pd.DataFrame(rows), toy.fasta, toy.annotation, "edit")
    edits.to_csv(toy.root / "e.tsv", sep="\t", index=False)
    (toy.root / "g.json").write_text(json.dumps(genes))
    ag1_tracks(toy.root / "t.json")
    out, _ = prepare_inference.build_user(toy.root / "e.tsv", toy.root / "g.json", "ag", toy.root / "t.json",
                                          toy.fasta, toy.root / "prepared", "toy", "edit", geometry=AG_GEOMETRY)
    out = {r["edit_id"]: r for r in out}
    start = 280 - 32
    assert all(r["reference_start"] == start for r in out.values())
    deletion = read_sequence(toy.root, out["del"]["alternate_sequence_id"])
    assert deletion == toy.chrom[start:274] + toy.chrom[278:start + 64 + 4]  # native right flank extends
    insertion = read_sequence(toy.root, out["ins"]["alternate_sequence_id"])
    assert insertion == toy.chrom[start:274] + "CCCCCC" + toy.chrom[274:start + 64 - 6]
    assert out["del"]["failure_reason"] == out["ins"]["failure_reason"] == "scored"
    # 8 bases inserted at 309 would push the native flank past the 64 bp input: out of wrapper.
    assert out["edge"]["edit_in_effective_context"] and not out["edge"]["edit_in_wrapper_input"]
    assert out["edge"]["failure_reason"] == "edit_outside_input"
    assert out["edge"]["alternate_sequence_id"] == out["edge"]["reference_sequence_id"]
    assert out["outside"]["failure_reason"] == "edit_outside_input"


# --------------------------------------------------------------------------- AG1 reduction


def test_user_reduction_restores_strands_and_averages_members(prepared, monkeypatch):
    forward = {s["sequence_id"] for s in prepared.manifest["sequences"]}

    def backend(config, checkpoint):
        def predict(sequence):
            uid = hashlib.sha256(sequence.encode()).hexdigest()
            values = np.ones((64, 2), np.float32) * (np.array([1, 2], np.float32) if uid in forward
                                                        else np.array([3, 5], np.float32))
            return {"rna_seq": values}
        return predict

    monkeypatch.setattr(score_profiles, "backend", backend)
    monkeypatch.setattr(score_profiles, "STOP", False)
    profiles = prepared.root / "profiles"
    assert score_profiles.run(argparse.Namespace(manifest=prepared.root / "prepared/manifest.json",
                                                 output=profiles)) == 0
    out = prepared.root / "reduced"
    effects = reduce_profiles.main(["--manifest", str(prepared.root / "prepared/manifest.json"),
                                    "--associations", str(prepared.root / "prepared/associations.json"),
                                    "--profiles", str(profiles), "--edits", str(prepared.edits),
                                    "--out-dir", str(out)])
    members = pd.read_csv(out / "member_sums.tsv.gz", sep="\t")
    minus = members[members.edit_id.eq("minus")].set_index("orientation")
    # Minus-strand gene reads track 8: forward native column 1 (2 per base); the
    # reverse-complement member's restored column 8 is native column 0 (3 per base).
    assert minus.loc["forward", "reference_sum"] == 2 * 18
    assert minus.loc["reverse_complement", "reference_sum"] == 3 * 18
    row = effects.set_index("edit_id").loc["minus"]
    assert row.n_members == 2 and row.reference_sum == 45 and row.alternate_sum == 45
    assert row.pseudocount == pytest.approx(0.018) and row.effect_percent == 0 and row.eligible
    assert effects.set_index("edit_id").loc["sub"].failure_reason == "readout_outside_input"
    assert np.isnan(effects.set_index("edit_id").loc["sub"].effect_percent)
    assert list(effects.edit_id) == ["sub", "del", "ins", "minus", "long"]
    assert list(effects.note) == ["a", "b", "c", "d", "e"]


def test_user_reduction_deletion_effect(toy, monkeypatch):
    rows = [dict(edit_id="del", chrom="chr1", start="274", end="278", ref=toy.chrom[274:278], alt="",
                 measuredGeneSymbol="GENE2")]
    edits, genes, _ = prepare_edits.prepare(pd.DataFrame(rows), toy.fasta, toy.annotation, "tss")
    edits.to_csv(toy.root / "e.tsv", sep="\t", index=False)
    (toy.root / "g.json").write_text(json.dumps(genes))
    ag1_tracks(toy.root / "t.json")
    checkpoint = toy.root / "ck"
    checkpoint.write_bytes(b"w")
    prepare_inference.build_user(toy.root / "e.tsv", toy.root / "g.json", "ag", toy.root / "t.json",
                                 toy.fasta, toy.root / "prepared", "toy", "tss", checkpoints=[checkpoint],
                                 geometry=AG_GEOMETRY)
    monkeypatch.setattr(score_profiles, "backend",
                        lambda config, checkpoint: lambda s: {"rna_seq": np.ones((64, 2), np.float32)})
    monkeypatch.setattr(score_profiles, "STOP", False)
    score_profiles.run(argparse.Namespace(manifest=toy.root / "prepared/manifest.json",
                                          output=toy.root / "profiles"))
    effects = reduce_profiles.main(["--manifest", str(toy.root / "prepared/manifest.json"),
                                    "--associations", str(toy.root / "prepared/associations.json"),
                                    "--profiles", str(toy.root / "profiles"), "--edits", str(toy.root / "e.tsv"),
                                    "--out-dir", str(toy.root / "reduced")])
    row = effects.iloc[0]
    # Four deleted exon bases contribute zero: alternate 14 of 18 exon bases.
    eps = 0.001 * 18
    assert row.reference_sum == 18 and row.alternate_sum == 14
    assert row.effect_percent == pytest.approx(100 * np.expm1(np.log((14 + eps) / (18 + eps))), rel=1e-12)
    assert bool(row.tss_deleted) is False


# --------------------------------------------------------------------------- AG2 calls


class FakeAg2:
    """Closed-form RNA_SEQ responses; records every request."""

    def __init__(self, log, imputation="observed", drop_minus=False):
        self.log, self.lock = log, threading.Lock()
        self.imputation, self.drop_minus = imputation, drop_minus

    def predict_sequence(self, sequence, *, organism, requested_outputs, **kw):
        with self.lock:
            self.log.append({"sha": hashlib.sha256(sequence.encode()).hexdigest(), "organism": organism,
                             "outputs": list(requested_outputs), "kwargs": sorted(kw),
                             "condition": kw.get("condition"), "name": kw.get("cell_condition_name"),
                             "cells": kw.get("cell_conditioning")})
        name = (f"{PROTOCOL}_{kw['cell_condition_name']}" if "cell_conditioning" in kw
                else f"{kw['condition']}_{PROTOCOL}")
        strands = ["+", "-", "."] if not self.drop_minus else ["+", "."]
        meta = pd.DataFrame({"name": [name] * len(strands), "strand": strands,
                             "imputation_mode": "" if "cell_conditioning" in kw else self.imputation})
        position = np.arange(len(sequence), dtype=np.float32)[:, None]
        gc = np.array([c in "GC" for c in sequence], dtype=np.float32)[:, None]
        values = np.hstack([1 + gc + 0 * position, 10 + gc, 100 + gc][:len(strands)]).astype(np.float32)
        return SimpleNamespace(rna_seq=SimpleNamespace(values=values, metadata=meta, resolution=1))


@pytest.fixture
def ag2_prepared(toy, monkeypatch):
    monkeypatch.setenv(ag2_client.KEY_ENV, FAKE_KEY)
    runner.STOP.clear()
    edits, genes, _ = prepare_edits.prepare(edit_rows(toy.chrom).iloc[[3]], toy.fasta, toy.annotation, "tss")
    edits.to_csv(toy.root / "e.tsv", sep="\t", index=False)
    (toy.root / "g.json").write_text(json.dumps(genes))
    sys.path.insert(0, str(REPO / "workflow/scripts/scoring"))
    import importlib
    select = importlib.import_module("select_tracks")
    settings = {"arms": ["proxy_rna", "cond_rna"], "condition": CONDITION, "conditioning_name": "toycells",
                "proxy_rna_track": {"protocol": PROTOCOL, "strand": "gene"},
                "cond_rna_track": {"protocol": PROTOCOL, "strand": "."}}
    (toy.root / "t.json").write_text(json.dumps(select.ag2_edit_record(settings)))
    _, manifest = prepare_inference.build_user(toy.root / "e.tsv", toy.root / "g.json", "ag2", toy.root / "t.json",
                                               toy.fasta, toy.root / "prepared", "toy", "tss", geometry=AG_GEOMETRY)
    toy.manifest = manifest
    yield toy
    runner.STOP.clear()


def ag2_call(toy, label, log, **fake):
    argv = ["--manifest", str(toy.root / "prepared/manifest.json"), "--label", label,
            "--output-dir", str(toy.root / "profiles")]
    if label == "cond_rna":
        argv += ["--conditioning", str(toy.root / "cells.h5ad")]
    return ag2_profiles.main(argv, client_factory=lambda i: FakeAg2(log, **fake))


def test_ag2_requests_profiles_resume_and_reduction(ag2_prepared, monkeypatch, capsys):
    toy = ag2_prepared
    manifest = toy.manifest
    assert manifest["conditions"]["proxy_rna"]["tracks"] == {
        "RNA_SEQ": [f"{CONDITION}_{PROTOCOL}|+", f"{CONDITION}_{PROTOCOL}|-"]}
    assert manifest["conditions"]["cond_rna"]["tracks"] == {"RNA_SEQ": [f"{PROTOCOL}_toycells|."]}
    log = []
    assert ag2_call(toy, "proxy_rna", log) == 0
    sequences = [s["sequence_id"] for s in manifest["sequences"]]
    rc = {}
    for s in manifest["sequences"]:
        text = read_sequence(toy.root, s["sequence_id"])
        rc[hashlib.sha256(reverse_complement(text).encode()).hexdigest()] = s["sequence_id"]
    assert len(log) == 2 * len(sequences) + 2
    assert {e["sha"] for e in log} == set(sequences) | set(rc)
    assert all(e["outputs"] == ["RNA_SEQ"] and e["organism"] == "HOMO_SAPIENS"
               and e["kwargs"] == ["condition"] and e["condition"] == CONDITION for e in log)
    out = toy.root / "profiles"
    complete = json.loads((out / "complete_proxy_rna.json").read_text())
    assert complete["complete"] == complete["expected"] == len(log) and complete["identity_end"]
    assert json.loads((out / "identity_proxy_rna.json").read_text())["passed"]
    assert FAKE_KEY not in capsys.readouterr().out
    assert FAKE_KEY not in "".join(p.read_text() for p in out.glob("*.json"))
    # Resume: nothing is called again.
    assert ag2_call(toy, "proxy_rna", log) == 0 and len(log) == 2 * len(sequences) + 2
    # Conditioned arm: cell_conditioning and cell_condition_name, never condition.
    monkeypatch.setattr(ag2_profiles, "load_cells", lambda path, sha: "CELLS")
    (toy.root / "cells.h5ad").write_bytes(b"cells")
    cond_log = []
    assert ag2_call(toy, "cond_rna", cond_log) == 0
    assert all(e["kwargs"] == ["cell_condition_name", "cell_conditioning"] and e["cells"] == "CELLS"
               and e["name"] == "toycells" for e in cond_log)
    # Reduction: the minus-strand gene reads the '-' column (10 + GC); the RC member
    # reads the restored '-' column, native '+' (1 + GC) reversed.
    effects = reduce_profiles.main(["--manifest", str(toy.root / "prepared/manifest.json"),
                                    "--associations", str(toy.root / "prepared/associations.json"),
                                    "--profiles", str(out), "--edits", str(toy.root / "e.tsv"),
                                    "--label", "proxy_rna", "--out-dir", str(toy.root / "reduced")])
    a = json.loads((toy.root / "prepared/associations.json").read_text())[0]
    reference = read_sequence(toy.root, a["reference_sequence_id"])
    gc = np.array([c in "GC" for c in reference], dtype=float)
    mask = [(s - a["reference_start"], e - a["reference_start"]) for s, e in a["readout_mask"]]
    forward = sum((10 + gc[s:e]).sum() for s, e in mask)
    reverse = sum((1 + gc[s:e]).sum() for s, e in mask)
    members = pd.read_csv(toy.root / "reduced/member_sums.tsv.gz", sep="\t").set_index("orientation")
    assert members.loc["forward", "reference_sum"] == pytest.approx(forward, rel=1e-12)
    assert members.loc["reverse_complement", "reference_sum"] == pytest.approx(reverse, rel=1e-12)
    assert effects.iloc[0].arm == "proxy_rna" and effects.iloc[0].failure_reason == "scored"


def test_ag2_track_checks_and_missing_key(ag2_prepared, monkeypatch):
    toy = ag2_prepared
    with pytest.raises(RuntimeError, match="matched 0 response tracks"):
        ag2_call(toy, "proxy_rna", [], drop_minus=True)
    with pytest.raises(RuntimeError, match="not observed"):
        ag2_call(toy, "proxy_rna", [], imputation="imputed")
    monkeypatch.delenv(ag2_client.KEY_ENV)
    assert ag2_call(toy, "proxy_rna", []) == 2


def test_ag2_calls_stay_within_five_per_key(ag2_prepared, monkeypatch):
    toy = ag2_prepared
    state = {"now": 0, "peak": 0}
    lock = threading.Lock()

    class Slow(FakeAg2):
        def predict_sequence(self, sequence, **kw):
            with lock:
                state["now"] += 1
                state["peak"] = max(state["peak"], state["now"])
            import time
            time.sleep(0.02)
            try:
                return super().predict_sequence(sequence, **kw)
            finally:
                with lock:
                    state["now"] -= 1

    argv = ["--manifest", str(toy.root / "prepared/manifest.json"), "--label", "proxy_rna",
            "--output-dir", str(toy.root / "slow")]
    assert ag2_profiles.main(argv, client_factory=lambda i: Slow([])) == 0
    assert 1 <= state["peak"] <= calls.MAX_IN_FLIGHT_PER_KEY
