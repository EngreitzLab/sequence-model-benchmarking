"""A user edit set built from the released PPIF alleles reproduces the manuscript RNA preparation.

The released Variant-EFFECTS promoter alleles (anchor ``edit``, with
``edit_site`` the source edit site), Variant-EFFECTS enhancer alleles and
SWAP-seq constructs (anchor ``tss``) are written as user edit tables with
target gene PPIF and prepared by the user route for AG1 and Cerberus. Every
reference and alternate sequence hash, window start and eligibility flag
equals the released manuscript associations; the readout mask is the
manuscript's 2,671 bp exon union; the track rules select the manuscript RNA
tracks (AG1 41, Cerberus 3319, AG2 the AG1-41 equivalent); and the user
geometry equals the released runs. Local only: needs the released artifacts,
the hg38 FASTA, the GENCODE v46 parquet and the AG1 track metadata.
"""

from __future__ import annotations

import importlib
import json
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

from common import config
from sequence_edits import edit_cohorts, prepare_edits, prepare_inference

REPO = Path(__file__).resolve().parents[2]
ANNOTATION = json.loads((REPO / "resources/reference/sequence_edits_ppif_annotation.json").read_text())
SPEC = yaml.safe_load((REPO / "config/benchmarks/sequence_edits.yaml").read_text())
COMPARED = ["reference_start", "reference_sequence_id", "alternate_sequence_id",
            "edit_in_effective_context", "edit_in_wrapper_input", "tss_deleted"]
CERBERUS_TABLE = REPO / "resources/reference/scoring/cerberus_rna_tracks.tsv"


def select_tracks():
    sys.path.insert(0, str(REPO / "workflow/scripts/scoring"))
    return importlib.import_module("select_tracks")


@pytest.fixture(scope="module")
def local():
    cfg = config.load()
    data = Path(cfg["data_dir"])
    reference = cfg.get("reference") or {}
    paths = {"fasta": reference.get("hg38_fasta"), "gencode": reference.get("gencode_v46_annotation"),
             "metadata": reference.get("alphagenome_track_metadata_human")}
    if not (data / "sequence_edits_observations_v1").is_dir() or not all(p and Path(p).exists()
                                                                          for p in paths.values()):
        pytest.skip("released sequence-edit artifacts or local references absent")
    return {"data": data, **{k: Path(v) for k, v in paths.items()}}


def user_tables(data: Path) -> dict:
    obs = data / "sequence_edits_observations_v1"
    ve = pd.read_csv(obs / "variant_effects_alleles.tsv", sep="\t", dtype=str, keep_default_na=False)
    swap = pd.read_csv(obs / "swap_seq_constructs.tsv", sep="\t", dtype=str, keep_default_na=False)

    def table(frame, alt, site):
        out = pd.DataFrame({"edit_id": frame.allele_id, "chrom": "chr10", "start": frame.hg38_start,
                            "end": (frame.hg38_start.astype(int) + frame.hg38_ref.str.len()).astype(str),
                            "ref": frame.hg38_ref, "alt": frame[alt], "measuredGeneSymbol": "PPIF",
                            "source_edit_id": frame.edit_id})
        if site:
            out["edit_site"] = frame.anchor_hg38
        return out

    return {"ve_promoter": ("ve", "edit", table(ve[ve.kind == "promoter"], "hg38_alt", True)),
            "ve_enhancer": ("ve", "tss", table(ve[ve.kind == "enhancer"], "hg38_alt", False)),
            "swap": ("swap", "tss", table(swap, "cassette", False))}


def test_user_geometry_equals_released_runs(local):
    runs = json.loads((local["data"] / "sequence_edits_predictions_v1/inference_runs.json").read_text())["runs"]
    for model in ("ag", "cerberus"):
        for study in ("ve", "swap"):
            run = runs[f"{study}_{model}"]
            assert prepare_inference.GEOMETRY[model] == {k: run[k] for k in prepare_inference.GEOMETRY[model]}
            assert run["orientations"] == prepare_inference.ORIENTATIONS and run["shifts"] == [0]
    assert prepare_inference.GEOMETRY["ag2"] == prepare_inference.GEOMETRY["ag"]


def test_track_rules_select_the_manuscript_rna_tracks(local, tmp_path):
    st = select_tracks()
    _, ag1 = st.edit_selection("ag1", edit_cohorts.ag1_candidates(local["metadata"], "CL:0001054"),
                               "gene_strand", {"ontology_curie": "CL:0001054"})
    assert ag1["readout_tracks"]["+"] == SPEC["readouts"]["rna"]["tracks"]["ag"] == [41]
    biosample = {"description": "RNA:CD14-positive monocyte female"}
    _, cerberus = st.edit_selection("cerberus", edit_cohorts.cerberus_candidates(CERBERUS_TABLE, biosample),
                                    "gene_strand", biosample)
    assert cerberus["readout_tracks"]["+"] == SPEC["readouts"]["rna"]["tracks"]["cerberus"] == [3319]
    runs = json.loads((local["data"] / "sequence_edits_predictions_v1/inference_runs.json").read_text())["runs"]
    for model, record in (("ag", ag1), ("cerberus", cerberus)):
        released = {int(r.get("track_index", r.get("Unnamed: 0"))): r for r in runs[f"ve_{model}"]["selected_tracks"]}
        for row in record["selected_tracks"]:
            for key, value in row.items():
                if key in released[row["track_index"]]:
                    assert str(released[row["track_index"]][key]) == str(value), (model, key)
    ag2 = st.ag2_edit_record({"arms": ["proxy_rna"], "condition": SPEC["ag2_api"]["rna_condition"],
                              "proxy_rna_track": {"protocol": "polyA plus RNA-seq-encode-paired-ended",
                                                  "strand": "gene"}})
    selected = pd.read_csv(local["data"] / "ag2_prime_editing_v1/ve_selected_tracks.tsv", sep="\t", dtype=str,
                           keep_default_na=False)
    row = selected[selected.ag1_equivalent.eq("41")].iloc[0]
    assert ag2["arms"]["proxy_rna"]["readout"]["+"] == f"{row['name']}|{row['strand']}"
    assert row["condition"] == SPEC["ag2_api"]["rna_condition"]


@pytest.mark.parametrize("name", ["ve_promoter", "ve_enhancer", "swap"])
def test_user_preparation_equals_manuscript(local, tmp_path, name):
    study, anchor, table = user_tables(local["data"])[name]
    edits, genes, report = prepare_edits.prepare(table, local["fasta"], local["gencode"], anchor)
    assert report["genes"] == 1 and set(edits.gene_id) == {"ENSG00000108179"}
    gene = genes["ENSG00000108179"]
    assert gene["tss"] == ANNOTATION["tss"]["hg38"]
    assert gene["exon_union"] == ANNOTATION["hg38_exon_union"]
    edits.to_csv(tmp_path / "edits.tsv", sep="\t", index=False)
    (tmp_path / "genes.json").write_text(json.dumps(genes))
    st = select_tracks()
    tracks = {
        "ag": st.edit_selection("ag1", edit_cohorts.ag1_candidates(local["metadata"], "CL:0001054"),
                                "gene_strand", {"ontology_curie": "CL:0001054"})[1],
        "cerberus": st.edit_selection("cerberus", edit_cohorts.cerberus_candidates(
            CERBERUS_TABLE, {"description": "RNA:CD14-positive monocyte female"}), "gene_strand",
            {"description": "RNA:CD14-positive monocyte female"})[1]}
    released = pd.read_csv(local["data"] / "sequence_edits_predictions_v1/associations.tsv.gz", sep="\t")
    for model, record in tracks.items():
        (tmp_path / f"{model}.json").write_text(json.dumps(record))
        rows, manifest = prepare_inference.build_user(
            tmp_path / "edits.tsv", tmp_path / "genes.json", model, tmp_path / f"{model}.json",
            local["fasta"], tmp_path / model, name, anchor, write_sequences=False)
        ours = pd.DataFrame(rows).set_index("edit_id")
        expected = released[released.dataset.eq(f"{study}_{model}")].set_index("allele_id").loc[ours.index]
        assert len(ours) == len(table)
        for column in COMPARED:
            assert (ours[column].astype(str) == expected[column].astype(str)).all(), (model, column)
        assert ours.failure_reason.eq("scored").all() and ours.eligible.all()
        assert all(m == ANNOTATION["hg38_exon_union"] for m in ours.readout_mask)
        assert ours.readout_mask_bp.eq(SPEC["readouts"]["rna"]["mask_bp"]).all()
        # Mask coordinates in each input are the manuscript's (exon union - reference start).
        for row in rows[:3]:
            relative = [[s - row["reference_start"], e - row["reference_start"]] for s, e in row["readout_mask"]]
            manuscript = [[s - int(expected.loc[row["edit_id"], "reference_start"]),
                           e - int(expected.loc[row["edit_id"], "reference_start"])]
                          for s, e in ANNOTATION["hg38_exon_union"]]
            assert relative == manuscript
        assert {k: manifest[k] for k in prepare_inference.GEOMETRY[model]} == prepare_inference.GEOMETRY[model]
        assert manifest["orientations"] == ["forward", "reverse_complement"] and manifest["shifts"] == [0]
