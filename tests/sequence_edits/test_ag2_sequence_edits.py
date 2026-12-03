"""AG2 sequence-edit route against the research Task 15 PPIF profiles and the deposit.

``tests/fixtures/sequence_edits/ag2_task15_*`` hold, for two constructs, the
research profile values the reduction reads and the deposited
``ag2_prime_editing_v1`` member sums (``tests/fixtures/sequence_edits/README.md``).
The fixture test needs no data. The local-only tests skip unless
``research_root`` (config/local.yaml) holds the research Task 15 run: the full
reduction of every research profile must equal the deposited member sums
bitwise, and the repository's AG2 manifest must match the research manifest.
"""

from __future__ import annotations

import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from common import config
from sequence_edits import ag2_profiles, prepare_inference, reduce_profiles

REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "tests/fixtures/sequence_edits"
CONFIG = REPO / "config/benchmarks/sequence_edits.yaml"
ANNOTATION = REPO / "resources/reference/sequence_edits_ppif_annotation.json"
L = 1048576
RESEARCH_RUN = "sp_analysis/sp_AlphaGenome/results/task15_alphagenome2/r1_20261118/task12"
RESEARCH_MANIFEST = "sp_analysis/data/task15_alphagenome2/prepared/r1/{study}_ag2/manifest.json"
KEY = ["allele_id", "orientation", "readout"]


def fixture_case(tmp_path: Path, study: str):
    """Research-schema profiles (zero outside the kept positions) bound to a two-input manifest."""
    record = json.loads((FIXTURES / "ag2_task15_constructs.json").read_text())[study]
    manifest = {"study": study, "model": "ag2", "input_length": L, "effective_input_length": L,
                "output_bins": L, "output_crop_bp": 0, "bin_width": 1,
                "orientations": ["forward", "reverse_complement"], "shifts": [0], "output_resolution": 1,
                "conditions": record["conditions"], "sequences": record["sequences"]}
    root = tmp_path / study
    root.mkdir()
    manifest_path = root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest))
    sha = reduce_profiles.provenance.sha256(manifest_path)
    crops = np.load(FIXTURES / "ag2_task15_profile_crops.npz")
    for key in sorted({k.rsplit("/", 1)[0] for k in crops.files if k.startswith(study + "/")}):
        _, label, orientation, uid = key.split("/")
        head = record["conditions"][label]["heads"][0]
        tracks = record["conditions"][label]["tracks"][head]
        full = np.zeros((L, len(tracks)), np.float32)
        values, offset = crops[key + "/values"], 0
        for s, e in crops[key + "/runs"]:
            full[s:e] = values[offset:offset + e - s]
            offset += e - s
        provenance = {"study": study, "manifest_sha256": sha, "condition_label": label,
                      "condition": record["conditions"][label]["condition"], "sequence_id": uid,
                      "orientation": orientation, "purpose": "profile", "output_resolution": 1,
                      "tracks": {head: tracks}}
        ag2_profiles.save_profile(root / "profiles" / label / orientation / uid[:2] / f"{uid}.npz",
                                  {head.lower(): full}, {"provenance": provenance})
    (root / "associations.json").write_text(json.dumps([record["association"]]))
    pd.DataFrame(record["selected_tracks"]).to_csv(root / "selected_tracks.tsv", sep="\t", index=False)
    (root / "observations").mkdir()
    pd.DataFrame([record["allele_row"]]).to_csv(root / "observations" / record["allele_file"], sep="\t",
                                                index=False)
    return root, manifest_path, record


@pytest.mark.parametrize("study", ["ve", "swap"])
def test_ag2_reduction_reproduces_deposited_member_sums(tmp_path, study):
    """An 8 bp insertion in the CAGE window and a 161 -> 71 bp cassette across the TSS."""
    root, manifest_path, record = fixture_case(tmp_path, study)
    args = argparse.Namespace(manifest=manifest_path, associations=root / "associations.json",
                              profiles=root, observations=root / "observations", annotation=ANNOTATION,
                              config=CONFIG, selected_tracks=root / "selected_tracks.tsv",
                              out_dir=root / "reduced", edits=None, label=None)
    frame = reduce_profiles.ag2_manuscript_main(args)
    expected = pd.DataFrame(record["expected_member_sums"])
    pd.testing.assert_frame_equal(frame.reset_index(drop=True), expected.reset_index(drop=True),
                                  check_exact=True, check_dtype=False)
    assert set(frame.reference_mask_bp) == {768, 2671}
    assert record["readouts"] == reduce_profiles.ag2_manuscript_readouts(
        root / "selected_tracks.tsv", yaml.safe_load(CONFIG.read_text()))
    stored = pd.read_parquet(root / "reduced/member_sums.parquet")
    pd.testing.assert_frame_equal(stored, frame)


def test_ag2_manuscript_readouts_are_the_ag1_equivalents():
    record = json.loads((FIXTURES / "ag2_task15_constructs.json").read_text())["ve"]["readouts"]
    assert record["cage"] == {"label": "thp1", "head": "cage",
                              "tracks": ["EFO:0001253_hCAGE-fantom|+", "EFO:0001253_hCAGE-fantom|-"]}
    assert record["rna"] == {"label": "cd14", "head": "rna_seq", "tracks": [
        "UBERON:0000178_CL:0001054_polyA plus RNA-seq-encode-paired-ended|+"]}


def test_ag2_rc_columns_pair_strands():
    assert reduce_profiles.ag2_rc_columns(["a|.", "b|+", "b|-", "c|."]) == [0, 2, 1, 3]
    with pytest.raises(ValueError, match="no strand partner"):
        reduce_profiles.ag2_rc_columns(["b|+"])


def test_ag2_profile_identity_is_checked(tmp_path):
    root, manifest_path, record = fixture_case(tmp_path, "ve")
    manifest = json.loads(manifest_path.read_text())
    manifest["changed"] = True
    manifest_path.write_text(json.dumps(manifest))
    args = argparse.Namespace(manifest=manifest_path, associations=root / "associations.json",
                              profiles=root, observations=root / "observations", annotation=ANNOTATION,
                              config=CONFIG, selected_tracks=root / "selected_tracks.tsv",
                              out_dir=root / "reduced", edits=None, label=None)
    with pytest.raises(ValueError, match="manifest_sha256"):
        reduce_profiles.ag2_manuscript_main(args)


# ------------------------------------------------------------------------- local only


def research_root() -> Path:
    root = config.load().get("research_root")
    path = Path(root) if root else None
    if path is None or not (path / RESEARCH_RUN).is_dir():
        pytest.skip("research Task 15 AG2 profiles absent (research_root)")
    return path


def released_associations(study: str) -> list[dict]:
    data = Path(config.load()["data_dir"])
    frame = pd.read_csv(data / "sequence_edits_predictions_v1/associations.tsv.gz", sep="\t")
    frame = frame[frame.dataset.eq(f"{study}_ag")]
    return [dict(allele_id=r.allele_id, edit_id=r.edit_id, reference_start=int(r.reference_start),
                 reference_sequence_id=r.reference_sequence_id, alternate_sequence_id=r.alternate_sequence_id,
                 edit_in_effective_context=bool(r.edit_in_effective_context),
                 edit_in_wrapper_input=bool(r.edit_in_wrapper_input), tss_deleted=bool(r.tss_deleted),
                 observed=bool(r.observed)) for r in frame.itertuples()]


def _reduce_chunk(task):
    study, rows, out, root = task
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "associations.json").write_text(json.dumps(rows))
    data = Path(config.load()["data_dir"])
    args = argparse.Namespace(
        manifest=Path(root) / RESEARCH_MANIFEST.format(study=study), associations=out / "associations.json",
        profiles=Path(root) / RESEARCH_RUN / f"{study}_ag2", observations=data / "sequence_edits_observations_v1",
        annotation=ANNOTATION, config=CONFIG,
        selected_tracks=data / f"ag2_prime_editing_v1/{study}_selected_tracks.tsv", out_dir=out,
        edits=None, label=None)
    return reduce_profiles.ag2_manuscript_main(args)


@pytest.mark.requires_data
def test_full_reduction_of_research_profiles_equals_deposit(tmp_path):
    """Every research Task 15 profile (2,892 files, read-only) reduced; sums bitwise equal to the deposit."""
    root = research_root()
    data = Path(config.load()["data_dir"])
    tasks = []
    for study in ("ve", "swap"):
        rows = released_associations(study)
        half = len(rows) // 2
        tasks += [(study, chunk, str(tmp_path / f"{study}_{i}"), str(root))
                  for i, chunk in enumerate([rows[:half], rows[half:]])]
    with ProcessPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as pool:
        frames = list(pool.map(_reduce_chunk, tasks))
    for study in ("ve", "swap"):
        frame = pd.concat([f for f, t in zip(frames, tasks) if t[0] == study], ignore_index=True)
        deposited = pd.read_parquet(data / f"ag2_prime_editing_v1/{study}_member_sums.parquet")
        order = {k: i for i, k in enumerate(map(tuple, deposited[KEY].to_numpy()))}
        assert len(frame) == len(deposited) == len(order)
        frame = frame.iloc[np.argsort([order[tuple(k)] for k in frame[KEY].to_numpy()])].reset_index(drop=True)
        pd.testing.assert_frame_equal(frame, deposited, check_exact=True)


@pytest.mark.requires_data
def test_repository_ag2_manifest_matches_research(tmp_path):
    """Conditions, request tracks, geometry and input hashes of the manuscript AG2 preparation."""
    root = research_root()
    data = Path(config.load()["data_dir"])
    fasta = (config.load().get("reference") or {}).get("hg38_fasta")
    if not fasta or not Path(fasta).exists():
        pytest.skip("hg38 FASTA absent")
    for study, alleles in [("ve", ["chr10:81046471:GGAAG>AGCCA", "chr10:81107165:G>GAAGTAGGC"]),
                           ("swap", ["chr10:81106774-81107400_PPIF_promoter_105_Barcode-1_417"])]:
        research = json.loads((root / RESEARCH_MANIFEST.format(study=study)).read_text())
        out = tmp_path / study
        rows = prepare_inference.build(data / "sequence_edits_observations_v1",
                                       data / "sequence_edits_predictions_v1/inference_runs.json",
                                       ANNOTATION, fasta, f"{study}_ag2", out, allele_ids=alleles,
                                       ag2_tracks=data / f"ag2_prime_editing_v1/{study}_selected_tracks.tsv")
        ours = json.loads((out / "manifest.json").read_text())
        assert ours["conditions"] == research["conditions"]
        for key in ["input_length", "effective_input_length", "orientations", "shifts", "output_resolution",
                    "bin_width", "output_bins", "output_crop_bp", "float_dtype", "profile_orientation"]:
            assert ours[key] == research[key], key
        assert {s["sequence_id"] for s in ours["sequences"]} <= {s["sequence_id"] for s in research["sequences"]}
        released = {r["allele_id"]: r for r in released_associations(study)}
        for row in rows:
            assert row["dataset"] == f"{study}_ag2"
            for column in ["reference_start", "reference_sequence_id", "alternate_sequence_id",
                           "edit_in_effective_context", "edit_in_wrapper_input", "tss_deleted"]:
                assert row[column] == released[row["allele_id"]][column], column
