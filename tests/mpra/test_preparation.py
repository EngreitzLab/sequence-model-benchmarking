"""Sequence/preflight checks independent of model inference."""

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow/scripts"))
sys.path.insert(0, str(REPO / "workflow/scripts/mpra"))
import prepare_sequences as prep
from scoring import explicit_forward as forward


def output_dir(tmp_path, name):
    out = tmp_path / name
    out.mkdir(parents=True, exist_ok=True)
    return out


def test_shuffle_preserves_fixed_ns_and_dinucleotides():
    from collections import Counter
    seq = "ACGACGTAGCACGTNNACACGTCACGACGT"
    alt = prep.shuffle_block(seq, 991)
    assert alt == prep.shuffle_block(seq, 991)
    assert [i for i, x in enumerate(seq) if x == "N"] == [i for i, x in enumerate(alt) if x == "N"]
    assert Counter(zip(seq, seq[1:])) == Counter(zip(alt, alt[1:]))


def test_relative_fasta_and_hash_guard(tmp_path):
    out = output_dir(tmp_path, "relative_fasta")
    (out / "dna.fa").write_text(">test\nACGTNN\n")
    manifest = pd.DataFrame([dict(sequence_id="test", fasta_record="test", fasta_path="dna.fa",
                                  sequence_length=6, organism_index=0,
                                  sequence_sha256=prep.digest("ACGTNN"))])
    assert forward.load_sequences(manifest, out) == {"test": "ACGTNN"}
    manifest.loc[0, "sequence_sha256"] = prep.digest("ACGTAA")
    with pytest.raises(ValueError, match="Sequence hash differs"):
        forward.load_sequences(manifest, out)


def test_checkpoint_checksum_rejected_before_model_loading(monkeypatch,tmp_path):
    out = output_dir(tmp_path, "checkpoint_guard")
    (out / "dna.fa").write_text(">test\nACGTNN\n")
    (out / "weights.bin").write_bytes(b"checkpoint fixture")
    pd.DataFrame([dict(sequence_id="test", fasta_record="test", fasta_path="dna.fa",
                      sequence_length=6, organism_index=0)]).to_csv(out / "manifest.tsv", sep="\t", index=False)
    pd.DataFrame([dict(sequence_id="test", region_name="readout", start=0, end=6)]).to_csv(
        out / "regions.tsv", sep="\t", index=False)
    pd.DataFrame([dict(output_type="rna_seq", track_index=571, organism="human",
                      track_name="fixture", nonzero_mean=1)]).to_parquet(out / "metadata.parquet", index=False)
    monkeypatch.setattr(sys, "argv", ["explicit_forward.py", "--manifest", str(out / "manifest.tsv"),
        "--regions", str(out / "regions.tsv"), "--metadata", str(out / "metadata.parquet"),
        "--model", str(out / "weights.bin"), "--checkpoint-sha256", "0" * 64,
        "--track-config", "rna_seq:571", "--resolution", "1", "--output", str(out / "scores.parquet")])
    def forbidden():
        raise AssertionError("Model dependencies must not load before checksum validation")
    monkeypatch.setattr(forward, "require_alphagenome_deps", forbidden)
    with pytest.raises(ValueError, match="checkpoint SHA-256 differs"):
        forward.main()


@pytest.mark.requires_data
def test_reporter_readout_matches_original_scoring(release_dir,tmp_path):
    out = output_dir(tmp_path, "reporter_readout")
    args = argparse.Namespace(constructs_dir=release_dir / "mpra_reporter_constructs_v1",
        pairs=release_dir / "mpra_reporter_observations_v1/pairs.tsv.gz", max_pairs=8)
    if not args.pairs.exists():
        pytest.skip("MPRA design not staged")
    writer = prep.Writer(out, check_only=True, shards=1)
    _, report = prep.reporter(args, writer)
    assert report["construct_hash_matches"] == 8
    regions = pd.DataFrame(writer.regions).groupby("sequence_id").apply(
        lambda g: list(zip(g.start.astype(int), g.end.astype(int))), include_groups=False)
    original = pd.read_parquet(release_dir / "mpra_reporter_alphagenome_v1/rna_track571_scores.parquet",
        filters=[("construct_condition", "=", "full_construct"),
                 ("region_name", "=", "reporter_exon_union_with_barcode")],
        columns=["pair_uid", "region_intervals_construct_0based"]).set_index("pair_uid")
    for row in writer.manifest:
        expected = json.loads(original.at[row["pair_uid"], "region_intervals_construct_0based"])
        assert regions[row["sequence_id"]] == [(6212+a, 6212+b) for a, b in expected]


@pytest.mark.requires_data
def test_complete_build_hash_reports_when_available(optional_result_dir):
    base = optional_result_dir("mpra/preparation_full_check")
    for name in ["reporter/build_report.json", "endogenous/build_report.json"]:
        assert (base / name).is_file(), f"Configured preparation audit is incomplete: {base / name}"
    reporter = json.loads((base / "reporter/build_report.json").read_text())
    endogenous = json.loads((base / "endogenous/build_report.json").read_text())
    assert reporter["construct_hash_matches"] == 17067
    assert endogenous["pairs"] == 12122 and endogenous["distinct_sequences"] == 45695
    assert endogenous["pair_replicates"] == 3 * 12122

