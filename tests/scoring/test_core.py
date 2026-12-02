"""CPU tests of the shared scoring building blocks (no model weights)."""

from __future__ import annotations

import json
import random
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scoring.annotation import Element, Gene, exon_bin_weights, exon_mask, load_genes, merge_intervals
from scoring.cerberus.prepare import build_track_config
from scoring.geometry import (
    choose_context_window,
    element_in_real_sequence,
    gradient_eligible,
    gradient_windows,
    permutation_placement,
    score_window_label,
    window_center,
)
from scoring.pairs import prefilter_reachable, prepare_pairs
from scoring.sequence import IndexedFasta, extract_padded
from scoring.shuffle import LegacySeedStream, check_shuffle, dinucleotide_shuffle, permute_interval
from scoring.tracks import TrackInfo, permutation_gene_tracks, strand_matched

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "scoring"
EXPECTED = Path(__file__).resolve().parents[1] / "expected" / "scoring"


def test_wtc11_cerberus_permutation_track_selection():
    reference = Path(__file__).resolve().parents[2] / "resources/reference/scoring"
    tracks = pd.read_csv(reference / "cerberus_candidate_tracks.tsv", sep="\t", index_col=0)
    experiments = json.loads((reference / "cerberus_experiments.json").read_text())
    cells, _, _, _ = build_track_config(tracks, experiments)
    wtc11 = cells["WTC11"]
    proxy = next(group for group in wtc11["gradient_groups"] if group["strand_sum_proxy"])
    assert [experiment["experiment"] for experiment in proxy["experiments"]] == ["ENCSR450EXF", "ENCSR673UKZ"]
    assert wtc11["permutation_groups"][0]["experiments"] == [
        {"experiment": "ENCSR450EXF", "members": [{".": [3878, 3879]}]}
    ]


def gene(start=100_000, end=120_000, exons=((100_000, 101_000), (119_000, 120_000)), strand="+"):
    return Gene("ENSG1", "G1", "chr1", start, end, strand, tuple(exons))


# --- sequence -----------------------------------------------------------------


def test_indexed_fasta_matches_plain_parse():
    text = (FIXTURES / "tiny.fa").read_text().split(">")[1:]
    records = {r.split("\n", 1)[0]: r.split("\n", 1)[1].replace("\n", "").upper() for r in text}
    with IndexedFasta(FIXTURES / "tiny.fa") as fasta:
        for name, seq in records.items():
            assert fasta.length(name) == len(seq)
            for start, end in [(0, 1), (0, len(seq)), (59, 61), (60, 100), (37, 98)]:
                assert fasta.fetch(name, start, end) == seq[start:end]
        with pytest.raises(ValueError):
            fasta.fetch("chrA", 0, 251)


def test_padding_and_mask_shift_at_both_edges():
    with IndexedFasta(FIXTURES / "tiny.fa") as fasta:
        full = fasta.fetch("chrA", 0, 250)
        left = extract_padded(fasta, "chrA", -30, 100)
        assert left.sequence == "N" * 30 + full[:70]
        assert (left.pad_left, left.pad_right, left.real_start, left.real_end) == (30, 0, 30, 100)
        right = extract_padded(fasta, "chrA", 200, 100)
        assert right.sequence == full[200:] + "N" * 50
        assert (right.pad_left, right.pad_right, right.real_end) == (0, 50, 50)
    # An exon at genomic [5, 10) sits at window positions [35, 40) after 30 N.
    mask = exon_mask([(5, 10)], -30, 100)
    assert np.flatnonzero(mask).tolist() == list(range(35, 40))
    # Exon partly beyond the window end is clipped, not wrapped.
    assert np.flatnonzero(exon_mask([(290, 320)], 200, 100)).tolist() == list(range(90, 100))


# --- annotation ---------------------------------------------------------------


def test_exon_union_counts_overlaps_once_and_merges_abutting():
    assert merge_intervals([(10, 20), (15, 30), (30, 35), (40, 50), (12, 14)]) == [(10, 35), (40, 50)]
    mask = exon_mask(merge_intervals([(10, 20), (15, 30)]), 0, 50)
    assert mask.sum() == 20


def test_exon_bin_weights_fractional():
    weights = exon_bin_weights([(40, 72), (64, 80)], 0, 128, 32)
    assert weights.tolist() == pytest.approx([0.0, 24 / 32, 16 / 32, 0.0])
    with pytest.raises(ValueError):
        exon_bin_weights([(5, 5)], 0, 64, 32)


def test_load_genes_strips_versions_and_uses_all_transcripts(tmp_path):
    table = pd.DataFrame({
        "Chromosome": ["chr1"] * 5,
        "Feature": ["gene", "exon", "exon", "exon", "transcript"],
        "Start": [100, 100, 150, 180, 100],
        "End": [300, 160, 200, 300, 300],
        "Strand": ["-"] * 5,
        "gene_id": ["ENSG9.4", "ENSG9.4", "ENSG9.4", "ENSG9.4", "ENSG9.4"],
        "gene_name": ["G9"] * 5,
    })
    path = tmp_path / "ann.parquet"
    table.to_parquet(path)
    genes = load_genes(path, ["ENSG9.1"])
    assert genes["ENSG9"].exons == ((100, 300),)
    assert genes["ENSG9"].midpoint == 200 and genes["ENSG9"].strand == "-"


# --- tracks -------------------------------------------------------------------


def test_strand_matched_tracks_keep_unstranded_and_gene_strand():
    tracks = [TrackInfo(119, "+", "polyA plus RNA-seq", "EFO:0002067"),
              TrackInfo(120, "+", "total RNA-seq", "EFO:0002067"),
              TrackInfo(390, "-", "polyA plus RNA-seq", "EFO:0002067"),
              TrackInfo(391, "-", "total RNA-seq", "EFO:0002067"),
              TrackInfo(571, ".", "polyA plus RNA-seq", "EFO:0002067")]
    assert strand_matched(tracks, "+") == [119, 120, 571]
    assert strand_matched(tracks, "-") == [390, 391, 571]
    info = {t.index: t for t in tracks}
    assert permutation_gene_tracks(info, "-") == [390, 391, 571]
    assert permutation_gene_tracks({571: info[571]}, "+") == [571]


# --- geometry -----------------------------------------------------------------


def test_adaptive_tier_uses_5kb_margin_at_the_boundary():
    g = gene(exons=((100_000, 101_000),), end=101_000)
    center = 100_000 + 65_536 - 5_000  # exon start is exactly half-width - margin away
    assert choose_context_window(center, center, g.exons) == 131072
    assert choose_context_window(center + 1, center + 1, g.exons) == 262144
    assert choose_context_window(center, center, g.exons, fixed_context=131072) == 131072
    assert choose_context_window(center + 1, center + 1, g.exons, fixed_context=131072) is None
    assert choose_context_window(center, center, []) is None


def test_midpoint_and_element_centering():
    g = gene()
    e = Element("e", "chr1", 300_000, 300_500)
    assert window_center(e, g, "midpoint") == (300_250 + 110_000) // 2
    assert window_center(e, g, "element") == 300_250
    context, start = permutation_placement(e, g, "midpoint")
    # farthest point: exon start 100,000 is 105,125 bp away; + 5 kb margin -> 262,144 tier
    assert context == 262144 and start == (300_250 + 110_000) // 2 - 131072


def test_element_in_real_sequence_and_gradient_eligibility_at_edges():
    e = Element("e", "chr1", 500, 900)
    assert element_in_real_sequence(e, -1000, 131072, 10_000_000)
    assert not element_in_real_sequence(Element("e", "chr1", 9_999_900, 10_000_100),
                                        9_900_000, 131072, 10_000_000)
    # Gaussian interval [center - 1200, center + 1200) must be genomic.
    assert not gradient_eligible(Element("e", "chr1", 1000, 1100), -5000, 131072, 10_000_000)
    assert gradient_eligible(Element("e", "chr1", 1150, 1250), -5000, 131072, 10_000_000)


def test_dual_windows_and_long_gene_fallback():
    g = gene(start=1_000_000, end=1_020_000)
    assert gradient_windows(g, 131072, True) == [("left", 1_025_000 - 131072), ("right", 995_000)]
    assert gradient_windows(g, 131072, False) == [("center", 1_010_000 - 65536)]
    long = gene(start=1_000_000, end=1_000_000 + 131072 - 9_999)
    assert gradient_windows(long, 131072, True)[0][0] == "center"
    assert [score_window_label(x) for x in ([], ["left"], ["left", "right"])] == ["none", "left", "both"]


# --- shuffle ------------------------------------------------------------------


def test_dinucleotide_shuffle_matches_research_vectors():
    vectors = pd.read_csv(EXPECTED / "shuffle_vectors.tsv", sep="\t", keep_default_na=False)
    for row in vectors.itertuples(index=False):
        assert dinucleotide_shuffle(row.sequence, random.Random(int(row.seed))) == row.shuffled


def test_shuffle_preserves_dinucleotides_and_flanks():
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(6000))
    alt = permute_interval(seq, 3000, 2000, random.Random(11))
    assert alt[:2000] == seq[:2000] and alt[4000:] == seq[4000:]
    check_shuffle(seq[2000:4000], alt[2000:4000])
    assert alt != seq
    # Interval clipped at the sequence start keeps its 2 kb width.
    alt = permute_interval(seq, 300, 2000, random.Random(11))
    assert alt[2000:] == seq[2000:]


def test_legacy_seed_stream():
    stream = LegacySeedStream(42)
    assert [stream.draw() for _ in range(3)] == [478163327, 107420369, 1181241943]
    stream = LegacySeedStream(42)
    stream.skip(2)
    assert stream.draw() == 1181241943


# --- pairs --------------------------------------------------------------------


def test_prepare_pairs_and_prefilter(tmp_path):
    bench = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr1"], "chromStart": [300_000, 105_000, 900_000],
        "chromEnd": [300_500, 105_400, 900_400], "name": ["a", "b", "c"],
        "measuredGeneEnsemblId": ["ENSG1.3", "ENSG1.3", "ENSGX.1"],
        "measuredGeneSymbol": ["G1", "G1", "GX"], "Regulated": [True, False, False],
    })
    path = tmp_path / "bench.tsv"
    bench.to_csv(path, sep="\t", index=False)
    pairs = prepare_pairs(path)
    assert pairs.columns[-5:].tolist() == ["gene_id", "element_chr", "element_start",
                                           "element_end", "element_id"]
    assert pairs.gene_id.tolist() == ["ENSG1", "ENSG1", "ENSGX"]
    reachable, excluded, summary = prefilter_reachable(pairs, {"ENSG1": gene()}, 524288)
    assert reachable.name.tolist() == ["a", "b"]
    assert excluded.prefilter_status.tolist() == ["gene_missing_in_annotation"]
    assert int(summary.set_index("required_tier_bp").loc["total_input_rows", "n_pairs"]) == 3
