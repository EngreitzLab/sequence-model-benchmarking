"""End-to-end scorer tests with stub models (CPU, no weights).

The stubs replace the AlphaGenome network with closed-form functions of the
one-hot input so that permutation LFCs, seed handling, score orientation,
input x gradient attributions, Gaussian weighting and window averaging can
be checked against independent numpy calculations.
"""

from __future__ import annotations

import math
import random

import numpy as np
import pytest

torch = pytest.importorskip("torch")

from scoring.alphagenome import gradient, permutation  # noqa: E402
from scoring.annotation import Element, Gene, exon_mask  # noqa: E402
from scoring.cerberus.reductions import gradient_score, group_matrix, inverse_rna  # noqa: E402
from scoring.sequence import IndexedFasta, extract_padded  # noqa: E402
from scoring.shuffle import LegacySeedStream, permute_interval  # noqa: E402
from scoring.tracks import TrackInfo  # noqa: E402

N_TRACKS = 3


def write_genome(tmp_path, length=60_000, seed=5):
    rng = random.Random(seed)
    seq = "".join(rng.choice("ACGT") for _ in range(length))
    fa = tmp_path / "g.fa"
    lines = [seq[i:i + 80] for i in range(0, length, 80)]
    fa.write_text(">chr1\n" + "\n".join(lines) + "\n")
    (tmp_path / "g.fa.fai").write_text(f"chr1\t{length}\t6\t80\t81\n")
    return fa


class PositionalG(torch.nn.Module):
    """y[b, i, t] = (t + 1) * exp(sum_j G_bj * j / L / 1000): shuffles change it."""

    def forward(self, x, organism, resolutions, heads):
        length = x.shape[1]
        weights = torch.arange(length, dtype=torch.float32) / length
        s = (x[..., 2] * weights).sum(dim=1) / 1000.0
        scale = torch.arange(1, N_TRACKS + 1, dtype=torch.float32)
        y = torch.exp(s)[:, None, None] * scale[None, None, :]
        return {heads[0]: {resolutions[0]: y.expand(x.shape[0], length, N_TRACKS)}}


def stub_s(seq: str) -> float:
    length = len(seq)
    return sum(j / length for j, base in enumerate(seq) if base == "G") / 1000.0


def test_permutation_scores_match_independent_calculation(tmp_path):
    fasta_path = write_genome(tmp_path)
    context = 16384
    genes = [Gene("ENSGA", "A", "chr1", 20_000, 22_000, "+", ((20_000, 20_500), (21_500, 22_000))),
             Gene("ENSGB", "B", "chr1", 40_000, 41_000, "-", ((40_000, 41_000),))]
    pairs = [(Element("e1", "chr1", 22_500, 23_000), genes[0]),
             (Element("e2", "chr1", 39_000, 39_400), genes[1]),
             (Element("e3", "chr1", 10_000, 10_400), genes[1])]  # too far: out of context
    info = {0: TrackInfo(0, ".", "polyA plus RNA-seq", "X"),
            1: TrackInfo(1, "+", "total RNA-seq", "X"),
            2: TrackInfo(2, "-", "total RNA-seq", "X")}
    with IndexedFasta(fasta_path) as fasta:
        rows = permutation.score_pairs(PositionalG(), pairs, fasta, info, "midpoint", 4, 2000, 42,
                                       2, context, "cpu", progress=False)
        stream = LegacySeedStream(42)
        expected = {}
        for element, g in pairs[:2]:
            center = (element.center + g.midpoint) // 2
            start = center - context // 2
            seq = extract_padded(fasta, "chr1", start, context).sequence
            n_exon = exon_mask(g.exons, start, context).sum()
            tracks = [0, 1] if g.strand == "+" else [0, 2]
            lfcs = []
            for _ in range(4):
                alt = permute_interval(seq, element.center - start, 2000, random.Random(stream.draw()))
                lfcs.append(np.mean([math.log2(n_exon * (t + 1) * math.exp(stub_s(alt)) + 1e-8)
                                     - math.log2(n_exon * (t + 1) * math.exp(stub_s(seq)) + 1e-8)
                                     for t in tracks]))
            expected[element.element_id] = (np.mean(lfcs), np.std(lfcs, ddof=1), tracks)
    by_id = {r.element.element_id: r for r in rows}
    assert rows[0].element.element_id == "e3"  # unscored pairs are written first
    assert math.isnan(by_id["e3"].mean_lfc) and not by_id["e3"].is_within_context
    assert by_id["e3"].context_window == 0
    for key, (mean, std, tracks) in expected.items():
        row = by_id[key]
        assert row.is_within_context and row.n_permutations == 4 and row.track_indices == tracks
        # log2 exon sums are about 12 while their difference is about 4e-4.
        # Float32 subtraction therefore needs an absolute error bound. Eight
        # ulps at log2(4096) cover the network exp, exon sum, and two logs.
        roundoff = 8 * np.spacing(np.float32(12.0))
        assert row.mean_lfc == pytest.approx(mean, rel=1e-4, abs=roundoff)
        assert row.std_lfc == pytest.approx(std, rel=1e-3, abs=roundoff)
    frame = permutation.to_frame(rows, info, "midpoint", 2000, 42, "X", context)
    scored = frame[frame.failure_reason.eq("scored")]
    assert (scored.score_oriented == -scored.mean_lfc).all()
    assert frame.track_config.iloc[0] == "custom:0,1,2"


def test_permutation_resume_skips_seed_draws(tmp_path):
    fasta_path = write_genome(tmp_path)
    g = Gene("ENSGA", "A", "chr1", 20_000, 22_000, "+", ((20_000, 22_000),))
    pairs = [(Element(f"e{i}", "chr1", 23_000 + 300 * i, 23_200 + 300 * i), g) for i in range(3)]
    info = {0: TrackInfo(0, ".", "polyA plus RNA-seq", "X")}
    with IndexedFasta(fasta_path) as fasta:
        full = permutation.score_pairs(PositionalG(), pairs, fasta, info, "midpoint", 3, 2000, 42,
                                       2, 16384, "cpu", progress=False)
        done = {permutation.pair_key(*pairs[0])}
        resumed = permutation.score_pairs(PositionalG(), pairs, fasta, info, "midpoint", 3, 2000, 42,
                                          2, 16384, "cpu", completed=done, progress=False)
    assert [r.mean_lfc for r in resumed] == [r.mean_lfc for r in full[1:]]


class LinearExp(torch.nn.Module):
    """y[b, i, t] = exp(sum_j x_bj . V_j): ds/dX = V up to the 1e-8 epsilon."""

    def __init__(self, v):
        super().__init__()
        self.v = torch.tensor(v, dtype=torch.float32)

    def forward(self, x, organism, resolutions, heads):
        u = (x * self.v[None]).sum(dim=(1, 2))
        y = torch.exp(u)[:, None, None].expand(x.shape[0], x.shape[1], N_TRACKS)
        return {heads[0]: {resolutions[0]: y}}


def test_gradient_scores_match_closed_form(tmp_path):
    fasta_path = write_genome(tmp_path)
    context = 16384
    rng = np.random.default_rng(0)
    v = rng.normal(scale=1e-4, size=(context, 4))
    g = Gene("ENSGA", "A", "chr1", 30_000, 31_000, "+", ((30_000, 31_000),))
    tracks = [TrackInfo(0, ".", "polyA plus RNA-seq", "X"), TrackInfo(1, "-", "total", "X")]
    inside_both = Element("both", "chr1", 30_200, 30_300)
    left_only = Element("left", "chr1", 22_000, 22_400)
    edge = Element("edge", "chr1", 40_300, 40_500)  # Gaussian interval leaves the right window
    pairs = [(inside_both, g), (left_only, g), (edge, g)]
    with IndexedFasta(fasta_path) as fasta:
        rows = gradient.score_pairs(LinearExp(v), pairs, fasta, tracks, context, True, 5000,
                                    True, "cpu", progress=False)
        windows = {"left": 31_000 + 5000 - context, "right": 30_000 - 5000}
        contrib = {}
        for label, start in windows.items():
            seq = extract_padded(fasta, "chr1", start, context).sequence
            index = np.array(["ACGT".index(b) for b in seq])
            contrib[label] = np.abs(v[np.arange(context), index])
    offsets = np.arange(-1200, 1200)
    w = np.exp(-0.5 * (offsets / 300.0) ** 2)
    w /= w.sum()

    def expected(element, labels):
        raws, norms = [], []
        for label in labels:
            c = contrib[label]
            m = element.center - windows[label]
            raw = float((c[m - 1200:m + 1200] * w).sum())
            raws.append(raw)
            norms.append(raw / (c.mean() + 1e-10))
        return np.mean(raws), np.mean(norms)

    by_id = {r.element.element_id: r for r in rows}
    for element, labels, window in [(inside_both, ["left", "right"], "both"),
                                    (left_only, ["left"], "left")]:
        raw, norm = expected(element, labels)
        row = by_id[element.element_id]
        assert row.score_window == window and row.is_within_context
        assert row.raw_score == pytest.approx(raw, rel=1e-3)
        assert row.normalized_score == pytest.approx(norm, rel=1e-3)
    assert by_id["edge"].score_window == "none" and math.isnan(by_id["edge"].normalized_score)


def test_gaussian_weights_are_normalized():
    contributions = torch.ones(10_000)
    assert gradient.gaussian_weighted_score(contributions, 5000) == pytest.approx(1.0, rel=1e-6)
    raw, norm, denominator = gradient_score(np.ones(10_000), 5000)
    assert raw == pytest.approx(1.0) and denominator == 1.0
    with pytest.raises(ValueError):
        gradient_score(np.ones(10_000), 1199)


def test_cerberus_inverse_transform_and_categories():
    scales = torch.tensor([0.3, 0.3])
    pred = torch.tensor([[0.0, 1.0], [3.0, 0.5]])
    native = inverse_rna(pred, scales)
    assert torch.allclose(native, ((pred + 1) ** 2 - 1) / 0.3)
    groups = [
        {"experiments": [{"members": [{"+": [10], "-": [11]}, {"+": [12], "-": [13]}]},
                         {"members": [{"+": [14], "-": [15]}]}]},
        {"experiments": [{"members": [{".": [10, 11]}]}]},  # strand-sum proxy
    ]
    matrix = group_matrix(groups, [10, 11, 12, 13, 14, 15], "+")
    assert matrix[0].tolist() == pytest.approx([0.25, 0, 0.25, 0, 0.5, 0])
    assert matrix[1].tolist() == pytest.approx([1, 1, 0, 0, 0, 0])
    assert group_matrix(groups, [10, 11, 12, 13, 14, 15], "-")[0].tolist() == pytest.approx(
        [0, 0.25, 0, 0.25, 0, 0.5])
