"""Dinucleotide shuffle and the legacy permutation seed stream.

``dinucleotide_shuffle`` is the research function
``variant_scorer_common._dinucleotide_shuffle_altschul`` (also frozen as
``common/task14_shuffle.py`` for Cerberus), copied without change. It
upper-cases the region, shuffles each base's list of successor bases with the
supplied ``random.Random`` and walks the resulting edge lists with
Hierholzer's algorithm from the first base. The walk always uses every edge of
the region's dinucleotide multigraph, so the result preserves length, base
and dinucleotide counts and the first and last base. It is not the
Altschul-Erikson algorithm (which samples uniformly among Eulerian paths);
the name is historical. The mononucleotide fallback branch is unreachable for
sequences produced by the walk but is kept verbatim.

The optional ``ushuffle`` fast path of the research ``shuffle_region`` is
removed: ``ushuffle`` was not installed in the environment that produced the
released scores, so the in-repo function above was the one that ran.

Seed stream (AlphaGenome permutation scorer, research policy
``legacy-sequential``): one ``random.Random(seed)`` master stream; each
permutation draws ``master.randint(0, 2**31 - 1)`` and shuffles with
``random.Random(draw)``. Draws are taken group by group in input order (see
``alphagenome.permutation``). Cerberus uses the same function and seed but a
per-cohort stream drawn pair by pair (see ``cerberus.prepare``).
"""

from __future__ import annotations

import hashlib
import random
from collections import Counter

SEED_DRAW_MAX = 2**31 - 1


def dinucleotide_shuffle(seq: str, rng: random.Random) -> str:
    if len(seq) <= 2:
        return seq

    seq = seq.upper()
    edges: dict[str, list[str]] = {}
    for i in range(len(seq) - 1):
        source, target = seq[i], seq[i + 1]
        edges.setdefault(source, []).append(target)

    for source in edges:
        rng.shuffle(edges[source])

    edge_idx: dict[str, int] = {source: 0 for source in edges}
    stack = [seq[0]]
    path: list[str] = []

    while stack:
        source = stack[-1]
        if source in edges and edge_idx[source] < len(edges[source]):
            target = edges[source][edge_idx[source]]
            edge_idx[source] += 1
            stack.append(target)
        else:
            path.append(stack.pop())

    path.reverse()
    if len(path) != len(seq):
        result = list(seq)
        rng.shuffle(result)
        return "".join(result)

    return "".join(path)


def permute_interval(seq: str, rel_center: int, width: int, rng: random.Random) -> str:
    """Dinucleotide-shuffle ``width`` bases centered on ``rel_center``.

    The interval is ``[max(0, rel_center - width // 2), lo + width)`` clipped
    to the sequence end, as in the research ``permute_interval``.
    """
    lo = max(0, rel_center - width // 2)
    hi = min(len(seq), lo + width)
    return seq[:lo] + dinucleotide_shuffle(seq[lo:hi], rng) + seq[hi:]


def random_shuffle(seq: str, rng: random.Random) -> str:
    """Mononucleotide shuffle (research ``--shuffle-mode random``; ablation drivers)."""
    shuffled = list(seq)
    rng.shuffle(shuffled)
    return "".join(shuffled)


def uniform_replacement(seq: str, rng: random.Random) -> str:
    """Independent uniform A/C/G/T draws (research ``--shuffle-mode uniform``)."""
    return "".join(rng.choice("ACGT") for _ in seq)


class LegacySeedStream:
    """The research ``rng_master`` stream: sequential seed draws from one seed."""

    def __init__(self, seed: int):
        self._rng = random.Random(seed)

    def draw(self) -> int:
        return self._rng.randint(0, SEED_DRAW_MAX)

    def skip(self, n: int) -> None:
        for _ in range(n):
            self.draw()


def check_shuffle(reference: str, alternate: str) -> None:
    """Raise unless length, composition, dinucleotides and endpoints match."""
    if (
        len(reference) != len(alternate)
        or Counter(reference) != Counter(alternate)
        or Counter(zip(reference, reference[1:])) != Counter(zip(alternate, alternate[1:]))
        or reference[:1] != alternate[:1]
        or reference[-1:] != alternate[-1:]
    ):
        raise ValueError("Shuffle changed length, composition, or endpoints")


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()
