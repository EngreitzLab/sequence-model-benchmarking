"""Window groups and the legacy seed plan of the AlphaGenome permutation scorer.

Torch-free, so that the AG1 scorer (``alphagenome.permutation``) and the AG2
replay (``alphagenome2.permutation``) share one definition.

Groups. Pairs are grouped by AG1 input window: chromosome, clipped window
start, context, element ID and left padding. Groups are visited in
first-occurrence input order; pairs without a fitting context are not grouped.

Seed plan (research policy ``legacy-sequential``). One master
``random.Random(seed)``. A group that reaches the permutation loop takes the
next ``n_permutations`` master draws, in group order; permutation ``k`` of
the group shuffles with ``random.Random(draw_k)``. A group reaches the loop
when its window intersects the chromosome and at least one member element
lies fully in the genomic (non-padded) part of the window. AG1 also skips a
group whose reference forward pass fails (``model_failed``); that cannot be
known before inference, and the released runs contain no such group
(``docs/scoring.md``). The plan therefore depends on the pair order and on
every earlier group of the same input table.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

from .annotation import Element, Gene
from .geometry import choose_context_window, element_in_real_sequence, window_center
from .shuffle import LegacySeedStream


@dataclass(frozen=True)
class _Group:
    chromosome: str
    actual_start: int
    context: int
    element_id: str
    pad_left: int

    @property
    def desired_start(self) -> int:
        return self.actual_start - self.pad_left


PermutationGroup = _Group


def pair_key(element: Element, gene: Gene) -> tuple[str, int, int, str]:
    return (element.chromosome, element.start, element.end, gene.gene_id)


def group_pairs(
    pairs: list[tuple[Element, Gene]],
    center_strategy: str,
    fixed_context: int | None,
) -> tuple[list[tuple[Element, Gene]], dict[_Group, list[tuple[Element, Gene]]]]:
    """Split pairs into those without a fitting context and window groups."""
    out_of_range: list[tuple[Element, Gene]] = []
    groups: dict[_Group, list[tuple[Element, Gene]]] = defaultdict(list)
    for element, gene in pairs:
        center = window_center(element, gene, center_strategy)
        context = choose_context_window(center, element.center, gene.exons, fixed_context)
        if context is None:
            out_of_range.append((element, gene))
            continue
        desired_start = center - context // 2
        actual_start = max(0, desired_start)
        key = _Group(element.chromosome, actual_start, context, element.element_id,
                     actual_start - desired_start)
        groups[key].append((element, gene))
    return out_of_range, groups


def members_in_window(
    spec: _Group, members: list[tuple[Element, Gene]], chrom_size: int
) -> list[tuple[Element, Gene]]:
    """Members whose element lies fully in the genomic part of the group window."""
    return [(e, g) for e, g in members
            if element_in_real_sequence(e, spec.desired_start, spec.context, chrom_size)]


@dataclass
class SeedPlan:
    """``seeds[group]``: the master draws of each group that reaches the loop."""

    out_of_range: list[tuple[Element, Gene]]
    groups: dict[_Group, list[tuple[Element, Gene]]]
    inside: dict[_Group, list[tuple[Element, Gene]]]
    seeds: dict[_Group, list[int]]


def legacy_seed_plan(
    pairs: list[tuple[Element, Gene]],
    chrom_sizes: dict[str, int],
    center_strategy: str = "midpoint",
    fixed_context: int | None = None,
    n_permutations: int = 10,
    seed: int = 42,
) -> SeedPlan:
    """Replay the fresh-run AG1 seed stream for one input table."""
    out_of_range, groups = group_pairs(pairs, center_strategy, fixed_context)
    stream = LegacySeedStream(seed)
    inside, seeds = {}, {}
    for spec, members in groups.items():
        size = chrom_sizes.get(spec.chromosome)
        if size is None or min(size, spec.desired_start + spec.context) <= max(0, spec.desired_start):
            continue  # AG1: sequence_extract_failed before any draw
        kept = members_in_window(spec, members, size)
        if not kept:
            continue
        inside[spec] = kept
        seeds[spec] = [stream.draw() for _ in range(n_permutations)]
    return SeedPlan(out_of_range, groups, inside, seeds)
