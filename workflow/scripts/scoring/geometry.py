"""Context-window placement and eligibility rules.

All coordinates are 0-based half-open genomic coordinates; window positions
are offsets from the requested (unclipped) window start.

Permutation placement (AlphaGenome and Cerberus)
    ``center = (element.center + gene.midpoint) // 2`` for midpoint placement
    and ``element.center`` for element-centered placement. The required half
    width is the largest distance from the center to the element center or to
    any exon-union boundary, plus ``GENE_MARGIN_BP``. AlphaGenome adaptive
    placement takes the smallest tier in ``CONTEXT_TIERS`` with
    ``tier // 2 >= required``; a fixed context accepts the pair only when
    ``context // 2 >= required``. Genes without exons are never placed. The
    window starts at ``center - context // 2``. AlphaGenome additionally
    requires the full element to lie in the genomic (non-padded) part of the
    window.

RNA-gradient placement (AlphaGenome and Cerberus)
    Dual-window: ``left`` starts at ``gene.end + padding - context`` (gene at
    the right edge) and ``right`` at ``gene.start - padding`` (gene at the left
    edge). Genes with ``end - start + 2 * padding > context`` fall back to one
    gene-centered window starting at ``gene.midpoint - context // 2``.
    Single-window mode always uses the gene-centered window. A pair is
    eligible in a window when the full element and the Gaussian interval
    ``[center - 1200, center + 1200)`` lie inside the genomic part of the
    window.
"""

from __future__ import annotations

from typing import Iterable, Literal

from .annotation import Element, Gene

CONTEXT_TIERS = (131072, 262144, 524288, 1048576)
GENE_MARGIN_BP = 5000
PERMUTE_WIDTH_BP = 2000
GAUSSIAN_WINDOW_BP = 2400
GAUSSIAN_SIGMA_BP = 300
DUAL_WINDOW_PADDING_BP = 5000

CenterStrategy = Literal["midpoint", "element"]


def window_center(element: Element, gene: Gene, center_strategy: CenterStrategy) -> int:
    if center_strategy == "midpoint":
        return (element.center + gene.midpoint) // 2
    if center_strategy == "element":
        return element.center
    raise ValueError(f"Unknown center strategy: {center_strategy}")


def required_half_width(
    center: int, element_center: int, exons: Iterable[tuple[int, int]]
) -> int:
    distance = abs(center - element_center)
    for start, end in exons:
        distance = max(distance, abs(center - start), abs(center - end))
    return distance + GENE_MARGIN_BP


def choose_context_window(
    center: int,
    element_center: int,
    exons: Iterable[tuple[int, int]],
    fixed_context: int | None = None,
    tiers: Iterable[int] = CONTEXT_TIERS,
) -> int | None:
    """Context length for a permutation input, or ``None`` if none fits."""
    exons = list(exons)
    if not exons:
        return None
    required = required_half_width(center, element_center, exons)
    if fixed_context is not None:
        return fixed_context if fixed_context // 2 >= required else None
    for tier in tiers:
        if tier // 2 >= required:
            return tier
    return None


def element_in_real_sequence(
    element: Element, desired_start: int, context: int, chrom_size: int
) -> bool:
    """Full element inside the non-padded part of a window."""
    return max(0, desired_start) <= element.start and element.end <= min(
        chrom_size, desired_start + context
    )


def permutation_placement(
    element: Element,
    gene: Gene,
    center_strategy: CenterStrategy,
    fixed_context: int | None = None,
) -> tuple[int, int] | None:
    """``(context, desired_start)`` of the permutation input, or ``None``."""
    center = window_center(element, gene, center_strategy)
    context = choose_context_window(center, element.center, gene.exons, fixed_context)
    if context is None:
        return None
    return context, center - context // 2


def gradient_windows(
    gene: Gene, context: int, dual_window: bool, padding: int = DUAL_WINDOW_PADDING_BP
) -> list[tuple[str, int]]:
    """``[(label, desired_start), ...]`` RNA-gradient windows for one gene."""
    centered = [("center", gene.midpoint - context // 2)]
    if not dual_window or gene.end - gene.start + 2 * padding > context:
        return centered
    return [
        ("left", gene.end + padding - context),
        ("right", gene.start - padding),
    ]


def gradient_eligible(
    element: Element,
    desired_start: int,
    context: int,
    chrom_size: int,
    gaussian_window: int = GAUSSIAN_WINDOW_BP,
) -> bool:
    """Full element and full Gaussian interval inside the genomic window part."""
    half = gaussian_window // 2
    left = max(0, desired_start)
    right = min(chrom_size, desired_start + context)
    return (
        left <= element.start
        and element.end <= right
        and left <= element.center - half
        and element.center + half <= right
    )


def score_window_label(labels: list[str]) -> str:
    """Output label for the windows in which a pair was scored."""
    if not labels:
        return "none"
    if len(labels) == 1:
        return labels[0]
    return "both"
