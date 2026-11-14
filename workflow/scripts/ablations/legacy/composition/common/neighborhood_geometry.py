"""Geometry for body-flanking ablations; historical scorer defaults are separate."""

from __future__ import annotations

from .constants import CONTEXT_TIERS

PROTECTION_BP = 1_000
FLANK_BP = 20_000
SCHEMA = "task9_neighborhood_ablation_v3"
RANGES = ("internal", "Eprox20k_each_side", "Gprox20k_each_side")


def expand_context(base_context, center, element, gene, chrom_size, flank_bp):
    """Keep the original center and exon constraints; contain both neighborhoods."""
    if flank_bp < 0:
        raise ValueError("flank_bp must be nonnegative")
    if base_context is None or flank_bp == 0:
        return base_context
    lo = max(0, min(element[0], gene[0]) - flank_bp)
    hi = min(chrom_size, max(element[1], gene[1]) + flank_bp)
    return next(
        (
            tier
            for tier in CONTEXT_TIERS
            if tier >= base_context
            and center - tier // 2 <= lo
            and center + tier // 2 >= hi
        ),
        None,
    )


def merge(intervals):
    result = []
    for start, end in sorted(intervals):
        if end <= start:
            continue
        if result and start <= result[-1][1]:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return tuple(result)


def intersect(left, right):
    return merge((max(a, c), min(b, d)) for a, b in left for c, d in right)


def subtract(interval, protected):
    start, end = interval
    result = []
    for lo, hi in merge(protected):
        if hi <= start:
            continue
        if lo >= end:
            break
        if lo > start:
            result.append((start, lo))
        start = max(start, hi)
    if start < end:
        result.append((start, end))
    return tuple(result)


def bp(intervals):
    return sum(b - a for a, b in intervals)


def regions(element, gene, chrom_size, protection_bp=PROTECTION_BP, flank_bp=FLANK_BP):
    """Return disjoint proximal domains, full internal domain, and protection.

    The inward arms divide a short gap, with an odd midpoint base assigned to
    Gprox. A midpoint partition also prevents a neighborhood reaching beyond
    the opposite protected body when the bodies are very close.
    """
    if not 0 <= protection_bp < flank_bp:
        raise ValueError("Require 0 <= protection_bp < flank_bp")
    es, ee = element
    gs, ge = gene
    if not (0 <= es < ee <= chrom_size and 0 <= gs < ge <= chrom_size):
        raise ValueError("Body outside chromosome")
    pe = (max(0, es - protection_bp), min(chrom_size, ee + protection_bp))
    pg = (max(0, gs - protection_bp), min(chrom_size, ge + protection_bp))
    protected = merge((pe, pg))
    e_window = (max(0, es - flank_bp), min(chrom_size, ee + flank_bp))
    g_window = (max(0, gs - flank_bp), min(chrom_size, ge + flank_bp))
    if ee <= gs:
        lo, hi = pe[1], pg[0]
        midpoint = lo + (hi - lo) // 2
        e_window = (e_window[0], min(e_window[1], midpoint))
        g_window = (max(g_window[0], midpoint), g_window[1])
    elif ge <= es:
        lo, hi = pg[1], pe[0]
        midpoint = hi - (hi - lo) // 2
        g_window = (g_window[0], min(g_window[1], midpoint))
        e_window = (max(e_window[0], midpoint), e_window[1])
    else:
        return {name: () for name in RANGES}, protected
    return {
        "internal": ((lo, hi),) if hi > lo else (),
        "Eprox20k_each_side": subtract(e_window, protected),
        "Gprox20k_each_side": subtract(g_window, protected),
    }, protected


def translate(mask, domain, offset):
    """Rotate on concatenated eligible bases, then split at genomic gaps."""
    domain = merge(domain)
    length = bp(domain)
    if not mask:
        return ()
    if not length or intersect(mask, domain) != merge(mask):
        raise ValueError("Mask is outside eligible domain")
    linear = []
    cursor = 0
    for start, end in domain:
        for lo, hi in intersect(mask, ((start, end),)):
            a = (cursor + lo - start + offset) % length
            b = a + hi - lo
            linear.append((a, min(b, length)))
            if b > length:
                linear.append((0, b - length))
        cursor += end - start
    result = []
    cursor = 0
    for start, end in domain:
        for lo, hi in intersect(linear, ((cursor, cursor + end - start),)):
            result.append((start + lo - cursor, start + hi - cursor))
        cursor += end - start
    return merge(result)
