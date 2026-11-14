"""CRISPRi benchmark tables to scorer inputs, and scorer-input loading.

``prepare_pairs`` reproduces ``sp_AlphaGenome/scripts/prep/prepare_input.py``
for benchmark tables that carry ``measuredGeneEnsemblId`` (both the K562
training table and the held-out table do; the GTF symbol-lookup branch is
removed). Every input column is kept; the scorer aliases ``gene_id``
(version-stripped ``measuredGeneEnsemblId``), ``element_chr``,
``element_start``, ``element_end`` and ``element_id`` (the benchmark
``name``) are appended. No rows are filtered: pairs whose gene is missing
from GENCODE v46 are dropped later by the scorers and reported.

``prefilter_reachable`` reproduces ``permutation_prefilter.py`` (midpoint
placement, adaptive tiers, cutoff 524,288 bp) that produced the 6,371-pair
input of the fixed-context permutation runs.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from .annotation import Element, Gene, strip_version
from .geometry import CONTEXT_TIERS, choose_context_window, window_center

PAIR_KEY = ["element_chr", "element_start", "element_end", "gene_id"]


def add_scorer_aliases(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["gene_id"] = out["measuredGeneEnsemblId"].astype(str).str.split(".", n=1).str[0]
    out["element_chr"] = out["chrom"]
    out["element_start"] = out["chromStart"]
    out["element_end"] = out["chromEnd"]
    out["element_id"] = out["name"]
    return out


def prepare_pairs(benchmark: str | Path) -> pd.DataFrame:
    """Scorer input for one benchmark table (all rows, all columns)."""
    return add_scorer_aliases(pd.read_csv(benchmark, sep="\t"))


def split_by_cell_type(pairs: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Held-out mode: one scorer input per ``CellType`` (sorted)."""
    return {cell: group for cell, group in pairs.groupby("CellType")}


def load_scorer_pairs(
    path: str | Path, genes: dict[str, Gene]
) -> tuple[list[tuple[Element, Gene]], set[str]]:
    """Read a scorer input; return ``(element, gene)`` pairs and missing gene IDs.

    Input order is preserved; it determines the permutation seed stream.
    """
    df = pd.read_csv(path, sep="\t")
    pairs, missing = [], set()
    for row in df.itertuples(index=False):
        gene_id = str(row.gene_id)
        gene = genes.get(strip_version(gene_id))
        if gene is None:
            missing.add(gene_id)
            continue
        element = Element(
            element_id=str(row.element_id),
            chromosome=str(row.element_chr),
            start=int(row.element_start),
            end=int(row.element_end),
        )
        pairs.append((element, gene))
    return pairs, missing


def required_tier(element: Element, gene: Gene) -> int | None:
    """Smallest adaptive midpoint tier that fits a pair (None if none)."""
    center = window_center(element, gene, "midpoint")
    return choose_context_window(center, element.center, gene.exons)


def prefilter_reachable(
    pairs: pd.DataFrame, genes: dict[str, Gene], max_tier: int = 524288
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Split scorer input rows into ``(reachable, excluded, summary)``."""
    tiers, statuses = [], []
    for row in pairs.itertuples(index=False):
        gene = genes.get(strip_version(row.gene_id))
        if gene is None:
            tiers.append(None)
            statuses.append("gene_missing_in_annotation")
            continue
        if not gene.exons:
            tiers.append(None)
            statuses.append("no_exons_in_annotation")
            continue
        element = Element("", str(row.element_chr), int(row.element_start), int(row.element_end))
        tier = required_tier(element, gene)
        tiers.append(tier)
        if tier is None:
            statuses.append("exceeds_largest_tier")
        elif tier > max_tier:
            statuses.append("tier_above_cutoff")
        else:
            statuses.append("reachable")
    annotated = pairs.copy()
    annotated["required_tier"] = tiers
    annotated["prefilter_status"] = statuses
    keep = annotated["prefilter_status"].eq("reachable")
    reachable = annotated.loc[keep, list(pairs.columns)]
    excluded = annotated.loc[~keep]
    rows = [
        {"required_tier_bp": t, "n_pairs": int((annotated["required_tier"] == t).sum())}
        for t in CONTEXT_TIERS
    ]
    rows += [
        {"required_tier_bp": "no_tier_fits", "n_pairs": int(annotated["required_tier"].isna().sum())},
        {"required_tier_bp": f"reachable_<= {max_tier}bp", "n_pairs": int(keep.sum())},
        {"required_tier_bp": "excluded", "n_pairs": int((~keep).sum())},
        {
            "required_tier_bp": "gene_missing_in_annotation",
            "n_pairs": statuses.count("gene_missing_in_annotation"),
        },
        {
            "required_tier_bp": "no_exons_in_annotation",
            "n_pairs": statuses.count("no_exons_in_annotation"),
        },
        {"required_tier_bp": "total_input_rows", "n_pairs": len(annotated)},
    ]
    return reachable, excluded, pd.DataFrame(rows)
