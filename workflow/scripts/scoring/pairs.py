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

``prepare_generic_pairs`` is the user-cohort path and is never used for the
manuscript inputs. It accepts EPCrisprBenchmark tables without labels or
without Ensembl IDs (exact GENCODE v46 symbol resolution, unlike the research
script's first-match GTF lookup) and tables already in scorer format, and
rejects missing coordinates, unresolved or ambiguous symbols and duplicate
element-gene keys. Zero-length elements are kept and counted.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from .annotation import Element, Gene, load_genes, strip_version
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


# --- generic tables (user cohorts) ------------------------------------------------

SCORER_COLUMNS = ["element_chr", "element_start", "element_end", "element_id", "gene_id"]
EPCRISPR_COLUMNS = ["chrom", "chromStart", "chromEnd", "name"]


class PairsError(ValueError):
    """A generic pairs table cannot be converted without guessing."""


def _examples(values, limit=10) -> str:
    values = list(values)
    more = f" (+{len(values) - limit} more)" if len(values) > limit else ""
    return ", ".join(map(str, values[:limit])) + more


def resolve_gene_symbols(
    symbols: pd.Series, annotation_path: str | Path
) -> tuple[pd.Series, dict]:
    """Version-stripped GENCODE gene IDs for exact gene symbols.

    Every symbol must name exactly one ``Feature == "gene"`` row's gene ID in
    the annotation. Missing, unresolved and ambiguous symbols are errors; no
    symbol is guessed from coordinates or aliases.
    """
    if symbols.isna().any() or symbols.astype(str).str.strip().eq("").any():
        raise PairsError(f"{int(symbols.isna().sum())} rows have no measuredGeneSymbol")
    genes = pd.read_parquet(annotation_path, columns=["Feature", "gene_id", "gene_name"])
    genes = genes[genes["Feature"] == "gene"]
    base = genes["gene_id"].astype(str).str.split(".", n=1).str[0]
    candidates = base.groupby(genes["gene_name"].to_numpy()).agg(lambda ids: sorted(set(ids)))
    wanted = pd.Index(symbols.astype(str).unique())
    unresolved = sorted(set(wanted) - set(candidates.index))
    ambiguous = {s: candidates[s] for s in wanted if s in candidates.index and len(candidates[s]) > 1}
    problems = []
    if unresolved:
        problems.append(f"{len(unresolved)} symbols absent from the annotation: {_examples(unresolved)}")
    if ambiguous:
        listed = [f"{s} -> {'/'.join(ids)}" for s, ids in sorted(ambiguous.items())]
        problems.append(f"{len(ambiguous)} symbols name several genes: {_examples(listed)}")
    if problems:
        raise PairsError("Gene symbols do not resolve uniquely against "
                         f"{Path(annotation_path).name}; supply measuredGeneEnsemblId. "
                         + "; ".join(problems))
    mapping = {s: candidates[s][0] for s in wanted}
    report = {"gene_source": "measuredGeneSymbol", "n_symbols": len(wanted),
              "n_symbols_resolved": len(mapping)}
    return symbols.astype(str).map(mapping), report


def _integer_column(df: pd.DataFrame, column: str) -> pd.Series:
    values = pd.to_numeric(df[column], errors="coerce")
    bad = values.isna() | (values % 1 != 0)
    if bad.any():
        raise PairsError(f"{column}: {int(bad.sum())} rows are not integers "
                         f"(rows {_examples(df.index[bad])})")
    return values.astype("int64")


def prepare_generic_pairs(
    table: pd.DataFrame,
    annotation_path: str | Path | None = None,
    cell_type: str | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Scorer input from an EPCrisprBenchmark-format or scorer-format table.

    Scorer format (all of ``SCORER_COLUMNS``) is kept as given. An
    EPCrisprBenchmark table needs ``chrom, chromStart, chromEnd, name`` and
    ``measuredGeneEnsemblId`` or, failing that, ``measuredGeneSymbol``
    (resolved with ``resolve_gene_symbols``). Labels are optional. Every input
    column and row order are kept; ``gene_id`` is version-stripped. Duplicate
    element-gene keys and a ``CellType`` column that differs from
    ``cell_type`` are errors.
    """
    if table.empty:
        raise PairsError("Pairs table has no rows")
    present = [c for c in SCORER_COLUMNS if c in table.columns]
    report: dict = {"input_rows": len(table)}
    if len(present) == len(SCORER_COLUMNS):
        report["input_format"] = "scorer"
        report["gene_source"] = "gene_id"
        out = table.copy()
    elif present:
        raise PairsError(f"Partial scorer columns {present}; give all of {SCORER_COLUMNS} or none")
    else:
        missing = [c for c in EPCRISPR_COLUMNS if c not in table.columns]
        if missing:
            raise PairsError(f"Missing columns {missing}; expected EPCrisprBenchmark columns "
                             f"{EPCRISPR_COLUMNS} or scorer columns {SCORER_COLUMNS}")
        report["input_format"] = "epcrispr"
        if "measuredGeneEnsemblId" in table.columns:
            if table["measuredGeneEnsemblId"].isna().any():
                raise PairsError(f"{int(table['measuredGeneEnsemblId'].isna().sum())} rows have no "
                                 "measuredGeneEnsemblId")
            report["gene_source"] = "measuredGeneEnsemblId"
            out = add_scorer_aliases(table)
        elif "measuredGeneSymbol" in table.columns:
            if annotation_path is None:
                raise PairsError("measuredGeneSymbol needs --annotation (GENCODE v46 parquet)")
            gene_ids, resolution = resolve_gene_symbols(table["measuredGeneSymbol"], annotation_path)
            report.update(resolution)
            out = table.copy()
            out["gene_id"] = gene_ids.to_numpy()
            out["element_chr"] = out["chrom"]
            out["element_start"] = out["chromStart"]
            out["element_end"] = out["chromEnd"]
            out["element_id"] = out["name"]
        else:
            raise PairsError("Need measuredGeneEnsemblId or measuredGeneSymbol")

    empty = {c: int(out[c].isna().sum()) for c in SCORER_COLUMNS if out[c].isna().any()}
    if empty:
        raise PairsError(f"Missing values in {empty}")
    out["element_start"] = _integer_column(out, "element_start")
    out["element_end"] = _integer_column(out, "element_end")
    bad = (out["element_start"] < 0) | (out["element_end"] < out["element_start"])
    if bad.any():
        raise PairsError(
            f"{int(bad.sum())} elements need 0 <= start <= end (rows {_examples(out.index[bad])})")
    # Point perturbations (start == end) occur in the held-out benchmark and are scored.
    report["zero_length_elements"] = int((out["element_end"] == out["element_start"]).sum())
    stripped = out["gene_id"].astype(str).str.split(".", n=1).str[0]
    report["n_gene_id_versions_stripped"] = int((stripped != out["gene_id"].astype(str)).sum())
    out["gene_id"] = stripped
    out["element_chr"] = out["element_chr"].astype(str)
    out["element_id"] = out["element_id"].astype(str)
    duplicated = out.duplicated(subset=PAIR_KEY, keep=False)
    if duplicated.any():
        keys = out.loc[duplicated, PAIR_KEY].drop_duplicates().astype(str).agg(":".join, axis=1)
        raise PairsError(f"{len(keys)} element-gene pairs occur more than once: {_examples(keys)}")
    if cell_type is not None and "CellType" in out.columns:
        other = sorted(set(out["CellType"].astype(str)) - {cell_type})
        if other:
            raise PairsError(f"CellType values {other} differ from the cohort cell type {cell_type!r}; "
                             "split the table into one cohort per cell type")
    report["rows"] = len(out)
    report["genes"] = int(out["gene_id"].nunique())
    report["elements"] = int(out[["element_chr", "element_start", "element_end"]].drop_duplicates().shape[0])
    if annotation_path is not None:
        known = load_genes(annotation_path, out["gene_id"])
        absent = sorted(set(out["gene_id"]) - set(known))
        report["genes_absent_from_annotation"] = len(absent)
        report["rows_with_absent_genes"] = int(out["gene_id"].isin(absent).sum())
        if len(absent) == report["genes"]:
            raise PairsError(f"No gene ID is in {Path(annotation_path).name}; expected Ensembl gene IDs")
    return out, report
