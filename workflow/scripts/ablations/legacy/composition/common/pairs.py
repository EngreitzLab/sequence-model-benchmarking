"""Element-gene pair loading and score metadata merge helpers."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

from .models import Element, Gene


def strip_ensembl_version(values):
    """Strip a .N Ensembl version suffix from a scalar or pandas Series."""
    if isinstance(values, pd.Series):
        return values.astype(str).str.split(".", n=1).str[0]
    return str(values).split(".", 1)[0]


def load_crispri_table(path: str | Path) -> pd.DataFrame:
    """Load a CRISPRi benchmark TSV without changing columns or dtypes."""
    return pd.read_csv(path, sep="\t")


def add_scorer_pair_aliases(
    df: pd.DataFrame,
    *,
    gene_id_col: str = "measuredGeneEnsemblId",
    chrom_col: str = "chrom",
    start_col: str = "chromStart",
    end_col: str = "chromEnd",
    element_name_col: str = "name",
) -> pd.DataFrame:
    """Add scorer-required element/gene alias columns to a CRISPRi table."""
    out = df.copy()
    out["gene_id"] = strip_ensembl_version(out[gene_id_col])
    out["element_chr"] = out[chrom_col]
    out["element_start"] = out[start_col]
    out["element_end"] = out[end_col]
    out["element_id"] = out[element_name_col]
    return out


def load_element_gene_pairs(
    pairs_file: str | Path,
    annotation: Any,
    element_chr_col: str = "element_chr",
    element_start_col: str = "element_start",
    element_end_col: str = "element_end",
    element_id_col: str | None = "element_id",
    gene_id_col: str = "gene_id",
) -> list[tuple[Element, Gene]]:
    """Load scorer TSV element-gene pairs and resolve genes from annotation."""
    from .annotation import load_gene_from_annotation

    df = pd.read_csv(pairs_file, sep="\t")
    gene_cache: dict[str, Gene | None] = {}
    pairs: list[tuple[Element, Gene]] = []
    skipped_genes: set[str] = set()

    for i, row in df.iterrows():
        elem_id = (
            str(row[element_id_col])
            if element_id_col and element_id_col in df.columns
            else f"element_{i}"
        )
        element = Element(
            element_id=elem_id,
            chromosome=str(row[element_chr_col]),
            start=int(row[element_start_col]),
            end=int(row[element_end_col]),
        )

        gene_id = str(row[gene_id_col])
        if gene_id not in gene_cache:
            gene_cache[gene_id] = load_gene_from_annotation(annotation, gene_id)

        gene = gene_cache[gene_id]
        if gene is None:
            skipped_genes.add(gene_id)
            continue

        pairs.append((element, gene))

    if skipped_genes:
        print(f"Warning: skipped {len(skipped_genes)} genes not found in annotation")

    return pairs


def merge_input_metadata(
    score_df: pd.DataFrame,
    pairs_file: str | Path,
    *,
    element_chr_col: str = "element_chr",
    element_start_col: str = "element_start",
    element_end_col: str = "element_end",
    element_id_col: str = "element_id",
    gene_id_col: str = "gene_id",
) -> pd.DataFrame:
    """Merge non-score input columns back onto scorer output rows."""
    input_df = pd.read_csv(pairs_file, sep="\t")
    score_cols = set(score_df.columns)
    reserved = {
        element_chr_col,
        element_start_col,
        element_end_col,
        element_id_col,
        gene_id_col,
    }
    extra_cols = [col for col in input_df.columns if col not in score_cols and col not in reserved]
    if not extra_cols:
        return score_df

    merge_key = (
        input_df[
            [element_chr_col, element_start_col, element_end_col, gene_id_col] + extra_cols
        ]
        .rename(
            columns={
                element_chr_col: "chr",
                element_start_col: "start",
                element_end_col: "end",
                gene_id_col: "TargetGeneEnsemblID",
            }
        )
        .drop_duplicates(subset=["chr", "start", "end", "TargetGeneEnsemblID"])
    )
    return score_df.merge(
        merge_key,
        on=["chr", "start", "end", "TargetGeneEnsemblID"],
        how="left",
    )
