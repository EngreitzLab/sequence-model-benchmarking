"""AG2 cell-conditioning sets (research ``prep/prepare_task16_conditioning.py`` and
``prepare_task16_yannick_conditioning.py``).

From the user's AnnData of raw counts and cell selection:

1. Cells: the selection (all cells, an ``obs`` column filter or a barcode
   list), in AnnData order. Fewer than 256 selected cells is an error: the
   method uses 256 cells.
2. Sampling: ``numpy.random.default_rng(42).permutation(n_selected)[:256]``;
   cells keep that order (the research files are in permutation order, not
   sorted).
3. Counts: ``X`` or a named layer, as CSR. Every stored value of the sampled
   cells must be a non-negative integer within int32; matrices are cast to
   int32 and explicit zeros removed.
4. Genes, mapped to GENCODE v46 (``_PAR_Y`` copies excluded): Ensembl IDs
   (with or without version) by unversioned ID when present in v46; other
   names by a unique v46 ``gene_name``. Unmatched and ambiguous names are
   dropped, as is every copy of an ID that occurs twice. Dropped genes are
   listed with their reason and sampled UMIs in ``dropped_genes.tsv``,
   counted in the summary and ``uns`` and reported as a warning on stderr.
   No gene mapped is an error, and so is a sampled cell left with no counts.
5. Output: unversioned Ensembl IDs as ``var_names``, barcodes as
   ``obs_names``, the order, source row, total UMI and genes detected per
   cell in ``obs``; validated with the client's
   ``gene_counts_condition.from_anndata`` (no API call).

At call time ``check_for_calls`` repeats the research driver checks: 1 to 256
cells, positive integer stored counts, unique gene IDs and the SHA-256
recorded in the call settings.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd
import scipy.sparse as sp

N_CELLS = 256
SEED = 42
ENSEMBL = re.compile(r"^ENSG\d{11}$")
ENSEMBL_INPUT = re.compile(r"^ENSG\d{11}(\.\d+)?$")
INT32_MAX = 2**31 - 1


class ConditioningError(ValueError):
    """A conditioning input that the method cannot use."""


def select_cells(obs: pd.DataFrame, selection) -> np.ndarray:
    """Positions of the selected cells, in AnnData order."""
    if selection == "all":
        return np.arange(len(obs))
    if not isinstance(selection, dict):
        raise ConditioningError("cells must be 'all', {obs_column, values} or {barcodes}")
    if "obs_column" in selection:
        column = selection["obs_column"]
        if column not in obs.columns:
            raise ConditioningError(f"obs has no column {column!r}; columns: {list(obs.columns)}")
        values = {str(v) for v in selection["values"]}
        return np.flatnonzero(obs[column].astype(str).isin(values).to_numpy())
    if "barcodes" in selection:
        wanted = pd.Index([str(b) for b in selection["barcodes"]])
        names = pd.Index(obs.index.astype(str))
        missing = wanted.difference(names)
        if len(missing):
            raise ConditioningError(f"{len(missing)} listed barcodes are not in the AnnData, "
                                    f"e.g. {list(missing[:5])}")
        return np.flatnonzero(names.isin(wanted))
    raise ConditioningError("cells must be 'all', {obs_column, values} or {barcodes}")


def sample_cells(n_selected: int, n_cells: int = N_CELLS, seed: int = SEED) -> np.ndarray:
    """First ``n_cells`` of ``default_rng(seed).permutation(n_selected)``."""
    if n_selected < n_cells:
        raise ConditioningError(f"{n_selected} cells selected; the AG2 conditioned arms use "
                                f"{n_cells} cells")
    return np.random.default_rng(seed).permutation(n_selected)[:n_cells]


def to_counts(matrix) -> sp.csr_matrix:
    matrix = sp.csr_matrix(matrix)
    data = matrix.data
    if not np.all(np.isfinite(data)) or not np.array_equal(data, np.round(data)):
        raise ConditioningError("Counts are not integers: conditioning needs raw UMI counts "
                                "(set conditioning.layer if X holds normalized values)")
    if data.size and (data.min() < 0 or data.max() > INT32_MAX):
        raise ConditioningError("Counts are negative or exceed the int32 range")
    matrix = sp.csr_matrix(matrix.astype(np.int32))
    matrix.eliminate_zeros()
    matrix.sort_indices()
    return matrix


def gencode_genes(annotation_path) -> tuple[set, pd.Series, pd.DataFrame]:
    """v46 unversioned IDs, ``gene_name -> [IDs]`` and ``ID -> name, type``."""
    g = pd.read_parquet(annotation_path, columns=["Feature", "gene_id", "gene_name", "gene_type"])
    g = g[g["Feature"].eq("gene")]
    g = g[~g["gene_id"].astype(str).str.endswith("_PAR_Y")].copy()
    g["base"] = g["gene_id"].astype(str).str.split(".").str[0]
    g["gene_name"] = g["gene_name"].astype(str)
    g["gene_type"] = g["gene_type"].astype(str)
    names = g.groupby("gene_name")["base"].agg(lambda s: sorted(set(s)))
    return set(g["base"]), names, g.drop_duplicates("base").set_index("base")[["gene_name", "gene_type"]]


def map_gene_ids(ids, bases: set, names: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """``(mapped unversioned ID or "", kind)`` per source gene."""
    mapped, kind = [], []
    for x in map(str, ids):
        if ENSEMBL_INPUT.match(x):
            base = x.split(".")[0]
            mapped.append(base if base in bases else "")
            kind.append("ensembl" if base in bases else "ensembl_not_in_v46")
        elif x in names.index:
            value = names[x]
            mapped.append(value[0] if len(value) == 1 else "")
            kind.append("symbol" if len(value) == 1 else "symbol_ambiguous")
        else:
            mapped.append("")
            kind.append("symbol_not_in_v46")
    return np.array(mapped, dtype=object), np.array(kind, dtype=object)


def clean_genes(mapped) -> tuple[np.ndarray, dict]:
    """Keep valid IDs that occur once (every copy of a duplicated ID is dropped)."""
    ids = pd.Series(mapped, dtype=str)
    valid = ids.str.fullmatch(r"ENSG\d{11}")
    duplicated = ids.duplicated(keep=False) & valid
    keep = (valid & ~duplicated).to_numpy()
    return keep, {"genes_source": int(len(ids)), "genes_unmapped": int((~valid).sum()),
                  "genes_duplicated": int(duplicated.sum()), "genes_kept": int(keep.sum())}


def build_counts(sampled, gene_ids, bases: set, names: pd.Series
                 ) -> tuple[sp.csr_matrix, np.ndarray, dict, pd.DataFrame]:
    """Map and clean the genes of the sampled cells' counts (cells x source genes).

    Returns the counts, the kept IDs, the mapping counts and one row per dropped
    source gene (``source_row``, ``source_id``, ``reason``, ``sampled_umi``).
    """
    raw = sp.csr_matrix(sampled)
    mapped, kind = map_gene_ids(gene_ids, bases, names)
    keep, info = clean_genes(mapped)
    if not keep.any():
        raise ConditioningError("No gene maps to a GENCODE v46 Ensembl ID or unique gene name; "
                                "check conditioning.gene_ids")
    matrix = to_counts(raw[:, keep])
    detected = np.diff(matrix.indptr)
    if (detected == 0).any():
        raise ConditioningError(f"{int((detected == 0).sum())} sampled cells have no counts on "
                                "mapped genes; the client rejects empty cells")
    total = float(raw.sum())
    gene_umi = np.asarray(raw.sum(axis=0)).ravel()
    rows = np.flatnonzero(~keep)
    dropped = pd.DataFrame({
        "source_row": rows,
        "source_id": np.asarray(list(map(str, gene_ids)), dtype=object)[rows],
        "reason": np.where(mapped[rows] == "", kind[rows], "duplicated_id"),
        "sampled_umi": gene_umi[rows],
    })
    info.update({f"rows_{k}": int(v) for k, v in pd.Series(kind).value_counts().items()},
                genes_dropped=int(len(rows)),
                sampled_umi_share_kept=round(float(matrix.sum()) / total, 4) if total else 0.0,
                sampled_umi_share_dropped=round(float(gene_umi[rows].sum()) / total, 6) if total else 0.0)
    return matrix, mapped[keep].astype(str), info, dropped


def check_for_calls(adata, sha256: str | None, digest: str | None,
                    max_cells: int = N_CELLS) -> None:
    """Research driver checks on a conditioning AnnData before any call."""
    if sha256 and digest != sha256:
        raise ConditioningError("Conditioning file SHA-256 differs from the call settings")
    if not 1 <= adata.n_obs <= max_cells:
        raise ConditioningError(f"{adata.n_obs} cells (1 to {max_cells} allowed)")
    x = adata.X
    stored = x.data if sp.issparse(x) else np.asarray(x)[np.asarray(x) != 0]
    if np.any(stored <= 0) or not np.all(stored == np.round(stored)):
        raise ConditioningError("Stored counts must be positive integers")
    if not adata.var_names.is_unique:
        raise ConditioningError("Duplicated gene IDs")


def validate_with_client(adata) -> int:
    """``from_anndata`` conversion (local, no API call); returns the cell count."""
    from alphagenome.models.v2 import gene_counts_condition

    proto = gene_counts_condition.from_anndata(adata)
    if len(proto.cells) != adata.n_obs or len(proto.gene_ids) != adata.n_vars:
        raise ConditioningError("from_anndata changed the number of cells or genes")
    return len(proto.cells)
