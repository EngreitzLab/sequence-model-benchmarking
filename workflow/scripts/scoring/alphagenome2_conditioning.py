#!/usr/bin/env python
"""Prepare the AG2 cell-conditioning set: 256 raw-count cells, GENCODE v46 genes.

    python alphagenome2_conditioning.py --anndata cells.h5ad --cells all \
        --annotation gencode.v46.annotation.parquet --name my_cells \
        --output conditioning/cells.h5ad [--layer counts] [--gene-ids gene_id]

``--cells`` is ``all``, or JSON ``{"obs_column": "...", "values": [...]}`` or
``{"barcodes": "<file with one barcode per line>"}``. Runs in the AG2
environment (``anndata`` and the client's ``from_anndata`` check; no API
call). Rules: ``scoring/alphagenome2/conditioning.py``.
"""

from __future__ import annotations

import argparse
import datetime
import json
import sys
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from common import provenance  # noqa: E402
from scoring.alphagenome2 import conditioning as cond  # noqa: E402


def parse_cells(text: str):
    if text == "all":
        return "all"
    selection = json.loads(text)
    if isinstance(selection, dict) and "barcodes" in selection:
        path = Path(selection["barcodes"])
        selection = {"barcodes": [b.strip() for b in path.read_text().splitlines() if b.strip()]}
    return selection


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--anndata", type=Path, required=True, help="AnnData (.h5ad) of raw counts")
    p.add_argument("--cells", required=True, help="'all' or a JSON selection")
    p.add_argument("--layer", default=None, help="Layer holding raw counts (default: X)")
    p.add_argument("--gene-ids", default=None, help="var column of gene IDs (default: var_names)")
    p.add_argument("--annotation", type=Path, required=True, help="GENCODE v46 parquet")
    p.add_argument("--name", required=True, help="cell_condition_name of the calls")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args(argv)

    import anndata as ad

    try:
        adata = ad.read_h5ad(args.anndata)
        selected = cond.select_cells(adata.obs, parse_cells(args.cells))
        rows = selected[cond.sample_cells(len(selected))]
        if args.layer and args.layer not in adata.layers:
            raise cond.ConditioningError(f"No layer {args.layer!r}; layers: {list(adata.layers)}")
        matrix = adata.layers[args.layer] if args.layer else adata.X
        sampled = sp.csr_matrix(matrix[rows])
        if args.gene_ids and args.gene_ids not in adata.var.columns:
            raise cond.ConditioningError(f"var has no column {args.gene_ids!r}")
        ids = (adata.var[args.gene_ids] if args.gene_ids else adata.var_names).astype(str).to_numpy()
        bases, names, info = cond.gencode_genes(args.annotation)
        counts, genes, summary, dropped = cond.build_counts(sampled, ids, bases, names)
    except cond.ConditioningError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    barcodes = adata.obs_names.to_numpy()[rows].astype(str)
    obs = pd.DataFrame({"order": np.arange(len(rows)), "source_row": rows,
                        "total_umi": np.asarray(counts.sum(axis=1)).ravel(),
                        "n_genes": np.diff(counts.indptr)},
                       index=pd.Index(barcodes, name="barcode"))
    var = pd.DataFrame({"gene_symbol": info.reindex(genes)["gene_name"].to_numpy(),
                        "gene_type": info.reindex(genes)["gene_type"].to_numpy()},
                       index=pd.Index(genes, name="gene_id"))
    uns = {"source": args.anndata.name, "seed": cond.SEED, "n_cells": cond.N_CELLS,
           "n_obs_source": int(adata.n_obs), "n_selected": int(len(selected)),
           "layer": args.layer or "X", "gene_mapping": "GENCODE v46 (PAR_Y excluded): Ensembl IDs "
           "by unversioned ID, other names by unique gene_name",
           "genes_dropped": {str(k): int(v) for k, v in dropped["reason"].value_counts().items()},
           "created": datetime.datetime.now(datetime.timezone.utc).isoformat()}
    out = ad.AnnData(X=counts, obs=obs, var=var, uns=uns)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.output.with_name(args.output.stem + ".partial.h5ad")
    out.write_h5ad(tmp)
    tmp.replace(args.output)
    reread = ad.read_h5ad(args.output)
    cond.check_for_calls(reread, None, None)
    n_cells = cond.validate_with_client(reread)
    barcodes_path = args.output.with_name("barcodes.tsv")
    obs.reset_index()[["order", "barcode", "source_row", "total_umi", "n_genes"]].to_csv(
        barcodes_path, sep="\t", index=False)
    dropped_path = args.output.with_name("dropped_genes.tsv")
    dropped.to_csv(dropped_path, sep="\t", index=False)
    if len(dropped):
        reasons = ", ".join(f"{n} {r}" for r, n in dropped["reason"].value_counts().items())
        print(f"warning: {len(dropped)} of {summary['genes_source']} source genes dropped "
              f"({reasons}), carrying {summary['sampled_umi_share_dropped']} of the sampled "
              f"UMIs; listed in {dropped_path}", file=sys.stderr)
    umi = obs["total_umi"].to_numpy()
    summary.update(cells=int(reread.n_obs), genes=int(reread.n_vars), from_anndata_cells=n_cells,
                   n_obs_source=int(adata.n_obs), n_selected=int(len(selected)),
                   median_umi=float(np.median(umi)), min_umi=int(umi.min()), max_umi=int(umi.max()))
    print(json.dumps(summary))
    provenance.write(args.output.parent, step="scoring.alphagenome2_conditioning",
                     inputs={"anndata": args.anndata, "annotation": args.annotation},
                     outputs={"cells": args.output, "barcodes": barcodes_path,
                              "dropped_genes": dropped_path},
                     parameters={"cells": args.cells, "layer": args.layer, "gene_ids": args.gene_ids,
                                 "name": args.name, "summary": summary},
                     code=[Path(__file__), Path(cond.__file__)],
                     packages=("numpy", "pandas", "scipy", "anndata"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
