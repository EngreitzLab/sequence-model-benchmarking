#!/usr/bin/env python3
"""Validate a user edit table and resolve its target genes (CPU).

    python prepare_edits.py --edits my_edits.tsv --fasta hg38.fa \
        --annotation gencode.v46.annotation.parquet --anchor edit \
        --output inputs/edits.tsv --genes inputs/genes.json

One row is one edit: ``edit_id``, an hg38 reference interval ``chrom``,
``start``, ``end`` (0-based, half-open; ``start == end`` inserts), ``ref``
(must equal the FASTA interval; empty for an insertion), ``alt`` (the
replacement; empty for a deletion) and the target gene, ``measuredGeneEnsemblId``
or else ``measuredGeneSymbol`` (an exact, unique GENCODE v46 gene name). The
optional ``edit_site`` is the anchor coordinate for ``--anchor edit`` (default
``start``). Other columns pass through. The format is in
``docs/input_formats.md#user-sequence-edits``.

The output keeps every input column and row order and adds the resolved gene
(``gene_id``, ``gene_symbol``, ``gene_chrom``, ``gene_strand``,
``gene_start``, ``gene_end``, ``gene_tss``, ``exon_bp``), the anchor
(``anchor_position``) and ``failure_reason`` (``missing_annotation`` when the
gene is absent from GENCODE v46, else empty). The TSS is the 5' end of the
GENCODE v46 gene record: ``gene_start`` on the plus strand and
``gene_end - 1`` on the minus strand; the gene record spans every transcript,
so for a gene with several TSSs this is the most upstream one (the
manuscript's PPIF TSS 79,347,468). ``genes.json`` holds each gene's exon union.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import provenance  # noqa: E402
from scoring.annotation import load_genes, strip_version  # noqa: E402
from scoring.explicit_sequences import IndexedFasta  # noqa: E402
from scoring.pairs import PairsError, resolve_gene_symbols  # noqa: E402

REQUIRED = ["edit_id", "chrom", "start", "end", "ref", "alt"]
ADDED = ["gene_id", "gene_symbol", "gene_chrom", "gene_strand", "gene_start", "gene_end", "gene_tss",
         "exon_bp", "anchor_position", "failure_reason"]
BASES = re.compile(r"^[ACGTN]*$")
ANCHORS = ("edit", "tss")


class EditTableError(ValueError):
    """An edit table that cannot be used without guessing."""


def _examples(values, limit=10) -> str:
    values = list(values)
    return ", ".join(map(str, values[:limit])) + (f" (+{len(values) - limit} more)" if len(values) > limit else "")


def _integers(frame: pd.DataFrame, column: str) -> pd.Series:
    values = pd.to_numeric(frame[column], errors="coerce")
    bad = values.isna() | (values % 1 != 0)
    if bad.any():
        raise EditTableError(f"{column}: {int(bad.sum())} rows are not integers "
                             f"(edits {_examples(frame.edit_id[bad])})")
    return values.astype("int64")


def gene_tss(gene) -> int:
    """0-based TSS: the 5' end of the GENCODE v46 gene record."""
    return gene.start if gene.strand == "+" else gene.end - 1


def prepare(table: pd.DataFrame, fasta_path, annotation_path, anchor: str) -> tuple[pd.DataFrame, dict, dict]:
    """Checked edit table, ``{gene_id: gene record}`` and a report."""
    if anchor not in ANCHORS:
        raise EditTableError(f"anchor must be one of {ANCHORS}")
    if table.empty:
        raise EditTableError("Edit table has no rows")
    missing = [c for c in REQUIRED if c not in table.columns]
    if missing:
        raise EditTableError(f"Missing columns {missing}; required {REQUIRED} and "
                             "measuredGeneEnsemblId or measuredGeneSymbol")
    reserved = sorted(set(ADDED) & set(table.columns))
    if reserved:
        raise EditTableError(f"Columns {reserved} are written by preparation; rename them")
    out = table.copy()
    ids = out["edit_id"].astype(str)
    if (ids.str.strip() == "").any() or ids.str.contains(r"[\t\n\r]").any():
        raise EditTableError("edit_id must be non-empty and contain no tabs or newlines")
    duplicated = ids[ids.duplicated()]
    if len(duplicated):
        raise EditTableError(f"{duplicated.nunique()} edit_id values occur more than once: "
                             f"{_examples(duplicated.unique())}")
    out["start"], out["end"] = _integers(out, "start"), _integers(out, "end")
    if "edit_site" in out.columns:
        out["edit_site"] = _integers(out, "edit_site")
    for column in ("ref", "alt"):
        bad = ~out[column].astype(str).str.match(BASES)
        if bad.any():
            raise EditTableError(f"{column} must use uppercase A, C, G, T or N (edits "
                                 f"{_examples(out.edit_id[bad])})")
    report = {"rows": len(out), "anchor": anchor}
    with IndexedFasta(fasta_path) as genome:
        problems = []
        for row in out.itertuples(index=False):
            chrom, start, end = str(row.chrom), int(row.start), int(row.end)
            if chrom not in genome.records:
                problems.append(f"{row.edit_id}: chromosome {chrom} is not in the FASTA")
                continue
            length = genome.records[chrom].length
            if not 0 <= start <= end <= length:
                problems.append(f"{row.edit_id}: interval {start}-{end} outside {chrom} (0-{length})")
                continue
            if len(row.ref) != end - start:
                problems.append(f"{row.edit_id}: ref has {len(row.ref)} bases for a {end - start} bp interval")
            elif genome.fetch(chrom, start, end) != row.ref:
                problems.append(f"{row.edit_id}: ref differs from the hg38 FASTA at {chrom}:{start}-{end}")
            if not row.ref and not row.alt:
                problems.append(f"{row.edit_id}: empty ref and alt")
            site = getattr(row, "edit_site", start)
            if not 0 <= int(site) < length:
                problems.append(f"{row.edit_id}: edit_site {site} outside {chrom}")
        if problems:
            raise EditTableError(f"{len(problems)} edits fail the reference check: " + "; ".join(problems[:10])
                                 + (f" (+{len(problems) - 10} more)" if len(problems) > 10 else ""))
    if "measuredGeneEnsemblId" in out.columns:
        values = out["measuredGeneEnsemblId"]
        if values.isna().any() or values.astype(str).str.strip().eq("").any():
            raise EditTableError("Every edit needs a measuredGeneEnsemblId")
        out["gene_id"] = values.astype(str).map(strip_version)
        report["gene_source"] = "measuredGeneEnsemblId"
    elif "measuredGeneSymbol" in out.columns:
        try:
            gene_ids, resolution = resolve_gene_symbols(out["measuredGeneSymbol"], annotation_path)
        except PairsError as error:
            raise EditTableError(str(error)) from None
        out["gene_id"] = gene_ids.to_numpy()
        report.update(resolution)
    else:
        raise EditTableError("Need measuredGeneEnsemblId or measuredGeneSymbol for the target gene")
    genes = load_genes(annotation_path, out["gene_id"])
    records, columns = {}, {c: [] for c in ADDED if c != "gene_id"}
    for row in out.itertuples(index=False):
        gene = genes.get(row.gene_id)
        if gene is None or not gene.exons:
            for c in columns:
                columns[c].append("missing_annotation" if c == "failure_reason" else None)
            continue
        tss = gene_tss(gene)
        records[gene.gene_id] = {"gene_id": gene.gene_id, "gene_symbol": gene.gene_name,
                                 "chrom": gene.chromosome, "strand": gene.strand, "start": gene.start,
                                 "end": gene.end, "tss": tss, "exon_union": [list(e) for e in gene.exons]}
        position = (int(getattr(row, "edit_site")) if "edit_site" in out.columns else int(row.start)) \
            if anchor == "edit" else tss
        for c, v in [("gene_symbol", gene.gene_name), ("gene_chrom", gene.chromosome),
                     ("gene_strand", gene.strand), ("gene_start", gene.start), ("gene_end", gene.end),
                     ("gene_tss", tss), ("exon_bp", sum(e - s for s, e in gene.exons)),
                     ("anchor_position", position), ("failure_reason", "")]:
            columns[c].append(v)
    for c, values in columns.items():
        out[c] = pd.array(values, dtype="Int64") if c in (
            "gene_start", "gene_end", "gene_tss", "exon_bp", "anchor_position") else values
    absent = sorted(set(out.loc[out.failure_reason.eq("missing_annotation"), "gene_id"]))
    if len(absent) == out["gene_id"].nunique():
        raise EditTableError(f"No target gene is in {Path(annotation_path).name}; expected Ensembl gene IDs")
    report.update(genes=len(records), genes_absent_from_annotation=len(absent),
                  edits_missing_annotation=int(out.failure_reason.eq("missing_annotation").sum()),
                  edits_on_other_chromosome=int((out.failure_reason.eq("")
                                                 & (out.chrom.astype(str) != out.gene_chrom)).sum()),
                  insertions=int((out.start == out.end).sum()),
                  length_changes=int((out.ref.str.len() != out.alt.str.len()).sum()))
    return out, records, report


def read_edits(path) -> pd.DataFrame:
    """A user edit table: TSV (optionally gzipped), every value text, empty strings kept."""
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--edits", type=Path, required=True)
    p.add_argument("--fasta", type=Path, required=True)
    p.add_argument("--annotation", type=Path, required=True, help="GENCODE v46 parquet")
    p.add_argument("--anchor", choices=ANCHORS, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--genes", type=Path, required=True)
    args = p.parse_args(argv)
    try:
        table, genes, report = prepare(read_edits(args.edits), args.fasta, args.annotation, args.anchor)
    except EditTableError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    args.output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)
    args.genes.write_text(json.dumps(genes, indent=1) + "\n")
    print(json.dumps(report))
    provenance.write(args.output.parent, step="sequence_edits.prepare_edits",
                     inputs={"edits": args.edits, "annotation": args.annotation},
                     outputs={"edits": args.output, "genes": args.genes},
                     parameters={**report, "reference_fasta": str(args.fasta),
                                 "reference_index_sha256": provenance.sha256(str(args.fasta) + ".fai")},
                     code=[__file__, HERE.parent / "scoring/annotation.py", HERE.parent / "scoring/pairs.py"],
                     packages=("pandas",))
    return 0


if __name__ == "__main__":
    sys.exit(main())
