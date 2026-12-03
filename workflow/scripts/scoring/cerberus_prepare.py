#!/usr/bin/env python
"""Prepare Cerberus CRISPRi cohorts, frozen shuffles and the run configuration (CPU).

    python workflow/scripts/scoring/cerberus_prepare.py \
        --cohort primary_K562=K562_pairs_input.tsv \
        --cohort heldout_GM12878=heldout_pairs_GM12878.tsv ... \
        --fasta hg38.fa --annotation gencode.v46.annotation.parquet \
        --candidate-tracks config/scoring/cerberus_candidate_tracks.tsv \
        --experiments encode_experiments.json \
        --params cerberus/params.json --checkpoint cerberus/f0c0/model_best.pth ... \
        --checkpoint-sha256 config/fragments/scoring_models.tsv \
        --baskerville-src baskerville-cerberus/src/baskerville \
        --output-dir results/predictions/cerberus_prepared

Manuscript mode: cohort names are ``primary_K562`` or ``heldout_<CellType>``;
the cell type selects the manuscript categories (``prepare.build_track_config``).

User cohort mode (one cohort, ``workflow/rules/scoring.smk``)::

    python workflow/scripts/scoring/cerberus_prepare.py \
        --cohort my_screen=results/.../inputs/pairs.tsv \
        --cell-config results/.../cerberus/cell.json \
        --track-table resources/reference/scoring/cerberus_rna_tracks.tsv \
        --fasta ... --annotation ... --params ... --checkpoint ... (x8) \
        --baskerville-src ... --output-dir results/.../cerberus/prepared

``cell.json`` is written by ``select_tracks.py --model cerberus``; its
categories are stored under the cohort's ``cell`` key. The pilot has
``prepare.PILOT_SIZE`` pairs. Every other setting is the manuscript's.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import pandas as pd  # noqa: E402

from scoring.annotation import load_genes  # noqa: E402
from scoring.cerberus.prepare import (  # noqa: E402
    PILOT_SIZE,
    build_track_config,
    load_track_table,
    pilot_size,
    prepare_cohort,
    select_pilot,
)
from scoring.cerberus.reductions import BIN, LENGTH  # noqa: E402
from scoring.cerberus.runio import atomic_json, atomic_jsonl_gz, digest  # noqa: E402
from scoring.sequence import IndexedFasta  # noqa: E402


def load_experiments(path: Path) -> dict:
    if path.is_dir():
        return {p.stem: json.loads(p.read_text()) for p in path.glob("ENCSR*.json")}
    return json.loads(path.read_text())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--cohort", action="append", required=True, metavar="NAME=PAIRS_TSV")
    p.add_argument("--fasta", type=Path, required=True)
    p.add_argument("--annotation", type=Path, required=True)
    p.add_argument("--candidate-tracks", type=Path, help="Manuscript candidate track table")
    p.add_argument("--experiments", type=Path,
                   help="JSON {accession: record} or a directory of ENCSR*.json records")
    p.add_argument("--cell-config", type=Path,
                   help="User cohort categories from select_tracks.py --model cerberus")
    p.add_argument("--track-table", type=Path,
                   help="Shipped ENCODE RNA track table (user cohort mode)")
    p.add_argument("--params", type=Path, required=True)
    p.add_argument("--checkpoint", type=Path, action="append", required=True)
    p.add_argument("--checkpoint-sha256", action="append", default=[],
                   metavar="PATH=SHA256", help="Expected checkpoint checksums")
    p.add_argument("--baskerville-src", type=Path, required=True,
                   help="Directory holding baskerville seqnn.py, dataset.py, blocks.py, layers.py")
    p.add_argument("--output-dir", type=Path, required=True)
    args = p.parse_args(argv)

    if len(args.checkpoint) != 8 or len(set(args.checkpoint)) != 8:
        p.error("The released Cerberus scoring contract requires eight distinct checkpoints")

    user = args.cell_config is not None
    if user and (args.candidate_tracks or args.experiments or not args.track_table
                 or len(args.cohort) != 1):
        p.error("--cell-config needs --track-table and exactly one --cohort, "
                "without --candidate-tracks/--experiments")
    if not user and not (args.candidate_tracks and args.experiments):
        p.error("Give --candidate-tracks and --experiments, or --cell-config and --track-table")

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    if user:
        cell_config = json.loads(args.cell_config.read_text())
        table = load_track_table(args.track_table)
        track_indices = cell_config["track_indices"]
        chosen = table.loc[track_indices]
        if not chosen.sum_stat.eq("sum_sqrt").all():
            raise ValueError("Unexpected selected RNA transform")
        scales = chosen.scale.astype(float).tolist()
        if scales != cell_config["scales"]:
            raise ValueError("Cell configuration scales differ from the track table")
        cells = {cell_config["cell"]: {k: cell_config[k]
                                       for k in ("gradient_groups", "permutation_groups")}}
    else:
        candidates = pd.read_csv(args.candidate_tracks, sep="\t", index_col=0)
        cells, track_indices, scales, chosen = build_track_config(
            candidates, load_experiments(args.experiments))
    chosen.to_csv(out / "selected_tracks.tsv", sep="\t", index_label="track_index")

    cohorts = dict(item.split("=", 1) for item in args.cohort)
    frames = {name: pd.read_csv(path, sep="\t") for name, path in cohorts.items()}
    wanted = {str(g).split(".")[0] for f in frames.values() for g in f.gene_id}
    genes = load_genes(args.annotation, wanted)
    genes_json = {g.gene_id: dict(start=g.start, end=g.end, chrom=g.chromosome, strand=g.strand,
                                  name=g.gene_name, exons=[list(e) for e in g.exons])
                  for g in genes.values()}
    atomic_json(out / "genes.json", genes_json)

    specs, coverage = {}, []
    with IndexedFasta(args.fasta) as fasta:
        sizes = fasta.chrom_sizes()
        for name, frame in frames.items():
            cell = cell_config["cell"] if user else name.split("_", 1)[1]
            rows, mutants = prepare_cohort(name, frame, genes, fasta, cell=cell)
            atomic_json(out / f"{name}.json", rows)
            atomic_jsonl_gz(out / f"{name}_mutants.jsonl.gz", mutants)
            pilot = select_pilot(rows, genes_json, PILOT_SIZE if user else pilot_size(name))
            atomic_json(out / f"{name}_pilot.json", pilot)
            specs[name] = dict(cell=cell, input=str(cohorts[name]),
                               pairs=str(out / f"{name}.json"),
                               pilot_pairs=str(out / f"{name}_pilot.json"),
                               mutants=str(out / f"{name}_mutants.jsonl.gz"),
                               n_input=len(rows), n_pilot=len(pilot))
            coverage.append(dict(cohort=name, input=len(rows),
                                 gradient=sum(bool(r["gradient_windows"]) for r in rows),
                                 permutation=sum(r["permutation_start"] is not None for r in rows),
                                 pilot=len(pilot)))
    pd.DataFrame(coverage).to_csv(out / "geometry_counts.tsv", sep="\t", index=False)

    expected = dict(item.split("=", 1) for item in args.checkpoint_sha256)
    sources = [args.annotation, Path(str(args.fasta) + ".fai"), args.params,
               *([args.track_table, args.cell_config] if user else []),
               *map(Path, cohorts.values()), out / "genes.json", out / "selected_tracks.tsv",
               *[out / f"{n}{s}" for n in cohorts for s in (".json", "_mutants.jsonl.gz", "_pilot.json")]]
    config = dict(
        version=2,
        input_length=LENGTH,
        bin_width=BIN,
        checkpoints=[str(c) for c in args.checkpoint],
        checkpoint_sha256={str(c): expected.get(str(c), "UNRESOLVED") for c in args.checkpoint},
        params=str(args.params),
        fasta=str(args.fasta),
        genes=str(out / "genes.json"),
        chrom_sizes=sizes,
        cells=cells,
        track_indices=track_indices,
        scales=scales,
        cohorts=specs,
        n_permutations=10,
        permute_width=2000,
        seed=42,
        augmentation="forward-only; zero shift",
        shuffle="scoring.shuffle.dinucleotide_shuffle; per-cohort Random(42) stream",
        source_hashes={str(s): digest(s) for s in sources},
        baskerville_hashes={str(args.baskerville_src / n): digest(args.baskerville_src / n)
                            for n in ["seqnn.py", "dataset.py", "blocks.py", "layers.py"]},
    )
    atomic_json(out / "run_config.json", config)
    print(pd.DataFrame(coverage).to_string(index=False))


if __name__ == "__main__":
    main()
