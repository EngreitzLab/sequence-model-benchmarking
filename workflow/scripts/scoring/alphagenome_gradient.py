#!/usr/bin/env python
"""AlphaGenome RNA-gradient scoring of CRISPRi element-gene pairs (GPU).

Example (main K562 score, dual 1 Mb windows)::

    python workflow/scripts/scoring/alphagenome_gradient.py \
        --pairs K562_pairs_input.tsv --fasta hg38.fa \
        --annotation gencode.v46.annotation.parquet \
        --metadata track_metadata_human.parquet \
        --checkpoint model_all_folds.safetensors \
        --ontology-curie EFO:0002067 --context 1048576 --dual-window \
        --gradient-checkpointing --output scores.tsv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import pandas as pd  # noqa: E402

from common import provenance  # noqa: E402
from scoring import outputs  # noqa: E402
from scoring.alphagenome import gradient  # noqa: E402
from scoring.alphagenome.model import load_model  # noqa: E402
from scoring.annotation import load_genes  # noqa: E402
from scoring.pairs import load_scorer_pairs  # noqa: E402
from scoring.sequence import IndexedFasta  # noqa: E402
from scoring.tracks import rna_tracks  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--pairs", type=Path, required=True)
    p.add_argument("--fasta", type=Path, required=True)
    p.add_argument("--annotation", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--checkpoint", type=Path, required=True, help="AlphaGenome weights")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--ontology-curie", required=True)
    p.add_argument("--cell-type", default="K562", help="Value of the CellType column")
    p.add_argument("--context", type=int, required=True)
    p.add_argument("--dual-window", action="store_true")
    p.add_argument("--dual-window-padding", type=int, default=5000)
    p.add_argument("--nan-out-of-context", action="store_true")
    p.add_argument("--gradient-checkpointing", action="store_true")
    p.add_argument("--checkpoint-every", type=int, default=50)
    p.add_argument("--device", default="cuda")
    p.add_argument("--checkpoint-sha256", default=None,
                   help="Expected weights checksum; verified before loading")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    tracks = rna_tracks(args.metadata, args.ontology_curie)
    if not tracks:
        raise SystemExit(f"No RNA-seq tracks for {args.ontology_curie}")
    settings = {
        "scorer": "alphagenome_gradient",
        "context": args.context,
        "dual_window": args.dual_window,
        "dual_window_padding": args.dual_window_padding,
        "nan_out_of_context": args.nan_out_of_context,
        "ontology_curie": args.ontology_curie,
        "tracks": [[t.index, t.strand] for t in tracks],
        "gaussian_window": 2400,
        "gaussian_sigma": 300,
    }
    settings["input_identity"] = outputs.input_identity(
        pairs=args.pairs, annotation=args.annotation, metadata=args.metadata,
        fasta=args.fasta, checkpoint=args.checkpoint,
        expected_checkpoint=args.checkpoint_sha256)
    settings["code_sha256"] = {
        str(p.relative_to(Path(__file__).parent)): provenance.sha256(p)
        for p in sorted(Path(__file__).parent.rglob("*.py"))}
    outputs.check_run_settings(args.output, settings)

    pair_table = pd.read_csv(args.pairs, sep="\t")
    genes = load_genes(args.annotation, pair_table["gene_id"].astype(str))
    pairs, missing = load_scorer_pairs(args.pairs, genes)
    if missing:
        print(f"Skipped {len(missing)} genes absent from the annotation: {sorted(missing)}")

    previous = outputs.read_checkpoint(args.output)
    completed = set(previous["TargetGeneEnsemblID"].astype(str)) if previous is not None else set()

    def to_frame(rows):
        return gradient.to_frame(rows, args.cell_type, args.context, args.dual_window,
                                 args.dual_window_padding, args.nan_out_of_context,
                                 args.ontology_curie)

    def flush(rows):
        outputs.append_checkpoint(args.output, to_frame(rows))

    model = load_model(args.checkpoint, args.device, args.gradient_checkpointing)
    with IndexedFasta(args.fasta) as fasta:
        gradient.score_pairs(
            model, pairs, fasta, tracks,
            context=args.context,
            dual_window=args.dual_window,
            padding=args.dual_window_padding,
            nan_out_of_context=args.nan_out_of_context,
            device=args.device,
            completed_genes=completed,
            checkpoint_callback=flush,
            checkpoint_every=args.checkpoint_every,
        )
    frame = outputs.read_checkpoint(args.output)
    if frame is None:
        frame = to_frame([])
    frame = outputs.merge_input_metadata(frame, args.pairs)
    outputs.finalize(args.output, frame)
    stats = {
        "rows": int(len(frame)),
        "failure_reason": frame["failure_reason"].value_counts().to_dict(),
        "score_window": frame["score_window"].value_counts().to_dict(),
    }
    print(stats)
    provenance.write(
        args.output.parent,
        step="scoring.alphagenome_gradient",
        inputs={"pairs": args.pairs, "annotation": args.annotation, "metadata": args.metadata},
        outputs={"scores": args.output},
        parameters={**settings, "fasta": args.fasta.name, "checkpoint": args.checkpoint.name,
                    "checkpoint_sha256": args.checkpoint_sha256,
                    "gradient_checkpointing": args.gradient_checkpointing,
                    "missing_genes": sorted(missing), "summary": stats},
        code=[Path(__file__), *Path(__file__).parent.rglob("*.py")],
        packages=("numpy", "pandas", "torch", "alphagenome_pytorch"),
    )


if __name__ == "__main__":
    main()
