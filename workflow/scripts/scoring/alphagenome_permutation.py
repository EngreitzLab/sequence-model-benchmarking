#!/usr/bin/env python
"""AlphaGenome permutation scoring of CRISPRi element-gene pairs (GPU).

Example (main K562 score, Figure 1b-c)::

    python workflow/scripts/scoring/alphagenome_permutation.py \
        --pairs K562_pairs_input.tsv --fasta hg38.fa \
        --annotation gencode.v46.annotation.parquet \
        --metadata track_metadata_human.parquet \
        --checkpoint model_all_folds.safetensors \
        --ontology-curie EFO:0002067 --track-indices 571 \
        --center midpoint --output scores.tsv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import pandas as pd  # noqa: E402

from common import provenance  # noqa: E402
from scoring import outputs  # noqa: E402
from scoring.alphagenome import permutation  # noqa: E402
from scoring.alphagenome.model import load_model  # noqa: E402
from scoring.annotation import load_genes  # noqa: E402
from scoring.geometry import CONTEXT_TIERS  # noqa: E402
from scoring.pairs import load_scorer_pairs  # noqa: E402
from scoring.sequence import IndexedFasta  # noqa: E402
from scoring.tracks import select_tracks  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--pairs", type=Path, required=True)
    p.add_argument("--fasta", type=Path, required=True)
    p.add_argument("--annotation", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--checkpoint", type=Path, required=True, help="AlphaGenome weights")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--ontology-curie", required=True)
    p.add_argument("--track-indices", required=True,
                   help="Comma-separated rna_seq track indices (one index: same track "
                        "for every gene; several: strand-matched subset per gene)")
    p.add_argument("--cell-type", default="K562", help="Value of the CellType column")
    p.add_argument("--center", choices=["midpoint", "element"], required=True)
    p.add_argument("--fixed-context", type=int, choices=CONTEXT_TIERS, default=None)
    p.add_argument("--n-permutations", type=int, required=True)
    p.add_argument("--permute-width", type=int, default=2000)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--permute-batch-size", type=int, default=2)
    p.add_argument("--checkpoint-every", type=int, default=50)
    p.add_argument("--device", default="cuda")
    p.add_argument("--checkpoint-sha256", default=None,
                   help="Expected weights checksum; verified before loading")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    indices = [int(i) for i in args.track_indices.split(",")]
    track_info = select_tracks(args.metadata, args.ontology_curie, indices)
    settings = {
        "scorer": "alphagenome_permutation",
        "center_strategy": args.center,
        "fixed_context": args.fixed_context,
        "n_permutations": args.n_permutations,
        "permute_width": args.permute_width,
        "seed": args.seed,
        "seed_policy": "legacy-sequential",
        "shuffle_mode": "dinucleotide",
        "ontology_curie": args.ontology_curie,
        "track_indices": sorted(track_info),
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
    completed = set()
    if previous is not None:
        ambiguous = previous.failure_reason.isin(["sequence_extract_failed", "model_failed"])
        ambiguous |= previous.failure_reason.eq("out_of_context") & previous.context_window.gt(0)
        if ambiguous.any():
            raise SystemExit("Cannot replay the legacy seed stream after failed groups; use a new output path")
        completed = set(map(tuple, previous[outputs.KEY].itertuples(index=False, name=None)))
        print(f"Resuming: {len(completed)} pairs already in checkpoint")

    def to_frame(rows):
        return permutation.to_frame(rows, track_info, args.center, args.permute_width,
                                    args.seed, args.cell_type, args.fixed_context)

    def flush(rows):
        outputs.append_checkpoint(args.output, to_frame(rows))

    model = load_model(args.checkpoint, args.device)
    with IndexedFasta(args.fasta) as fasta:
        permutation.score_pairs(
            model, pairs, fasta, track_info,
            center_strategy=args.center,
            n_permutations=args.n_permutations,
            permute_width=args.permute_width,
            seed=args.seed,
            permute_batch_size=args.permute_batch_size,
            fixed_context=args.fixed_context,
            device=args.device,
            completed={(c, int(s), int(e), g) for c, s, e, g in completed},
            checkpoint_callback=flush,
            checkpoint_every=args.checkpoint_every,
        )
    frame = outputs.read_checkpoint(args.output)
    if frame is None:
        frame = to_frame([])
    frame = outputs.merge_input_metadata(frame, args.pairs)
    outputs.finalize(args.output, frame)
    stats = permutation.summary(frame)
    print(stats)
    provenance.write(
        args.output.parent,
        step="scoring.alphagenome_permutation",
        inputs={"pairs": args.pairs, "annotation": args.annotation, "metadata": args.metadata},
        outputs={"scores": args.output},
        parameters={**settings, "fasta": args.fasta.name, "checkpoint": args.checkpoint.name,
                    "checkpoint_sha256": args.checkpoint_sha256,
                    "permute_batch_size": args.permute_batch_size,
                    "missing_genes": sorted(missing), "summary": stats},
        code=[Path(__file__), *Path(__file__).parent.rglob("*.py")],
        packages=("numpy", "pandas", "torch", "alphagenome_pytorch"),
    )


if __name__ == "__main__":
    main()
