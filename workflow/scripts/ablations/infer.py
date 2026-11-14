"""CPU preparation or explicit GPU rescoring of one frozen ablation condition.

The exact original masks, pair order and settings are read from the release.
--prepare-only replaces the forward operation with an in-memory constant
tensor to exercise sequence construction; no dummy RNA values are exported.
Only DNA hashes, seed lists, contexts and preparation status are retained.
"""
from __future__ import annotations

import argparse
import importlib
import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance


def resume_identity(args, paths, kwargs, recipe, engine):
    """Identify checkpoint bytes, scientific inputs and the imported code closure."""
    engine_path = Path(engine.__file__)
    code = [Path(__file__), engine_path, *sorted((engine_path.parent / "common").glob("*.py"))]
    fasta_stat = args.fasta.stat()
    return {
        "schema": "ablation_resume_v1",
        "family": args.family,
        "condition": args.condition,
        "engine": recipe["engine"],
        "checkpoint_sha256": provenance.sha256(args.checkpoint),
        "inputs": {key: provenance.sha256(path) for key, path in paths.items()},
        "fasta": {"path": str(args.fasta.resolve()), "bytes": fasta_stat.st_size,
                  "mtime_ns": fasta_stat.st_mtime_ns,
                  "index_sha256": provenance.sha256(Path(str(args.fasta) + ".fai"))},
        "settings": kwargs,
        "code": {"adapter" if path == Path(__file__) else str(path.relative_to(engine_path.parent)):
                 provenance.sha256(path) for path in code},
    }


def bind_resume_identity(output, identity):
    """Refuse changed identities and legacy partial outputs lacking an identity."""
    path = Path(str(output) + ".resume.json")
    if path.exists():
        if json.loads(path.read_text()) != identity:
            raise ValueError("Resume identity differs; use a new output path")
        return path
    existing = [output, Path(str(output) + ".checkpoint.tsv"), Path(str(output) + ".run.json")]
    if any(path.exists() for path in existing):
        raise ValueError("Existing scoring output has no resume identity; use a new output path")
    # Exclusive creation leaves an immutable identity even after interruption.
    with path.open("x") as handle:
        json.dump(identity, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return path


def run_inference(engine, args, paths, kwargs, recipe):
    identity = resume_identity(args, paths, kwargs, recipe, engine)
    if args.checkpoint_sha256 and identity["checkpoint_sha256"] != args.checkpoint_sha256:
        raise ValueError("Checkpoint SHA-256 differs")
    identity_path = bind_resume_identity(args.output, identity)
    if kwargs.get("seed_policy", "legacy-sequential") != "stable-pair-v1" and Path(str(args.output) + ".checkpoint.tsv").exists():
        raise ValueError("Partial legacy-sequential resume is unsafe; use a new output path")
    engine.score_from_files(model_path=args.checkpoint, fasta_path=args.fasta,
        annotation_path=args.annotation, metadata_path=args.metadata, pairs_file=paths["pairs"],
        output_path=args.output, device="cuda", ontology_curie="EFO:0002067", cell_type_name="K562",
        checkpoint_every=50, perturbation_intervals=paths.get("perturbation_intervals_path"),
        compact_perturbation_spec=paths.get("compact_perturbation_spec_path"), **kwargs)
    return identity, identity_path


def validate_preparation(rows, expected_ids, examples, constructed_sequences=None):
    observed = [row["pair_id"] for row in rows]
    if not observed or len(observed) != len(set(observed)) or set(observed) != set(expected_ids):
        raise ValueError("CPU preparation did not retain every selected pair exactly once")
    scored = {"scored", "scored_ref_only"}
    exclusions = {"no_perturbation_intervals", "no_internal_span", "out_of_context",
                  "focal_overlaps_gene_protection"}
    for row in rows:
        reason = row["failure_reason"]
        archived = examples.get(row["pair_id"])
        if reason not in scored | exclusions:
            raise ValueError(f"CPU construction failed: {row['pair_id']}: {reason}")
        if archived and reason != archived["failure_reason"]:
            raise ValueError(f"CPU construction status differs from archive: {row['pair_id']}")
        if reason in exclusions and not archived:
            raise ValueError(f"Unverified structural exclusion: {row['pair_id']}: {reason}")
    if not any(row["failure_reason"] in scored for row in rows):
        raise ValueError("CPU prefix contains no scored sequence; increase --max-pairs")
    if constructed_sequences is not None and constructed_sequences < 1:
        raise ValueError("CPU preparation constructed no model input sequences")


def subset_manifest(path, pairs, condition, output):
    keys = {(str(r.element_chr), int(r.element_start), int(r.element_end), str(r.gene_id).split(".")[0])
            for r in pairs.itertuples()}
    blocks = []
    for chunk in pd.read_csv(path, sep="\t", chunksize=10000):
        matches = [(str(r.element_chr), int(r.element_start), int(r.element_end), str(r.gene_id).split(".")[0]) in keys
                   and r.condition == condition for r in chunk.itertuples()]
        blocks.append(chunk.loc[matches])
    pd.concat(blocks, ignore_index=True).to_csv(output, sep="\t", index=False)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--designs", type=Path, required=True)
    parser.add_argument("--family", choices=["regional", "feature", "composition"], required=True)
    parser.add_argument("--condition", required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--annotation", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--checkpoint-sha256")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--identity-only", action="store_true", help="Bind immutable resume identity without loading a model")
    parser.add_argument("--max-pairs", type=int, default=3, help="CPU prefix check only")
    args = parser.parse_args()
    if not args.prepare_only and not args.checkpoint:
        parser.error("GPU scoring requires --checkpoint")
    if args.max_pairs < 1:
        parser.error("--max-pairs must be positive")
    if args.prepare_only and args.identity_only:
        parser.error("--prepare-only and --identity-only are mutually exclusive")
    package = json.loads((args.designs / "conditions.json").read_text())
    selected = [r for r in package["conditions"] if r["family"] == args.family and r["condition"] == args.condition]
    if len(selected) != 1:
        parser.error("Condition is absent or duplicated in the release")
    recipe = selected[0]
    cfg = recipe["settings"]
    if cfg.get("center_strategy") != "midpoint" or cfg.get("fixed_context") is not None:
        raise ValueError("This adapter requires the released adaptive midpoint geometry")
    if cfg.get("track_config") != "single:571":
        raise ValueError("This adapter requires the released single RNA track 571")
    if cfg.get("target_mode", "rna-exons") != "rna-exons" or cfg.get("target_head", "rna_seq") != "rna_seq":
        raise ValueError("This adapter requires the released RNA exon-sum target")
    if cfg["seed"] != 42 or cfg["permute_width"] != 2000 or cfg["shuffle_mode"] != "dinucleotide":
        raise ValueError("Unexpected released focal perturbation settings")
    engine = importlib.import_module(f"ablations.legacy.{recipe['engine']}.engine")
    engine.get_selected_track_info(args.metadata, 571, "EFO:0002067")
    if cfg.get("shuffle_engine", "auto") == "auto" and importlib.util.find_spec("ushuffle") is not None:
        raise RuntimeError("Historical auto runs require the released environment without ushuffle")
    paths = {"designs": args.designs / "conditions.json", "pairs": args.designs / recipe["pairs"],
             "annotation": args.annotation, "metadata": args.metadata}
    for key in ("perturbation_intervals_path", "compact_perturbation_spec_path"):
        if recipe.get(key):
            paths[key] = args.designs / recipe[key]
    for key in ("pairs", "perturbation_intervals_path", "compact_perturbation_spec_path"):
        if key in paths:
            name = str(paths[key].relative_to(args.designs))
            if provenance.sha256(paths[key]) != package["files"][name]["sha256"]:
                raise ValueError(f"Released input checksum differs: {name}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    kwargs = dict(track_mode="single", single_track_index=571, center_strategy="midpoint",
        n_permutations=cfg["n_permutations"], permute_width=cfg["permute_width"],
        shuffle_mode=cfg["shuffle_mode"], permute_batch_size=2, seed=cfg["seed"],
        perturbation_condition=cfg.get("perturbation_condition"),
        perturbation_as_reference=cfg.get("perturbation_as_reference", False),
        score_reference_only=cfg.get("score_reference_only", False),
        seed_policy=cfg.get("seed_policy", "legacy-sequential"),
        shuffle_engine=cfg.get("shuffle_engine", "auto"),
        context_flank_bp=cfg.get("context_flank_bp", 0),
        require_nonempty_mask=cfg.get("require_nonempty_mask", False))
    if args.identity_only:
        identity = resume_identity(args, paths, kwargs, recipe, engine)
        if args.checkpoint_sha256 and identity["checkpoint_sha256"] != args.checkpoint_sha256:
            raise ValueError("Checkpoint SHA-256 differs")
        identity_path = bind_resume_identity(args.output, identity)
        provenance.write(args.output.parent / "resume_binding", step="ablations_resume_binding",
                         inputs=paths, outputs={"identity": identity_path}, parameters=identity,
                         code=[__file__, engine.__file__])
        print(f"{args.family}/{args.condition}: resume identity bound; no model loaded")
        return
    if args.prepare_only:
        import torch
        from alphagenome_pytorch.variant_scoring.annotations import GeneAnnotation
        from alphagenome_pytorch.variant_scoring.sequence import FastaExtractor
        pairs = pd.read_csv(paths["pairs"], sep="\t", nrows=args.max_pairs)
        pair_path = args.output.parent / "cpu_pair_prefix.tsv"
        pairs.to_csv(pair_path, sep="\t", index=False)
        annotation = GeneAnnotation(str(args.annotation))
        loaded = engine.load_element_gene_pairs(pair_path, annotation)
        if "perturbation_intervals_path" in paths:
            manifest = subset_manifest(paths["perturbation_intervals_path"], pairs, kwargs["perturbation_condition"], args.output.parent / "cpu_intervals.tsv")
            kwargs["pair_perturbations"] = engine.load_pair_perturbations(manifest, kwargs["perturbation_condition"])
        if "compact_perturbation_spec_path" in paths:
            manifest = subset_manifest(paths["compact_perturbation_spec_path"], pairs, kwargs["perturbation_condition"], args.output.parent / "cpu_compact.tsv")
            kwargs["compact_perturbations"] = engine.load_compact_perturbations(manifest, kwargs["perturbation_condition"])
        class NoModel:
            def eval(self):
                pass
        original_forward = engine.run_model_batch
        constructed_sequences = 0
        def constant_forward(model, sequences, device, track_indices=None, head="rna_seq", resolution=1):
            nonlocal constructed_sequences
            if not sequences or not all(sequences):
                raise ValueError("Empty CPU model input")
            constructed_sequences += len(sequences)
            return torch.ones((len(sequences), len(sequences[0]) // resolution, len(track_indices or [571])), device="cpu")
        engine.run_model_batch = constant_forward
        fasta = FastaExtractor(str(args.fasta))
        try:
            scored = engine.score_element_gene_pairs(NoModel(), loaded, fasta, annotation,
                device="cpu", progress=False, chrom_sizes=engine.load_chrom_sizes(args.fasta), **kwargs)
        finally:
            engine.run_model_batch = original_forward
            fasta.close()
        rows = [dict(pair_id=engine.stable_pair_id(r.element, r.gene), context_window=r.context_window,
                     failure_reason=r.failure_reason, ref_sequence_sha256=r.ref_sequence_sha256,
                     focal_sequence_sha256s=r.focal_sequence_sha256s,
                     focal_permutation_seeds=r.focal_permutation_seeds) for r in scored]
        examples = {f"{r['chr']}:{r['start']}-{r['end']}|{str(r['TargetGeneEnsemblID']).split('.')[0]}": r
                    for r in recipe["preparation_examples"]}
        expected_ids = {f"{r.element_chr}:{int(r.element_start)}-{int(r.element_end)}|{str(r.gene_id).split('.')[0]}"
                        for r in pairs.itertuples()}
        validate_preparation(rows, expected_ids, examples, constructed_sequences)
        checked = 0
        for row in rows:
            archived = examples.get(row["pair_id"], {})
            if archived.get("ref_sequence_sha256"):
                assert row["ref_sequence_sha256"] == archived["ref_sequence_sha256"], row["pair_id"]
                assert row["focal_sequence_sha256s"] == json.loads(archived["focal_sequence_sha256s"]), row["pair_id"]
                assert row["focal_permutation_seeds"] == json.loads(archived["focal_permutation_seeds"]), row["pair_id"]
                checked += 1
        args.output.write_text(json.dumps({"family": args.family, "condition": args.condition,
            "status": "passed", "pairs_checked": len(rows), "archived_DNA_hash_matches": checked,
            "verification": "historical_DNA_parity" if checked else "sequence_smoke",
            "constructed_sequences": constructed_sequences,
            "model_loaded": False, "rows": rows}, indent=2) + "\n")
    else:
        identity, identity_path = run_inference(engine, args, paths, kwargs, recipe)
        checkpoint_sha256 = identity["checkpoint_sha256"]
        paths["resume_identity"] = identity_path
    provenance.write(args.output.parent / "preparation" if args.prepare_only else args.output.parent,
                     step="ablations_prepare" if args.prepare_only else "ablations_inference",
                     inputs=paths, outputs={"result": args.output},
                     parameters={k: v for k, v in kwargs.items() if k not in {"pair_perturbations", "compact_perturbations"}} |
                                ({"checkpoint_sha256": checkpoint_sha256} if not args.prepare_only else {}),
                     code=[__file__, engine.__file__],
                     packages=("numpy", "pandas", "torch", "alphagenome_pytorch"),
                     notes="CPU preparation exports no model predictions" if args.prepare_only else None)
    print(f"{args.family}/{args.condition}: {'CPU preparation passed' if args.prepare_only else 'scored'}")


if __name__ == "__main__":
    main()
