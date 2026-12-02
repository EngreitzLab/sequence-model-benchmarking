#!/usr/bin/env python
"""Compare the migrated scorer core with the saved research outputs (CPU, author-side).

Recomputes, without a model, everything in the released CRISPRi score files
that does not depend on network outputs: scorer inputs, gene records, window
placement, context and eligibility flags, track selections, Cerberus cohort
geometry and frozen shuffles, and the AlphaGenome legacy seed stream. Reads
the research workspace through ``--research-root`` and the source map
``config/scoring/verification_sources.yaml``; writes JSON summaries and
mismatch tables to ``--output-dir``.

    python workflow/scripts/scoring/verify_saved_outputs.py \
        --research-root /path/to/research --output-dir results/scoring/verification \
        --steps inputs permutation gradient cerberus shuffles rerun
"""

from __future__ import annotations

import argparse
import ast
import gzip
import hashlib
import json
import random
import sys
import time
from collections import Counter
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

from scoring.alphagenome.permutation import group_pairs  # noqa: E402
from scoring.annotation import Element, exon_mask, load_genes  # noqa: E402
from scoring.cerberus.prepare import build_track_config, prepare_cohort  # noqa: E402
from scoring.geometry import (  # noqa: E402
    choose_context_window,
    element_in_real_sequence,
    gradient_eligible,
    gradient_windows,
    score_window_label,
    window_center,
)
from scoring.pairs import prefilter_reachable, prepare_pairs, split_by_cell_type  # noqa: E402
from scoring.sequence import IndexedFasta, extract_padded  # noqa: E402
from scoring.shuffle import (  # noqa: E402
    LegacySeedStream,
    check_shuffle,
    dinucleotide_shuffle,
    permute_interval,
    sha256_text,
)
from scoring.tracks import permutation_gene_tracks, select_tracks  # noqa: E402

KEY = ["chr", "start", "end", "TargetGeneEnsemblID"]
DEFAULT_SOURCES = Path(__file__).resolve().parents[3] / "config/scoring/verification_sources.yaml"


def sha_frame(frame: pd.DataFrame) -> str:
    return hashlib.sha256(frame.to_csv(sep="\t", index=False).encode()).hexdigest()


def sha_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Context:
    def __init__(self, root: Path, sources: dict, out: Path):
        self.root, self.src, self.out = root, sources, out
        self.fasta = IndexedFasta(root / sources["reference"]["fasta"])
        self.sizes = self.fasta.chrom_sizes()
        inputs = sources["inputs"]
        self.tables = {"k562": pd.read_csv(root / inputs["k562"], sep="\t")}
        for cell in ["GM12878", "HCT116", "Jurkat", "K562", "WTC11"]:
            self.tables[f"heldout_{cell}"] = pd.read_csv(
                root / f"{inputs['heldout_prefix']}_{cell}.tsv", sep="\t")
        self.tables["reachable_512kb"] = pd.read_csv(
            root / inputs["prefilter_dir"] / "K562_pairs_input_reachable_512kb.tsv", sep="\t")
        wanted = {str(g) for t in self.tables.values() for g in t.gene_id}
        self.genes = load_genes(root / sources["reference"]["annotation"], wanted)

    def pairs(self, name):
        out = []
        for row in self.tables[name].itertuples(index=False):
            gene = self.genes.get(str(row.gene_id).split(".")[0])
            if gene is None:
                continue
            out.append((Element(str(row.element_id), str(row.element_chr),
                                int(row.element_start), int(row.element_end)), gene))
        return out

    def missing(self, name):
        return sorted({str(g) for g in self.tables[name].gene_id} - set(self.genes))


def step_inputs(ctx: Context) -> dict:
    r, src = ctx.root, ctx.src
    result = {}
    k562 = prepare_pairs(r / src["benchmarks"]["k562"])
    result["k562_pairs_input"] = {
        "rows": len(k562), "rebuilt_sha256": sha_frame(k562),
        "saved_sha256": sha_file(r / src["inputs"]["k562"]),
    }
    heldout = split_by_cell_type(prepare_pairs(r / src["benchmarks"]["heldout"]))
    for cell, frame in heldout.items():
        saved = r / f"{src['inputs']['heldout_prefix']}_{cell}.tsv"
        result[f"heldout_pairs_{cell}"] = {"rows": len(frame), "rebuilt_sha256": sha_frame(frame),
                                           "saved_sha256": sha_file(saved)}
    reachable, excluded, summary = prefilter_reachable(ctx.tables["k562"], ctx.genes, 524288)
    pdir = r / src["inputs"]["prefilter_dir"]
    for name, frame in [("K562_pairs_input_reachable_512kb.tsv", reachable),
                        ("permutation_excluded_1mb_only_pairs.tsv", excluded),
                        ("permutation_prefilter_summary.tsv", summary)]:
        result[name] = {"rows": len(frame), "rebuilt_sha256": sha_frame(frame),
                        "saved_sha256": sha_file(pdir / name)}
    for value in result.values():
        value["identical"] = value["rebuilt_sha256"] == value["saved_sha256"]
    result["missing_genes"] = {n: ctx.missing(n) for n in ctx.tables}
    result["genes_without_exons"] = sorted(g.gene_id for g in ctx.genes.values() if not g.exons)
    dup = ctx.tables["k562"].duplicated(subset=["element_chr", "element_start", "element_end", "gene_id"])
    result["k562_duplicate_pair_keys"] = int(dup.sum())
    return result


def read_saved(path: Path, columns: list[str]) -> pd.DataFrame:
    header = pd.read_csv(path, sep="\t", nrows=0).columns
    return pd.read_csv(path, sep="\t", usecols=[c for c in columns if c in header])


def compare(expected: pd.DataFrame, saved: pd.DataFrame, fields: list[str], out: Path, tag: str):
    merged = expected.merge(saved, on=KEY, how="outer", suffixes=("_expected", "_saved"),
                            indicator=True)
    report = {"expected_rows": len(expected), "saved_rows": len(saved),
              "only_expected": int((merged["_merge"] == "left_only").sum()),
              "only_saved": int((merged["_merge"] == "right_only").sum())}
    both = merged[merged["_merge"] == "both"]
    bad = pd.Series(False, index=both.index)
    for field in fields:
        if f"{field}_saved" not in both:
            report[f"{field}_mismatches"] = "not in saved file"
            continue
        a, b = both[f"{field}_expected"], both[f"{field}_saved"]
        if field in ("is_within_context", "dual_window"):
            a, b = a.astype(str).str.lower(), b.astype(str).str.lower()
        else:
            a, b = a.astype(str), b.astype(str)
        mismatch = a.ne(b)
        report[f"{field}_mismatches"] = int(mismatch.sum())
        bad |= mismatch
    if bad.any():
        both[bad].to_csv(out / f"{tag}_mismatches.tsv", sep="\t", index=False)
    return report


def step_permutation(ctx: Context) -> dict:
    metadata = ctx.root / ctx.src["reference"]["metadata"]
    results = {}
    for entry in ctx.src["alphagenome_permutation"]:
        info = select_tracks(metadata, entry["ontology"], entry["tracks"])
        pairs = ctx.pairs(entry["pairs"])
        rows = []
        for element, gene in pairs:
            center = window_center(element, gene, entry["center"])
            context = choose_context_window(center, element.center, gene.exons,
                                            entry["fixed_context"])
            within, reason, ctx_value = False, "out_of_context", 0
            if context is not None:
                ctx_value = context
                start = center - context // 2
                if element_in_real_sequence(element, start, context, ctx.sizes[element.chromosome]):
                    if exon_mask(gene.exons, start, context).any():
                        within, reason = True, "scored"
                    else:
                        reason = "missing_exon_mask"
            rows.append({
                "chr": element.chromosome, "start": element.start, "end": element.end,
                "TargetGeneEnsemblID": gene.gene_id, "TargetGene": gene.gene_name,
                "gene_start": gene.start, "gene_end": gene.end, "gene_midpoint": gene.midpoint,
                "gene_strand": gene.strand, "distance": abs(element.center - gene.midpoint),
                "context_window": ctx_value, "is_within_context": within,
                "failure_reason": reason,
                "track_indices": ",".join(map(str, permutation_gene_tracks(info, gene.strand))),
            })
        expected = pd.DataFrame(rows)
        fields = ["TargetGene", "gene_start", "gene_end", "gene_midpoint", "gene_strand",
                  "distance", "context_window", "is_within_context", "failure_reason",
                  "track_indices"]
        saved = read_saved(ctx.root / entry["path"], KEY + fields + ["n_permutations", "mean_lfc"])
        report = compare(expected, saved, fields, ctx.out, entry["id"])
        scored = saved[saved["is_within_context"].astype(str).str.lower().eq("true")]
        report["saved_scored"] = int(len(scored))
        report["saved_scored_n_permutations"] = {int(k): int(v) for k, v in
                                                 scored["n_permutations"].value_counts().items()}
        report["saved_context_window_counts"] = {int(k): int(v) for k, v in
                                                 saved["context_window"].value_counts().items()}
        _, groups = group_pairs(pairs, entry["center"], entry["fixed_context"])
        early = 0
        for spec, members in groups.items():
            if not any(element_in_real_sequence(e, spec.desired_start, spec.context,
                                                ctx.sizes[spec.chromosome]) for e, _ in members):
                early += 1
        report["window_groups"] = len(groups)
        report["groups_ending_before_permutations"] = early
        report["edge_padded_groups"] = sum(
            1 for s in groups if s.pad_left > 0
            or s.desired_start + s.context > ctx.sizes[s.chromosome])
        results[entry["id"]] = report
        print(entry["id"], report, flush=True)
    return results


def step_gradient(ctx: Context) -> dict:
    results = {}
    for entry in ctx.src["alphagenome_gradient"]:
        rows = []
        for element, gene in ctx.pairs(entry["pairs"]):
            labels = [label for label, start in gradient_windows(gene, entry["context"],
                                                                 entry["dual_window"])
                      if gradient_eligible(element, start, entry["context"],
                                           ctx.sizes[element.chromosome])]
            rows.append({"chr": element.chromosome, "start": element.start, "end": element.end,
                         "TargetGeneEnsemblID": gene.gene_id,
                         "score_window": score_window_label(labels),
                         "is_within_context": bool(labels)})
        expected = pd.DataFrame(rows)
        saved = read_saved(ctx.root / entry["path"],
                           KEY + ["score_window", "is_within_context", "normalized_score",
                                  "failure_reason"])
        report = compare(expected, saved, ["score_window", "is_within_context"], ctx.out,
                         entry["id"])
        report["saved_score_window_counts"] = saved["score_window"].value_counts().to_dict()
        out_rows = saved[saved["is_within_context"].astype(str).str.lower().ne("true")]
        values = out_rows["normalized_score"].astype(float)
        report["out_of_context_fill"] = ("no_unscored_rows" if values.empty
                                         else "nan" if values.isna().all()
                                         else "zero" if values.fillna(1).eq(0).all() else "mixed")
        if "failure_reason" in saved:
            report["saved_failure_reason"] = saved["failure_reason"].value_counts().to_dict()
        results[entry["id"]] = report
        print(entry["id"], report, flush=True)
    return results


def step_cerberus(ctx: Context) -> dict:
    c = ctx.src["cerberus"]
    prepared = ctx.root / c["prepared_dir"]
    run_roots = c.get("run_roots") or {method: c["run_root"] for method in ("gradient", "permutation")}
    frozen = {method: json.loads((ctx.root / path / "config.json").read_text())
              for method, path in run_roots.items()}
    results = {}
    candidates = pd.read_csv(ctx.root / c["candidate_tracks"], sep="\t", index_col=0)
    experiments = {p.stem: json.loads(p.read_text())
                   for p in (ctx.root / c["experiment_dir"]).glob("ENCSR*.json")}
    cells, tracks, scales, _ = build_track_config(candidates, experiments)
    results["track_config"] = {
        "cells_equal": all(cells.keys() == cfg["cells"].keys() and all(
            groups[f"{method}_groups"] == cfg["cells"][cell][f"{method}_groups"]
            for cell, groups in cells.items()) for method, cfg in frozen.items()),
        "track_indices_equal": all(tracks == cfg["track_indices"] for cfg in frozen.values()),
        "scales_equal": all(scales == cfg["scales"] for cfg in frozen.values()),
    }
    saved_genes = json.loads((prepared / "genes.json").read_text())
    mismatched = [g for g, v in saved_genes.items()
                  if g not in ctx.genes
                  or [list(e) for e in ctx.genes[g].exons] != v["exons"]
                  or (ctx.genes[g].start, ctx.genes[g].end, ctx.genes[g].strand,
                      ctx.genes[g].chromosome) != (v["start"], v["end"], v["strand"], v["chrom"])]
    results["genes_json"] = {"genes": len(saved_genes), "mismatched": mismatched}
    for cohort, table in c["cohorts"].items():
        t0 = time.time()
        rows, mutants = prepare_cohort(cohort, ctx.tables[table], ctx.genes, ctx.fasta)
        saved_rows = json.loads((prepared / f"{cohort}.json").read_text())
        row_mismatch = sum(a != b for a, b in zip(rows, saved_rows)) + abs(len(rows) - len(saved_rows))
        fields = ["pair_id", "permutation", "seed", "reference_sha256", "alternate_sha256"]
        saved_mutants = []
        with gzip.open(prepared / f"{cohort}_mutants.jsonl.gz", "rt") as handle:
            for line in handle:
                record = json.loads(line)
                saved_mutants.append(tuple(record[f] for f in fields))
        rebuilt = [tuple(m[f] for f in fields) for m in mutants]
        mutant_mismatch = sum(a != b for a, b in zip(rebuilt, saved_mutants))
        mutant_mismatch += abs(len(rebuilt) - len(saved_mutants))
        report = {"rows": len(rows), "row_mismatches": int(row_mismatch),
                  "gradient_eligible": sum(bool(r["gradient_windows"]) for r in rows),
                  "permutation_eligible": sum(r["permutation_start"] is not None for r in rows),
                  "shuffles": len(rebuilt), "shuffle_mismatches": int(mutant_mismatch),
                  "seconds": round(time.time() - t0, 1)}
        expected = {r["pair_id"]: r for r in rows}
        for method in ["gradient", "permutation"]:
            path = ctx.root / run_roots[method] / "production" / cohort / method / "scores.tsv"
            saved = pd.read_csv(path, sep="\t")
            if method == "gradient":
                want = saved.pair_id.map(lambda p: score_window_label(
                    [w["label"] for w in expected[p]["gradient_windows"]]))
                report["gradient_score_window_mismatches"] = int(want.ne(saved.score_window).sum())
                eligible = saved.pair_id.map(lambda p: bool(expected[p]["gradient_windows"]))
            else:
                eligible = saved.pair_id.map(lambda p: expected[p]["permutation_start"] is not None)
                scored = saved[saved.failure_reason.eq("scored")]
                report["permutation_n_permutations"] = scored.n_permutations.value_counts().to_dict()
            report[f"{method}_within_context_mismatches"] = int(
                eligible.ne(saved.is_within_context.astype(bool)).sum())
            report[f"{method}_scored"] = int(saved.failure_reason.eq("scored").sum())
        results[cohort] = report
        print(cohort, report, flush=True)
    return results


def research_shuffle(path: Path):
    source = path.read_text()
    node = next(n for n in ast.parse(source).body
                if isinstance(n, ast.FunctionDef) and n.name == "_dinucleotide_shuffle_altschul")
    namespace = {"random": random}
    exec(compile("from __future__ import annotations\n" + ast.get_source_segment(source, node),
                 str(path), "exec"), namespace)
    return namespace["_dinucleotide_shuffle_altschul"]


def step_shuffles(ctx: Context, sample_groups: int) -> dict:
    original = research_shuffle(ctx.root / ctx.src["research_scorer"])
    rng = random.Random(0)
    differences = 0
    for trial in range(2000):
        length = rng.choice([3, 10, 200, 2000])
        seq = "".join(rng.choice("ACGTN" if trial % 7 == 0 else "ACGT") for _ in range(length))
        seed = rng.randint(0, 2**31 - 1)
        mine, theirs = dinucleotide_shuffle(seq, random.Random(seed)), original(seq, random.Random(seed))
        differences += mine != theirs
        if len(seq) > 2:
            check_shuffle(seq, mine)
    report = {"function_equivalence_trials": 2000, "function_output_differences": differences}

    # Legacy stream for the released midpoint K562 run: groups in input order.
    entry = next(e for e in ctx.src["alphagenome_permutation"] if e["id"] == "ag_perm_midpoint_k562")
    _, groups = group_pairs(ctx.pairs("k562"), "midpoint", None)
    stream = LegacySeedStream(42)
    specs = list(groups)
    chosen = set(random.Random(1).sample(range(len(specs)), min(sample_groups, len(specs))))
    records = []
    for index, spec in enumerate(specs):
        seeds = [stream.draw() for _ in range(10)]
        if index not in chosen:
            continue
        window = extract_padded(ctx.fasta, spec.chromosome, spec.desired_start, spec.context)
        element = groups[spec][0][0]
        rel = element.center - spec.desired_start
        lo = max(0, rel - 1000)
        for k, s in enumerate(seeds):
            alt = permute_interval(window.sequence, rel, 2000, random.Random(s))
            check_shuffle(window.sequence[lo:lo + 2000], alt[lo:lo + 2000])
            if alt[:lo] != window.sequence[:lo] or alt[lo + 2000:] != window.sequence[lo + 2000:]:
                raise ValueError("Shuffle changed sequence outside the 2 kb interval")
            records.append({"group_index": index, "element_id": spec.element_id,
                            "chromosome": spec.chromosome, "window_start": spec.desired_start,
                            "context": spec.context, "permutation": k, "seed": s,
                            "reference_sha256": sha256_text(window.sequence[lo:lo + 2000]),
                            "alternate_sha256": sha256_text(alt[lo:lo + 2000])})
    pd.DataFrame(records).to_csv(ctx.out / "ag_legacy_stream_sample.tsv", sep="\t", index=False)
    report["ag_midpoint_groups"] = len(specs)
    report["ag_sampled_groups"] = len(chosen)
    report["ag_sampled_shuffles_checked"] = len(records)
    report["source"] = entry["path"]
    return report


def step_rerun(ctx: Context) -> dict:
    src = ctx.src["alphagenome_rerun"]
    cols = KEY + ["mean_lfc", "is_within_context", "n_permutations", "context_window"]
    ref = read_saved(ctx.root / src["reference"], cols)
    new = read_saved(ctx.root / src["rerun"], cols)
    both = ref.merge(new, on=KEY, suffixes=("_ref", "_new"))
    scored = both[both.is_within_context_ref.astype(bool) & both.is_within_context_new.astype(bool)]
    diff = (scored.mean_lfc_ref - scored.mean_lfc_new).abs()
    return {"joined": len(both), "scored_both": len(scored),
            "context_window_mismatches": int(both.context_window_ref.ne(both.context_window_new).sum()),
            "within_context_mismatches": int(
                both.is_within_context_ref.astype(bool).ne(both.is_within_context_new.astype(bool)).sum()),
            "exact": int((diff == 0).sum()), "within_1e-6": int((diff <= 1e-6).sum()),
            "max_abs_difference": float(diff.max())}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--research-root", type=Path, required=True)
    p.add_argument("--sources", type=Path, default=DEFAULT_SOURCES)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--steps", nargs="+",
                   default=["inputs", "permutation", "gradient", "cerberus", "shuffles", "rerun"])
    p.add_argument("--sample-groups", type=int, default=50)
    args = p.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    sources = yaml.safe_load(args.sources.read_text())
    ctx = Context(args.research_root, sources, args.output_dir)
    steps = {"inputs": step_inputs, "permutation": step_permutation, "gradient": step_gradient,
             "cerberus": step_cerberus, "rerun": step_rerun,
             "shuffles": lambda c: step_shuffles(c, args.sample_groups)}
    for name in args.steps:
        t0 = time.time()
        report = steps[name](ctx)
        report = json.loads(json.dumps(report, default=lambda v: v.item() if hasattr(v, "item") else str(v)))
        (args.output_dir / f"{name}.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        print(f"== {name} done in {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
