#!/usr/bin/env python
"""Cerberus RNA-gradient and frozen-shuffle permutation scoring (GPU).

Port of the frozen Task 14 scorer (``code/score_task14_cerberus.py``, sha256
``6263e8e9...``). The scoring functions ``run_gradient``, ``run_permutation``
and ``finish`` and the SQLite unit store are unchanged; sequence extraction
and exon weights call the shared ``scoring.sequence``/``scoring.annotation``
functions, which return identical values. Configuration comes from
``cerberus_prepare.py``. Gradient categories are looked up through the
cohort's configured ``cell`` (for the manuscript cohorts the same key as the
frozen scorer's ``cohort.split("_", 1)[1]``), so user cohorts with any name
use the same code. Runs inside the Cerberus runtime (Baskerville
``7d4973e``, torch 2.11.0+cu128); see ``workflow/envs/cerberus.md``.

Definitions (paper M3):

gradient
    Per gene window, per checkpoint ``m`` and category ``c``: exon sum
    ``Q_{m,c}``; ``S = mean_c ln(mean_m Q_{m,c} + 1e-8)``; signed input
    gradients are accumulated over checkpoints and reduced to
    ``|sum_b X_b dS/dX_b|``; Gaussian score and window-mean normalization as
    for AlphaGenome; eligible windows averaged.
permutation
    ``LFC_k = mean_c [log2(mean_m A_{k,m,c} + 1e-8) - log2(mean_m R_{m,c} + 1e-8)]``
    over the single unstranded (or WTC11 strand-sum) category;
    ``mean_lfc = mean_k LFC_k``; ``score_oriented = -mean_lfc``;
    ``std_lfc`` is the population standard deviation (``np.std``).

Usage::

    python cerberus_score.py --config run_config.json --mode pilot --output OUT
    python cerberus_score.py --config run_config.json --mode gradient --cohort primary_K562 --output OUT
    python cerberus_score.py --config run_config.json --mode permutation --cohort primary_K562 --output OUT
"""

from __future__ import annotations

import argparse
import datetime
import json
import signal
import sqlite3
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402

from scoring.annotation import exon_bin_weights  # noqa: E402
from scoring.cerberus.ensemble import Ensemble  # noqa: E402
from scoring.cerberus.reductions import BIN, EPS, LENGTH, gradient_score, group_matrix  # noqa: E402
from scoring.cerberus.runio import (  # noqa: E402
    atomic_json,
    atomic_jsonl_gz,
    digest,
    read_jsonl_gz,
    sequence_digest,
)
from scoring.sequence import IndexedFasta, extract_padded  # noqa: E402
from scoring.shuffle import check_shuffle  # noqa: E402

SCORING = Path(__file__).resolve().parent


def fetch_sequence(fasta, chrom, start, length=LENGTH):
    return extract_padded(fasta, chrom, start, length).sequence


def exon_weights(exons, start, length=LENGTH, bin_width=BIN):
    return exon_bin_weights(exons, start, length, bin_width)


class Store:
    def __init__(self, directory, provenance):
        self.directory = Path(directory)
        self.directory.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(self.directory / "checkpoint.sqlite")
        self.db.execute("PRAGMA synchronous=FULL")
        self.db.execute(
            "CREATE TABLE IF NOT EXISTS metadata (key TEXT PRIMARY KEY, body TEXT NOT NULL)"
        )
        self.db.execute(
            "CREATE TABLE IF NOT EXISTS units (key TEXT PRIMARY KEY, body TEXT NOT NULL)"
        )
        expected = json.dumps(provenance, sort_keys=True, allow_nan=False)
        previous = self.db.execute(
            "SELECT body FROM metadata WHERE key='provenance'"
        ).fetchone()
        if previous is not None and previous[0] != expected:
            raise ValueError("Checkpoint provenance differs; refusing resume")
        with self.db:
            self.db.execute(
                "INSERT OR IGNORE INTO metadata VALUES ('provenance', ?)", (expected,)
            )

    def get(self, key):
        row = self.db.execute("SELECT body FROM units WHERE key=?", (key,)).fetchone()
        return json.loads(row[0]) if row else None

    def put(self, key, value):
        with self.db:
            self.db.execute(
                "INSERT INTO units VALUES (?,?)",
                (key, json.dumps(value, allow_nan=False)),
            )

    def values(self):
        return [
            json.loads(row[0])
            for row in self.db.execute("SELECT body FROM units ORDER BY key")
        ]


def provenance(config_path, mode):
    return {
        "config_sha256": digest(config_path),
        "mode": mode,
        "code_sha256": {
            str(p.relative_to(SCORING)): digest(p)
            for p in sorted([Path(__file__), *SCORING.glob("cerberus/*.py"),
                             SCORING / "sequence.py", SCORING / "annotation.py",
                             SCORING / "shuffle.py"])
        },
    }


def verify_inputs(config):
    for path, expected in {**config["source_hashes"], **config["baskerville_hashes"]}.items():
        if digest(path) != expected:
            raise ValueError(f"Input/source changed: {path}")
    for path, expected in config["checkpoint_sha256"].items():
        if expected != "UNRESOLVED" and digest(path) != expected:
            raise ValueError(f"Checkpoint changed: {path}")


def row_base(row, method):
    return {
        **{
            k: row[k]
            for k in [
                "pair_id",
                "cohort",
                "cell",
                "gene_id",
                "chrom",
                "start",
                "end",
                "name",
                "gene_symbol",
            ]
        },
        "method": method,
        "context_window": LENGTH,
        "n_checkpoints": 8,
    }


def write_table(path, rows):
    frame = pd.DataFrame(rows)
    temporary = path.with_suffix(path.suffix + ".partial")
    frame.to_csv(temporary, sep="\t", index=False)
    temporary.replace(path)


def run_gradient(
    config, cohort, rows, genes, fasta, ensemble, output, signature, pilot
):
    store = Store(output / cohort / "gradient", signature)
    windows = defaultdict(list)
    for row in rows:
        for window in row["gradient_windows"]:
            windows[(row["gene_id"], window["label"], window["start"])].append(row)
    by_pair = defaultdict(list)
    save_count = 0
    for (gene_id, label, start), pair_rows in windows.items():
        unit = f"{gene_id}|{label}|{start}"
        record = store.get(unit)
        if record is None:
            started = time.monotonic()
            torch.cuda.reset_peak_memory_stats()
            gene = genes[gene_id]
            sequence = fetch_sequence(fasta, gene["chrom"], start)
            weights = exon_weights(gene["exons"], start)
            if not np.any(weights):
                raise ValueError("Empty exon target")
            groups = config["cells"][config["cohorts"][cohort]["cell"]]["gradient_groups"]
            matrix = group_matrix(groups, config["track_indices"], gene["strand"])
            contribution, member_sums, checks = ensemble.gradient(
                sequence, weights, matrix, check=pilot and save_count == 0
            )
            denominator = float(np.mean(contribution, dtype=np.float64))
            scored = []
            for row in pair_rows:
                center = (row["start"] + row["end"]) // 2 - start
                raw, norm, mag = gradient_score(contribution, center, denominator)
                scored.append(
                    {
                        "pair_id": row["pair_id"],
                        "label": label,
                        "raw_score": raw,
                        "normalized_score": norm,
                        "mean_abs_gradient": mag,
                    }
                )
            record = dict(
                gene_id=gene_id,
                window_label=label,
                window_start=start,
                sequence_sha256=sequence_digest(sequence),
                member_sums=member_sums.tolist(),
                exon_weight_sum=float(weights.sum()),
                gradient_checks=checks or None,
                scored=scored,
                seconds=time.monotonic() - started,
                peak_gpu_gb=torch.cuda.max_memory_allocated() / 1e9,
            )
            if pilot and save_count < 2:
                destination = store.directory / f"attribution_{gene_id}_{label}.npz"
                temporary = destination.with_suffix(".partial.npz")
                np.savez_compressed(
                    temporary, contribution=contribution, window_start=start
                )
                temporary.replace(destination)
            store.put(unit, record)
            print(
                json.dumps(
                    {
                        "cohort": cohort,
                        "method": "gradient",
                        "unit": unit,
                        "seconds": record["seconds"],
                        "peak_gpu_gb": record["peak_gpu_gb"],
                    }
                ),
                flush=True,
            )
        save_count += 1
        for value in record["scored"]:
            by_pair[value["pair_id"]].append(value)
    results = []
    for row in rows:
        values = by_pair[row["pair_id"]]
        result = row_base(row, "gradient")
        result.update(
            is_within_context=bool(values),
            failure_reason=(
                "scored"
                if values
                else (
                    row["annotation_status"]
                    if row["annotation_status"] != "ok"
                    else "out_of_context"
                )
            ),
            score_window=(
                "both" if len(values) == 2 else values[0]["label"] if values else "none"
            ),
        )
        for column in ["raw_score", "normalized_score", "mean_abs_gradient"]:
            result[column] = (
                float(np.mean([v[column] for v in values])) if values else None
            )
        results.append(result)
    write_table(store.directory / "scores.tsv", results)
    atomic_jsonl_gz(store.directory / "window_details.jsonl.gz", store.values())
    finish(store, rows, results, "normalized_score")
    store.db.close()


def run_permutation(
    config, cohort, rows, genes, fasta, ensemble, output, signature, pilot
):
    store = Store(output / cohort / "permutation", signature)
    mutants = pd.DataFrame(read_jsonl_gz(config["cohorts"][cohort]["mutants"]))
    mutations = {
        key: frame.sort_values("permutation")
        for key, frame in mutants.groupby("pair_id", sort=False)
    }
    results = []
    identity_done = False
    for row in rows:
        key = row["pair_id"]
        record = store.get(key)
        if record is None:
            started = time.monotonic()
            result = row_base(row, "permutation")
            start = row["permutation_start"]
            if start is None:
                result.update(
                    is_within_context=False,
                    failure_reason=(
                        row["annotation_status"]
                        if row["annotation_status"] != "ok"
                        else "out_of_context"
                    ),
                    mean_lfc=None,
                    score_oriented=None,
                    std_lfc=None,
                    n_permutations=0,
                )
                record = {"result": result}
            else:
                torch.cuda.reset_peak_memory_stats()
                gene = genes[row["gene_id"]]
                sequence = fetch_sequence(fasta, row["chrom"], start)
                weights = exon_weights(gene["exons"], start)
                if not np.any(weights):
                    raise ValueError("Empty exon target")
                groups = config["cells"][row["cell"]]["permutation_groups"]
                matrix = group_matrix(groups, config["track_indices"], gene["strand"])
                reference = ensemble.predict_sums(sequence, weights, matrix)
                identity_error = None
                if pilot and not identity_done:
                    repeat = ensemble.predict_sums(sequence, weights, matrix)
                    np.testing.assert_allclose(reference, repeat, rtol=1e-5, atol=1e-5)
                    identity_error = float(
                        np.max(
                            np.abs(
                                np.log2(
                                    (repeat.mean(axis=0) + EPS)
                                    / (reference.mean(axis=0) + EPS)
                                )
                            )
                        )
                    )
                    identity_done = True
                frame = mutations[key]
                if frame.permutation.tolist() != list(range(10)):
                    raise ValueError("Missing or duplicate permutations")
                center = (row["start"] + row["end"]) // 2 - start
                original = sequence[center - 1000 : center + 1000]
                alternate_sums, lfc_values = [], []
                for mutation in frame.to_dict("records"):
                    if (
                        sequence_digest(original) != mutation["reference_sha256"]
                        or sequence_digest(mutation["alternate"])
                        != mutation["alternate_sha256"]
                    ):
                        raise ValueError("Frozen shuffle/reference mismatch")
                    check_shuffle(original, mutation["alternate"])
                    alternate = (
                        sequence[: center - 1000]
                        + mutation["alternate"]
                        + sequence[center + 1000 :]
                    )
                    values = ensemble.predict_sums(alternate, weights, matrix)
                    alternate_sums.append(values.tolist())
                    lfc_values.append(
                        float(
                            np.mean(
                                np.log2(values.mean(axis=0) + EPS)
                                - np.log2(reference.mean(axis=0) + EPS)
                            )
                        )
                    )
                if not np.isfinite(lfc_values).all():
                    raise FloatingPointError("Nonfinite permutation score")
                result.update(
                    is_within_context=True,
                    failure_reason="scored",
                    mean_lfc=float(np.mean(lfc_values)),
                    score_oriented=-float(np.mean(lfc_values)),
                    std_lfc=float(np.std(lfc_values)),
                    n_permutations=10,
                )
                record = dict(
                    result=result,
                    sequence_sha256=sequence_digest(sequence),
                    reference_member_sums=reference.tolist(),
                    alternate_member_sums=alternate_sums,
                    permutation_lfcs=lfc_values,
                    alternate_sha256=frame.alternate_sha256.tolist(),
                    identity_max_abs_lfc=identity_error,
                    seconds=time.monotonic() - started,
                    peak_gpu_gb=torch.cuda.max_memory_allocated() / 1e9,
                )
            store.put(key, record)
            print(
                json.dumps(
                    {
                        "cohort": cohort,
                        "method": "permutation",
                        "pair_id": key,
                        "status": record["result"]["failure_reason"],
                        "seconds": record.get("seconds"),
                    }
                ),
                flush=True,
            )
        results.append(record["result"])
    write_table(store.directory / "scores.tsv", results)
    atomic_jsonl_gz(store.directory / "permutation_details.jsonl.gz", store.values())
    finish(store, rows, results, "mean_lfc")
    store.db.close()


def finish(store, rows, results, score):
    if {r["pair_id"] for r in rows} != {r["pair_id"] for r in results} or len(
        rows
    ) != len(results):
        raise ValueError("Output accounting mismatch")
    scored = [r for r in results if r["failure_reason"] == "scored"]
    if not scored or not all(np.isfinite(r[score]) for r in scored):
        raise ValueError("Missing finite scores")
    if score == "mean_lfc" and any(r["n_permutations"] != 10 for r in scored):
        raise ValueError("Partial permutation result")
    atomic_json(
        store.directory / "complete.json",
        {
            "input_rows": len(rows),
            "scored": len(scored),
            "unscored": len(rows) - len(scored),
            "n_checkpoints": 8,
            "scores_sha256": digest(store.directory / "scores.tsv"),
            "completed_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        },
    )


def require_passed_pilot(output, signature):
    passed = Path(output) / "jobs/pilot/complete.json"
    if not passed.exists():
        raise RuntimeError("The pilot has not passed; production is disabled")
    pilot_signature = json.loads(passed.read_text())["provenance"]
    if any(signature[k] != pilot_signature[k] for k in signature if k != "mode"):
        raise ValueError("Production code/config differs from the passed pilot")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--mode", choices=["pilot", "gradient", "permutation"], required=True)
    parser.add_argument("--cohort")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--skip-pilot-gate", action="store_true",
                        help="Allow production without a passed pilot under --output")
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    if args.mode != "pilot" and args.cohort not in config["cohorts"]:
        parser.error("Production mode requires one configured cohort")
    args.output.mkdir(parents=True, exist_ok=True)
    for sig in (signal.SIGTERM, signal.SIGINT):
        signal.signal(sig, lambda number, frame: sys.exit(128 + number))
    verify_inputs(config)
    signature = provenance(args.config, args.mode)
    if args.mode != "pilot" and not args.skip_pilot_gate:
        require_passed_pilot(args.output, signature)
    job_record = args.output / "jobs" / ("pilot" if args.mode == "pilot" else f"{args.cohort}_{args.mode}")
    previous = job_record / "run_provenance.json"
    if previous.exists() and json.loads(previous.read_text()) != signature:
        raise ValueError("Run provenance changed; refusing overwrite")
    atomic_json(previous, signature)
    genes = json.loads(Path(config["genes"]).read_text())
    fasta = IndexedFasta(config["fasta"])
    ensemble = Ensemble(config)
    atomic_json(job_record / "runtime.json", {
        "torch": torch.__version__,
        "cuda": torch.version.cuda,
        "gpu": torch.cuda.get_device_name(),
        "gpu_total_gb": torch.cuda.get_device_properties(0).total_memory / 1e9,
        "input_gradient_shape": [1, 4, LENGTH],
        "ensemble_members": len(ensemble.models),
    })
    scoring_output = args.output / ("pilot" if args.mode == "pilot" else "production")
    cohorts = list(config["cohorts"]) if args.mode == "pilot" else [args.cohort]
    for cohort in cohorts:
        path = config["cohorts"][cohort]["pilot_pairs" if args.mode == "pilot" else "pairs"]
        rows = json.loads(Path(path).read_text())
        if args.mode in ["pilot", "gradient"]:
            run_gradient(config, cohort, rows, genes, fasta, ensemble, scoring_output,
                         signature, args.mode == "pilot")
        if args.mode in ["pilot", "permutation"]:
            run_permutation(config, cohort, rows, genes, fasta, ensemble, scoring_output,
                            signature, args.mode == "pilot")
    fasta.close()
    atomic_json(job_record / "complete.json", {
        "mode": args.mode,
        "cohorts": cohorts,
        "provenance": signature,
        "completed_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    })


if __name__ == "__main__":
    main()
