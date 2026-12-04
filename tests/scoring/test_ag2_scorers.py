"""AlphaGenome 2 call and reduce stages with a fake client (CPU, no network, fake keys).

The fake client answers ``predict_sequence``, ``predict_variant`` and
``predict_interval_gradients`` with closed-form functions of the request, so
request construction (windows, the 524,288 bp substitution, the variant, the
condition or conditioning payload), track and channel selection, the
per-key concurrency cap, retries, resume and the reductions can be checked
against independent calculations.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import random
import sys
import threading
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from scoring.alphagenome2 import arms, calls, client as ag2_client, gradient, permutation, runner
from scoring.alphagenome2.store import read_store
from scoring.annotation import Element, Gene, load_genes
from scoring.geometry import gradient_eligible
from scoring.permutation_groups import legacy_seed_plan
from scoring.sequence import IndexedFasta, extract_padded
from scoring.shuffle import LegacySeedStream, dinucleotide_shuffle

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow/scripts/scoring"
FAKE_KEY = "FAKE-ag2-key-0123456789"
FAKE_KEY_2 = "FAKE-ag2-key-abcdefghij"
CONDITION = "EFO:0002067"
PROTOCOL = "polyA plus RNA-seq-encode-paired-ended"
CHROM_LENGTH = 1_300_000


def load_cli(name):
    saved = list(sys.path)
    spec = importlib.util.spec_from_file_location(f"cli_{name}", SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    sys.path[:] = saved
    return module


PERM_CLI = load_cli("alphagenome2_permutation")
GRAD_CLI = load_cli("alphagenome2_gradient")
FAST = calls.RetryPolicy(initial_seconds=0.001, max_seconds=0.002, stall_attempts=3)


@pytest.fixture(autouse=True)
def fast_policy(monkeypatch):
    monkeypatch.setattr(PERM_CLI, "PERMUTATION_POLICY", FAST)
    monkeypatch.setattr(GRAD_CLI, "GRADIENT_POLICY", calls.RetryPolicy(initial_seconds=0.001,
                                                                         max_seconds=0.002))
    monkeypatch.delenv(ag2_client.KEY_ENV, raising=False)
    runner.STOP.clear()
    yield
    runner.STOP.clear()


# --- toy genome, annotation and pairs ---------------------------------------------------


def write_genome(root: Path) -> Path:
    rng = random.Random(11)
    seq = "".join(rng.choice("ACGT") for _ in range(CHROM_LENGTH))
    fasta = root / "genome.fa"
    fasta.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    (root / "genome.fa.fai").write_text(f"chr1\t{CHROM_LENGTH}\t6\t60\t61\n")
    return fasta


GENES = [  # gene_id, name, start, end, strand, exons
    ("ENSG00000000001", "PLUS", 300_000, 302_000, "+", [(300_000, 300_500), (301_500, 302_000)]),
    ("ENSG00000000002", "MINUS", 600_000, 603_000, "-", [(600_000, 601_000), (602_500, 603_000)]),
    ("ENSG00000000003", "FAR", 10_000, 12_000, "+", [(10_000, 12_000)]),
]


def write_annotation(root: Path) -> Path:
    rows = []
    for gene_id, name, start, end, strand, exons in GENES:
        rows.append(("chr1", "gene", start, end, strand, f"{gene_id}.4", name, "protein_coding"))
        rows += [("chr1", "exon", s, e, strand, f"{gene_id}.4", name, "protein_coding") for s, e in exons]
    path = root / "annotation.parquet"
    pd.DataFrame(rows, columns=["Chromosome", "Feature", "Start", "End", "Strand", "gene_id",
                                "gene_name", "gene_type"]).to_parquet(path)
    return path


def write_pairs(root: Path) -> Path:
    rows = [  # element, gene: 131 kb (twice in one group), 262 kb -> 524 kb, minus strand,
        ("chr1", 310_000, 310_400, "e1", "ENSG00000000001"),  # out of context, missing gene
        ("chr1", 309_000, 309_300, "e2", "ENSG00000000001"),
        ("chr1", 440_000, 440_500, "e3", "ENSG00000000001"),
        ("chr1", 590_000, 590_400, "e4", "ENSG00000000002"),
        ("chr1", 1_250_000, 1_250_400, "e5", "ENSG00000000003"),
        ("chr1", 320_000, 320_300, "e6", "ENSG00000099999"),
        ("chr1", 20_000, 20_300, "e7", "ENSG00000000003"),  # window starts before the chromosome
    ]
    frame = pd.DataFrame(rows, columns=["element_chr", "element_start", "element_end",
                                        "element_id", "gene_id"])
    frame["Regulated"] = [True, False, True, False, False, True, False]
    path = root / "pairs.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


@pytest.fixture
def toy(tmp_path):
    return SimpleNamespace(root=tmp_path, fasta=write_genome(tmp_path),
                           annotation=write_annotation(tmp_path), pairs=write_pairs(tmp_path))


# --- fake client -----------------------------------------------------------------------------


def positional(seq: str) -> float:
    """s(X) = sum_j [X_j = G] * j / L / 1000, as the AG1 stub model."""
    g = np.frombuffer(seq.encode(), dtype=np.uint8) == ord("G")
    return float((np.flatnonzero(g) / len(seq)).sum() / 1000.0)


class RpcError(Exception):
    def __init__(self, status, details=""):
        super().__init__(details)
        self._status, self._details = status, details

    def code(self):
        return SimpleNamespace(name=self._status)

    def details(self):
        return self._details


SC_PROTOCOLS = ["EasySci-easy_sci-nuclear", "SHARE-seq-share_seq-nuclear", "SPLIT-seq-star_solo-nuclear",
                "scRNA-seq 10X 3-cellranger-cell", "scRNA-seq 10X 3-cellranger-nuclear",
                "scRNA-seq 10X 3-star_solo-nuclear", "scRNA-seq 10X 5-cellranger-cell"]
RNA_TRACKS = [(PROTOCOL, "."), (PROTOCOL, "+"), (PROTOCOL, "-"),
              ("total RNA-seq-encode-paired-ended", "+"), ("total RNA-seq-encode-paired-ended", "-")]


class FakeClient:
    """Closed-form AG2 responses; records every request."""

    def __init__(self, fasta, key_index=0, log=None, failures=None, delay=0.0):
        self.fasta = IndexedFasta(fasta)
        self.lock = threading.Lock()
        self.key_index = key_index
        self.log = [] if log is None else log
        self.failures = failures or {}
        self.delay = delay

    def _fail(self, key):
        with self.lock:
            queue = self.failures.get(key)
            if queue:
                raise queue.pop(0)

    def _record(self, **entry):
        with self.lock:
            self.log.append({"key_index": self.key_index, **entry})

    def _rna(self, seq, kw):
        conditioned = "cell_conditioning" in kw
        names = [f"{p}_{kw['cell_condition_name']}" if conditioned else f"{kw['condition']}_{p}"
                 for p, _ in RNA_TRACKS]
        meta = pd.DataFrame({"name": names, "strand": [s for _, s in RNA_TRACKS],
                             "imputation_mode": "" if conditioned else "observed"})
        scale = np.arange(1, len(RNA_TRACKS) + 1, dtype=np.float32) * (2.0 if conditioned else 1.0)
        values = np.exp(np.float32(positional(seq))) * np.broadcast_to(scale, (len(seq), len(scale)))
        return SimpleNamespace(values=values.astype(np.float32), metadata=meta, resolution=1)

    def _sc(self, seq, output, kw):
        conditioned = "cell_conditioning" in kw
        protocols = ["scRNA-seq"] if output == "SC_GENE_EXPRESSION_DENOISED" else SC_PROTOCOLS
        names, strands = [], []
        for strand in "+-":
            for p in protocols:
                names.append(f"{p}_{kw['cell_condition_name']}" if conditioned else f"{kw['condition']}_{p}")
                strands.append(strand)
        genes = pd.DataFrame({"gene_id": ["ENSG00000000001.4", "ENSG00000000002.4", "ENSG00000000777.1"],
                              "strand": ["+", "-", "+"]})
        base = math.exp(positional(seq))
        values = np.array([[(g + 1) * (c + 1) * base for c in range(len(names))]
                           for g in range(len(genes))])
        return SimpleNamespace(values=values, gene_metadata=genes,
                               track_metadata=pd.DataFrame({"name": names, "strand": strands}))

    def _output(self, seq, outputs, kw):
        out = SimpleNamespace(rna_seq=None, sc_gene_expression=None, sc_gene_expression_denoised=None)
        for o in outputs:
            if o == "RNA_SEQ":
                out.rna_seq = self._rna(seq, kw)
            else:
                setattr(out, permutation.ATTR[o], self._sc(seq, o, kw))
        return out

    def predict_sequence(self, sequence, *, organism, requested_outputs, **kw):
        self._record(method="predict_sequence", length=len(sequence), outputs=list(requested_outputs),
                     kwargs=sorted(kw), condition=kw.get("condition"),
                     name=kw.get("cell_condition_name"), cells=kw.get("cell_conditioning"),
                     sha=hashlib.sha256(sequence.encode()).hexdigest())
        self._fail("predict_sequence")
        time.sleep(self.delay)
        return self._output(sequence, requested_outputs, kw)

    def predict_variant(self, interval, variant, *, organism, requested_outputs, **kw):
        _, chrom, start, end = interval
        _, vchrom, position, ref, alt = variant
        with self.lock:  # one reader shared by this key's worker threads
            native = extract_padded(self.fasta, chrom, start, end - start).sequence
        lo = position - 1 - start
        assert native[lo:lo + len(ref)] == ref
        mutated = native[:lo] + alt + native[lo + len(ref):]
        self._record(method="predict_variant", interval=(chrom, start, end), position=position,
                     ref=ref, alt=alt, outputs=list(requested_outputs), kwargs=sorted(kw),
                     condition=kw.get("condition"), name=kw.get("cell_condition_name"))
        self._fail("predict_variant")
        return SimpleNamespace(reference=self._output(native, requested_outputs, kw),
                               alternate=self._output(mutated, requested_outputs, kw))

    def predict_interval_gradients(self, gene_id, *, organism, requested_output, sequence_length, **kw):
        self._record(method="predict_interval_gradients", gene_id=gene_id, output=requested_output,
                     length=sequence_length, kwargs=sorted(kw), condition=kw.get("condition"),
                     name=kw.get("cell_condition_name"))
        self._fail("predict_interval_gradients")
        if gene_id == "ENSG00000099999":
            raise RpcError("INVALID_ARGUMENT", f"Gene {gene_id} not found in the gene annotation")
        record = next(g for g in GENES if g[0] == gene_id)
        tss = record[2] if record[4] == "+" else record[3]
        start = tss - sequence_length // 2
        rng = np.random.default_rng(int(gene_id[-3:]))
        grads = np.zeros((sequence_length, 4), dtype=np.float32)
        grads[np.arange(sequence_length), rng.integers(0, 4, sequence_length)] = rng.normal(
            size=sequence_length).astype(np.float32)
        grads[: max(0, -start)] = 0
        interval = SimpleNamespace(chromosome="chr1", start=start, end=start + sequence_length,
                                   width=sequence_length)
        target = SimpleNamespace(gene_id=f"{gene_id}.4", gene_name=record[1], gene_type="protein_coding",
                                 interval=SimpleNamespace(chromosome="chr1", start=record[2],
                                                          end=record[3], strand=record[4]))
        names = [f"{kw['cell_condition_name']}" if "cell_conditioning" in kw else kw["condition"]]
        meta = pd.DataFrame({"name": [f"{names[0]}_{PROTOCOL}"], "strand": ["."],
                             "biosample_name": ["toy"]})
        return SimpleNamespace(gradients=grads, interval=interval, scalar_score=1.25,
                               target_gene=target, track_metadata=meta, biosample_name="toy",
                               output_type=SimpleNamespace(name=requested_output))


def factory(toy, log, **options):
    return lambda key_index: FakeClient(toy.fasta, key_index, log, **options)


def settings(**extra):
    base = {"arms": ["proxy_rna", "proxy_sc"], "condition": CONDITION, "shards": 1,
            "proxy_rna_track": {"protocol": PROTOCOL, "strand": "."}}
    base.update(extra)
    return base


def key_file(root: Path, key: str = FAKE_KEY, name: str = "key0") -> Path:
    path = root / name
    path.write_text(key + "\n")
    return path


def plan(toy, **extra) -> Path:
    out = toy.root / "plan"
    code = PERM_CLI.main(["plan", "--pairs", str(toy.pairs), "--fasta", str(toy.fasta),
                          "--annotation", str(toy.annotation), "--settings",
                          json.dumps(settings(**extra)), "--output-dir", str(out)])
    assert code == 0
    return out


def call(toy, plan_dir, callset, shard=0, keys=(FAKE_KEY,), make=None, log=None, extra=()):
    files = []
    for i, key in enumerate(keys):
        files += ["--api-key-file", str(key_file(toy.root, key, f"key{i}"))]
    out = toy.root / "calls" / callset / f"shard_{shard}"
    log = [] if log is None else log
    return PERM_CLI.main(["call", "--plan-dir", str(plan_dir), "--callset", callset, "--shard",
                          str(shard), "--fasta", str(toy.fasta), *files, *extra, "--output-dir",
                          str(out)], client_factory=make or factory(toy, log)), out, log


# --- keys ------------------------------------------------------------------------------------


def test_keys_come_from_files_or_environment_and_never_show(tmp_path):
    keys = ag2_client.load_keys([key_file(tmp_path)])
    assert keys.source == "files" and len(keys) == 1
    assert FAKE_KEY not in repr(keys) and FAKE_KEY not in str(keys)
    keys = ag2_client.load_keys(None, {ag2_client.KEY_ENV: f"{FAKE_KEY}, {FAKE_KEY_2}"})
    assert keys.source == "environment" and len(keys) == 2
    redact = ag2_client.Redactor(keys)
    assert redact(f"bad key {FAKE_KEY_2} here") == "bad key <redacted> here"
    with pytest.raises(ag2_client.KeyConfigError, match="No AlphaGenome 2 API key"):
        ag2_client.load_keys(None, {})
    with pytest.raises(ag2_client.KeyConfigError, match="same key twice"):
        ag2_client.load_keys(None, {ag2_client.KEY_ENV: f"{FAKE_KEY},{FAKE_KEY}"})
    (tmp_path / "empty").write_text("\n")
    with pytest.raises(ag2_client.KeyConfigError, match="exactly one key") as error:
        ag2_client.load_keys([tmp_path / "empty"])
    with pytest.raises(ag2_client.KeyConfigError, match="does not exist"):
        ag2_client.load_keys([tmp_path / "absent"])
    assert FAKE_KEY not in str(error.value)


def test_call_stage_refuses_without_keys(toy, capsys):
    plan_dir = plan(toy)
    made = []
    code = PERM_CLI.main(["call", "--plan-dir", str(plan_dir), "--callset", "proxy_rna", "--fasta",
                          str(toy.fasta), "--output-dir", str(toy.root / "out")],
                         client_factory=lambda i: made.append(i))
    assert code == 2 and not made
    assert "No AlphaGenome 2 API key is configured" in capsys.readouterr().err
    code = GRAD_CLI.main(["call", "--pairs", str(toy.pairs), "--fasta", str(toy.fasta), "--arm",
                          "proxy_rna", "--settings", json.dumps(settings()), "--output-dir",
                          str(toy.root / "g")], client_factory=lambda i: made.append(i))
    assert code == 2 and not made


def test_client_import_is_guarded():
    if importlib.util.find_spec("alphagenome") is None:
        with pytest.raises(ag2_client.ClientUnavailable, match="not importable"):
            ag2_client.require_client()
    assert "alphagenome" not in sys.modules or importlib.util.find_spec("alphagenome") is not None


# --- policy and pool -------------------------------------------------------------------------


def test_retry_stall_fatal_and_gene_resolution():
    attempts = []

    def flaky():
        attempts.append(1)
        if len(attempts) < 3:
            raise RpcError("UNAVAILABLE", "try later")
        return "ok"

    sleeps = []
    result, record = calls.call_with_retry(flaky, policy=calls.RetryPolicy(), request={},
                                           sleep=sleeps.append)
    assert result == "ok" and record.attempts == 3 and sleeps == [15.0, 30.0]
    assert record.retried_statuses == ["UNAVAILABLE", "UNAVAILABLE"]

    def always(status, details=""):
        def fn():
            raise RpcError(status, details)
        return fn

    sleeps.clear()
    with pytest.raises(calls.ApiFailure) as error:
        calls.call_with_retry(always("RESOURCE_EXHAUSTED"), policy=calls.RetryPolicy(), request={},
                              sleep=sleeps.append)
    assert error.value.kind == "retries_exhausted" and error.value.attempts == 8
    assert sleeps == [15.0, 30.0, 60.0, 120.0, 240.0, 480.0, 600.0]
    with pytest.raises(calls.ApiFailure) as error:
        calls.call_with_retry(always("DEADLINE_EXCEEDED"), policy=calls.PERMUTATION_POLICY,
                              request={}, sleep=lambda s: None)
    assert error.value.kind == "node_stall" and error.value.attempts == 3
    with pytest.raises(calls.ApiFailure) as error:
        calls.call_with_retry(always("PERMISSION_DENIED"), policy=calls.RetryPolicy(), request={})
    assert error.value.kind == "fatal_status" and error.value.attempts == 1
    with pytest.raises(calls.GeneResolutionError):
        calls.call_with_retry(always("INVALID_ARGUMENT", "ENSGX not found in the gene annotation"),
                              policy=calls.RetryPolicy(), request={}, resolve_genes=True)
    with pytest.raises(calls.ApiFailure):
        calls.call_with_retry(always("INVALID_ARGUMENT", "bad sequence"), policy=calls.RetryPolicy(),
                              request={}, resolve_genes=True)


def test_pool_never_exceeds_five_calls_per_key_and_quota_drops_to_one():
    stop = threading.Event()
    active = {0: 0, 1: 0}
    peak = {0: 0, 1: 0}
    lock = threading.Lock()

    def work(client, monitor, task):
        with lock:
            active[client] += 1
            peak[client] = max(peak[client], active[client])
        time.sleep(0.01)
        with lock:
            active[client] -= 1
        return task, None

    pool = calls.KeyPool({0: 0, 1: 1}, 5, stop)
    outcomes = list(pool.run(range(60), work))
    assert sorted(o.task for o in outcomes) == list(range(60))
    assert peak == {0: 5, 1: 5} and pool.peak == {0: 5, 1: 5}
    with pytest.raises(ValueError):
        calls.KeyPool({0: 0}, 6, stop)
    pool = calls.KeyPool({0: 0}, 5, stop)
    for _ in range(3):
        pool.monitors[0].quota_error()
    peak[0] = 0
    list(pool.run(range(10), work))
    assert peak[0] == 1


def test_shard_keys_split_five_calls_per_key():
    assert calls.shard_keys(0, 1, 4) == ([0, 1, 2, 3], 5)
    assert calls.shard_keys(1, 2, 4) == ([1, 3], 5)
    assert calls.shard_keys(5, 8, 4) == ([1], 2)
    assert calls.shard_keys(19, 20, 4) == ([3], 1)
    with pytest.raises(ValueError, match="more than 5 calls"):
        calls.shard_keys(0, 21, 4)


# --- permutation plan ------------------------------------------------------------------------


def test_plan_replays_ag1_geometry_seeds_and_shuffles(toy):
    plan_dir = plan(toy, arms=["proxy_rna", "proxy_sc", "cond_den"],
                    conditioning_name="cells_a", cond_rna_track=None)
    pairs = pd.read_parquet(plan_dir / "pairs.parquet")
    scored = pairs["is_within_context"].to_numpy()
    assert pairs["failure_reason"].tolist() == ["pending", "pending", "pending", "pending",
                                                "out_of_context", "missing_annotation", "pending"]
    assert pairs["ag1_context_window"][scored].tolist() == [131072, 131072, 262144, 131072, 131072]
    assert pairs["context_window"][scored].tolist() == [131072, 131072, 524288, 131072, 131072]
    assert pairs["edge_window"][scored].tolist() == [False, False, False, False, True]
    genes = load_genes(toy.annotation)
    ag1 = [(Element(r.element_id, r.element_chr, r.element_start, r.element_end), genes[r.gene_id])
           for r in pd.read_csv(toy.pairs, sep="\t").itertuples() if r.gene_id in genes]
    seed_plan = legacy_seed_plan(ag1, {"chr1": CHROM_LENGTH})
    seeds = [s for group in seed_plan.seeds.values() for s in group]
    stream = LegacySeedStream(42)
    assert len(seeds) == 50 and seeds == [stream.draw() for _ in range(50)]
    replayed = [json.loads(s) for s in pairs["seeds"][scored]]
    assert [s for group in replayed for s in group] == seeds
    tasks = pd.read_parquet(plan_dir / "tasks_proxy_rna.parquet")
    assert tasks["kind"].value_counts().to_dict() == {"alternate": 50, "reference": 5}
    assert set(tasks["track_name"]) == {f"{CONDITION}_{PROTOCOL}"} and set(tasks["track_strand"]) == {"."}
    with IndexedFasta(toy.fasta) as fasta:
        for row in pairs[scored].itertuples():
            region = fasta.fetch("chr1", (row.start + row.end) // 2 - 1000, (row.start + row.end) // 2 + 1000)
            alts = tasks[tasks.task_id.str.startswith(f"alt|proxy_rna|chr1:{row.start}-{row.end}|")]
            assert alts["mutant_lo"].eq(row.mutant_lo).all()
            for alt, seed in zip(alts.sort_values("perm_index")["mutant_seq"], json.loads(row.seeds)):
                assert alt == dinucleotide_shuffle(region, random.Random(seed))
            window = extract_padded(fasta, "chr1", int(row.window_start), int(row.context_window)).sequence
            assert window[int(row.mutant_lo):int(row.mutant_lo) + 2000] == region
            assert permutation.sha_text(window) == row.sequence_sha256
    sc = pd.read_parquet(plan_dir / "tasks_cond_sc.parquet")
    assert set(sc["requested_outputs"]) == {'["SC_GENE_EXPRESSION", "SC_GENE_EXPRESSION_DENOISED"]'}
    assert sc["kind"].eq("variant").all() and len(sc) == 50
    assert set(sc["target_gene_id"]) == {"ENSG00000000001", "ENSG00000000002", "ENSG00000000003"}
    plan_json = json.loads((plan_dir / "plan.json").read_text())
    assert plan_json["ag1_to_ag2_context"] == {"131072->131072": 4, "262144->524288": 1}
    assert plan_json["edge_window_pairs"] == 1


# --- permutation calls and reduction --------------------------------------------------------


def fake_rna(seq, scale):
    """The fake client's float32 RNA value at every position."""
    return float(np.exp(np.float32(positional(seq))) * np.float32(scale))


def expected_rna_lfcs(fasta_path, pairs, tasks, scale):
    """``scale(gene_strand)`` is the fake track's scale."""
    out = {}
    with IndexedFasta(fasta_path) as fasta:
        for row in pairs[pairs.is_within_context].itertuples():
            window = extract_padded(fasta, "chr1", int(row.window_start), int(row.context_window)).sequence
            exon_bp = row.exon_bp
            ref = exon_bp * fake_rna(window, scale(row.gene_strand))
            alts = tasks[tasks.task_id.str.startswith("alt|") & tasks.task_id.str.contains(
                f"chr1:{row.start}-{row.end}|", regex=False)].sort_values("perm_index")
            lfcs = []
            for lo, alt in zip(alts.mutant_lo, alts.mutant_seq):
                seq = window[:lo] + alt + window[lo + 2000:]
                value = exon_bp * fake_rna(seq, scale(row.gene_strand))
                lfcs.append(math.log2(value + 1e-8) - math.log2(ref + 1e-8))
            out[(row.start, row.gene_id)] = lfcs
    return out


def test_proxy_rna_requests_and_scores(toy):
    plan_dir = plan(toy, arms=["proxy_rna"])
    log = []
    code, out, log = call(toy, plan_dir, "proxy_rna", log=log)
    assert code == 0
    requests = [r for r in log if r["method"] == "predict_sequence"]
    assert len(requests) == 55 + 1  # 5 references, 50 alternates, 1 end repeat
    assert {r["condition"] for r in requests} == {CONDITION}
    assert {tuple(r["kwargs"]) for r in requests} == {("condition",)}
    assert {r["length"] for r in requests} == {131072, 524288}
    assert {tuple(r["outputs"]) for r in requests} == {("RNA_SEQ",)}
    complete = json.loads((out / "complete.json").read_text())
    assert complete["tasks"] == 55 and complete["end_repeat"]["passed"]
    scores = toy.root / "scores.tsv"
    assert PERM_CLI.main(["reduce", "--plan-dir", str(plan_dir), "--pairs", str(toy.pairs),
                          "--calls-dir", str(toy.root / "calls"), "--arm", "proxy_rna",
                          "--cell-type", "K562", "--output", str(scores)]) == 0
    table = pd.read_csv(scores, sep="\t")
    assert table["failure_reason"].tolist() == ["scored"] * 4 + ["out_of_context",
                                                                 "missing_annotation", "scored"]
    assert table["Regulated"].tolist() == [True, False, True, False, False, True, False]
    assert table["track_name"].eq(f"{CONDITION}_{PROTOCOL}").all() and table["track_strand"].eq(".").all()
    pairs = pd.read_parquet(plan_dir / "pairs.parquet")
    tasks = pd.read_parquet(plan_dir / "tasks_proxy_rna.parquet")
    expected = expected_rna_lfcs(toy.fasta, pairs, tasks, scale=lambda strand: 1.0)
    for row in table[table.failure_reason.eq("scored")].itertuples():
        lfcs = expected[(row.start, row.TargetGeneEnsemblID)]
        assert row.n_permutations == 10
        assert row.mean_lfc == pytest.approx(np.mean(lfcs), rel=1e-6, abs=1e-9)
        assert row.std_lfc == pytest.approx(np.std(lfcs, ddof=1), rel=1e-5, abs=1e-9)
        assert row.score_oriented == -row.mean_lfc
        assert row.track_name == f"{CONDITION}_{PROTOCOL}" and row.track_strand == "."


def test_gene_strand_track_and_conditioned_rna_payload(toy):
    anndata = pytest.importorskip("anndata")
    import scipy.sparse as sp

    cells = anndata.AnnData(X=sp.csr_matrix(np.ones((4, 2), dtype=np.int32)),
                            var=pd.DataFrame(index=["ENSG00000000001", "ENSG00000000002"]))
    path = toy.root / "cells.h5ad"
    cells.write_h5ad(path)
    plan_dir = plan(toy, arms=["cond_rna"], conditioning_name="cells_a", condition=None,
                    proxy_rna_track=None, cond_rna_track={"protocol": PROTOCOL, "strand": "gene"})
    tasks = pd.read_parquet(plan_dir / "tasks_cond_rna.parquet")
    assert set(tasks["track_name"]) == {f"{PROTOCOL}_cells_a"}
    assert set(tasks["track_strand"]) == {"+", "-"}
    code, out, log = call(toy, plan_dir, "cond_rna", extra=("--conditioning", str(path)))
    assert code == 0
    assert {tuple(r["kwargs"]) for r in log} == {("cell_condition_name", "cell_conditioning")}
    assert {r["name"] for r in log} == {"cells_a"} and all(r["cells"].n_obs == 4 for r in log)
    _, stored = read_store(out / "calls.sqlite")
    track = next(iter(stored.values()))["record"]["detail"]["rna_track"]
    assert track["imputation_mode"] == "none (cell conditioning)"
    scores = toy.root / "cond.tsv"
    assert PERM_CLI.main(["reduce", "--plan-dir", str(plan_dir), "--pairs", str(toy.pairs),
                          "--calls-dir", str(toy.root / "calls"), "--arm", "cond_rna",
                          "--cell-type", "K562", "--output", str(scores)]) == 0
    table = pd.read_csv(scores, sep="\t")
    scored = table[table.failure_reason.eq("scored")]
    assert set(zip(scored.gene_strand, scored.track_strand)) == {("+", "+"), ("-", "-")}
    assert scored["conditioning_name"].eq("cells_a").all() and scored["ontology_curie"].isna().all()
    # Conditioned fake tracks: plus strand column 2 (scale 2 x 2), minus column 3 (scale 3 x 2).
    expected = expected_rna_lfcs(toy.fasta, pd.read_parquet(plan_dir / "pairs.parquet"), tasks,
                                 lambda strand: 4.0 if strand == "+" else 6.0)
    for row in scored.itertuples():
        assert row.mean_lfc == pytest.approx(np.mean(expected[(row.start, row.TargetGeneEnsemblID)]),
                                             rel=1e-6, abs=1e-9)


def test_sc_variant_requests_channels_and_denoised_readout(toy):
    anndata = pytest.importorskip("anndata")
    import scipy.sparse as sp

    path = toy.root / "cells.h5ad"
    anndata.AnnData(X=sp.csr_matrix(np.ones((3, 1), dtype=np.int32)),
                    var=pd.DataFrame(index=["ENSG00000000001"])).write_h5ad(path)
    plan_dir = plan(toy, arms=["proxy_sc", "cond_sc", "cond_den"], conditioning_name="cells_b",
                    proxy_rna_track=None)
    code, _, log = call(toy, plan_dir, "proxy_sc")
    assert code == 0
    pairs = pd.read_parquet(plan_dir / "pairs.parquet")
    variant = [r for r in log if r["method"] == "predict_variant"]
    assert len(variant) == 50 + 1
    big = pairs[pairs.context_window.eq(524288)].iloc[0]
    hits = [r for r in variant if r["interval"][1] == big.window_start]
    assert hits and all(r["interval"] == ("chr1", int(big.window_start), int(big.window_start) + 524288)
                        for r in hits)
    assert {r["position"] for r in hits} == {int(big.window_start) + int(big.mutant_lo) + 1}
    assert {tuple(r["outputs"]) for r in variant} == {("SC_GENE_EXPRESSION",)}
    code, _, log = call(toy, plan_dir, "cond_sc", extra=("--conditioning", str(path)))
    assert code == 0
    assert {tuple(r["outputs"]) for r in log} == {("SC_GENE_EXPRESSION", "SC_GENE_EXPRESSION_DENOISED")}
    for arm, n_channels in (("proxy_sc", 7), ("cond_sc", 7), ("cond_den", 1)):
        out = toy.root / f"{arm}.tsv"
        assert PERM_CLI.main(["reduce", "--plan-dir", str(plan_dir), "--pairs", str(toy.pairs),
                              "--calls-dir", str(toy.root / "calls"), "--arm", arm, "--cell-type",
                              "K562", "--output", str(out)]) == 0
        table = pd.read_csv(out, sep="\t")
        scored = table[table.failure_reason.eq("scored")]
        assert len(scored) == 4 and scored["readout"].eq(arms.ARMS[arm].readout).all()
        # The fake response omits the third gene: its pair is not scored.
        assert table.loc[table.element_id.eq("e7"), "failure_reason"].tolist() == ["target_gene_not_returned"]
        # Gene-strand mean of channel scales: + uses channels 1..n, - uses n+1..2n; it cancels in LFC.
        with IndexedFasta(toy.fasta) as fasta:
            for row in scored.itertuples():
                p = pairs[(pairs.start == row.start) & (pairs.gene_id == row.TargetGeneEnsemblID)].iloc[0]
                native = extract_padded(fasta, "chr1", int(p.window_start), int(p.context_window)).sequence
                tasks = pd.read_parquet(plan_dir / f"tasks_{arms.ARMS[arm].callset}.parquet")
                alts = tasks[tasks.task_id.str.contains(f"chr1:{row.start}-{row.end}|", regex=False)
                             ].sort_values("perm_index")
                lfcs = [(positional(native[:lo] + alt + native[lo + 2000:]) - positional(native)) / math.log(2)
                        for lo, alt in zip(alts.mutant_lo, alts.mutant_seq)]
                assert row.mean_lfc == pytest.approx(np.mean(lfcs), rel=1e-6, abs=1e-7)
    _, stored = read_store(toy.root / "calls/proxy_sc/shard_0/calls.sqlite")
    detail = next(iter(stored.values()))["record"]["detail"]["ref_sc_ge"]
    assert detail["n_gene_strand_tracks"] == 7 and detail["returned_gene_id"].endswith(".4")
    assert set(detail["channels"]) == {f"{p}|{s}" for p in SC_PROTOCOLS for s in "+-"}


def test_resume_after_stop_repeats_no_committed_call(toy):
    plan_dir = plan(toy, arms=["proxy_rna"])
    log = []

    class StoppingClient(FakeClient):
        def predict_sequence(self, *a, **k):
            result = super().predict_sequence(*a, **k)
            if len(self.log) >= 12:
                runner.STOP.set()
            return result

    code, out, _ = call(toy, plan_dir, "proxy_rna",
                        make=lambda i: StoppingClient(toy.fasta, i, log, delay=0.001))
    assert code == calls.EXIT_STOPPED and not (out / "complete.json").exists()
    _, first = read_store(out / "calls.sqlite")
    assert 12 <= len(first) < 55
    runner.STOP.clear()
    code, out, _ = call(toy, plan_dir, "proxy_rna", log=log)
    assert code == 0
    _, final = read_store(out / "calls.sqlite")
    assert len(final) == 55
    counts = pd.Series([r["sha"] for r in log]).value_counts()
    assert len(log) == 56 and counts.max() <= 2  # the end repeat calls the first task twice
    # A changed plan is refused.
    other = plan(toy, arms=["proxy_rna"], shards=2)
    code, _, _ = call(toy, other, "proxy_rna")
    assert code == 2


def test_retries_and_failures_keep_keys_out_of_logs_and_outputs(toy, capsys):
    plan_dir = plan(toy, arms=["proxy_rna"])
    failures = {"predict_sequence": [RpcError("UNAVAILABLE", f"auth {FAKE_KEY} retry"),
                                     RpcError("RESOURCE_EXHAUSTED", "quota")]}
    log = []
    code, out, _ = call(toy, plan_dir, "proxy_rna", make=lambda i: FakeClient(
        toy.fasta, i, log, failures=failures))
    assert code == 0
    _, stored = read_store(out / "calls.sqlite")
    assert sum(e["record"]["attempts"] - 1 for e in stored.values()) == 2
    failures = {"predict_sequence": [RpcError("PERMISSION_DENIED", f"key {FAKE_KEY} rejected")]}
    other = plan(toy, arms=["proxy_rna"], shards=2)
    with pytest.raises(RuntimeError) as error:
        call(toy, other, "proxy_rna", shard=1,
             make=lambda i: FakeClient(toy.fasta, i, [], failures=failures))
    assert FAKE_KEY not in str(error.value) and "<redacted>" in str(error.value)
    text = capsys.readouterr()
    written = "".join(p.read_bytes().decode("latin-1") for p in toy.root.rglob("*")
                      if p.is_file() and not p.name.startswith("key"))
    digest = hashlib.sha256(FAKE_KEY.encode()).hexdigest()
    for blob in (text.out, text.err, written):
        assert FAKE_KEY not in blob and digest not in blob


def test_node_stall_exits_for_resume(toy):
    plan_dir = plan(toy, arms=["proxy_rna"])
    failures = {"predict_sequence": [RpcError("DEADLINE_EXCEEDED") for _ in range(15)]}
    code, out, _ = call(toy, plan_dir, "proxy_rna", make=lambda i: FakeClient(
        toy.fasta, i, [], failures=failures))
    assert code == calls.EXIT_STOPPED and not (out / "complete.json").exists()
    code, out, _ = call(toy, plan_dir, "proxy_rna")
    assert code == 0


def test_shards_split_tasks_and_keys(toy):
    plan_dir = plan(toy, arms=["proxy_rna"], shards=2)
    logs = []
    for shard in (0, 1):
        code, _, log = call(toy, plan_dir, "proxy_rna", shard=shard, keys=(FAKE_KEY, FAKE_KEY_2))
        assert code == 0
        assert {r["key_index"] for r in log} == {shard}
        logs.append(log)
    assert len(logs[0]) + len(logs[1]) == 55 + 2
    out = toy.root / "s.tsv"
    assert PERM_CLI.main(["reduce", "--plan-dir", str(plan_dir), "--pairs", str(toy.pairs),
                          "--calls-dir", str(toy.root / "calls"), "--arm", "proxy_rna",
                          "--cell-type", "K562", "--output", str(out)]) == 0
    assert pd.read_csv(out, sep="\t")["n_permutations"].tolist() == [10, 10, 10, 10, 0, 0, 10]


def test_wrong_track_name_stops_with_the_response_tracks(toy):
    plan_dir = plan(toy, arms=["proxy_rna"], proxy_rna_track={"protocol": "no such", "strand": "."})
    with pytest.raises(RuntimeError, match="matched 0 of the response's RNA_SEQ tracks"):
        call(toy, plan_dir, "proxy_rna")


# --- gradient --------------------------------------------------------------------------------


def run_gradient(toy, arm="proxy_rna", extra=(), **kw):
    log = []
    out = toy.root / "gcalls" / arm
    code = GRAD_CLI.main(["call", "--pairs", str(toy.pairs), "--fasta", str(toy.fasta), "--arm", arm,
                          "--settings", json.dumps(settings(**kw)), "--api-key-file",
                          str(key_file(toy.root)), *extra, "--output-dir", str(out)],
                         client_factory=factory(toy, log))
    return code, out, log


def test_gradient_requests_scores_and_unresolved_genes(toy):
    code, out, log = run_gradient(toy)
    assert code == 0
    requests = [r for r in log if r["method"] == "predict_interval_gradients"]
    assert [r["gene_id"] for r in requests] == ["ENSG00000000001", "ENSG00000000002",
                                                "ENSG00000000003", "ENSG00000099999",
                                                "ENSG00000000001"]
    assert {r["length"] for r in requests} == {1048576} and {r["output"] for r in requests} == {"RNA_SEQ"}
    assert {r["condition"] for r in requests} == {CONDITION}
    scores = toy.root / "g.tsv"
    assert GRAD_CLI.main(["reduce", "--pairs", str(toy.pairs), "--fasta", str(toy.fasta), "--arm",
                          "proxy_rna", "--settings", json.dumps(settings()), "--calls-dir", str(out),
                          "--cell-type", "K562", "--output", str(scores)]) == 0
    table = pd.read_csv(scores, sep="\t")
    assert table.loc[table.TargetGeneEnsemblID.eq("ENSG00000099999"), "failure_reason"].tolist() == [
        "gene_not_in_server_annotation"]
    genes = pd.read_csv(toy.root / "genes.tsv", sep="\t").set_index("gene_id")
    assert json.loads(genes.loc["ENSG00000000001", "track_names"]) == [f"{CONDITION}_{PROTOCOL}"]
    assert json.loads(genes.loc["ENSG00000000001", "track_strands"]) == ["."]
    weights = np.exp(-0.5 * (np.arange(-1200, 1200) / 300.0) ** 2)
    weights /= weights.sum()
    client = FakeClient(toy.fasta)
    for row in table.itertuples():
        if row.TargetGeneEnsemblID == "ENSG00000099999":
            continue
        response = client.predict_interval_gradients(row.TargetGeneEnsemblID, organism=None,
                                                     requested_output="RNA_SEQ",
                                                     sequence_length=1048576, condition=CONDITION)
        contrib = response.gradients.sum(axis=1).astype(np.float64)
        start = response.interval.start
        center = (row.start + row.end) // 2
        eligible = gradient_eligible(Element("", "chr1", row.start, row.end), start, 1048576, CHROM_LENGTH)
        assert row.is_within_context == eligible
        assert row.context_start == start and row.tss_coordinate == start + 524288
        if not eligible:
            assert row.failure_reason == "out_of_context" and math.isnan(row.normalized_score)
            continue
        window = contrib[center - start - 1200:center - start + 1200]
        raw = float(np.abs(window) @ weights)
        mean_abs = float(np.abs(contrib).mean())
        assert row.raw_score == pytest.approx(raw, rel=1e-5)
        assert row.raw_score_signed == pytest.approx(float(window @ weights), rel=1e-4, abs=1e-7)
        assert row.normalized_score == pytest.approx(raw / (mean_abs + 1e-10), rel=1e-5)
        assert row.mean_abs_gradient == pytest.approx(mean_abs, rel=1e-6)
    complete = json.loads((out / "complete.json").read_text())
    assert complete["genes_status"] == {"ok": 3, "failed": 1} and complete["end_repeat"]["passed"]


def test_gradient_sc_and_conditioned_payloads(toy):
    anndata = pytest.importorskip("anndata")
    import scipy.sparse as sp

    path = toy.root / "cells.h5ad"
    anndata.AnnData(X=sp.csr_matrix(np.ones((2, 1), dtype=np.int32)),
                    var=pd.DataFrame(index=["ENSG00000000001"])).write_h5ad(path)
    arms_ = ["proxy_sc", "cond_rna", "cond_den"]
    for arm, output in (("proxy_sc", "SC_GENE_EXPRESSION"), ("cond_rna", "RNA_SEQ"),
                        ("cond_den", "SC_GENE_EXPRESSION_DENOISED")):
        extra = ("--conditioning", str(path)) if arm.startswith("cond") else ()
        code, _, log = run_gradient(toy, arm, extra, arms=arms_, conditioning_name="cells_c")
        assert code == 0
        assert {r["output"] for r in log} == {output}
        kwargs = {tuple(r["kwargs"]) for r in log}
        if arm.startswith("cond"):
            assert kwargs == {("cell_condition_name", "cell_conditioning")}
            assert {r["name"] for r in log} == {"cells_c"}
        else:
            assert kwargs == {("condition",)}
    code, _, _ = run_gradient(toy, "cond_rna", (), arms=arms_, conditioning_name="cells_c")
    assert code == 2  # conditioned arm without its cells


def test_crops_reproduce_whole_window_gaussian_scores():
    rng = np.random.default_rng(3)
    contrib = rng.normal(size=1048576).astype(np.float32)
    grads = np.zeros((1048576, 4), dtype=np.float32)
    grads[:, 2] = contrib
    response = SimpleNamespace(gradients=grads, scalar_score=1.0,
                               interval=SimpleNamespace(chromosome="chr1", start=-1000, end=1047576,
                                                        width=1048576),
                               target_gene=SimpleNamespace(gene_id="G.1", gene_name="G", gene_type="x",
                                                           interval=SimpleNamespace(
                                                               chromosome="chr1", start=10, end=20,
                                                               strand="+")),
                               track_metadata=pd.DataFrame({"name": ["t"], "strand": ["."]}))
    centers = [-500, 5000, 700_000, 1_047_000]
    record, blob = gradient.reduce_response(response, centers)
    crops = gradient.unpack(blob)
    assert sorted(crops) == [5000, 700_000]  # -500 and 1,047,000 leave the window
    weights = gradient.gaussian_weights()
    for center, crop in crops.items():
        rel = center + 1000
        full = np.abs(contrib)[rel - 1200:rel + 1200]
        assert gradient.gaussian_score(np.abs(crop), weights) == gradient.gaussian_score(full, weights)
    assert record["mean_abs_gradient"] == float(np.abs(contrib).mean(dtype=np.float64))


# --- conditioning ----------------------------------------------------------------------------


def test_conditioning_selection_sampling_counts_and_genes():
    import scipy.sparse as sp

    from scoring.alphagenome2 import conditioning as cond

    obs = pd.DataFrame({"day": ["d0"] * 300 + ["d2"] * 10}, index=[f"c{i}" for i in range(310)])
    assert len(cond.select_cells(obs, "all")) == 310
    d2 = cond.select_cells(obs, {"obs_column": "day", "values": ["d2"]})
    assert list(d2) == list(range(300, 310))
    with pytest.raises(cond.ConditioningError, match="10 cells selected; the AG2 conditioned arms use 256"):
        cond.sample_cells(len(d2))
    assert list(cond.sample_cells(300)) == list(np.random.default_rng(42).permutation(300)[:256])
    assert list(cond.select_cells(obs, {"barcodes": ["c5", "c1"]})) == [1, 5]
    with pytest.raises(cond.ConditioningError, match="not in the AnnData"):
        cond.select_cells(obs, {"barcodes": ["x"]})
    with pytest.raises(cond.ConditioningError, match="obs has no column"):
        cond.select_cells(obs, {"obs_column": "sample", "values": ["a"]})
    with pytest.raises(cond.ConditioningError, match="not integers"):
        cond.to_counts(sp.csr_matrix(np.array([[0.5, 1.0]])))
    with pytest.raises(cond.ConditioningError, match="negative"):
        cond.to_counts(sp.csr_matrix(np.array([[-1.0, 1.0]])))
    bases = {"ENSG00000000001", "ENSG00000000002", "ENSG00000000003", "ENSG00000000004"}
    names = pd.Series({"GENEB": ["ENSG00000000002"], "DUP": ["ENSG00000000003", "ENSG00000000004"]})
    ids = ["ENSG00000000001.7", "GENEB", "DUP", "ENSG00000999999", "NOPE", "ENSG00000000002"]
    counts = sp.csr_matrix(np.array([[1, 2, 3, 4, 5, 6], [1, 0, 0, 0, 0, 0]], dtype=np.float32))
    matrix, genes, info, dropped = cond.build_counts(counts, ids, bases, names)
    assert list(genes) == ["ENSG00000000001"]  # GENEB and ENSG00000000002 collide: both dropped
    assert matrix.dtype == np.int32 and matrix.toarray().tolist() == [[1], [1]]
    assert info["rows_symbol_ambiguous"] == 1 and info["rows_ensembl_not_in_v46"] == 1
    assert info["genes_duplicated"] == 2 and info["sampled_umi_share_kept"] == round(2 / 22, 4)
    # Every dropped gene is listed with its reason and sampled UMIs.
    assert info["genes_dropped"] == 5 and info["sampled_umi_share_dropped"] == round(20 / 22, 6)
    assert dropped["source_row"].tolist() == [1, 2, 3, 4, 5]
    assert dropped["source_id"].tolist() == ids[1:]
    assert dropped["reason"].tolist() == ["duplicated_id", "symbol_ambiguous", "ensembl_not_in_v46",
                                          "symbol_not_in_v46", "duplicated_id"]
    assert dropped["sampled_umi"].tolist() == [2, 3, 4, 5, 6]
    with pytest.raises(cond.ConditioningError, match="No gene maps"):
        cond.build_counts(counts, ["NOPE"] * 6, bases, names)
    with pytest.raises(cond.ConditioningError, match="have no counts on mapped genes"):
        cond.build_counts(sp.csr_matrix(np.array([[0, 1], [1, 0]])), ["NOPE", "ENSG00000000001"],
                          bases, names)
