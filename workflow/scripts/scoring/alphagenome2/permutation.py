"""AG2 permutation scoring: call plan, call reductions and score reducer.

Research method: Task 15 r3 (``prep/build_task15_ag2_permutation.py``,
``scoring/ag2_exon_sums.py``, ``analysis/task15_ag2_permutation.py``) for the
``RNA_SEQ`` arms and Task 16 (``prep/build_task16_ag2_permutation.py``,
``scoring/ag2_task16_calls.py``, ``analysis/task16_ag2_permutation.py``) for
the single-cell and conditioned arms.

Plan (CPU, no client). Pairs keep the order of the cohort's ``pairs.tsv``.
The AG1 geometry and seed stream are replayed with the AG1 functions
(``permutation_groups.legacy_seed_plan``: midpoint centre, adaptive
131,072/262,144/524,288/1,048,576 bp context with the 5 kb gene margin, one
``random.Random(42)`` for the table, ten draws per AG1 window group that
reaches the permutation loop, in group order). Each pair then uses the
smallest AG2 length meeting the same rule among 131,072, 524,288 and
1,048,576 bp: AG2 does not accept 262,144 bp, so those pairs use 524,288 bp.
The shuffled region is the 2,000 bp centred on the element midpoint, which
lies at least 5 kb inside both windows, so the length change leaves the
shuffled bases and the ten alternates unchanged. Alternate ``k`` is
``shuffle.dinucleotide_shuffle(region, random.Random(seed_k))``.

Calls (one per plan task):

- ``predict_sequence`` arms (``proxy_rna``, ``cond_rna``): one reference call
  per (window, gene) and ten alternate calls per pair. The request is the full
  N-padded hg38 window (alternates with the 2 kb replaced), ``organism``
  ``HOMO_SAPIENS``, ``requested_outputs=[RNA_SEQ]`` and either
  ``condition=<CURIE>`` or ``cell_conditioning=<AnnData>,
  cell_condition_name=<name>``. Reduction: the named track (name and strand
  must match exactly one response track, observed for reference conditions)
  summed in float64 over the 1 bp GENCODE v46 exon union of the target gene.
- ``predict_variant`` arms (``proxy_sc``, ``cond_sc``/``cond_den``): ten calls
  per pair, each ``interval=Interval(chrom, window_start, window_start + L)``
  and the 2 kb shuffle as one substitution ``Variant(chrom, window_start + lo
  + 1, reference 2 kb, alternate 2 kb)`` (1-based position), with
  ``requested_outputs=[SC_GENE_EXPRESSION]`` (proxy) or ``[SC_GENE_EXPRESSION,
  SC_GENE_EXPRESSION_DENOISED]`` (conditioned). Each response holds the
  reference and the alternate. Reduction: the target gene's row (matched by
  unversioned Ensembl ID), mean of the channels on the gene's strand (the 7
  protocols of ``SC_GENE_EXPRESSION``; the single denoised channel); all
  channels are kept in the call record.

Scores. ``lfc_k = log2(alt_k + 1e-8) - log2(ref_k + 1e-8)``; RNA arms use the
pair's one reference value, SC arms the reference of the same response.
``mean_lfc`` is the mean over the ten shuffles, ``std_lfc`` their sample SD,
``score_oriented = -mean_lfc``. These are the AG1 single-track formulas.
"""

from __future__ import annotations

import hashlib
import json
import math
import random
import threading
from collections import Counter

import numpy as np
import pandas as pd

from ..annotation import Element, exon_mask
from ..geometry import choose_context_window, element_in_real_sequence, window_center
from ..permutation_groups import legacy_seed_plan, pair_key
from ..sequence import IndexedFasta, extract_padded
from ..shuffle import dinucleotide_shuffle
from .arms import ARMS, PREDICT_SEQUENCE, SC_DEN, SC_GE, callset_arm, callsets, label, rna_track_name

AG1_TIERS = (131072, 262144, 524288, 1048576)
AG2_TIERS = (131072, 524288, 1048576)
N_PERMUTATIONS = 10
PERMUTE_WIDTH = 2000
SEED = 42
EPS = 1e-8
CENTER = "midpoint"
RESERVED_INPUT = {"element_chr", "element_start", "element_end", "element_id", "gene_id"}
SC_SHORT = {SC_GE: "sc_ge", SC_DEN: "sc_den"}
ATTR = {"RNA_SEQ": "rna_seq", SC_GE: "sc_gene_expression", SC_DEN: "sc_gene_expression_denoised"}


def sha_text(text: str) -> str:
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def mask_intervals(mask: np.ndarray) -> list[list[int]]:
    idx = np.flatnonzero(mask)
    if not len(idx):
        return []
    breaks = np.flatnonzero(np.diff(idx) > 1)
    starts = np.r_[idx[0], idx[breaks + 1]]
    ends = np.r_[idx[breaks], idx[-1]] + 1
    return [[int(a), int(b)] for a, b in zip(starts, ends)]


# --------------------------------------------------------------------------- plan


def plan_pairs(table: pd.DataFrame, genes: dict, fasta: IndexedFasta,
               hash_windows: bool = True) -> list[dict]:
    """AG1 geometry, seed replay and AG2 windows; one dict per input row."""
    sizes = fasta.chrom_sizes()
    keys = list(zip(table["element_chr"].astype(str), table["element_start"].astype(int),
                    table["element_end"].astype(int), table["gene_id"].astype(str)))
    if len(set(keys)) != len(keys):
        raise ValueError("Duplicate element-gene keys in the pairs table")
    pairs = []
    for (chrom, start, end, gene_id), element_id in zip(keys, table["element_id"].astype(str)):
        gene = genes.get(gene_id.split(".")[0])
        if gene is not None:
            pairs.append((Element(element_id, chrom, start, end), gene))
    plan = legacy_seed_plan(pairs, sizes, CENTER, None, N_PERMUTATIONS, SEED)
    geometry = {}
    for e, g in plan.out_of_range:
        geometry[pair_key(e, g)] = {"failure_reason": "out_of_context", "ag1_context_window": None}
    for index, (spec, members) in enumerate(plan.groups.items()):
        inside = plan.inside.get(spec, [])
        for e, g in members:
            key = pair_key(e, g)
            if (e, g) in inside:
                geometry[key] = {"failure_reason": "pending", "ag1_context_window": spec.context,
                                 "ag1_group_index": index, "seeds": plan.seeds[spec],
                                 "group_center": inside[0][0].center, "element": e, "gene": g}
            else:
                geometry[key] = {"failure_reason": "out_of_context", "ag1_context_window": spec.context,
                                 "ag1_group_index": index}
    rows, window = [], {}
    for input_row, (chrom, start, end, gene_id) in enumerate(keys):
        base = dict(input_row=input_row, chrom=chrom, start=start, end=end, gene_id=gene_id,
                    gene_strand=None, gene_name=None, ag1_context_window=None, ag1_group_index=None,
                    context_window=None, window_start=None, pad_left=None, edge_window=None,
                    is_within_context=False, seeds=None, exon_bp=None, intervals=None,
                    sequence_sha256=None, mutant_lo=None, region_sha256=None, alternates=None)
        gene = genes.get(gene_id.split(".")[0])
        if gene is None:
            rows.append({**base, "failure_reason": "missing_annotation"})
            continue
        geo = geometry[(chrom, start, end, gene.gene_id)]
        base.update(gene_strand=gene.strand, gene_name=gene.gene_name,
                    ag1_context_window=geo["ag1_context_window"],
                    ag1_group_index=geo.get("ag1_group_index"))
        if geo["failure_reason"] != "pending":
            rows.append({**base, "failure_reason": geo["failure_reason"]})
            continue
        element = geo["element"]
        center = window_center(element, gene, CENTER)
        tier = choose_context_window(center, element.center, gene.exons, None, AG2_TIERS)
        expected = 524288 if geo["ag1_context_window"] == 262144 else geo["ag1_context_window"]
        if tier != expected:
            raise AssertionError(f"AG2 length {tier} for AG1 length {geo['ag1_context_window']}")
        desired = center - tier // 2
        size = sizes[chrom]
        base.update(context_window=tier, window_start=desired, pad_left=max(0, desired) - desired,
                    edge_window=bool(desired < 0 or desired + tier > size),
                    seeds=json.dumps(geo["seeds"]))
        if not element_in_real_sequence(element, desired, tier, size):
            rows.append({**base, "failure_reason": "out_of_context"})
            continue
        intervals = mask_intervals(exon_mask(gene.exons, desired, tier))
        if not intervals:
            rows.append({**base, "failure_reason": "missing_exon_mask"})
            continue
        # AG1 shuffles the 2 kb centred on the group's element (permute_interval).
        rel = geo["group_center"] - desired
        lo = max(0, rel - PERMUTE_WIDTH // 2)
        hi = min(tier, lo + PERMUTE_WIDTH)
        if hi - lo != PERMUTE_WIDTH or desired + lo < 0 or desired + hi > size:
            raise AssertionError(f"{chrom}:{start}-{end}: shuffled region leaves the chromosome")
        if hash_windows:
            wkey = (chrom, desired, tier)
            if wkey not in window:
                window.clear()  # one window in memory; pairs are not sorted by window
                seq = extract_padded(fasta, chrom, desired, tier).sequence
                window[wkey] = (seq, sha_text(seq))
            seq, wsha = window[wkey]
            region = seq[lo:hi]
        else:
            wsha, region = None, fasta.fetch(chrom, desired + lo, desired + hi)
        alternates = [dinucleotide_shuffle(region, random.Random(s)) for s in geo["seeds"]]
        rows.append({**base, "failure_reason": "pending", "is_within_context": True,
                     "exon_bp": int(sum(b - a for a, b in intervals)),
                     "intervals": json.dumps(intervals), "sequence_sha256": wsha,
                     "mutant_lo": int(lo), "region_sha256": sha_text(region),
                     "alternates": alternates})
    return rows


def ref_task_id(callset, lab, row) -> str:
    return (f"ref|{callset}|{lab}|{row['chrom']}|{int(row['window_start'])}|"
            f"{int(row['context_window'])}|{row['gene_id']}")


def alt_task_id(callset, kind, row, p) -> str:
    prefix = "alt" if kind == "alternate" else "var"
    return f"{prefix}|{callset}|{row['chrom']}:{row['start']}-{row['end']}|{row['gene_id']}|{p}"


def rna_track(arm, settings) -> tuple[str, str]:
    """``(track name, strand rule)`` of an RNA arm from the cohort settings."""
    spec = settings.get(f"{arm.name}_track")
    if not spec:
        raise ValueError(f"{arm.name} permutation needs ag2.{arm.name}_track")
    name = rna_track_name(arm, spec["protocol"], settings.get("condition"),
                          settings.get("conditioning_name"))
    return name, spec["strand"]


def plan_tasks(rows: list[dict], settings: dict, n_shards: int) -> dict[str, pd.DataFrame]:
    """One task table per permutation call set."""
    out = {}
    for callset in callsets(settings["arms"]):
        arm = callset_arm(callset)
        lab = label(arm, settings.get("condition"), settings.get("conditioning_name"))
        tasks: dict[str, dict] = {}
        for row in rows:
            if not row["is_within_context"]:
                continue
            common = dict(callset=callset, method=arm.endpoint,
                          requested_outputs=json.dumps(list(arm.outputs)), chrom=row["chrom"],
                          window_start=int(row["window_start"]), length=int(row["context_window"]),
                          edge_window=bool(row["edge_window"]),
                          sequence_sha256=row["sequence_sha256"], track_name=None,
                          track_strand=None, intervals=None, target_gene_id=None,
                          target_gene_strand=None)
            if arm.endpoint == PREDICT_SEQUENCE:
                name, strand = rna_track(arm, settings)
                common.update(track_name=name,
                              track_strand=row["gene_strand"] if strand == "gene" else strand,
                              intervals=row["intervals"])
                ref_id = ref_task_id(callset, lab, row)
                if ref_id in tasks:
                    if tasks[ref_id]["intervals"] != row["intervals"]:
                        raise AssertionError(f"{ref_id}: one window, two exon unions")
                else:
                    tasks[ref_id] = dict(task_id=ref_id, kind="reference", perm_index=-1,
                                         mutant_lo=-1, mutant_seq=None, mutant_sha256=None, **common)
                kind = "alternate"
            else:
                common.update(target_gene_id=row["gene_id"].split(".")[0],
                              target_gene_strand=row["gene_strand"])
                kind = "variant"
            for p, alt in enumerate(row["alternates"]):
                task_id = alt_task_id(callset, kind, row, p)
                tasks[task_id] = dict(task_id=task_id, kind=kind, perm_index=p,
                                      mutant_lo=int(row["mutant_lo"]), mutant_seq=alt,
                                      mutant_sha256=sha_text(alt), **common)
        frame = pd.DataFrame(list(tasks.values()))
        frame["shard"] = np.arange(len(frame)) % n_shards if len(frame) else []
        out[callset] = frame
    return out


def pairs_frame(rows: list[dict]) -> pd.DataFrame:
    return pd.DataFrame([{k: v for k, v in r.items() if k != "alternates"} for r in rows])


# --------------------------------------------------------------------------- calls


def dinucleotides(seq: str) -> Counter:
    return Counter(zip(seq, seq[1:]))


class SequenceSource:
    """Thread-local FASTA readers; every window is checked against its plan hash."""

    def __init__(self, fasta_path):
        self.fasta_path = fasta_path
        self.local = threading.local()

    def fasta(self) -> IndexedFasta:
        if getattr(self.local, "fasta", None) is None:
            self.local.fasta = IndexedFasta(self.fasta_path)
        return self.local.fasta

    def native(self, task: dict) -> str:
        seq = extract_padded(self.fasta(), task["chrom"], int(task["window_start"]),
                             int(task["length"])).sequence
        if task.get("sequence_sha256") and sha_text(seq) != task["sequence_sha256"]:
            raise ValueError(f"{task['task_id']}: window SHA-256 differs from the plan")
        return seq

    def sequence(self, task: dict, native: str | None = None) -> str:
        seq = self.native(task) if native is None else native
        lo = int(task["mutant_lo"])
        if lo < 0:
            return seq
        alt = task["mutant_seq"]
        ref = seq[lo:lo + len(alt)]
        if sha_text(alt) != task["mutant_sha256"]:
            raise ValueError(f"{task['task_id']}: alternate SHA-256 differs from the plan")
        if (len(ref) != len(alt) or Counter(ref) != Counter(alt)
                or dinucleotides(ref) != dinucleotides(alt) or ref[:1] != alt[:1]
                or ref[-1:] != alt[-1:]):
            raise ValueError(f"{task['task_id']}: alternate changes length, composition, "
                             "dinucleotides or end bases")
        return seq[:lo] + alt + seq[lo + len(alt):]


def build_request(task: dict, api, source: SequenceSource, condition_kwargs: dict):
    """``(callable(client), request record)``; sequences are verified first."""
    outputs = json.loads(task["requested_outputs"])
    record = {"method": task["method"], "task_id": task["task_id"], "requested_outputs": outputs,
              "organism": "HOMO_SAPIENS", "sequence_length": int(task["length"]),
              "condition": condition_kwargs.get("condition"),
              "conditioning_name": condition_kwargs.get("cell_condition_name")}
    types = [api.output_type(o) for o in outputs]
    organism = api.organism()
    if task["method"] == PREDICT_SEQUENCE:
        seq = source.sequence(task)
        return (lambda client: client.predict_sequence(
            seq, organism=organism, requested_outputs=types, **condition_kwargs)), record
    native = source.native(task)
    source.sequence(task, native)
    lo, alt = int(task["mutant_lo"]), task["mutant_seq"]
    start, length = int(task["window_start"]), int(task["length"])
    interval = api.interval(task["chrom"], start, start + length)
    variant = api.variant(task["chrom"], start + lo + 1, native[lo:lo + len(alt)], alt)
    record["variant_position_1based"] = start + lo + 1
    return (lambda client: client.predict_variant(
        interval, variant, organism=organism, requested_outputs=types, **condition_kwargs)), record


class TargetGeneMissing(ValueError):
    pass


def select_track(output, task: dict, conditioned: bool) -> tuple[np.ndarray, dict]:
    """The task's ``RNA_SEQ`` track at 1 bp (research ``ag2_exon_sums.select_track``)."""
    td = output.rna_seq
    if td is None:
        raise ValueError("Response has no RNA_SEQ output")
    if int(td.resolution) != 1:
        raise ValueError(f"RNA_SEQ resolution {td.resolution} != 1")
    meta = td.metadata.reset_index(drop=True).copy()
    if conditioned and "imputation_mode" in meta:
        # Conditioned tracks carry no imputation mode (research conditioned_rna_view).
        mode = meta["imputation_mode"]
        blank = mode.isna() | (mode.astype(str).str.strip() == "")
        meta.loc[blank, "imputation_mode"] = "observed"
    hit = np.flatnonzero((meta["name"].astype(str) == task["track_name"]).to_numpy()
                         & (meta["strand"].astype(str) == task["track_strand"]).to_numpy())
    if len(hit) != 1:
        raise ValueError(f"Track {task['track_name']!r} strand {task['track_strand']} matched "
                         f"{len(hit)} of the response's RNA_SEQ tracks: "
                         f"{sorted(set(meta['name'].astype(str)))}")
    info = meta.iloc[int(hit[0])]
    mode = str(info.get("imputation_mode", "observed"))
    if mode != "observed":
        raise ValueError(f"Track {task['track_name']} is {mode}, not observed")
    values = np.asarray(td.values)
    if values.shape[0] != int(task["length"]):
        raise ValueError(f"RNA_SEQ has {values.shape[0]} positions, expected {task['length']}")
    a = np.ascontiguousarray(values[:, int(hit[0])], dtype=np.float32)
    if not np.isfinite(a).all():
        raise ValueError(f"{task['task_id']}: non-finite RNA values")
    detail = {"response_column": int(hit[0]), "n_response_tracks": int(values.shape[1]),
              **{c: (None if pd.isna(info[c]) else str(info[c])) for c in meta.columns}}
    if conditioned:
        detail["imputation_mode"] = "none (cell conditioning)"
    return a, detail


def exon_sum(a: np.ndarray, intervals) -> float:
    if not intervals:
        raise ValueError("Empty exon interval list")
    total = 0.0
    for s, e in intervals:
        if not 0 <= s < e <= len(a):
            raise ValueError(f"Interval {s}-{e} outside the window")
        total += float(a[s:e].astype(np.float64).sum())
    return total


def protocol_key(name: str, condition, conditioning_name) -> str:
    """Track name without the condition prefix or conditioning suffix."""
    if condition and name.startswith(f"{condition}_"):
        name = name[len(condition) + 1:]
    if conditioning_name and name.endswith(f"_{conditioning_name}"):
        name = name[: -len(conditioning_name) - 1]
    return name


def sc_target(gd, task: dict, output: str, condition, conditioning_name) -> tuple[float, dict]:
    """Target-gene value of one gene-expression output: mean of its gene-strand channels."""
    if gd is None:
        raise ValueError(f"{task['task_id']}: response has no {output}")
    genes = gd.gene_metadata.reset_index(drop=True)
    base = genes["gene_id"].astype(str).str.split(".").str[0].to_numpy()
    hit = np.flatnonzero(base == task["target_gene_id"])
    if len(hit) != 1:
        raise TargetGeneMissing(f"{task['task_id']}: target gene {task['target_gene_id']} "
                                f"matched {len(hit)} returned genes")
    g = int(hit[0])
    tracks = gd.track_metadata.reset_index(drop=True)
    values = np.asarray(gd.values, dtype=np.float64)
    if values.shape != (len(genes), len(tracks)):
        raise ValueError(f"{task['task_id']}: {output} shape {values.shape}")
    v = values[g]
    if not np.isfinite(v).all():
        raise ValueError(f"{task['task_id']}: non-finite {output} values")
    strands = tracks["strand"].astype(str).to_numpy()
    on = strands == task["target_gene_strand"]
    if not on.any():
        raise ValueError(f"{task['task_id']}: no {output} channel on strand {task['target_gene_strand']}")
    if "strand" in genes.columns and str(genes.loc[g, "strand"]) != task["target_gene_strand"]:
        raise ValueError(f"{task['task_id']}: returned gene strand {genes.loc[g, 'strand']}")
    channels = {f"{protocol_key(str(n), condition, conditioning_name)}|{s}": float(x)
                for n, s, x in zip(tracks["name"].astype(str), strands, v)}
    return float(v[on].mean()), {"returned_gene_id": str(genes.loc[g, "gene_id"]),
                                 "n_genes": int(len(genes)), "n_tracks": int(len(tracks)),
                                 "n_gene_strand_tracks": int(on.sum()), "channels": channels}


def reduce_output(output, task: dict, prefix: str, conditioned: bool, condition,
                  conditioning_name) -> tuple[dict, dict]:
    values, detail = {}, {}
    for name in json.loads(task["requested_outputs"]):
        if name == "RNA_SEQ":
            a, track = select_track(output, task, conditioned)
            values[f"{prefix}rna_exon_sum"] = exon_sum(a, json.loads(task["intervals"]))
            detail[f"{prefix}rna_track"] = track
        else:
            key = SC_SHORT[name]
            try:
                value, info = sc_target(getattr(output, ATTR[name]), task, name, condition,
                                        conditioning_name)
            except TargetGeneMissing as error:
                values[f"{prefix}{key}"] = float("nan")
                detail[f"{prefix}{key}_error"] = str(error)
            else:
                values[f"{prefix}{key}"] = value
                detail[f"{prefix}{key}"] = info
    return values, detail


def reduce_response(result, task: dict, conditioned: bool, condition, conditioning_name):
    """``(values, detail)`` of one response; ``predict_variant`` gives ``ref_``/``alt_`` values."""
    if task["method"] == PREDICT_SEQUENCE:
        return reduce_output(result, task, "", conditioned, condition, conditioning_name)
    values, detail = {}, {}
    for prefix, output in (("ref_", result.reference), ("alt_", result.alternate)):
        v, d = reduce_output(output, task, prefix, conditioned, condition, conditioning_name)
        values.update(v)
        detail.update(d)
    return values, detail


# --------------------------------------------------------------------------- scores


def oriented(mean_lfc: float) -> float:
    if math.isnan(mean_lfc):
        return float("nan")
    return 0.0 if mean_lfc == 0.0 else -mean_lfc


def score_arm(pairs: pd.DataFrame, values: dict[str, dict], arm_name: str, settings: dict,
              cell_type: str, inputs: pd.DataFrame) -> pd.DataFrame:
    """Pair scores of one arm from the plan and the merged call values."""
    arm = ARMS[arm_name]
    lab = label(arm, settings.get("condition"), settings.get("conditioning_name"))
    name, rule = rna_track(arm, settings) if arm.rna else (arm.readout, "gene")
    rows = []
    for r in pairs.sort_values("input_row").to_dict("records"):
        strand = r["gene_strand"]
        track_name, track_strand = name, strand if rule == "gene" else rule
        row = dict(chr=r["chrom"], start=int(r["start"]), end=int(r["end"]),
                   TargetGene=r["gene_name"], TargetGeneEnsemblID=r["gene_id"], CellType=cell_type,
                   arm=arm.name, readout=arm.readout,
                   ontology_curie="" if arm.conditioned else settings.get("condition"),
                   conditioning_name=settings.get("conditioning_name") if arm.conditioned else "",
                   track_name=track_name if r["is_within_context"] else "",
                   track_strand=track_strand if r["is_within_context"] else "",
                   gene_strand=strand, center_strategy=CENTER, shuffle_mode="dinucleotide",
                   permute_width=PERMUTE_WIDTH, seed=SEED, context_window=r["context_window"],
                   ag1_context_window=r["ag1_context_window"], window_start=r["window_start"],
                   edge_window=r["edge_window"], exon_bp=r["exon_bp"] if arm.rna else np.nan,
                   mean_lfc=np.nan, score_oriented=np.nan, std_lfc=np.nan, n_permutations=0,
                   ref_log2_sum=np.nan, mean_alt_log2_sum=np.nan, perm_mean_lfcs="",
                   is_within_context=bool(r["is_within_context"]), failure_reason=r["failure_reason"])
        if r["is_within_context"]:
            kind = "alternate" if arm.rna else "variant"
            ids = [alt_task_id(arm.callset, kind, r, p) for p in range(N_PERMUTATIONS)]
            missing = [i for i in ids if i not in values]
            if arm.rna:
                ref_id = ref_task_id(arm.callset, lab, r)
                missing += [] if ref_id in values else [ref_id]
            if missing:
                raise ValueError(f"{arm.name}: {len(missing)} calls missing, e.g. {missing[0]}")
            alts = np.array([values[i][arm.alt_value] for i in ids], dtype=float)
            if arm.rna:
                refs = np.full(len(alts), float(values[ref_id][arm.ref_value]))
            else:
                refs = np.array([values[i][arm.ref_value] for i in ids], dtype=float)
            if not (np.isfinite(alts).all() and np.isfinite(refs).all()):
                row["failure_reason"] = "target_gene_not_returned"
                row["is_within_context"] = False
            else:
                lfc = np.log2(alts + EPS) - np.log2(refs + EPS)
                mean = float(lfc.mean())
                row.update(mean_lfc=mean, score_oriented=oriented(mean),
                           std_lfc=float(lfc.std(ddof=1)), n_permutations=len(lfc),
                           ref_log2_sum=float(np.mean(np.log2(refs + EPS))),
                           mean_alt_log2_sum=float(np.mean(np.log2(alts + EPS))),
                           perm_mean_lfcs=",".join(f"{x:.6f}" for x in lfc), failure_reason="scored")
        rows.append(row)
    table = pd.DataFrame(rows)
    table.insert(table.columns.get_loc("TargetGene"), "element_id",
                 inputs["element_id"].astype(str).to_numpy())
    extra = [c for c in inputs.columns if c not in table.columns and c not in RESERVED_INPUT]
    return pd.concat([table, inputs[extra].reset_index(drop=True)], axis=1)
