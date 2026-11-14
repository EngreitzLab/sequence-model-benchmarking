"""AlphaGenome enhancer permutation scoring.

Definition (paper M2a; research ``variant_scorer_common.py``, default path):

For a pair with selected RNA tracks ``T`` (one track, or the strand-matched
subset of several), reference exon sums ``R_t`` and exon sums ``A_{k,t}`` after
shuffle ``k = 1..K``::

    LFC_k   = mean_t [ log2(A_{k,t} + 1e-8) - log2(R_t + 1e-8) ]
    mean_lfc = mean_k LFC_k          score_oriented = -mean_lfc

Exon sums are sums of 1 bp predictions over the exon-union mask of the input
window. Each shuffle dinucleotide-shuffles ``permute_width`` bases centered on
the element midpoint (``shuffle.permute_interval``). ``std_lfc`` is the sample
standard deviation of ``LFC_k``.

Pairs are grouped by input window (chromosome, clipped start, context,
element ID, left padding); a group shares one reference pass and one set of
shuffled sequences. Seeds follow the research ``legacy-sequential`` policy:
one master ``random.Random(seed)``; groups are visited in first-occurrence
input order and each permutation draws the next master value. Resuming from a
checkpoint skips ``n_permutations`` draws per completed group. Groups that end
before the permutation loop (failed extraction, element outside the genomic
part of the window, failed reference pass) draw nothing in a fresh run but are
skipped with ``n_permutations`` draws on resume; the released runs contain no
such groups (``docs/scoring.md``).

Unscored rows: pairs without a fitting context are written first with
``context_window = 0`` and score 0 (adaptive) or NaN (fixed context).
Use rows only when ``is_within_context`` and ``failure_reason == "scored"``.

Removed research options (not used by any released CRISPRi score): track
modes ``polyA-2track``/``all-rna-3track``, ``--lfc-detail-output``, explicit
perturbation manifests and compact specs, perturbation-as-reference and
reference-only scoring, ``--context-flank-bp``, ``--require-nonempty-mask``,
the ``stable-pair-v1`` seed policy and ``inrepo-altschul`` engine flag, the
``ushuffle`` path, shuffle modes other than dinucleotide, and the
promoter-H3K27ac prediction target.
"""

from __future__ import annotations

import gc
import math
import random
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
import pandas as pd
import torch

from ..annotation import Element, Gene, exon_mask
from ..geometry import choose_context_window, element_in_real_sequence, window_center
from ..sequence import IndexedFasta, extract_padded
from ..shuffle import LegacySeedStream, permute_interval
from ..tracks import TrackInfo, permutation_gene_tracks
from .model import is_cuda_recoverable, predict

EPS = 1e-8
TIER_BATCH_SIZES = {
    131072: [5, 3, 2, 1],
    262144: [5, 3, 2, 1],
    524288: [3, 2, 1],
    1048576: [2, 1],
}
DEFAULT_BATCH_SIZES = [2, 1]


@dataclass
class PermutationScore:
    element: Element
    gene: Gene
    mean_lfc: float
    std_lfc: float
    n_permutations: int
    context_window: int
    is_within_context: bool
    track_indices: list[int]
    track_mean_lfcs: list[float] = field(default_factory=list)
    perm_mean_lfcs: list[float] = field(default_factory=list)
    failure_reason: str = "scored"


@dataclass(frozen=True)
class _Group:
    chromosome: str
    actual_start: int
    context: int
    element_id: str
    pad_left: int

    @property
    def desired_start(self) -> int:
        return self.actual_start - self.pad_left


def pair_key(element: Element, gene: Gene) -> tuple[str, int, int, str]:
    return (element.chromosome, element.start, element.end, gene.gene_id)


def group_pairs(
    pairs: list[tuple[Element, Gene]],
    center_strategy: str,
    fixed_context: int | None,
) -> tuple[list[tuple[Element, Gene]], dict[_Group, list[tuple[Element, Gene]]]]:
    """Split pairs into those without a fitting context and window groups."""
    out_of_range: list[tuple[Element, Gene]] = []
    groups: dict[_Group, list[tuple[Element, Gene]]] = defaultdict(list)
    for element, gene in pairs:
        center = window_center(element, gene, center_strategy)
        context = choose_context_window(center, element.center, gene.exons, fixed_context)
        if context is None:
            out_of_range.append((element, gene))
            continue
        desired_start = center - context // 2
        actual_start = max(0, desired_start)
        key = _Group(element.chromosome, actual_start, context, element.element_id,
                     actual_start - desired_start)
        groups[key].append((element, gene))
    return out_of_range, groups


def score_pairs(
    model,
    pairs: list[tuple[Element, Gene]],
    fasta: IndexedFasta,
    track_info: dict[int, TrackInfo],
    center_strategy: str = "midpoint",
    n_permutations: int = 10,
    permute_width: int = 2000,
    seed: int = 42,
    permute_batch_size: int = 2,
    fixed_context: int | None = None,
    device: str | torch.device = "cuda",
    completed: set[tuple[str, int, int, str]] | None = None,
    checkpoint_callback: Callable[[list[PermutationScore]], None] | None = None,
    checkpoint_every: int = 50,
    progress: bool = True,
) -> list[PermutationScore]:
    """Score pairs; returns rows for pairs not already in ``completed``."""
    device = torch.device(device)
    completed = completed or set()
    unscored = float("nan") if fixed_context is not None else 0.0
    union = sorted(track_info)
    position = {index: i for i, index in enumerate(union)}

    def gene_tracks(gene: Gene) -> list[int]:
        return permutation_gene_tracks(track_info, gene.strand)

    def failed(element, gene, context, reason, within=False):
        return PermutationScore(element, gene, unscored, unscored, 0, context, within,
                                gene_tracks(gene), failure_reason=reason)

    out_of_range, groups = group_pairs(pairs, center_strategy, fixed_context)
    results: list[PermutationScore] = []
    oor = [failed(e, g, 0, "out_of_context") for e, g in out_of_range
           if pair_key(e, g) not in completed]
    results.extend(oor)
    if checkpoint_callback and oor:
        checkpoint_callback(oor)

    seeds = LegacySeedStream(seed)
    batch: list[PermutationScore] = []
    since_checkpoint = 0

    def finish_group(new_rows):
        nonlocal batch, since_checkpoint
        if new_rows:
            batch.extend(new_rows)
            since_checkpoint += 1
        if checkpoint_callback and checkpoint_every > 0 and since_checkpoint >= checkpoint_every:
            checkpoint_callback(batch)
            batch, since_checkpoint = [], 0

    iterator = groups.items()
    if progress:
        from tqdm import tqdm

        iterator = tqdm(iterator, desc="Scoring element groups", total=len(groups))

    model.eval()
    for spec, members in iterator:
        members = [(e, g) for e, g in members if pair_key(e, g) not in completed]
        if not members:
            seeds.skip(n_permutations)
            continue
        rows: list[PermutationScore] = []
        try:
            window = extract_padded(fasta, spec.chromosome, spec.desired_start, spec.context)
        except (ValueError, KeyError):
            rows = [failed(e, g, spec.context, "sequence_extract_failed") for e, g in members]
            results.extend(rows)
            finish_group(rows)
            continue
        chrom_size = fasta.length(spec.chromosome)
        inside = []
        for element, gene in members:
            if element_in_real_sequence(element, spec.desired_start, spec.context, chrom_size):
                inside.append((element, gene))
            else:
                rows.append(failed(element, gene, spec.context, "out_of_context"))
        if not inside:
            results.extend(rows)
            finish_group(rows)
            continue
        members = inside
        ref_seq = window.sequence
        rel_center = members[0][0].center - spec.desired_start

        try:
            ref = predict(model, [ref_seq], device, track_indices=union).cpu()[0]
        except (torch.cuda.OutOfMemoryError, RuntimeError) as exc:
            if not is_cuda_recoverable(exc):
                raise
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            rows += [failed(e, g, spec.context, "model_failed") for e, g in members]
            results.extend(rows)
            finish_group(rows)
            continue

        masks: dict[int, tuple[torch.Tensor, list[float], list[int]]] = {}
        for i, (element, gene) in enumerate(members):
            mask = torch.from_numpy(exon_mask(gene.exons, spec.desired_start, spec.context))
            if not mask.any():
                continue
            mask_f = mask.float()
            positions = [position[t] for t in gene_tracks(gene)]
            ref_sums = [(ref[:, p] * mask_f).sum().item() for p in positions]
            masks[i] = (mask_f, ref_sums, positions)
        del ref

        track_sums = {i: [0.0] * len(m[2]) for i, m in masks.items()}
        perm_lfcs: dict[int, list[float]] = {i: [] for i in masks}

        def reduce(alt: torch.Tensor) -> None:
            for i, (mask_f, ref_sums, positions) in masks.items():
                alt_sums = (alt[:, :, positions] * mask_f.unsqueeze(0).unsqueeze(-1)).sum(dim=1)
                ref_t = torch.tensor(ref_sums, dtype=torch.float32)
                lfcs = torch.log2(alt_sums + EPS) - torch.log2(ref_t + EPS)
                sums = lfcs.sum(dim=0)
                for t in range(len(positions)):
                    track_sums[i][t] += sums[t].item()
                perm_lfcs[i].extend(lfcs.mean(dim=1).tolist())

        sizes = [b for b in TIER_BATCH_SIZES.get(spec.context, DEFAULT_BATCH_SIZES)
                 if b <= permute_batch_size] or [1]
        size_index, done, fatal = 0, 0, False
        while done < n_permutations and not fatal:
            bs = min(sizes[size_index], n_permutations - done)
            alts = [permute_interval(ref_seq, rel_center, permute_width,
                                     random.Random(seeds.draw()))
                    for _ in range(bs)]
            try:
                reduce(predict(model, alts, device, track_indices=union).cpu())
                done += bs
            except (torch.cuda.OutOfMemoryError, RuntimeError) as exc:
                if not is_cuda_recoverable(exc):
                    raise
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()
                if size_index + 1 < len(sizes):
                    size_index += 1
                    for alt in alts:
                        try:
                            reduce(predict(model, [alt], device, track_indices=union).cpu())
                        except (torch.cuda.OutOfMemoryError, RuntimeError) as inner:
                            if not is_cuda_recoverable(inner):
                                raise
                            fatal = True
                            break
                    done += len(alts)
                else:
                    seeds.skip(n_permutations - done - len(alts))
                    fatal = True
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

        for i, (element, gene) in enumerate(members):
            if i not in masks:
                rows.append(failed(element, gene, spec.context, "missing_exon_mask"))
                continue
            values = perm_lfcs[i]
            count = len(values)
            if count == 0:
                rows.append(failed(element, gene, spec.context, "model_failed"))
                continue
            mean = sum(values) / count
            std = math.sqrt(sum((x - mean) ** 2 for x in values) / (count - 1)) if count > 1 else 0.0
            rows.append(PermutationScore(
                element, gene, mean, std, count, spec.context, True,
                gene_tracks(gene), [s / count for s in track_sums[i]], list(values),
            ))
        results.extend(rows)
        finish_group(rows)

    if checkpoint_callback and batch:
        checkpoint_callback(batch)
    gc.collect()
    return results


def oriented(mean_lfc: float) -> float:
    """``-mean_lfc`` with NaN kept and no negative zero."""
    if isinstance(mean_lfc, float) and math.isnan(mean_lfc):
        return float("nan")
    return 0.0 if mean_lfc == 0.0 else -mean_lfc


def to_frame(
    scores: list[PermutationScore],
    track_info: dict[int, TrackInfo],
    center_strategy: str,
    permute_width: int,
    seed: int,
    cell_type: str,
    fixed_context: int | None,
) -> pd.DataFrame:
    single = len(track_info) == 1
    track_mode = "single" if single else "custom"
    track_config = f"{track_mode}:" + ",".join(str(i) for i in sorted(track_info))
    rows = []
    for s in scores:
        row = {
            "chr": s.element.chromosome,
            "start": s.element.start,
            "end": s.element.end,
            "element_id": s.element.element_id,
            "TargetGene": s.gene.gene_name,
            "TargetGeneEnsemblID": s.gene.gene_id,
            "gene_chr": s.gene.chromosome,
            "gene_start": s.gene.start,
            "gene_end": s.gene.end,
            "gene_midpoint": s.gene.midpoint,
            "gene_strand": s.gene.strand,
            "distance": abs(s.element.center - s.gene.midpoint),
            "CellType": cell_type,
            "track_mode": track_mode,
            "track_config": track_config,
            "track_indices": ",".join(str(i) for i in s.track_indices),
            "center_strategy": center_strategy,
            "shuffle_mode": "dinucleotide",
            "permute_width": permute_width,
            "seed": seed,
            "context_window": s.context_window,
            "fixed_context": fixed_context if fixed_context is not None else "",
            "mean_lfc": s.mean_lfc,
            "score_oriented": oriented(s.mean_lfc),
            "std_lfc": s.std_lfc,
            "n_permutations": s.n_permutations,
            "is_within_context": s.is_within_context,
            "failure_reason": s.failure_reason,
            "track_mean_lfcs": ",".join(f"{v:.6f}" for v in s.track_mean_lfcs),
            "perm_mean_lfcs": ",".join(f"{v:.6f}" for v in s.perm_mean_lfcs),
        }
        if single:
            info = next(iter(track_info.values()))
            row.update(track_index=info.index, track_strand=info.strand,
                       track_assay_title=info.assay_title)
        rows.append(row)
    return pd.DataFrame(rows)


def summary(frame: pd.DataFrame) -> dict:
    scored = frame["failure_reason"].eq("scored") & frame["is_within_context"].astype(bool)
    return {
        "rows": int(len(frame)),
        "scored": int(scored.sum()),
        "failure_reason": frame["failure_reason"].value_counts().to_dict(),
        "context_window": {int(k): int(v) for k, v in frame["context_window"].value_counts().items()},
        "n_permutations_scored": sorted(set(frame.loc[scored, "n_permutations"].astype(int))),
        "mean_lfc_finite": bool(np.isfinite(frame.loc[scored, "mean_lfc"].astype(float)).all()),
    }
