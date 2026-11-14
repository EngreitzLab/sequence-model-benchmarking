"""AlphaGenome RNA-gradient scoring.

Definition (paper M2b; research ``rna_scorer.py``, ``--target-mode rna-exons``
with the Gaussian element mask):

For one gene and one input window with one-hot sequence ``X`` (``L x 4``),
strand-matched tracks ``T`` (all RNA-seq tracks of the ontology, keeping
unstranded tracks and those on the gene strand) and exon-union mask ``E``::

    S_t  = sum_{i in E} y_{i,t}(X)
    s(X) = mean_t ln(S_t + 1e-8)                   (natural log)
    c_i  = | sum_b X_{i,b} * ds/dX_{i,b} |           (input x gradient)
    raw  = sum_{j = m-1200}^{m+1199} w_j c_j ,  w_j ∝ exp(-(j-m)^2 / (2 * 300^2)),
           weights normalized to sum to 1 over the 2,400 positions
    norm = raw / (mean_i c_i + 1e-10)              (mean over all L positions,
                                                    N padding included)

``m`` is the element midpoint in window coordinates. A window is eligible for
a pair when the full element and ``[m - 1200, m + 1200)`` lie in the genomic
part of the window (``geometry.gradient_eligible``). Dual-window mode scores
each gene in two windows (``geometry.gradient_windows``) and reports the mean
of ``raw``, ``norm`` and the denominator over the eligible windows
(``score_window = left``, ``right`` or ``both``); genes longer than
``context - 2 * padding`` use one gene-centered window (``center``).

Ineligible pairs get score 0 (research default, used by the 1 Mb
production runs) or NaN with ``nan_out_of_context`` (window-length sweep).
Pairs are processed gene by gene; checkpoints contain whole genes only.

Removed research options (not used by any released CRISPRi score):
``--target-mode promoter-h3k27ac`` and its promoter flags,
``--element-mask annotated``, BED/gene-list inputs and the cartesian pair
builder, and the ``reference_target_sum``/``target_scalar`` diagnostics.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from typing import Callable

import pandas as pd
import torch

from ..annotation import Element, Gene, exon_mask
from ..geometry import (
    GAUSSIAN_SIGMA_BP,
    GAUSSIAN_WINDOW_BP,
    gradient_eligible,
    gradient_windows,
    score_window_label,
)
from ..sequence import IndexedFasta, extract_padded
from ..tracks import TrackInfo, strand_matched
from .model import HUMAN, onehot

TARGET_EPS = 1e-8
NORM_EPS = 1e-10


@dataclass
class GradientScore:
    element: Element
    gene: Gene
    raw_score: float
    normalized_score: float
    mean_abs_gradient: float
    is_within_context: bool
    score_window: str = "center"
    failure_reason: str = "scored"


@dataclass
class WindowContribution:
    label: str
    desired_start: int
    contributions: torch.Tensor  # (L,) on CPU
    mean_abs_gradient: float


def window_contributions(
    model, sequence: str, exons, desired_start: int, track_indices: list[int], device
) -> tuple[torch.Tensor, float]:
    """Input x gradient contributions of ``s(X)`` for one window."""
    x = onehot(sequence, device).unsqueeze(0)
    x.requires_grad_(True)
    organism = torch.tensor([HUMAN], device=device)
    outputs = model(x, organism, resolutions=(1,), heads=("rna_seq",))
    preds = outputs["rna_seq"][1][:, :, track_indices]
    mask = torch.from_numpy(exon_mask(exons, desired_start, preds.shape[1])).to(device)
    sums = (preds * mask.float().unsqueeze(0).unsqueeze(-1)).sum(dim=1)
    torch.log(sums + TARGET_EPS).mean().backward()
    grads = x.grad.squeeze(0)
    contributions = (x.squeeze(0).detach() * grads.detach()).sum(dim=-1).abs()
    return contributions, contributions.mean().item()


def gaussian_weighted_score(
    contributions: torch.Tensor,
    center: int,
    window: int = GAUSSIAN_WINDOW_BP,
    sigma: int = GAUSSIAN_SIGMA_BP,
) -> float:
    """Normalized-Gaussian weighted mean of contributions around ``center``."""
    half = window // 2
    start, end = max(0, center - half), min(contributions.shape[0], center + half)
    if start >= end:
        return 0.0
    positions = torch.arange(start - center, end - center, dtype=torch.float32,
                             device=contributions.device)
    weights = torch.exp(-0.5 * (positions / sigma) ** 2)
    weights = weights / weights.sum()
    return (contributions[start:end] * weights).sum().item()


def score_pairs(
    model,
    pairs: list[tuple[Element, Gene]],
    fasta: IndexedFasta,
    tracks: list[TrackInfo],
    context: int = 1048576,
    dual_window: bool = True,
    padding: int = 5000,
    nan_out_of_context: bool = False,
    device: str | torch.device = "cuda",
    completed_genes: set[str] | None = None,
    checkpoint_callback: Callable[[list[GradientScore]], None] | None = None,
    checkpoint_every: int = 50,
    progress: bool = True,
) -> list[GradientScore]:
    device = torch.device(device)
    unscored = float("nan") if nan_out_of_context else 0.0
    by_gene: dict[str, list[tuple[Element, Gene]]] = defaultdict(list)
    for element, gene in pairs:
        by_gene[gene.gene_id].append((element, gene))
    if completed_genes:
        by_gene = {g: p for g, p in by_gene.items() if g not in completed_genes}

    def failed(element, gene, reason):
        return GradientScore(element, gene, unscored, unscored, unscored, False, "none", reason)

    results: list[GradientScore] = []
    batch: list[GradientScore] = []
    since_checkpoint = 0
    iterator = by_gene.items()
    if progress:
        from tqdm import tqdm

        iterator = tqdm(iterator, desc="Scoring genes", total=len(by_gene))

    model.eval()
    for _gene_id, members in iterator:
        gene = members[0][1]
        rows: list[GradientScore] = []
        indices = strand_matched(tracks, gene.strand)
        windows: list[WindowContribution] = []
        if indices:
            for label, desired_start in gradient_windows(gene, context, dual_window, padding):
                try:
                    padded = extract_padded(fasta, gene.chromosome, desired_start, context)
                except (ValueError, KeyError):
                    continue
                try:
                    contributions, mean_abs = window_contributions(
                        model, padded.sequence, gene.exons, desired_start, indices, device
                    )
                except Exception as exc:  # research behavior: any failure drops the window
                    print(f"Warning: gradient failed for {gene.gene_id} {label}: "
                          f"{type(exc).__name__}: {exc}", flush=True)
                    model.zero_grad()
                    if torch.cuda.is_available():
                        torch.cuda.empty_cache()
                    continue
                windows.append(WindowContribution(label, desired_start, contributions.cpu(), mean_abs))
                model.zero_grad()
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()
        chrom_size = fasta.length(gene.chromosome)
        for element, _ in members:
            if not indices:
                rows.append(failed(element, gene, "missing_tracks"))
                continue
            if not windows:
                rows.append(failed(element, gene, "window_setup_failed"))
                continue
            scored = []
            for w in windows:
                if gradient_eligible(element, w.desired_start, context, chrom_size):
                    raw = gaussian_weighted_score(w.contributions, element.center - w.desired_start)
                    scored.append((w.label, raw, raw / (w.mean_abs_gradient + NORM_EPS),
                                   w.mean_abs_gradient))
            if not scored:
                rows.append(failed(element, gene, "out_of_context"))
                continue
            n = len(scored)
            rows.append(GradientScore(
                element, gene,
                sum(s[1] for s in scored) / n,
                sum(s[2] for s in scored) / n,
                sum(s[3] for s in scored) / n,
                True,
                score_window_label([s[0] for s in scored]),
            ))
        results.extend(rows)
        batch.extend(rows)
        since_checkpoint += 1
        if checkpoint_callback and checkpoint_every > 0 and since_checkpoint >= checkpoint_every:
            checkpoint_callback(batch)
            batch, since_checkpoint = [], 0
    if checkpoint_callback and batch:
        checkpoint_callback(batch)
    return results


def to_frame(
    scores: list[GradientScore],
    cell_type: str,
    context: int,
    dual_window: bool,
    padding: int,
    nan_out_of_context: bool,
    ontology_curie: str,
) -> pd.DataFrame:
    return pd.DataFrame([
        {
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
            "context_window": context,
            "dual_window": dual_window,
            "dual_window_padding": padding,
            "nan_out_of_context": nan_out_of_context,
            "ontology_curie": ontology_curie,
            "raw_score": s.raw_score,
            "normalized_score": s.normalized_score,
            "mean_abs_gradient": s.mean_abs_gradient,
            "is_within_context": s.is_within_context,
            "score_window": s.score_window,
            "failure_reason": s.failure_reason,
        }
        for s in scores
    ])
