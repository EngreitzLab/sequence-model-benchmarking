"""Cerberus output transforms and score reductions (paper M3).

Copied from the frozen Task 14 run code (``code/common/task14.py``, sha256
``53853e0f...``); geometry helpers now live in ``scoring.geometry`` and
``scoring.annotation`` and reproduce the frozen prepared windows exactly
(``docs/scoring.md``).

Definitions:

- Input length 786,432 bp, 32 bp output bins (24,576 bins), no cropping,
  forward orientation, no shifts.
- ``inverse_rna``: Cerberus RNA heads use ``sum_sqrt`` targets; native
  coverage is ``((y + 1)^2 - 1) / scale`` per track (scale 0.3 for every
  selected RNA track).
- Exon sums weight each bin by its exon-covered fraction
  (``annotation.exon_bin_weights``).
- ``group_matrix``: a category's exon sum is the mean over experiments of the
  mean over member libraries of the strand-selected track sum; a member with
  paired strands under the ``"."`` key (WTC11 proxy) contributes the sum of
  both strands.
- ``gradient_score``: Gaussian (sigma 300 bp) weights over the 2,400 positions
  ``[m - 1200, m + 1200)``, normalized to sum 1 (float64), divided by the
  window-mean attribution plus 1e-10.
"""

from __future__ import annotations

import numpy as np

LENGTH = 786432
BIN = 32
MARGIN = 5000
EPS = 1e-8


def inverse_rna(prediction, scales):
    """Pinned Cerberus sum_sqrt inverse, preserving the autograd graph."""
    return ((prediction + 1).square() - 1) / scales[:, None]


def group_matrix(groups, track_indices, strand):
    """``(n_categories, n_tracks)`` averaging matrix for one gene strand."""
    positions = {index: i for i, index in enumerate(track_indices)}
    matrix = np.zeros((len(groups), len(track_indices)), dtype=np.float32)
    for i, group in enumerate(groups):
        experiments = group["experiments"]
        for experiment in experiments:
            members = experiment["members"]
            for member in members:
                indices = member[strand] if strand in member else member["."]
                for index in indices:
                    matrix[i, positions[index]] += 1 / len(experiments) / len(members)
    return matrix


def gradient_score(contribution, center, denominator=None):
    if not 1200 <= center <= len(contribution) - 1200:
        raise ValueError("Truncated Gaussian neighborhood")
    positions = np.arange(-1200, 1200, dtype=np.float64)
    weights = np.exp(-0.5 * (positions / 300) ** 2)
    weights /= weights.sum()
    raw = float(np.dot(contribution[center - 1200 : center + 1200], weights))
    denominator = float(np.mean(contribution)) if denominator is None else denominator
    return raw, raw / (denominator + 1e-10), denominator


def onehot(sequence):
    """Channel-first ``(4, L)`` float32 one-hot (A, C, G, T); other bases zero."""
    lookup = np.zeros((256, 4), dtype=np.float32)
    for i, base in enumerate(b"ACGT"):
        lookup[base, i] = 1
    return lookup[np.frombuffer(sequence.upper().encode(), dtype=np.uint8)].T.copy()
