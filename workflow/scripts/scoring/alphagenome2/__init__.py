"""AlphaGenome 2 (hosted API) scoring of enhancer-gene pairs.

The AG2 weights are not released; every prediction is a call to the hosted
service through the ``alphagenome`` client (2.0.0, ``ModelVersion.ALL_FOLDS``).
Each method has a call stage and a reduce stage:

- ``client``: guarded client import, API keys, redaction.
- ``calls``: retry, stall and quota policy; at most 5 calls in flight per key.
- ``store``: the checkpointed raw-call store (SQLite; resumes after preemption).
- ``arms``: the five arms (``proxy_rna``, ``cond_rna``, ``proxy_sc``,
  ``cond_sc``, ``cond_den``) and their requests.
- ``conditioning``: cell-conditioning sets (256 raw-count cells, seed 42).
- ``permutation``: call plan (AG1 geometry and seed replay), call reductions
  and the permutation score reducer.
- ``gradient``: ``predict_interval_gradients`` call reductions and the
  RNA-gradient score reducer.

Only the call stage needs the client and the network; plans and reducers run
on CPU without either. ``docs/scoring_new_data.md`` lists every request and
every post-call step.
"""
