"""The five AG2 arms (research Task 16, ``docs/task16_igvf_resubmission/jobs_run.md``).

| Arm | Conditioning | Gradient readout | Permutation endpoint and readout |
|---|---|---|---|
| ``proxy_rna`` | ``condition=<ontology>`` | ``RNA_SEQ`` | ``predict_sequence``; one named ``RNA_SEQ`` track summed over the exon union |
| ``cond_rna`` | ``cell_conditioning=<256 cells>`` | ``RNA_SEQ`` | as ``proxy_rna`` on a conditioned track |
| ``proxy_sc`` | ``condition=<ontology>`` | ``SC_GENE_EXPRESSION`` | ``predict_variant``; mean of the 7 protocol channels on the gene strand |
| ``cond_sc`` | ``cell_conditioning=<256 cells>`` | ``SC_GENE_EXPRESSION`` | as ``proxy_sc`` |
| ``cond_den`` | ``cell_conditioning=<256 cells>`` | ``SC_GENE_EXPRESSION_DENOISED`` | the ``cond_sc`` calls; denoised gene-strand channel |

``cond_den`` has no permutation calls of its own: conditioned SC calls always
request both SC outputs and ``cond_den`` reads the denoised one (call set
``cond_sc``). Gradient arms are one ``predict_interval_gradients`` call per
gene each.
"""

from __future__ import annotations

from dataclasses import dataclass

RNA_SEQ = "RNA_SEQ"
SC_GE = "SC_GENE_EXPRESSION"
SC_DEN = "SC_GENE_EXPRESSION_DENOISED"
PREDICT_SEQUENCE = "predict_sequence"
PREDICT_VARIANT = "predict_variant"


@dataclass(frozen=True)
class Arm:
    name: str
    conditioned: bool
    readout: str
    endpoint: str
    outputs: tuple[str, ...]
    callset: str
    ref_value: str
    alt_value: str

    @property
    def rna(self) -> bool:
        return self.readout == RNA_SEQ


ARMS = {
    "proxy_rna": Arm("proxy_rna", False, RNA_SEQ, PREDICT_SEQUENCE, (RNA_SEQ,), "proxy_rna",
                     "rna_exon_sum", "rna_exon_sum"),
    "cond_rna": Arm("cond_rna", True, RNA_SEQ, PREDICT_SEQUENCE, (RNA_SEQ,), "cond_rna",
                    "rna_exon_sum", "rna_exon_sum"),
    "proxy_sc": Arm("proxy_sc", False, SC_GE, PREDICT_VARIANT, (SC_GE,), "proxy_sc",
                    "ref_sc_ge", "alt_sc_ge"),
    "cond_sc": Arm("cond_sc", True, SC_GE, PREDICT_VARIANT, (SC_GE, SC_DEN), "cond_sc",
                   "ref_sc_ge", "alt_sc_ge"),
    "cond_den": Arm("cond_den", True, SC_DEN, PREDICT_VARIANT, (SC_GE, SC_DEN), "cond_sc",
                    "ref_sc_den", "alt_sc_den"),
}
ARM_NAMES = tuple(ARMS)
CALLSETS = ("proxy_rna", "cond_rna", "proxy_sc", "cond_sc")


def callsets(arms) -> list[str]:
    """Permutation call sets needed by ``arms``, in ``CALLSETS`` order."""
    needed = {ARMS[a].callset for a in arms}
    return [c for c in CALLSETS if c in needed]


def callset_arm(callset: str) -> Arm:
    return ARMS[callset]


def label(arm: Arm, condition: str | None, conditioning_name: str | None) -> str:
    """Condition label in task IDs and records: the ontology or ``cells:<name>``."""
    return f"cells:{conditioning_name}" if arm.conditioned else str(condition)


def rna_track_name(arm: Arm, protocol: str, condition: str | None,
                   conditioning_name: str | None) -> str:
    """Request-local ``RNA_SEQ`` track name of one protocol.

    Reference conditions prefix the condition (``EFO:0002067_polyA plus
    RNA-seq-encode-paired-ended``); the client suffixes conditioned tracks with
    ``cell_condition_name`` (``total RNA-seq-encode-paired-ended_<name>``).
    """
    return f"{protocol}_{conditioning_name}" if arm.conditioned else f"{condition}_{protocol}"


def condition_kwargs(arm: Arm, condition: str | None, cells=None,
                     conditioning_name: str | None = None) -> dict:
    """The conditioning part of a request: exactly one of the two forms."""
    if arm.conditioned:
        if cells is None or not conditioning_name:
            raise ValueError(f"{arm.name} needs a conditioning set and its name")
        return {"cell_conditioning": cells, "cell_condition_name": conditioning_name}
    if not condition:
        raise ValueError(f"{arm.name} needs a condition (ontology CURIE)")
    return {"condition": condition}
