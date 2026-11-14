"""Model inference for CRISPRi enhancer-gene scoring.

Shared building blocks (no model dependency):

- ``sequence``: indexed FASTA reading and chromosome-edge N padding.
- ``annotation``: GENCODE gene records, exon unions, exon masks and
  fractional exon-bin weights.
- ``tracks``: AlphaGenome RNA-seq track selection by ontology and strand.
- ``geometry``: context-window placement and eligibility rules.
- ``shuffle``: the dinucleotide shuffle and the legacy seed stream.
- ``pairs``: CRISPRi benchmark to scorer-input conversion and prefilters.

Model-specific code lives in ``alphagenome/`` (PyTorch AlphaGenome) and
``cerberus/`` (Baskerville Cerberus). See ``README.md`` in this directory.
"""
