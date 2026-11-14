"""Shared dataclasses for AlphaGenome scoring scripts."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass
class Gene:
    """Gene with exon coordinates for scoring."""

    gene_id: str
    gene_name: str | None
    chromosome: str
    start: int
    end: int
    strand: str
    exon_coords: list[tuple[int, int]]

    @property
    def midpoint(self) -> int:
        return (self.start + self.end) // 2

    @property
    def total_exon_bp(self) -> int:
        return sum(end - start for start, end in self.exon_coords)


@dataclass
class Element:
    """Putative regulatory element."""

    element_id: str
    chromosome: str
    start: int
    end: int

    @property
    def center(self) -> int:
        return (self.start + self.end) // 2

    @property
    def width(self) -> int:
        return self.end - self.start


@dataclass
class TrackInfo:
    """RNA-seq track metadata used for strand-aware scoring."""

    index: int
    strand: str
    assay_title: str = "unknown"
    ontology_curie: str = ""
