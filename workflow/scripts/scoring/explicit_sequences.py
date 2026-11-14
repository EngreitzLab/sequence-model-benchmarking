"""Reusable helpers for assembling and scoring explicit DNA sequences."""

from __future__ import annotations

import hashlib
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import pandas as pd


HEAD_RESOLUTIONS = {
    "atac": {1, 128},
    "dnase": {1, 128},
    "procap": {1, 128},
    "cage": {1, 128},
    "rna_seq": {1, 128},
    "chip_tf": {128},
    "chip_histone": {128},
}
ORGANISM_ALIASES = {
    "human": {"human", "0"},
    "mouse": {"mouse", "1"},
}


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def reverse_complement(sequence: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return sequence.translate(table)[::-1].upper()


@dataclass(frozen=True)
class FastaRecord:
    length: int
    offset: int
    line_bases: int
    line_width: int


class IndexedFasta:
    """Minimal faidx-backed FASTA reader using 0-based half-open intervals."""

    def __init__(self, fasta_path: str | Path):
        self.fasta_path = Path(fasta_path)
        index_path = Path(str(self.fasta_path) + ".fai")
        if not index_path.exists():
            raise FileNotFoundError(f"Missing FASTA index: {index_path}")
        self.records: dict[str, FastaRecord] = {}
        with index_path.open() as handle:
            for line in handle:
                name, length, offset, line_bases, line_width = line.rstrip().split("\t")[:5]
                self.records[name] = FastaRecord(
                    length=int(length),
                    offset=int(offset),
                    line_bases=int(line_bases),
                    line_width=int(line_width),
                )
        self._handle = self.fasta_path.open("rb")

    def fetch(self, name: str, start: int, end: int) -> str:
        if name not in self.records:
            raise KeyError(f"FASTA record not found: {name}")
        record = self.records[name]
        if start < 0 or end > record.length or start > end:
            raise ValueError(f"Invalid interval {name}:{start}-{end}")
        if start == end:
            return ""
        byte_start = (
            record.offset
            + (start // record.line_bases) * record.line_width
            + start % record.line_bases
        )
        byte_end = (
            record.offset
            + ((end - 1) // record.line_bases) * record.line_width
            + (end - 1) % record.line_bases
            + 1
        )
        self._handle.seek(byte_start)
        raw = self._handle.read(byte_end - byte_start)
        sequence = re.sub(rb"\s+", b"", raw).decode("ascii").upper()
        if len(sequence) != end - start:
            raise RuntimeError(
                f"Short FASTA extraction for {name}:{start}-{end}: {len(sequence)} bp"
            )
        return sequence

    def close(self) -> None:
        self._handle.close()

    def __enter__(self) -> "IndexedFasta":
        return self

    def __exit__(self, *_args: object) -> None:
        self.close()


@dataclass(frozen=True)
class GenBankFeature:
    feature_type: str
    label: str
    start: int
    end: int
    strand: str


def parse_genbank(path: str | Path) -> tuple[str, list[GenBankFeature]]:
    """Parse an ApE-style GenBank ORIGIN and simple labeled feature locations."""
    current_type: str | None = None
    current_location: str | None = None
    features: list[GenBankFeature] = []
    sequence_parts: list[str] = []
    in_origin = False
    for line in Path(path).read_text().splitlines():
        if line.startswith("ORIGIN"):
            in_origin = True
            continue
        if line.startswith("//"):
            in_origin = False
        if in_origin:
            sequence_parts.append(re.sub(r"[^A-Za-z]", "", line).upper())
            continue
        match = re.match(r"^\s{5}(\S+)\s+(.+)$", line)
        if match:
            current_type, current_location = match.group(1), match.group(2).strip()
            continue
        label_match = re.search(r'/label="([^"]+)"', line)
        if not label_match or current_type is None or current_location is None:
            continue
        location_match = re.fullmatch(
            r"(complement\()?<?(\d+)\.\.>?(\d+)\)?", current_location
        )
        if not location_match:
            continue
        is_complement = location_match.group(1) is not None
        features.append(
            GenBankFeature(
                feature_type=current_type,
                label=label_match.group(1),
                start=int(location_match.group(2)) - 1,
                end=int(location_match.group(3)),
                strand="-" if is_complement else "+",
            )
        )
    sequence = "".join(sequence_parts)
    if not sequence:
        raise ValueError(f"No ORIGIN sequence found in {path}")
    return sequence, features


def find_genbank_feature(
    features: Iterable[GenBankFeature],
    label: str,
) -> GenBankFeature:
    matches = [feature for feature in features if feature.label == label]
    if len(matches) != 1:
        raise ValueError(f"Expected one GenBank feature labeled {label!r}; found {len(matches)}")
    return matches[0]


@dataclass(frozen=True)
class SequenceEdit:
    """A replacement in reference coordinates; insertions have start == end."""

    edit_id: str
    start: int
    end: int
    alt_sequence: str
    source: str = ""
    evidence_level: str = ""

    @property
    def delta(self) -> int:
        return len(self.alt_sequence) - (self.end - self.start)


@dataclass(frozen=True)
class AppliedEdit:
    edit: SequenceEdit
    sequence_start: int
    sequence_end: int


@dataclass(frozen=True)
class AssemblyResult:
    sequence: str
    reference_start: int
    reference_end: int
    applied_edits: tuple[AppliedEdit, ...]

    def transform_reference_interval(self, start: int, end: int) -> tuple[int, int]:
        """Map an unchanged reference interval into assembled-sequence coordinates."""
        if start < self.reference_start or end > self.reference_end or start >= end:
            raise ValueError(
                f"Reference interval {start}-{end} is outside "
                f"{self.reference_start}-{self.reference_end}"
            )
        shift = 0
        for applied in self.applied_edits:
            edit = applied.edit
            if edit.start == edit.end and start < edit.start < end:
                raise ValueError(
                    f"Reference interval {start}-{end} spans insertion {edit.edit_id} "
                    f"at {edit.start}"
                )
            if edit.start < end and edit.end > start:
                raise ValueError(
                    f"Reference interval {start}-{end} overlaps edit {edit.edit_id} "
                    f"({edit.start}-{edit.end})"
                )
            if edit.end <= start:
                shift += edit.delta
        return (
            start - self.reference_start + shift,
            end - self.reference_start + shift,
        )


def _validate_sequence(sequence: str, label: str) -> str:
    sequence = re.sub(r"\s+", "", sequence).upper()
    if not sequence or not re.fullmatch(r"[ACGTN]+", sequence):
        raise ValueError(f"{label} must be a non-empty A/C/G/T/N sequence")
    return sequence


def apply_reference_edits(
    reference_sequence: str,
    reference_start: int,
    edits: Iterable[SequenceEdit],
) -> AssemblyResult:
    """Apply non-overlapping genomic-reference edits to one reference interval."""
    reference_sequence = _validate_sequence(reference_sequence, "reference_sequence")
    reference_end = reference_start + len(reference_sequence)
    normalized = []
    for edit in sorted(edits, key=lambda item: (item.start, item.end, item.edit_id)):
        alt = re.sub(r"\s+", "", edit.alt_sequence).upper()
        if alt and not re.fullmatch(r"[ACGTN]+", alt):
            raise ValueError(f"Edit {edit.edit_id} has unsupported sequence characters")
        normalized.append(
            SequenceEdit(
                edit_id=edit.edit_id,
                start=edit.start,
                end=edit.end,
                alt_sequence=alt,
                source=edit.source,
                evidence_level=edit.evidence_level,
            )
        )

    previous_end = reference_start
    previous_insert_coordinate: int | None = None
    for edit in normalized:
        if edit.start < reference_start or edit.end > reference_end or edit.start > edit.end:
            raise ValueError(
                f"Edit {edit.edit_id} ({edit.start}-{edit.end}) is outside "
                f"{reference_start}-{reference_end}"
            )
        if edit.start < previous_end:
            raise ValueError(f"Edit {edit.edit_id} overlaps a preceding edit")
        if edit.start == edit.end and edit.start == previous_insert_coordinate:
            raise ValueError(f"Multiple insertions at coordinate {edit.start} are ambiguous")
        previous_end = max(previous_end, edit.end)
        previous_insert_coordinate = edit.start if edit.start == edit.end else None

    pieces: list[str] = []
    placements: list[AppliedEdit] = []
    cursor = reference_start
    assembled_length = 0
    for edit in normalized:
        left = reference_sequence[cursor - reference_start : edit.start - reference_start]
        pieces.append(left)
        assembled_length += len(left)
        alt_start = assembled_length
        pieces.append(edit.alt_sequence)
        assembled_length += len(edit.alt_sequence)
        placements.append(
            AppliedEdit(
                edit=edit,
                sequence_start=alt_start,
                sequence_end=assembled_length,
            )
        )
        cursor = edit.end
    pieces.append(reference_sequence[cursor - reference_start :])
    sequence = "".join(pieces)
    expected_length = len(reference_sequence) + sum(edit.delta for edit in normalized)
    if len(sequence) != expected_length:
        raise RuntimeError(f"Assembly length {len(sequence)} != expected {expected_length}")
    return AssemblyResult(
        sequence=sequence,
        reference_start=reference_start,
        reference_end=reference_end,
        applied_edits=tuple(placements),
    )


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    ordered = sorted((int(start), int(end)) for start, end in intervals)
    if not ordered:
        raise ValueError("At least one interval is required")
    merged: list[tuple[int, int]] = []
    for start, end in ordered:
        if start < 0 or start >= end:
            raise ValueError(f"Invalid interval {start}-{end}")
        if not merged or start > merged[-1][1]:
            merged.append((start, end))
        else:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
    return merged


def intervals_to_bins(
    intervals: Iterable[tuple[int, int]],
    resolution: int,
    sequence_length: int,
) -> list[tuple[int, int]]:
    """Convert base intervals to merged output-bin intervals."""
    if resolution <= 0 or sequence_length % resolution:
        raise ValueError(
            f"Resolution {resolution} must evenly divide sequence length {sequence_length}"
        )
    bins = []
    for start, end in merge_intervals(intervals):
        if end > sequence_length:
            raise ValueError(f"Interval {start}-{end} exceeds sequence length {sequence_length}")
        bins.append((start // resolution, math.ceil(end / resolution)))
    return merge_intervals(bins)


def parse_track_config(value: str | Path) -> dict[str, list[int]]:
    path = Path(value)
    if path.exists():
        loaded = json.loads(path.read_text())
        if "tracks" in loaded:
            loaded = loaded["tracks"]
        config = {
            str(head): sorted({int(index) for index in indices})
            for head, indices in loaded.items()
        }
    else:
        config: dict[str, list[int]] = {}
        for chunk in str(value).split(";"):
            chunk = chunk.strip()
            if not chunk:
                continue
            if ":" not in chunk:
                raise ValueError(f"Invalid track config chunk '{chunk}'")
            head, indices = chunk.split(":", 1)
            config[head.strip()] = sorted(
                {int(index.strip()) for index in indices.split(",") if index.strip()}
            )
    if not config or any(not indices for indices in config.values()):
        raise ValueError("Track config must select at least one track for every head")
    return config


def validate_track_selection(
    metadata_path: str | Path,
    track_config: dict[str, list[int]],
    resolution: int,
    expected_organism: str | None = None,
) -> pd.DataFrame:
    """Resolve requested tracks and reject padding or resolution mismatches."""
    metadata = pd.read_parquet(metadata_path)
    rows: list[dict[str, object]] = []
    for head, track_indices in track_config.items():
        if head not in HEAD_RESOLUTIONS:
            raise ValueError(
                f"Unsupported linear track head '{head}'. "
                f"Supported heads: {sorted(HEAD_RESOLUTIONS)}"
            )
        if resolution not in HEAD_RESOLUTIONS[head]:
            raise ValueError(f"Head {head} does not support {resolution} bp resolution")
        for track_index in track_indices:
            matches = metadata[
                metadata["output_type"].eq(head)
                & metadata["track_index"].eq(track_index)
            ]
            if matches.empty:
                raise ValueError(f"Track {head}:{track_index} not found in {metadata_path}")
            row = matches.iloc[0]
            if str(row.get("track_name", "")).lower() == "padding" or pd.isna(
                row.get("nonzero_mean")
            ):
                raise ValueError(f"Track {head}:{track_index} is a padding channel")
            organism = str(row.get("organism", ""))
            if expected_organism is not None:
                expected = expected_organism.lower()
                allowed = ORGANISM_ALIASES.get(expected, {expected})
                if organism.lower() not in allowed:
                    raise ValueError(
                        f"Track {head}:{track_index} organism={organism!r}, "
                        f"expected {expected_organism!r}"
                    )
            rows.append(
                {
                    "head": head,
                    "track_index": int(track_index),
                    **{
                        column: row.get(column, "")
                        for column in (
                            "track_name",
                            "organism",
                            "assay_title",
                            "ontology_curie",
                            "biosample_name",
                            "strand",
                            "data_source",
                            "transcription_factor",
                            "histone_mark",
                            "nonzero_mean",
                        )
                    },
                }
            )
    return pd.DataFrame(rows)
