"""User sequence-edit sets: the ``edit_cohorts`` section of the user cohort file.

The user cohort file (template ``config/scoring/cohorts.example.yaml``, named
by ``scoring.cohorts`` in ``config/local.yaml``) may hold ``cohorts``
(enhancer-gene pairs, ``scoring/cohorts.py``) and ``edit_cohorts``. Each edit
set names an edit table, the study anchor (``edit`` or ``tss``, no default),
its methods and one section per model:

| Method | Section | Readout |
|---|---|---|
| ``ag1_rna`` | ``ag1``: ``ontology_curie``, ``tracks`` | AG1 ``rna_seq`` tracks over the target gene's exon union |
| ``cerberus_rna`` | ``cerberus``: ``description`` and/or ``experiments``, ``tracks`` | Cerberus RNA tracks over the exon union |
| ``ag2_rna`` | ``ag2``: ``arms`` (``proxy_rna``, ``cond_rna``), ``condition`` / ``conditioning``, ``<arm>_track`` | One AG2 ``RNA_SEQ`` track per arm over the exon union |

``tracks`` is ``gene_strand`` (the ontology's or biosample's single track on
the target gene's strand), ``unstranded`` (its single unstranded track) or an
explicit list of track indices used for every edit. The section validators of
``scoring/cohorts.py`` check the ontology, the Cerberus biosample and the AG2
condition, conditioning set and tracks. The code never chooses an ontology,
biosample, condition, conditioning cells or track; ``select_tracks.py
--edit-tracks`` lists the candidates. The single-cell AG2 arms are gene-level
outputs, not profiles, and are not offered for edits.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scoring import cohorts as scoring_cohorts  # noqa: E402
from scoring.cohorts import CohortConfigError  # noqa: E402

METHODS = {"ag1_rna": "ag1", "cerberus_rna": "cerberus", "ag2_rna": "ag2"}
MODEL_DIRS = {"ag1": "alphagenome", "cerberus": "cerberus", "ag2": "alphagenome2"}
MANIFEST_MODELS = {"ag1": "ag", "cerberus": "cerberus", "ag2": "ag2"}
ANCHORS = ("edit", "tss")
TRACK_RULES = ("gene_strand", "unstranded")
AG2_ARMS = ("proxy_rna", "cond_rna")
EDIT_KEYS = {"edits", "anchor", "methods"}


@dataclass(frozen=True)
class EditAg1:
    ontology_curie: str
    tracks: str | tuple[int, ...]


@dataclass(frozen=True)
class EditCerberus:
    description: str | None
    experiments: tuple[str, ...] | None
    tracks: str | tuple[int, ...]

    def biosample(self) -> dict:
        out = {}
        if self.description is not None:
            out["description"] = self.description
        if self.experiments is not None:
            out["experiments"] = list(self.experiments)
        return out


@dataclass(frozen=True)
class EditCohort:
    name: str
    edits: str
    anchor: str
    methods: tuple[str, ...]
    ag1: EditAg1 | None = None
    cerberus: EditCerberus | None = None
    ag2: scoring_cohorts.Ag2Settings | None = None

    @property
    def models(self) -> list[str]:
        """Model sections in method order (``ag1``, ``cerberus``, ``ag2``)."""
        return [METHODS[m] for m in self.methods]


def track_rule(where: str, value: Any) -> str | tuple[int, ...]:
    if isinstance(value, str):
        if value not in TRACK_RULES:
            raise CohortConfigError(f"{where} must be one of {list(TRACK_RULES)} or a list of "
                                    "track indices")
        return value
    if (not isinstance(value, list) or not value
            or any(isinstance(t, bool) or not isinstance(t, int) or t < 0 for t in value)):
        raise CohortConfigError(f"{where} must be one of {list(TRACK_RULES)} or a non-empty list "
                                "of track indices; your choice, listed by select_tracks.py --edit-tracks")
    if len(set(value)) != len(value):
        raise CohortConfigError(f"{where} has duplicate indices")
    return tuple(value)


def _ag1(where: str, section: Any) -> EditAg1:
    if not isinstance(section, dict):
        raise CohortConfigError(f"{where} must be a mapping")
    scoring_cohorts._check_keys(where, section, {"ontology_curie", "tracks"},
                                {"ontology_curie", "tracks"})
    curie = scoring_cohorts._ag1(where, {"ontology_curie": section["ontology_curie"]}, []).ontology_curie
    return EditAg1(curie, track_rule(f"{where}.tracks", section["tracks"]))


def _cerberus(where: str, section: Any) -> EditCerberus:
    if not isinstance(section, dict):
        raise CohortConfigError(f"{where} must be a mapping")
    scoring_cohorts._check_keys(where, section, {"description", "experiments", "tracks"}, {"tracks"})
    biosample = scoring_cohorts._cerberus(where, {k: v for k, v in section.items() if k != "tracks"}, [])
    return EditCerberus(biosample.description, biosample.experiments,
                        track_rule(f"{where}.tracks", section["tracks"]))


def _ag2(where: str, section: Any, name: str) -> scoring_cohorts.Ag2Settings:
    if not isinstance(section, dict):
        raise CohortConfigError(f"{where} must be a mapping")
    scoring_cohorts._check_keys(where, section, {"arms", "condition", "conditioning",
                                                 "proxy_rna_track", "cond_rna_track"}, {"arms"})
    arms = section["arms"]
    if not isinstance(arms, list) or not arms or any(a not in AG2_ARMS for a in arms):
        raise CohortConfigError(f"{where}.arms must be a non-empty list from {list(AG2_ARMS)}; the "
                                "single-cell arms are gene-level outputs and are not offered for edits")
    for arm in AG2_ARMS:
        if arm in arms and f"{arm}_track" not in section:
            raise CohortConfigError(f"{where}: {arm} needs '{arm}_track' ({{protocol, strand}}); "
                                    "list candidates with select_tracks.py --model ag2")
    # The scoring validator with the permutation rules: one RNA_SEQ track per arm.
    return scoring_cohorts._ag2(where, section, ["permutation"], cohort_name=name)


def _edit_cohort(name: Any, data: Any) -> EditCohort:
    where = f"edit cohort {name!r}"
    if not isinstance(name, str) or not scoring_cohorts.COHORT_NAME.match(name):
        raise CohortConfigError(
            f"{where}: names use letters, digits, '_', '.' or '-' and start with a letter or digit")
    if not isinstance(data, dict):
        raise CohortConfigError(f"{where} must be a mapping")
    scoring_cohorts._check_keys(where, data, EDIT_KEYS | set(MODEL_DIRS), EDIT_KEYS)
    if data["anchor"] not in ANCHORS:
        raise CohortConfigError(f"{where}.anchor must be 'edit' (the edit site) or 'tss' (the target "
                                "gene's TSS); there is no default")
    methods = data["methods"]
    if not isinstance(methods, list) or not methods:
        raise CohortConfigError(f"{where}.methods must be a non-empty list from {sorted(METHODS)}")
    unknown = sorted(str(m) for m in methods if m not in METHODS)
    if unknown:
        raise CohortConfigError(f"{where}.methods: unknown {unknown}; available {sorted(METHODS)}")
    if len(set(methods)) != len(methods):
        raise CohortConfigError(f"{where}.methods has duplicates")
    sections = {}
    for method, model in METHODS.items():
        if method in methods and model not in data:
            raise CohortConfigError(f"{where}: method {method} needs an '{model}' section")
        if model in data and method not in methods:
            raise CohortConfigError(f"{where}: '{model}' section given but {method} is not requested")
    if "ag1" in data:
        sections["ag1"] = _ag1(f"{where}.ag1", data["ag1"])
    if "cerberus" in data:
        sections["cerberus"] = _cerberus(f"{where}.cerberus", data["cerberus"])
    if "ag2" in data:
        sections["ag2"] = _ag2(f"{where}.ag2", data["ag2"], name)
    return EditCohort(name=name, edits=scoring_cohorts._text(f"{where}.edits", data["edits"]),
                      anchor=data["anchor"], methods=tuple(m for m in METHODS if m in methods),
                      **sections)


def validate(data: Any) -> dict[str, EditCohort]:
    """Validated ``{name: EditCohort}`` from a parsed cohort file (``{}`` without edit sets)."""
    scoring_cohorts.validate(data)
    if "edit_cohorts" not in data:
        return {}
    sets = data["edit_cohorts"]
    if not isinstance(sets, dict) or not sets:
        raise CohortConfigError("cohort file: 'edit_cohorts' must be a non-empty mapping")
    return {name: _edit_cohort(name, body) for name, body in sets.items()}


def load(path: str | Path) -> dict[str, EditCohort]:
    """Read and validate the edit sets of a cohort file; errors name the file."""
    path = Path(path)
    if not path.is_file():
        raise CohortConfigError(f"scoring.cohorts file not found: {path}")
    try:
        return validate(yaml.load(path.read_text(), Loader=scoring_cohorts._UniqueKeyLoader))
    except (CohortConfigError, yaml.YAMLError) as error:
        raise CohortConfigError(f"{path.name}: {error}") from None


# ------------------------------------------------------------------ track rules


class EditTrackError(ValueError):
    """A track rule does not determine one track for a gene strand."""


def resolve_tracks(tracks: list[dict], rule) -> dict[str, list[int] | str]:
    """Readout tracks per target-gene strand: ``{"+": [...], "-": [...]}``.

    ``tracks`` are the candidate rows (``index``, ``strand``). ``gene_strand``
    and ``unstranded`` need exactly one matching track; a strand without one
    maps to an error text, raised only if an edit's gene has that strand. An
    explicit list is used for every edit.
    """
    by_index = {int(t["index"]): t for t in tracks}
    if not isinstance(rule, str):
        missing = sorted(set(rule) - set(by_index))
        if missing:
            raise EditTrackError(f"Tracks {missing} are not among the candidate tracks "
                                 f"{sorted(by_index)}")
        return {"+": list(rule), "-": list(rule)}
    out = {}
    for strand in ("+", "-"):
        wanted = strand if rule == "gene_strand" else "."
        hits = [i for i, t in by_index.items() if t["strand"] == wanted]
        if len(hits) == 1:
            out[strand] = hits
        else:
            out[strand] = (f"{rule}: {len(hits)} tracks with strand {wanted!r} {sorted(hits)} for "
                           f"{strand}-strand genes; list the tracks explicitly")
    return out


def output_tracks(selected: dict, partner: dict[int, int]) -> list[int]:
    """Native output tracks: every selected track and its strand partner, sorted."""
    chosen = {i for v in selected.values() if isinstance(v, list) for i in v}
    missing = sorted(i for i in chosen if i not in partner)
    if missing:
        raise EditTrackError(f"Tracks {missing} have no strand partner for reverse-complement "
                             "restoration")
    return sorted(chosen | {partner[i] for i in chosen})


def ag1_candidates(metadata_path: str | Path, ontology: str) -> list[dict]:
    """The ontology's AG1 ``rna_seq`` tracks in metadata order, with their strand partners.

    A stranded track's partner is the opposite-strand track with the same
    ``track_name`` and ``biosample_name`` (the manuscript reverse-complement
    rule, ``verify_reduction.head_transforms``); an unstranded track is its own.
    """
    import pandas as pd

    frame = pd.read_parquet(metadata_path)
    frame = frame[(frame["output_type"] == "rna_seq") & (frame["ontology_curie"] == ontology)]
    rows = []
    for record in frame.to_dict("records"):
        record = {k: (None if isinstance(v, float) and v != v else v) for k, v in record.items()}
        record["strand"] = record["strand"] if isinstance(record["strand"], str) else "."
        rows.append(record)
    for row in rows:
        if row["strand"] == ".":
            row["partner"] = int(row["track_index"])
            continue
        other = "-" if row["strand"] == "+" else "+"
        hits = [r for r in rows if r["strand"] == other and r["track_name"] == row["track_name"]
                and r["biosample_name"] == row["biosample_name"]]
        row["partner"] = int(hits[0]["track_index"]) if len(hits) == 1 else None
    return [{"index": int(r["track_index"]), **r} for r in rows]


def cerberus_candidates(table_path: str | Path, biosample: dict) -> list[dict]:
    """Tracks of the user's Cerberus RNA biosample in the shipped track table."""
    import pandas as pd

    table = pd.read_csv(table_path, sep="\t", keep_default_na=False)
    rows = table
    if biosample.get("description"):
        rows = rows[rows["description"] == biosample["description"]]
    if biosample.get("experiments"):
        rows = rows[rows["experiment"].isin(biosample["experiments"])]
        absent = sorted(set(biosample["experiments"]) - set(rows["experiment"]))
        if absent:
            raise EditTrackError(f"Experiments {absent} have no track in {Path(table_path).name}"
                                 + (f" with description {biosample['description']!r}"
                                    if biosample.get("description") else ""))
    if rows.empty:
        raise EditTrackError(f"No Cerberus RNA track matches {biosample}; check the description "
                             "column of the track table")
    out = []
    for record in rows.to_dict("records"):
        index = int(record["track_index"])
        partner = int(record["strand_pair"])
        if partner not in set(table["track_index"].astype(int)):
            partner = None
        out.append({"index": index, "partner": partner, **record})
    return out
