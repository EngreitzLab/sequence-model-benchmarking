"""User cohort configuration for scoring new enhancer-gene data.

A cohort file (template: ``config/scoring/cohorts.example.yaml``) is named by
``scoring.cohorts`` in ``config/local.yaml``. Each cohort runs the
manuscript's pinned scorer settings on the user's pairs, AG1 ontology,
Cerberus RNA biosample and AG2 condition or conditioning cells;
``config/scoring/runs.yaml`` and ``cerberus.prepare.MANUSCRIPT_CELLS`` remain
the manuscript presets (an ``ag2`` section may name a ``runs.yaml``
``alphagenome2`` preset). The same file may hold ``edit_cohorts``, user
sequence-edit sets validated by ``sequence_edits/edit_cohorts.py`` with these
section validators.

Validation is strict: unknown keys, duplicate keys, unknown methods, model
sections without methods and methods without their model section are errors.
The code never chooses an ontology, a Cerberus biosample, AG2 conditioning
cells or an AG2 permutation track. Track selection
within the declared biosample is done by ``select_tracks.py`` (AG1:
``tracks.permutation_rule``; Cerberus: ``cerberus.prepare.category_rule``;
AG2 lists request-local identities, see ``select_tracks.py``).

Extension points. A model is added by registering its section validator in
``MODEL_SECTIONS``, a matching field on ``Cohort``, its methods in ``METHODS``
and its output directory in ``MODEL_OUTPUT_DIRS``; Snakemake rules are added
in ``scoring.smk``. ``RESERVED_SECTIONS`` names sections that are rejected
until then (none at present).
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

import yaml

VERSION = 1
COHORT_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
CURIE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*:[A-Za-z0-9_.-]+$")
ENCODE_EXPERIMENT = re.compile(r"^ENCSR[0-9]{3}[A-Z]{3}$")
CERBERUS_TRACK_TYPES = ("gene_strand", "unstranded", "strand_sum")
AG2_ARMS = ("proxy_rna", "cond_rna", "proxy_sc", "cond_sc", "cond_den")
AG2_TRACK_STRANDS = (".", "gene")
RUNS_YAML = Path(__file__).resolve().parents[3] / "config/scoring/runs.yaml"

# method id -> (model section, scorer method)
METHODS = {
    "ag1_permutation": ("ag1", "permutation"),
    "ag1_gradient": ("ag1", "gradient"),
    "cerberus_permutation": ("cerberus", "permutation"),
    "cerberus_gradient": ("cerberus", "gradient"),
    "ag2_permutation": ("ag2", "permutation"),
    "ag2_gradient": ("ag2", "gradient"),
}
MODEL_OUTPUT_DIRS = {"ag1": "alphagenome", "cerberus": "cerberus", "ag2": "alphagenome2"}
RESERVED_SECTIONS: tuple[str, ...] = ()
COHORT_KEYS = {"pairs", "cell_type", "methods"}


class CohortConfigError(ValueError):
    """Invalid user cohort configuration."""


@dataclass(frozen=True)
class Ag1Settings:
    ontology_curie: str
    permutation_tracks: tuple[int, ...] | None = None
    gradient_nan_out_of_context: bool = True


@dataclass(frozen=True)
class CerberusSettings:
    """Cerberus RNA biosample and optional category overrides.

    ``gradient_categories`` and ``permutation_category`` hold
    ``(assay_title, track_type)`` pairs.
    """

    description: str | None = None
    experiments: tuple[str, ...] | None = None
    permutation_experiments: tuple[str, ...] | None = None
    gradient_categories: tuple[tuple[str, str], ...] | None = None
    permutation_category: tuple[str, str] | None = None

    def as_dict(self) -> dict:
        """JSON form passed to ``select_tracks.py --cerberus-settings``."""
        out = {}
        if self.description is not None:
            out["description"] = self.description
        for key in ("experiments", "permutation_experiments"):
            if getattr(self, key) is not None:
                out[key] = list(getattr(self, key))
        if self.gradient_categories is not None:
            out["gradient_categories"] = [{"assay_title": a, "tracks": t}
                                          for a, t in self.gradient_categories]
        if self.permutation_category is not None:
            assay, tracks = self.permutation_category
            out["permutation_category"] = {"assay_title": assay, "tracks": tracks}
        return out


@dataclass(frozen=True)
class Ag2Conditioning:
    """User AnnData of raw counts and the cell selection (``cells``)."""

    anndata: str
    cells: Any  # "all", ("obs_column", column, values) or ("barcodes", path)
    name: str
    layer: str | None = None
    gene_ids: str | None = None

    def cells_json(self) -> str:
        if self.cells == "all":
            return "all"
        kind, *rest = self.cells
        if kind == "obs_column":
            return json.dumps({"obs_column": rest[0], "values": list(rest[1])})
        return json.dumps({"barcodes": rest[0]})


@dataclass(frozen=True)
class Ag2Settings:
    """AG2 arms, the reference condition and/or conditioning set, and RNA tracks.

    ``proxy_rna_track`` and ``cond_rna_track`` hold ``(protocol, strand)``,
    strand ``'.'`` or ``'gene'``.
    """

    arms: tuple[str, ...]
    condition: str | None = None
    conditioning: Ag2Conditioning | None = None
    proxy_rna_track: tuple[str, str] | None = None
    cond_rna_track: tuple[str, str] | None = None
    shards: int = 1
    preset: str | None = None

    @property
    def conditioned(self) -> bool:
        return any(a.startswith("cond_") for a in self.arms)

    def as_dict(self) -> dict:
        """JSON form passed to the AG2 scripts (``--settings``)."""
        out = {"arms": list(self.arms), "shards": self.shards}
        if self.condition is not None:
            out["condition"] = self.condition
        if self.conditioning is not None:
            out["conditioning_name"] = self.conditioning.name
        for key in ("proxy_rna_track", "cond_rna_track"):
            if getattr(self, key) is not None:
                protocol, strand = getattr(self, key)
                out[key] = {"protocol": protocol, "strand": strand}
        if self.preset is not None:
            out["preset"] = self.preset
        return out


@dataclass(frozen=True)
class Cohort:
    name: str
    pairs: str
    cell_type: str
    methods: tuple[str, ...]
    ag1: Ag1Settings | None = None
    cerberus: CerberusSettings | None = None
    ag2: Ag2Settings | None = None

    def runs(self, model: str) -> list[str]:
        """Scorer methods requested for one model section, in method order."""
        return [METHODS[m][1] for m in self.methods if METHODS[m][0] == model]


class _UniqueKeyLoader(yaml.SafeLoader):
    pass


def _unique_mapping(loader, node, deep=False):
    keys = set()
    for key_node, _ in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if key in keys:
            raise CohortConfigError(f"Duplicate key {key!r} (line {key_node.start_mark.line + 1})")
        keys.add(key)
    return loader.construct_mapping(node, deep)


_UniqueKeyLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _unique_mapping)


def _check_keys(where: str, data: dict, allowed: set[str], required: set[str]) -> None:
    unknown = sorted(set(map(str, data)) - allowed)
    if unknown:
        raise CohortConfigError(f"{where}: unknown keys {unknown}; allowed {sorted(allowed)}")
    missing = sorted(required - set(data))
    if missing:
        raise CohortConfigError(f"{where}: missing required keys {missing}")


def _text(where: str, value: Any) -> str:
    if not isinstance(value, str) or not value.strip():
        raise CohortConfigError(f"{where} must be a non-empty string")
    if value != value.strip() or any(c in value for c in "\t\n\r"):
        raise CohortConfigError(f"{where} must not contain tabs, newlines or edge whitespace")
    return value


def _ag1(where: str, section: Any, runs: list[str]) -> Ag1Settings:
    if not isinstance(section, dict):
        raise CohortConfigError(f"{where} must be a mapping")
    _check_keys(where, section,
                {"ontology_curie", "permutation_tracks", "gradient_nan_out_of_context"},
                {"ontology_curie"})
    curie = _text(f"{where}.ontology_curie", section["ontology_curie"])
    if not CURIE.match(curie):
        raise CohortConfigError(f"{where}.ontology_curie {curie!r} is not a CURIE such as 'EFO:0002067'")
    tracks = section.get("permutation_tracks")
    if tracks is not None:
        if "permutation" not in runs:
            raise CohortConfigError(f"{where}.permutation_tracks is set but ag1_permutation is not requested")
        if (not isinstance(tracks, list) or not tracks
                or any(isinstance(t, bool) or not isinstance(t, int) or t < 0 for t in tracks)):
            raise CohortConfigError(f"{where}.permutation_tracks must be a non-empty list of track indices")
        if len(set(tracks)) != len(tracks):
            raise CohortConfigError(f"{where}.permutation_tracks has duplicate indices")
        tracks = tuple(tracks)
    nan = section.get("gradient_nan_out_of_context", True)
    if "gradient_nan_out_of_context" in section:
        if "gradient" not in runs:
            raise CohortConfigError(
                f"{where}.gradient_nan_out_of_context is set but ag1_gradient is not requested")
        if not isinstance(nan, bool):
            raise CohortConfigError(f"{where}.gradient_nan_out_of_context must be true or false")
    return Ag1Settings(curie, tracks, nan)


def _accessions(where: str, value: Any) -> tuple[str, ...]:
    if (not isinstance(value, list) or not value
            or any(not isinstance(v, str) or not ENCODE_EXPERIMENT.match(v) for v in value)):
        raise CohortConfigError(f"{where} must be a non-empty list of ENCODE experiment "
                                "accessions such as 'ENCSR450EXF'")
    if len(set(value)) != len(value):
        raise CohortConfigError(f"{where} has duplicate accessions")
    return tuple(value)


def _category(where: str, value: Any) -> tuple[str, str]:
    if not isinstance(value, dict):
        raise CohortConfigError(f"{where} must be a mapping with assay_title and tracks")
    _check_keys(where, value, {"assay_title", "tracks"}, {"assay_title", "tracks"})
    assay = _text(f"{where}.assay_title", value["assay_title"])
    if value["tracks"] not in CERBERUS_TRACK_TYPES:
        raise CohortConfigError(f"{where}.tracks must be one of {list(CERBERUS_TRACK_TYPES)}")
    return assay, value["tracks"]


def _cerberus(where: str, section: Any, runs: list[str]) -> CerberusSettings:
    # Keys are accepted whatever methods are requested: the Cerberus pilot
    # always runs both methods, so both category sets must be determined.
    if not isinstance(section, dict):
        raise CohortConfigError(f"{where} must be a mapping")
    _check_keys(where, section,
                {"description", "experiments", "permutation_experiments",
                 "gradient_categories", "permutation_category"}, set())
    if "description" not in section and "experiments" not in section:
        raise CohortConfigError(f"{where} needs 'description' (Cerberus RNA target description "
                                "such as 'RNA:K562') or 'experiments' (ENCODE accessions)")
    description = None
    if "description" in section:
        description = _text(f"{where}.description", section["description"])
        if not description.startswith("RNA:"):
            raise CohortConfigError(f"{where}.description {description!r} is not a Cerberus RNA "
                                    "target description (they start with 'RNA:')")
    experiments = (_accessions(f"{where}.experiments", section["experiments"])
                   if "experiments" in section else None)
    permutation_experiments = (
        _accessions(f"{where}.permutation_experiments", section["permutation_experiments"])
        if "permutation_experiments" in section else None)
    if experiments and permutation_experiments and set(permutation_experiments) - set(experiments):
        raise CohortConfigError(f"{where}.permutation_experiments must be among its experiments")
    gradient = None
    if "gradient_categories" in section:
        value = section["gradient_categories"]
        if not isinstance(value, list) or not value:
            raise CohortConfigError(f"{where}.gradient_categories must be a non-empty list")
        gradient = tuple(_category(f"{where}.gradient_categories[{i}]", c) for i, c in enumerate(value))
        if len(set(gradient)) != len(gradient):
            raise CohortConfigError(f"{where}.gradient_categories has duplicates")
    permutation = (_category(f"{where}.permutation_category", section["permutation_category"])
                   if "permutation_category" in section else None)
    return CerberusSettings(description, experiments, permutation_experiments, gradient, permutation)


def _condition(where: str, value: Any) -> str:
    text = _text(where, value)
    if not all(CURIE.match(part) for part in text.split("_")):
        raise CohortConfigError(f"{where} {text!r} is not an AG2 condition: a CURIE such as "
                                "'EFO:0002067' or a composite such as 'UBERON:0002257_CL:0002592'")
    return text


def _ag2_track(where: str, value: Any) -> tuple[str, str]:
    if not isinstance(value, dict):
        raise CohortConfigError(f"{where} must be a mapping with protocol and strand")
    _check_keys(where, value, {"protocol", "strand"}, {"protocol", "strand"})
    protocol = _text(f"{where}.protocol", value["protocol"])
    if value["strand"] not in AG2_TRACK_STRANDS:
        raise CohortConfigError(f"{where}.strand must be '.' (unstranded) or 'gene' (the target "
                                "gene's strand)")
    return protocol, value["strand"]


def _ag2_conditioning(where: str, value: Any, cohort_name: str) -> Ag2Conditioning:
    if not isinstance(value, dict):
        raise CohortConfigError(f"{where} must be a mapping")
    _check_keys(where, value, {"anndata", "cells", "layer", "gene_ids", "name"}, {"anndata", "cells"})
    anndata = _text(f"{where}.anndata", value["anndata"])
    cells = value["cells"]
    if cells == "all":
        pass
    elif isinstance(cells, dict) and set(cells) == {"obs_column", "values"}:
        column = _text(f"{where}.cells.obs_column", cells["obs_column"])
        values = cells["values"]
        if (not isinstance(values, list) or not values
                or any(isinstance(v, bool) or not isinstance(v, (str, int)) for v in values)):
            raise CohortConfigError(f"{where}.cells.values must be a non-empty list")
        cells = ("obs_column", column, tuple(str(v) for v in values))
    elif isinstance(cells, dict) and set(cells) == {"barcodes"}:
        cells = ("barcodes", _text(f"{where}.cells.barcodes", cells["barcodes"]))
    else:
        raise CohortConfigError(f"{where}.cells must be 'all', {{obs_column, values}} or "
                                "{barcodes: <file>}; the selection is your decision")
    layer = _text(f"{where}.layer", value["layer"]) if "layer" in value else None
    gene_ids = _text(f"{where}.gene_ids", value["gene_ids"]) if "gene_ids" in value else None
    name = _text(f"{where}.name", value.get("name", cohort_name))
    if not COHORT_NAME.match(name):
        raise CohortConfigError(f"{where}.name uses letters, digits, '_', '.' or '-'")
    return Ag2Conditioning(anndata, cells, name, layer, gene_ids)


def ag2_presets(path: Path = RUNS_YAML) -> dict:
    """Manuscript AG2 settings (``config/scoring/runs.yaml``, ``alphagenome2.presets``)."""
    return (yaml.safe_load(Path(path).read_text()).get("alphagenome2") or {}).get("presets") or {}


def _ag2(where: str, section: Any, runs: list[str], cohort_name: str = "") -> Ag2Settings:
    if not isinstance(section, dict):
        raise CohortConfigError(f"{where} must be a mapping")
    keys = {"arms", "condition", "conditioning", "proxy_rna_track", "cond_rna_track", "shards",
            "preset"}
    _check_keys(where, section, keys, set())
    preset = None
    if "preset" in section:
        presets = ag2_presets()
        preset = section["preset"]
        if preset not in presets:
            raise CohortConfigError(f"{where}.preset {preset!r} is not a manuscript preset; "
                                    f"available {sorted(presets)}")
        extra = sorted(set(section) - {"preset", "shards"})
        if extra:
            raise CohortConfigError(f"{where}.preset fixes every setting; remove {extra}")
        values = {k: v for k, v in presets[preset].items() if k in keys
                  and ("permutation" in runs or not k.endswith("_track"))}
        section = {**values, **{k: section[k] for k in ("shards",) if k in section}}
    if "arms" not in section:
        raise CohortConfigError(f"{where}: missing required keys ['arms']")
    arms = section["arms"]
    if not isinstance(arms, list) or not arms or any(a not in AG2_ARMS for a in arms):
        raise CohortConfigError(f"{where}.arms must be a non-empty list from {list(AG2_ARMS)}")
    if len(set(arms)) != len(arms):
        raise CohortConfigError(f"{where}.arms has duplicates")
    arms = tuple(a for a in AG2_ARMS if a in arms)
    proxy = [a for a in arms if a.startswith("proxy_")]
    conditioned = [a for a in arms if a.startswith("cond_")]
    condition = None
    if proxy:
        if "condition" not in section:
            raise CohortConfigError(f"{where}: arms {proxy} need 'condition', the AG2 ontology "
                                    "CURIE of your proxy biosample")
        condition = _condition(f"{where}.condition", section["condition"])
    elif "condition" in section:
        raise CohortConfigError(f"{where}.condition is set but no proxy_* arm is requested")
    conditioning = None
    if conditioned:
        if "conditioning" not in section:
            raise CohortConfigError(f"{where}: arms {conditioned} need 'conditioning', your "
                                    "AnnData of raw counts and its cell selection")
        conditioning = _ag2_conditioning(f"{where}.conditioning", section["conditioning"],
                                         cohort_name)
    elif "conditioning" in section:
        raise CohortConfigError(f"{where}.conditioning is set but no cond_* arm is requested")
    tracks = {}
    for arm in ("proxy_rna", "cond_rna"):
        key = f"{arm}_track"
        needed = arm in arms and "permutation" in runs
        if needed and key not in section:
            raise CohortConfigError(f"{where}: ag2_permutation with {arm} needs '{key}' "
                                    "({protocol, strand}); list candidates with select_tracks.py --model ag2")
        if key in section and not needed:
            raise CohortConfigError(f"{where}.{key} is set but {arm} permutation is not requested")
        tracks[key] = _ag2_track(f"{where}.{key}", section[key]) if needed else None
    shards = section.get("shards", 1)
    if "shards" in section:
        if "permutation" not in runs:
            raise CohortConfigError(f"{where}.shards is set but ag2_permutation is not requested")
        if isinstance(shards, bool) or not isinstance(shards, int) or shards < 1:
            raise CohortConfigError(f"{where}.shards must be a positive integer (at most 5 per "
                                    "API key run at once; see docs/scoring_new_data.md)")
    return Ag2Settings(arms, condition, conditioning, tracks["proxy_rna_track"],
                       tracks["cond_rna_track"], shards, preset)


MODEL_SECTIONS: dict[str, Callable[..., Any]] = {"ag1": _ag1, "cerberus": _cerberus, "ag2": _ag2}


def _cohort(name: Any, data: Any) -> Cohort:
    where = f"cohort {name!r}"
    if not isinstance(name, str) or not COHORT_NAME.match(name):
        raise CohortConfigError(
            f"{where}: names use letters, digits, '_', '.' or '-' and start with a letter or digit")
    if not isinstance(data, dict):
        raise CohortConfigError(f"{where} must be a mapping")
    reserved = sorted(set(data) & set(RESERVED_SECTIONS))
    if reserved:
        raise CohortConfigError(f"{where}: model sections {reserved} are not yet supported")
    _check_keys(where, data, COHORT_KEYS | set(MODEL_SECTIONS), COHORT_KEYS)
    methods = data["methods"]
    if not isinstance(methods, list) or not methods:
        raise CohortConfigError(f"{where}.methods must be a non-empty list from {sorted(METHODS)}")
    unknown = sorted(str(m) for m in methods if m not in METHODS)
    if unknown:
        raise CohortConfigError(f"{where}.methods: unknown {unknown}; available {sorted(METHODS)}")
    if len(set(methods)) != len(methods):
        raise CohortConfigError(f"{where}.methods has duplicates")
    sections = {}
    for model, validate in MODEL_SECTIONS.items():
        runs = [METHODS[m][1] for m in methods if METHODS[m][0] == model]
        if runs and model not in data:
            needed = [f"{model}_{r}" for r in runs]
            raise CohortConfigError(f"{where}: methods {needed} need an '{model}' section")
        if model in data and not runs:
            raise CohortConfigError(f"{where}: '{model}' section given but no {model}_* method requested")
        if runs:
            named = {"cohort_name": name} if model == "ag2" else {}
            sections[model] = validate(f"{where}.{model}", data[model], runs, **named)
    return Cohort(
        name=name,
        pairs=_text(f"{where}.pairs", data["pairs"]),
        cell_type=_text(f"{where}.cell_type", data["cell_type"]),
        methods=tuple(methods),
        **sections,
    )


def validate(data: Any) -> dict[str, Cohort]:
    """Validated ``{name: Cohort}`` from a parsed cohort file.

    A file may hold ``cohorts`` (enhancer-gene pairs), ``edit_cohorts``
    (sequence-edit sets, validated by ``sequence_edits/edit_cohorts.py``) or
    both. A file without ``cohorts`` gives no scoring cohorts.
    """
    if not isinstance(data, dict):
        raise CohortConfigError("Cohort file must be a mapping with 'version' and 'cohorts'")
    required = {"version"} if "edit_cohorts" in data else {"version", "cohorts"}
    _check_keys("cohort file", data, {"version", "cohorts", "edit_cohorts"}, required)
    if data["version"] != VERSION:
        raise CohortConfigError(f"cohort file version must be {VERSION}, got {data['version']!r}")
    if "cohorts" not in data:
        return {}
    cohorts = data["cohorts"]
    if not isinstance(cohorts, dict) or not cohorts:
        raise CohortConfigError("cohort file: 'cohorts' must be a non-empty mapping")
    return {name: _cohort(name, body) for name, body in cohorts.items()}


def load(path: str | Path) -> dict[str, Cohort]:
    """Read and validate a cohort file; errors name the file."""
    path = Path(path)
    if not path.is_file():
        raise CohortConfigError(f"scoring.cohorts file not found: {path}")
    try:
        data = yaml.load(path.read_text(), Loader=_UniqueKeyLoader)
        return validate(data)
    except (CohortConfigError, yaml.YAMLError) as error:
        raise CohortConfigError(f"{path.name}: {error}") from None
