"""Cerberus CRISPRi inputs: track categories, pair geometry and frozen shuffles.

Reproduces ``sp_AlphaGenome/scripts/prep/prepare_task14_cerberus.py``
(stages ``tracks`` and ``prepare``; job generation is replaced by
``workflow/rules/scoring.smk``).

Track categories. A category is an assay title and a track type:
``gene_strand`` (stranded tracks, the gene's strand), ``unstranded`` or
``strand_sum`` (both strands of a stranded library summed, the Task 14 WTC11
proxy). Within a category the tracks are grouped by experiment and then by
file (library): stranded members keep ``{"+": [plus], "-": [minus]}``,
unstranded members ``{".": [track]}`` and strand-sum members
``{".": [plus, minus]}`` (``category_group``). Experiments whose libraries are
fractionated, treated or genetically modified are rejected.

``category_rule`` is the manuscript rule for one biosample: gradient uses
every stranded assay as ``gene_strand`` plus one unstranded category, the
single unstranded assay or, without unstranded tracks, the ``strand_sum`` of
the single stranded assay. Permutation uses that unstranded category. Other
cases are ambiguous and raise ``CategoryError`` with the candidate tracks.

Manuscript preset (``MANUSCRIPT_CELLS``, ``build_track_config``): the five
manuscript cells with their Cerberus target descriptions, the categories the
rule gives for them and the WTC11 permutation restriction to ENCSR450EXF
(Task 14 r2; its gradient retains ENCSR450EXF and ENCSR673UKZ). User cohorts
use ``build_cohort_cell`` on the shipped ENCODE RNA track table
(``resources/reference/scoring/cerberus_rna_tracks.tsv``, built by
``build_cerberus_track_table.py`` with ``fetch_track_metadata``).

Geometry (``prepare_cohort``): genes and exon unions come from the same
GENCODE v46 parquet as AlphaGenome (``annotation.load_genes``). Gradient
windows are the dual 786,432 bp windows with 5 kb padding
(``geometry.gradient_windows``) kept when ``geometry.gradient_eligible``
holds and the gene has exons. The permutation window is midpoint-centered
with the fixed 786,432 bp context (``geometry.choose_context_window``).

Shuffles: per cohort one ``random.Random(42)`` stream; for each pair with a
permutation window, in input order, ten seeds ``randint(0, 2**31 - 1)``; each
alternate is ``shuffle.dinucleotide_shuffle`` of the reference 2 kb
``[center - 1000, center + 1000)`` with ``random.Random(seed)``. These are
new realizations, not the AlphaGenome shuffled sequences (whose stream is
drawn per input-window group).
"""

from __future__ import annotations

import json
import random
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable

import pandas as pd

from ..annotation import Element, Gene
from ..geometry import choose_context_window, gradient_eligible, gradient_windows, window_center
from ..sequence import IndexedFasta
from ..shuffle import check_shuffle, dinucleotide_shuffle, sha256_text
from .reductions import LENGTH

# Track type -> (stranded, strand_sum_proxy) as stored in the run configuration.
TRACK_TYPES = {"gene_strand": (True, False), "unstranded": (False, False), "strand_sum": (False, True)}

# Manuscript preset (Task 14 r2). Gradient categories are those of
# ``category_rule`` for each description; the last is the permutation category.
MANUSCRIPT_CELLS = {
    "K562": dict(
        description="RNA:K562",
        gradient=[("polyA plus RNA-seq", "gene_strand"), ("total RNA-seq", "gene_strand"),
                  ("polyA plus RNA-seq", "unstranded")],
        permutation_experiments=None,
    ),
    "GM12878": dict(
        description="RNA:GM12878",
        gradient=[("polyA plus RNA-seq", "gene_strand"), ("total RNA-seq", "gene_strand"),
                  ("polyA plus RNA-seq", "unstranded")],
        permutation_experiments=None,
    ),
    "HCT116": dict(
        description="RNA:HCT116",
        gradient=[("total RNA-seq", "gene_strand"), ("polyA plus RNA-seq", "unstranded")],
        permutation_experiments=None,
    ),
    "Jurkat": dict(
        description="RNA:Jurkat, Clone E6-1",
        gradient=[("polyA plus RNA-seq", "unstranded")],
        permutation_experiments=None,
    ),
    # The gradient includes ENCSR673UKZ (ENCFF118IXU, tracks 4141/4142), which
    # ENCODE revoked after the manuscript runs; see docs/scoring_new_data.md.
    "WTC11": dict(
        description="RNA:WTC11",
        gradient=[("total RNA-seq", "gene_strand"), ("total RNA-seq", "strand_sum")],
        permutation_experiments=["ENCSR450EXF"],
    ),
}
CELLS = list(MANUSCRIPT_CELLS)
CATEGORIES = {
    cell: [(assay, TRACK_TYPES[kind][0]) for assay, kind in spec["gradient"]]
    for cell, spec in MANUSCRIPT_CELLS.items()
}
N_PERMUTATIONS = 10
PERMUTE_HALF = 1000
SEED = 42
# Columns of the shipped ENCODE RNA track table (``fetch_track_metadata`` plus
# experiment-level library flags).
TRACK_TABLE_COLUMNS = [
    "identifier", "strand_pair", "scale", "sum_stat", "description", "strand",
    "file_accession", "file_status", "experiment", "experiment_status", "assay_title",
    "biosample_summary", "biosample_term_id", "biosample_term_name",
    "biosample_classification", "library_strand_specificity",
    "fractionated", "treated", "modified",
]


class CategoryError(ValueError):
    """The Cerberus category rule cannot decide, or a selection is invalid."""


def fetch_track_metadata(
    targets_path: Path, cache_dir: Path, descriptions: dict[str, str] | None = None,
    workers: int = 1, pause: float = 0.0,
) -> tuple[pd.DataFrame, dict]:
    """Annotate Cerberus RNA targets with ENCODE metadata (network; cached).

    ``descriptions`` maps Cerberus target descriptions to a ``cell`` label
    (default: the manuscript cells). ``pause`` seconds follow each network
    request; throttled requests are retried. Returns ``(rows, experiments)``;
    ``experiments`` maps an experiment accession to its record with a
    ``libraries`` list.
    """
    import time
    import urllib.error
    import urllib.request

    def fetch_json(path, attempts=5):
        request = urllib.request.Request(
            "https://www.encodeproject.org" + path.rstrip("/") + "/?format=json",
            headers={"Accept": "application/json"},
        )
        for attempt in range(attempts):
            try:
                with urllib.request.urlopen(request, timeout=40) as response:
                    record = json.load(response)
                time.sleep(pause)
                return record
            except urllib.error.HTTPError as error:
                # ENCODE answers 403/429 while throttling; back off and retry.
                if error.code not in (403, 429, 503) or attempt == attempts - 1:
                    raise
                time.sleep(60 * (attempt + 1))

    def cached(accession, path):
        target = cache_dir / f"{accession}.json"
        if target.exists():
            return json.loads(target.read_text())
        record = fetch_json(path)
        target.write_text(json.dumps(record, indent=2) + "\n")
        return record

    def file_record(accession):
        raw = cached(accession, f"/files/{accession}")
        return {k: raw.get(k) for k in
                ["accession", "dataset", "output_type", "biological_replicates",
                 "status", "assembly"]}

    def experiment_record(dataset):
        accession = dataset.strip("/").split("/")[-1]
        raw = cached(accession, dataset)
        libraries = []
        for replicate in raw.get("replicates", []):
            library = replicate.get("library", {})
            biosample = library.get("biosample", {})
            libraries.append({
                "accession": library.get("accession"),
                "strand_specificity": library.get("strand_specificity"),
                "biological_replicate": replicate.get("biological_replicate_number"),
                "fraction": biosample.get("subcellular_fraction_term_name"),
                "treatments": biosample.get("treatments", []),
                "modifications": biosample.get("genetic_modifications", []),
            })
        ontology = raw.get("biosample_ontology") or {}
        return accession, {
            "accession": raw.get("accession"),
            "assay_title": raw.get("assay_title"),
            "biosample_summary": raw.get("biosample_summary"),
            "status": raw.get("status"),
            "biosample_term_id": ontology.get("term_id"),
            "biosample_term_name": ontology.get("term_name"),
            "biosample_classification": ontology.get("classification"),
            "libraries": libraries,
        }

    cache_dir.mkdir(parents=True, exist_ok=True)
    targets = pd.read_csv(targets_path, sep="\t", index_col=0)
    if descriptions is None:
        descriptions = {spec["description"]: cell for cell, spec in MANUSCRIPT_CELLS.items()}
    selected = targets.loc[targets.assay.eq("rna") & targets.description.isin(descriptions)].copy()
    selected["cell"] = selected.description.map(descriptions)
    selected["file_accession"] = selected.identifier.str.rstrip("+-")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        records = list(pool.map(file_record, sorted(set(selected.file_accession))))
    files = {r["accession"]: r for r in records}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        experiments = dict(pool.map(experiment_record, sorted({f["dataset"] for f in files.values()})))
    selected["experiment"] = [files[a]["dataset"].strip("/").split("/")[-1]
                              for a in selected.file_accession]
    selected["assay_title"] = [experiments[e]["assay_title"] for e in selected.experiment]
    selected["biosample_summary"] = [experiments[e]["biosample_summary"] for e in selected.experiment]
    selected["strand"] = [v[-1] if v[-1] in "+-" else "." for v in selected.identifier]
    selected["file_status"] = [files[a]["status"] for a in selected.file_accession]
    selected["file_assembly"] = [files[a]["assembly"] for a in selected.file_accession]
    for key in ["status", "biosample_term_id", "biosample_term_name", "biosample_classification"]:
        column = "experiment_status" if key == "status" else key
        selected[column] = [experiments[e][key] for e in selected.experiment]
    (cache_dir / "experiments.json").write_text(json.dumps(experiments, indent=2) + "\n")
    return selected, experiments


def library_flags(experiment: dict) -> dict:
    """Experiment-level flags: any library fractionated, treated or modified."""
    libraries = experiment["libraries"]
    return {
        "library_strand_specificity": ";".join(
            sorted({str(lib["strand_specificity"]) for lib in libraries})),
        "fractionated": any(bool(lib["fraction"]) for lib in libraries),
        "treated": any(bool(lib["treatments"]) for lib in libraries),
        "modified": any(bool(lib["modifications"]) for lib in libraries),
    }


def category_group(
    rows: pd.DataFrame, assay: str, kind: str, perturbed: Callable[[str], bool], where: str,
) -> dict:
    """One category: ``rows`` (indexed by track) of ``assay`` and track type ``kind``."""
    stranded, proxy = TRACK_TYPES[kind]
    subset = rows.loc[rows.assay_title.eq(assay)]
    subset = subset.loc[subset.strand.ne(".") if stranded or proxy else subset.strand.eq(".")]
    if subset.empty:
        raise CategoryError(f"Unmatched assay: {where} {assay} stranded={stranded}")
    members_by_experiment = []
    for experiment, experiment_rows in subset.groupby("experiment", sort=True):
        if perturbed(experiment):
            raise CategoryError(f"Non-whole-cell/perturbed library requires review: {experiment}")
        members = []
        for accession, lib in experiment_rows.groupby("file_accession", sort=True):
            if stranded or proxy:
                plus = lib.index[lib.strand.eq("+")].tolist()
                minus = lib.index[lib.strand.eq("-")].tolist()
                if len(plus) != 1 or len(minus) != 1:
                    raise CategoryError(f"Unpaired library: {accession}")
                members.append({".": plus + minus} if proxy else {"+": plus, "-": minus})
            else:
                if len(lib) != 1:
                    raise CategoryError(f"Ambiguous unstranded library: {accession}")
                members.append({".": lib.index.tolist()})
        members_by_experiment.append({"experiment": experiment, "members": members})
    return {"assay": assay, "stranded": stranded, "strand_sum_proxy": proxy,
            "experiments": members_by_experiment}


def restrict_experiments(group: dict, experiments: list[str] | None, where: str) -> dict:
    """``group`` keeping only ``experiments`` (all must be in it)."""
    if not experiments:
        return group
    present = [e["experiment"] for e in group["experiments"]]
    missing = sorted(set(experiments) - set(present))
    if missing:
        raise CategoryError(f"{where}: permutation experiments {missing} are not in the "
                            f"permutation category ({group['assay']}; experiments {present})")
    return dict(group, experiments=[e for e in group["experiments"] if e["experiment"] in experiments])


def candidate_listing(rows: pd.DataFrame) -> str:
    columns = [c for c in ["assay_title", "strand", "experiment", "file_accession", "biosample_summary",
                           "biosample_classification", "file_status"] if c in rows.columns]
    return rows.reset_index()[["track_index", *columns]].to_string(index=False)


def category_rule(rows: pd.DataFrame) -> tuple[list[tuple[str, str]], tuple[str, str]]:
    """Manuscript categories for one biosample's RNA tracks.

    Returns ``(gradient_categories, permutation_category)`` as
    ``(assay_title, track_type)`` pairs; raises ``CategoryError`` with the
    candidates when the unstranded category is not unique.
    """
    stranded = sorted(set(rows.assay_title[rows.strand.ne(".")]))
    unstranded = sorted(set(rows.assay_title[rows.strand.eq(".")]))
    if len(unstranded) == 1:
        last = (unstranded[0], "unstranded")
    elif not unstranded and len(stranded) == 1:
        last = (stranded[0], "strand_sum")
    else:
        reason = (f"unstranded tracks in several assays {unstranded}" if unstranded
                  else f"no unstranded track and stranded tracks in several assays {stranded}"
                  if stranded else "no RNA tracks")
        raise CategoryError(
            f"The category rule is ambiguous: {reason}. Set gradient_categories and "
            "permutation_category explicitly. Candidate tracks:\n" + candidate_listing(rows))
    return [(assay, "gene_strand") for assay in stranded] + [last], last


def build_track_config(candidates: pd.DataFrame, experiments: dict[str, dict]):
    """Manuscript preset: return ``(cells, track_indices, scales, selected_rows)``.

    ``candidates`` is indexed by Cerberus track index with columns ``cell``,
    ``assay_title``, ``strand``, ``experiment``, ``file_accession``,
    ``sum_stat`` and ``scale``; ``experiments`` maps an experiment accession
    to its ENCODE record with a ``libraries`` list.
    """

    def perturbed(experiment):
        return any(lib["fraction"] or lib["treatments"] or lib["modifications"]
                   for lib in experiments[experiment]["libraries"])

    cells = {}
    for cell, spec in MANUSCRIPT_CELLS.items():
        rows = candidates.loc[candidates.cell.eq(cell)]
        groups = [category_group(rows, assay, kind, perturbed, cell) for assay, kind in spec["gradient"]]
        permutation = restrict_experiments(groups[-1], spec["permutation_experiments"], cell)
        cells[cell] = {"gradient_groups": groups, "permutation_groups": [permutation]}
    used = group_tracks(g for c in cells.values() for g in c["gradient_groups"])
    chosen = candidates.loc[used]
    if not chosen.sum_stat.eq("sum_sqrt").all():
        raise ValueError("Unexpected selected RNA transform")
    return cells, used, chosen.scale.astype(float).tolist(), chosen


def group_tracks(groups) -> list[int]:
    """Sorted track indices used by ``groups``."""
    return sorted({i for g in groups for e in g["experiments"] for m in e["members"]
                   for indices in m.values() for i in indices})


def load_track_table(path: Path) -> pd.DataFrame:
    """The shipped ENCODE RNA track table, indexed by Cerberus track index."""
    table = pd.read_csv(path, sep="\t", index_col="track_index", keep_default_na=False)
    for column in ["fractionated", "treated", "modified"]:
        table[column] = table[column].astype(str).str.lower().map({"true": True, "false": False})
    return table


def _categories(where: str, value) -> list[tuple[str, str]]:
    return [(str(c["assay_title"]), str(c["tracks"])) for c in value]


def build_cohort_cell(table: pd.DataFrame, settings: dict, where: str = "cerberus") -> dict:
    """Categories for one user biosample (``cohorts.CerberusSettings`` as a dict).

    ``settings`` keys: ``description`` and/or ``experiments`` (the biosample,
    named by the user), optional ``permutation_experiments``,
    ``gradient_categories`` and ``permutation_category``. Returns a dict with
    ``gradient_groups``, ``permutation_groups``, the categories, the rule that
    chose them and the selected track rows.
    """
    description, experiments = settings.get("description"), settings.get("experiments")
    rows = table
    if description:
        rows = rows.loc[rows.description.eq(description)]
        if rows.empty:
            raise CategoryError(f"{where}: no Cerberus ENCODE RNA tracks with description "
                                f"{description!r}; descriptions are in the track table")
    if experiments:
        missing = sorted(set(experiments) - set(rows.experiment))
        if missing:
            scope = f" with description {description!r}" if description else ""
            raise CategoryError(f"{where}: experiments {missing} have no Cerberus RNA tracks{scope}")
        rows = rows.loc[rows.experiment.isin(experiments)]
    else:
        # A description alone must name one released biosample.
        identity = rows[["biosample_summary", "biosample_classification"]].drop_duplicates()
        stale = rows.loc[rows.file_status.ne("released") | rows.experiment_status.ne("released")]
        if len(identity) > 1 or not stale.empty:
            reason = ("several biosamples share this description" if len(identity) > 1
                      else "files or experiments are not released")
            raise CategoryError(f"{where}: {reason}; list the experiments to use in 'experiments'. "
                                "Candidate tracks:\n" + candidate_listing(rows))
    perturbed = set(rows.experiment[rows.fractionated | rows.treated | rows.modified])

    if settings.get("gradient_categories"):
        gradient = _categories(where, settings["gradient_categories"])
        rule = "user"
    else:
        gradient, _ = category_rule(rows)
        rule = "manuscript"
    if settings.get("permutation_category"):
        permutation = _categories(where, [settings["permutation_category"]])[0]
        permutation_rule = "user"
    else:
        _, permutation = category_rule(rows)
        permutation_rule = "manuscript"

    def check(experiment):
        if experiment in perturbed:
            raise CategoryError(
                f"{where}: experiment {experiment} has fractionated, treated or modified libraries; "
                "list the experiments to use in 'experiments'. Candidate tracks:\n"
                + candidate_listing(rows))
        return False

    groups = [category_group(rows, assay, kind, check, where) for assay, kind in gradient]
    group = category_group(rows, *permutation, check, where)
    group = restrict_experiments(group, settings.get("permutation_experiments"), where)
    used = group_tracks([*groups, group])
    chosen = rows.loc[used]
    if not chosen.sum_stat.eq("sum_sqrt").all():
        raise CategoryError(f"{where}: selected tracks must use the sum_sqrt transform")
    return {
        "gradient_categories": [list(c) for c in gradient],
        "permutation_category": list(permutation),
        "gradient_rule": rule,
        "permutation_rule": permutation_rule,
        "gradient_groups": groups,
        "permutation_groups": [group],
        "track_indices": used,
        "scales": chosen.scale.astype(float).tolist(),
        "rows": rows,
    }


def pair_id(cohort: str, chrom: str, start: int, end: int, gene_id: str) -> str:
    return f"{cohort}|{chrom}:{start}-{end}|{gene_id}"


def prepare_cohort(
    cohort: str,
    pairs: pd.DataFrame,
    genes: dict[str, Gene],
    fasta: IndexedFasta,
    length: int = LENGTH,
    cell: str | None = None,
) -> tuple[list[dict], list[dict]]:
    """Return ``(rows, mutants)`` for one cohort (input order preserved).

    ``cell`` is the key of the cohort's categories in the run configuration;
    the manuscript cohorts ``<prefix>_<cell>`` leave it unset. Tables without
    ``name`` use ``element_id``; a missing ``measuredGeneSymbol`` becomes the
    GENCODE gene name (or null for genes absent from the annotation).
    """
    cell = cohort.split("_", 1)[1] if cell is None else cell
    sizes = fasta.chrom_sizes()
    rng = random.Random(SEED)
    rows, mutants = [], []
    for raw in pairs.to_dict("records"):
        gene_id = str(raw["gene_id"]).split(".")[0]
        name = raw["name"] if "name" in raw else str(raw["element_id"])
        symbol = raw.get("measuredGeneSymbol")
        if not isinstance(symbol, str):
            symbol = genes[gene_id].gene_name if gene_id in genes else None
        row = dict(cohort=cohort, cell=cell, gene_id=gene_id, chrom=raw["element_chr"],
                   start=int(raw["element_start"]), end=int(raw["element_end"]),
                   name=name, gene_symbol=symbol)
        row["pair_id"] = pair_id(cohort, row["chrom"], row["start"], row["end"], gene_id)
        row["gradient_windows"] = []
        row["permutation_start"] = None
        row["annotation_status"] = "missing_annotation"
        gene = genes.get(gene_id)
        if gene is not None:
            if gene.chromosome != row["chrom"]:
                raise ValueError("Trans-chromosome input")
            row["annotation_status"] = "ok" if gene.exons else "empty_exons"
            element = Element(row["name"], row["chrom"], row["start"], row["end"])
            row["gradient_windows"] = [
                dict(label=label, start=start)
                for label, start in gradient_windows(gene, length, dual_window=True)
                if gene.exons and gradient_eligible(element, start, length, sizes[row["chrom"]])
            ]
            center = window_center(element, gene, "midpoint")
            if choose_context_window(center, element.center, gene.exons, fixed_context=length):
                row["permutation_start"] = center - length // 2
            if row["permutation_start"] is not None:
                mid = element.center
                if mid < PERMUTE_HALF or mid + PERMUTE_HALF > sizes[row["chrom"]]:
                    raise ValueError("Scramble extends outside real chromosome")
                reference = fasta.fetch(row["chrom"], mid - PERMUTE_HALF, mid + PERMUTE_HALF)
                for permutation in range(N_PERMUTATIONS):
                    seed = rng.randint(0, 2**31 - 1)
                    alternate = dinucleotide_shuffle(reference, random.Random(seed))
                    check_shuffle(reference, alternate)
                    mutants.append(dict(pair_id=row["pair_id"], permutation=permutation, seed=seed,
                                        reference_sha256=sha256_text(reference),
                                        alternate_sha256=sha256_text(alternate),
                                        alternate=alternate))
        rows.append(row)
    if len({r["pair_id"] for r in rows}) != len(rows):
        raise ValueError(f"Duplicate pair keys: {cohort}")
    return rows, mutants


MANUSCRIPT_PILOT_SIZES = {"primary_K562": 32}
PILOT_SIZE = 8


def pilot_size(cohort: str) -> int:
    """Manuscript pilot sizes: 32 primary K562 pairs, 8 per other cohort."""
    return MANUSCRIPT_PILOT_SIZES.get(cohort, PILOT_SIZE)


def select_pilot(records, genes, count):
    """Frozen pilot subset of one cohort's prepared ``records``.

    Covers, where present, a missing or empty annotation, permutation-eligible
    and ineligible pairs, both gene strands, center and both-window gradients
    and the longest eligible gene, then fills to ``count`` pairs from a
    ``Random(42)`` shuffle of the pairs eligible for both methods. ``genes``
    is the ``genes.json`` mapping. Model scores are never used. Counts are
    ``pilot_size`` for the manuscript cohorts and ``PILOT_SIZE`` for a user
    cohort, which gets its own pilot.
    """
    chosen = {}

    def add(row):
        chosen.setdefault(row["pair_id"], row)

    for row in records:
        if row["annotation_status"] != "ok":
            add(row)
            break
    for eligible in [False, True]:
        candidates = [
            r for r in records if (r["permutation_start"] is not None) == eligible
        ]
        if candidates:
            add(candidates[0])
    for strand in ["+", "-"]:
        candidates = [
            r
            for r in records
            if r["gradient_windows"] and genes[r["gene_id"]]["strand"] == strand
        ]
        if candidates:
            add(candidates[0])
    for label in ["center", "both"]:
        candidates = [
            r
            for r in records
            if (
                len(r["gradient_windows"]) == 2
                if label == "both"
                else any(w["label"] == label for w in r["gradient_windows"])
            )
        ]
        if candidates:
            add(candidates[0])
    candidates = [
        r
        for r in records
        if r["permutation_start"] is not None and r["gradient_windows"]
    ]
    candidates.sort(
        key=lambda r: genes[r["gene_id"]]["end"] - genes[r["gene_id"]]["start"],
        reverse=True,
    )
    if candidates:
        add(candidates[0])
    random.Random(42).shuffle(candidates)
    for row in candidates:
        if len(chosen) >= count:
            break
        add(row)
    return list(chosen.values())

