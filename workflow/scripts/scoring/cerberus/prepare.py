"""Cerberus CRISPRi inputs: track categories, pair geometry and frozen shuffles.

Reproduces ``sp_AlphaGenome/scripts/prep/prepare_task14_cerberus.py``
(stages ``tracks`` and ``prepare``; job generation is replaced by
``workflow/rules/scoring.smk``).

Track categories (``build_track_config``): from the Cerberus human targets,
RNA tracks of the five cell types are annotated with ENCODE file and
experiment metadata (``fetch_track_metadata``; needs network access). For each
cell type and category (assay title, stranded or unstranded) the matching
tracks are grouped by experiment and then by file (library). Stranded members
keep ``{"+": [plus], "-": [minus]}``; unstranded members ``{".": [track]}``.
WTC11 has no unstranded total RNA track, so its unstranded category uses the
paired stranded files with both strands under ``"."`` (summed: strand-sum
proxy). Experiments whose libraries are fractionated, treated or genetically
modified are rejected. Permutation uses the last (unstranded) category.
The WTC11 permutation uses ENCSR450EXF. Its gradient retains both experiments.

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
from pathlib import Path

import pandas as pd

from ..annotation import Element, Gene
from ..geometry import choose_context_window, gradient_eligible, gradient_windows, window_center
from ..sequence import IndexedFasta
from ..shuffle import check_shuffle, dinucleotide_shuffle, sha256_text
from .reductions import LENGTH

CELLS = ["K562", "GM12878", "HCT116", "Jurkat", "WTC11"]
CATEGORIES = {
    "K562": [("polyA plus RNA-seq", True), ("total RNA-seq", True), ("polyA plus RNA-seq", False)],
    "GM12878": [("polyA plus RNA-seq", True), ("total RNA-seq", True), ("polyA plus RNA-seq", False)],
    "HCT116": [("total RNA-seq", True), ("polyA plus RNA-seq", False)],
    "Jurkat": [("polyA plus RNA-seq", False)],
    "WTC11": [("total RNA-seq", True), ("total RNA-seq", False)],
}
N_PERMUTATIONS = 10
PERMUTE_HALF = 1000
SEED = 42


def fetch_track_metadata(targets_path: Path, cache_dir: Path) -> pd.DataFrame:
    """Annotate Cerberus RNA targets with ENCODE metadata (network; cached)."""
    import urllib.request

    def fetch_json(path):
        request = urllib.request.Request(
            "https://www.encodeproject.org" + path.rstrip("/") + "/?format=json",
            headers={"Accept": "application/json"},
        )
        with urllib.request.urlopen(request, timeout=40) as response:
            return json.load(response)

    def cached(accession, path):
        target = cache_dir / f"{accession}.json"
        if target.exists():
            return json.loads(target.read_text())
        record = fetch_json(path)
        target.write_text(json.dumps(record, indent=2) + "\n")
        return record

    cache_dir.mkdir(parents=True, exist_ok=True)
    targets = pd.read_csv(targets_path, sep="\t", index_col=0)
    descriptions = {f"RNA:{c}": c for c in CELLS}
    descriptions["RNA:Jurkat, Clone E6-1"] = "Jurkat"
    selected = targets.loc[targets.assay.eq("rna") & targets.description.isin(descriptions)].copy()
    selected["cell"] = selected.description.map(descriptions)
    selected["file_accession"] = selected.identifier.str.rstrip("+-")
    files = {}
    for accession in sorted(set(selected.file_accession)):
        raw = cached(accession, f"/files/{accession}")
        files[accession] = {k: raw.get(k) for k in
                            ["accession", "dataset", "output_type", "biological_replicates",
                             "status", "assembly"]}
    experiments = {}
    for dataset in sorted({f["dataset"] for f in files.values()}):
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
        experiments[accession] = {
            "accession": raw.get("accession"),
            "assay_title": raw.get("assay_title"),
            "biosample_summary": raw.get("biosample_summary"),
            "libraries": libraries,
        }
    selected["experiment"] = [files[a]["dataset"].strip("/").split("/")[-1]
                              for a in selected.file_accession]
    selected["assay_title"] = [experiments[e]["assay_title"] for e in selected.experiment]
    selected["biosample_summary"] = [experiments[e]["biosample_summary"] for e in selected.experiment]
    selected["strand"] = [v[-1] if v[-1] in "+-" else "." for v in selected.identifier]
    (cache_dir / "experiments.json").write_text(json.dumps(experiments, indent=2) + "\n")
    return selected


def build_track_config(candidates: pd.DataFrame, experiments: dict[str, dict]):
    """Return ``(cells, track_indices, scales, selected_rows)``.

    ``candidates`` is indexed by Cerberus track index with columns ``cell``,
    ``assay_title``, ``strand``, ``experiment``, ``file_accession``,
    ``sum_stat`` and ``scale``; ``experiments`` maps an experiment accession
    to its ENCODE record with a ``libraries`` list.
    """
    cells = {}
    for cell, categories in CATEGORIES.items():
        groups = []
        for assay, stranded in categories:
            subset = candidates.loc[candidates.cell.eq(cell) & candidates.assay_title.eq(assay)]
            subset = subset.loc[subset.strand.ne(".") if stranded else subset.strand.eq(".")]
            proxy = False
            if subset.empty and cell == "WTC11" and not stranded:
                subset = candidates.loc[candidates.cell.eq(cell)
                                        & candidates.assay_title.eq(assay)
                                        & candidates.strand.ne(".")]
                proxy = True
            if subset.empty:
                raise ValueError(f"Unmatched assay: {cell} {assay} stranded={stranded}")
            members_by_experiment = []
            for experiment, rows in subset.groupby("experiment", sort=True):
                libraries = experiments[experiment]["libraries"]
                if any(lib["fraction"] or lib["treatments"] or lib["modifications"]
                       for lib in libraries):
                    raise ValueError(f"Non-whole-cell/perturbed library requires review: {experiment}")
                members = []
                for accession, lib in rows.groupby("file_accession", sort=True):
                    if stranded or proxy:
                        plus = lib.index[lib.strand.eq("+")].tolist()
                        minus = lib.index[lib.strand.eq("-")].tolist()
                        if len(plus) != 1 or len(minus) != 1:
                            raise ValueError(f"Unpaired library: {accession}")
                        members.append({".": plus + minus} if proxy else {"+": plus, "-": minus})
                    else:
                        if len(lib) != 1:
                            raise ValueError(f"Ambiguous unstranded library: {accession}")
                        members.append({".": lib.index.tolist()})
                members_by_experiment.append({"experiment": experiment, "members": members})
            groups.append({"assay": assay, "stranded": stranded, "strand_sum_proxy": proxy,
                           "experiments": members_by_experiment})
        permutation = groups[-1]
        if cell == "WTC11":
            experiments_used = [e for e in permutation["experiments"] if e["experiment"] == "ENCSR450EXF"]
            if len(experiments_used) != 1:
                raise ValueError("WTC11 permutation requires ENCSR450EXF")
            permutation = dict(permutation, experiments=experiments_used)
        cells[cell] = {"gradient_groups": groups, "permutation_groups": [permutation]}
    used = sorted({i for c in cells.values() for g in c["gradient_groups"]
                   for e in g["experiments"] for m in e["members"]
                   for indices in m.values() for i in indices})
    chosen = candidates.loc[used]
    if not chosen.sum_stat.eq("sum_sqrt").all():
        raise ValueError("Unexpected selected RNA transform")
    return cells, used, chosen.scale.astype(float).tolist(), chosen


def pair_id(cohort: str, chrom: str, start: int, end: int, gene_id: str) -> str:
    return f"{cohort}|{chrom}:{start}-{end}|{gene_id}"


def prepare_cohort(
    cohort: str,
    pairs: pd.DataFrame,
    genes: dict[str, Gene],
    fasta: IndexedFasta,
    length: int = LENGTH,
) -> tuple[list[dict], list[dict]]:
    """Return ``(rows, mutants)`` for one cohort (input order preserved)."""
    cell = cohort.split("_", 1)[1]
    sizes = fasta.chrom_sizes()
    rng = random.Random(SEED)
    rows, mutants = [], []
    for raw in pairs.to_dict("records"):
        gene_id = str(raw["gene_id"]).split(".")[0]
        row = dict(cohort=cohort, cell=cell, gene_id=gene_id, chrom=raw["element_chr"],
                   start=int(raw["element_start"]), end=int(raw["element_end"]),
                   name=raw["name"], gene_symbol=raw["measuredGeneSymbol"])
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


def select_pilot(records, genes, count):
    """Pilot subset (32 primary K562 pairs, 8 per held-out cohort); ``genes`` is
    the ``genes.json`` mapping."""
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

