"""Cerberus user cohorts: section validation, category rule, lister, pilot and rules (CPU).

The shipped ENCODE RNA track table is checked against the manuscript candidate
rows; no test uses the network, a GPU or model weights.
"""

from __future__ import annotations

import json
import os
import random
import shlex
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

from scoring import cohorts
from scoring.cerberus.prepare import (
    MANUSCRIPT_CELLS,
    PILOT_SIZE,
    TRACK_TABLE_COLUMNS,
    CategoryError,
    build_cohort_cell,
    build_track_config,
    category_rule,
    load_track_table,
    pilot_size,
    select_pilot,
)

REPO = Path(__file__).resolve().parents[2]
REFERENCE = REPO / "resources/reference/scoring"
SCRIPTS = REPO / "workflow/scripts/scoring"
SCORE = "<ROOT>/results/predictions/scoring"


# --- synthetic track tables -----------------------------------------------------------


def track_rows(specs, start=100):
    """Rows for ``(experiment, assay, kind)``; kind 'stranded' gives a +/- file pair."""
    rows, index = [], start
    for n, spec in enumerate(specs):
        experiment, assay, kind = spec[:3]
        extra = spec[3] if len(spec) > 3 else {}
        accession = f"ENCFF{n:03d}AAA"
        strands = ["+", "-"] if kind == "stranded" else ["."]
        for strand in strands:
            pair = index + (1 if strand == "+" else -1 if strand == "-" else 0)
            row = dict(track_index=index, identifier=accession + ("" if strand == "." else strand),
                       strand_pair=pair, scale=0.3, sum_stat="sum_sqrt", description="RNA:toy",
                       strand=strand, file_accession=accession, file_status="released",
                       experiment=experiment, experiment_status="released", assay_title=assay,
                       biosample_summary="Homo sapiens toy", biosample_term_id="CL:0000001",
                       biosample_term_name="toy", biosample_classification="cell line",
                       library_strand_specificity="reverse" if kind == "stranded" else "unstranded",
                       fractionated=False, treated=False, modified=False)
            row.update(extra)
            rows.append(row)
            index += 1
    return pd.DataFrame(rows).set_index("track_index")[TRACK_TABLE_COLUMNS]


POLYA, TOTAL = "polyA plus RNA-seq", "total RNA-seq"
K562_LIKE = [("ENCSR000AAA", TOTAL, "stranded"), ("ENCSR000AAB", POLYA, "stranded"),
             ("ENCSR000AAC", POLYA, "unstranded"), ("ENCSR000AAD", POLYA, "unstranded")]
WTC11_LIKE = [("ENCSR000AAA", TOTAL, "stranded"), ("ENCSR000AAB", TOTAL, "stranded")]


def experiments_of(group):
    return [e["experiment"] for e in group["experiments"]]


# --- section validation ---------------------------------------------------------------


def cerberus_cohort(methods=("cerberus_permutation", "cerberus_gradient"), **section):
    body = {"pairs": "pairs.tsv", "cell_type": "toy", "methods": list(methods),
            "cerberus": section or {"description": "RNA:K562"}}
    return {"version": 1, "cohorts": {"toy": body}}


def test_cerberus_section_parses():
    parsed = cohorts.validate(cerberus_cohort(
        description="RNA:WTC11", experiments=["ENCSR450EXF", "ENCSR673UKZ"],
        permutation_experiments=["ENCSR450EXF"],
        gradient_categories=[{"assay_title": TOTAL, "tracks": "gene_strand"},
                             {"assay_title": TOTAL, "tracks": "strand_sum"}],
        permutation_category={"assay_title": TOTAL, "tracks": "strand_sum"}))["toy"]
    assert parsed.runs("cerberus") == ["permutation", "gradient"]
    assert parsed.cerberus == cohorts.CerberusSettings(
        "RNA:WTC11", ("ENCSR450EXF", "ENCSR673UKZ"), ("ENCSR450EXF",),
        ((TOTAL, "gene_strand"), (TOTAL, "strand_sum")), (TOTAL, "strand_sum"))
    assert parsed.cerberus.as_dict() == {
        "description": "RNA:WTC11", "experiments": ["ENCSR450EXF", "ENCSR673UKZ"],
        "permutation_experiments": ["ENCSR450EXF"],
        "gradient_categories": [{"assay_title": TOTAL, "tracks": "gene_strand"},
                                {"assay_title": TOTAL, "tracks": "strand_sum"}],
        "permutation_category": {"assay_title": TOTAL, "tracks": "strand_sum"}}
    only = cohorts.validate(cerberus_cohort(methods=["cerberus_gradient"], experiments=["ENCSR000AEL"]))
    assert only["toy"].cerberus == cohorts.CerberusSettings(experiments=("ENCSR000AEL",))


@pytest.mark.parametrize("section, message", [
    ({"colour": "red"}, "unknown keys ['colour']"),
    ({"permutation_experiments": ["ENCSR450EXF"]}, "needs 'description'"),
    ({"description": "CAGE:K562"}, "not a Cerberus RNA target description"),
    ({"description": ""}, "non-empty string"),
    ({"experiments": ["ENCFF470BSF"]}, "ENCODE experiment accessions"),
    ({"experiments": []}, "ENCODE experiment accessions"),
    ({"experiments": ["ENCSR450EXF", "ENCSR450EXF"]}, "duplicate"),
    ({"experiments": ["ENCSR673UKZ"], "permutation_experiments": ["ENCSR450EXF"]}, "among its experiments"),
    ({"description": "RNA:K562", "gradient_categories": []}, "non-empty list"),
    ({"description": "RNA:K562", "gradient_categories": [{"assay_title": TOTAL, "tracks": "plus"}]},
     "tracks must be one of"),
    ({"description": "RNA:K562", "gradient_categories": [{"assay_title": TOTAL}]}, "missing required keys"),
    ({"description": "RNA:K562", "gradient_categories": [{"assay_title": TOTAL, "tracks": "unstranded"}] * 2},
     "duplicates"),
    ({"description": "RNA:K562", "permutation_category": "unstranded"}, "must be a mapping"),
])
def test_invalid_cerberus_sections(section, message):
    with pytest.raises(cohorts.CohortConfigError) as error:
        cohorts.validate(cerberus_cohort(**section))
    assert message in str(error.value)


def test_cerberus_section_and_methods_must_agree():
    data = cerberus_cohort()
    data["cohorts"]["toy"]["methods"] = ["ag1_gradient"]
    data["cohorts"]["toy"]["ag1"] = {"ontology_curie": "EFO:0002067"}
    with pytest.raises(cohorts.CohortConfigError, match="no cerberus_\\* method requested"):
        cohorts.validate(data)
    data = cerberus_cohort()
    del data["cohorts"]["toy"]["cerberus"]
    with pytest.raises(cohorts.CohortConfigError, match="need an 'cerberus' section"):
        cohorts.validate(data)


# --- category rule --------------------------------------------------------------------


def test_rule_with_unstranded_tracks():
    table = track_rows(K562_LIKE)
    assert category_rule(table) == (
        [(POLYA, "gene_strand"), (TOTAL, "gene_strand"), (POLYA, "unstranded")], (POLYA, "unstranded"))
    cell = build_cohort_cell(table, {"description": "RNA:toy"})
    assert [(g["assay"], g["stranded"], g["strand_sum_proxy"]) for g in cell["gradient_groups"]] == [
        (POLYA, True, False), (TOTAL, True, False), (POLYA, False, False)]
    assert cell["permutation_groups"] == [cell["gradient_groups"][-1]]
    assert cell["permutation_groups"][0]["experiments"] == [
        {"experiment": "ENCSR000AAC", "members": [{".": [104]}]},
        {"experiment": "ENCSR000AAD", "members": [{".": [105]}]}]
    assert cell["gradient_groups"][1]["experiments"][0]["members"] == [{"+": [100], "-": [101]}]
    assert cell["track_indices"] == [100, 101, 102, 103, 104, 105] and cell["scales"] == [0.3] * 6
    assert (cell["gradient_rule"], cell["permutation_rule"]) == ("manuscript", "manuscript")


def test_rule_without_unstranded_tracks_sums_strands():
    table = track_rows(WTC11_LIKE)
    assert category_rule(table) == ([(TOTAL, "gene_strand"), (TOTAL, "strand_sum")], (TOTAL, "strand_sum"))
    cell = build_cohort_cell(table, {"description": "RNA:toy", "permutation_experiments": ["ENCSR000AAA"]})
    proxy = cell["gradient_groups"][-1]
    assert (proxy["stranded"], proxy["strand_sum_proxy"]) == (False, True)
    assert proxy["experiments"][1]["members"] == [{".": [102, 103]}]
    assert cell["permutation_groups"] == [dict(proxy, experiments=proxy["experiments"][:1])]


@pytest.mark.parametrize("specs, reason", [
    ([("ENCSR000AAA", TOTAL, "unstranded"), ("ENCSR000AAB", POLYA, "unstranded")],
     "unstranded tracks in several assays"),
    ([("ENCSR000AAA", TOTAL, "stranded"), ("ENCSR000AAB", POLYA, "stranded")],
     "no unstranded track and stranded tracks in several assays"),
])
def test_ambiguous_rule_lists_candidates(specs, reason):
    table = track_rows(specs)
    with pytest.raises(CategoryError) as error:
        build_cohort_cell(table, {"description": "RNA:toy"})
    message = str(error.value)
    assert reason in message and "Candidate tracks" in message
    assert "ENCSR000AAA" in message and "ENCSR000AAB" in message


def test_explicit_categories_override_the_rule():
    table = track_rows([("ENCSR000AAA", TOTAL, "stranded"), ("ENCSR000AAB", POLYA, "stranded")])
    settings = {"description": "RNA:toy",
                "gradient_categories": [{"assay_title": TOTAL, "tracks": "gene_strand"},
                                        {"assay_title": POLYA, "tracks": "strand_sum"}],
                "permutation_category": {"assay_title": POLYA, "tracks": "strand_sum"}}
    cell = build_cohort_cell(table, settings)
    assert cell["gradient_categories"] == [[TOTAL, "gene_strand"], [POLYA, "strand_sum"]]
    assert cell["permutation_groups"][0]["experiments"] == [
        {"experiment": "ENCSR000AAB", "members": [{".": [102, 103]}]}]
    assert (cell["gradient_rule"], cell["permutation_rule"]) == ("user", "user")
    with pytest.raises(CategoryError, match="Unmatched assay"):
        build_cohort_cell(table, dict(settings, permutation_category={"assay_title": TOTAL,
                                                                      "tracks": "unstranded"}))
    with pytest.raises(CategoryError, match="not in the permutation category"):
        build_cohort_cell(table, dict(settings, permutation_experiments=["ENCSR000AAA"]))


def test_perturbed_and_unpaired_libraries_are_rejected():
    specs = K562_LIKE + [("ENCSR000AAE", POLYA, "unstranded", {"treated": True})]
    table = track_rows(specs)
    with pytest.raises(CategoryError, match="ENCSR000AAE has fractionated, treated or modified"):
        build_cohort_cell(table, {"description": "RNA:toy"})
    keep = ["ENCSR000AAA", "ENCSR000AAB", "ENCSR000AAC", "ENCSR000AAD"]
    cell = build_cohort_cell(table, {"description": "RNA:toy", "experiments": keep})
    assert experiments_of(cell["permutation_groups"][0]) == ["ENCSR000AAC", "ENCSR000AAD"]
    unpaired = track_rows(WTC11_LIKE).drop(index=101)
    with pytest.raises(CategoryError, match="Unpaired library"):
        build_cohort_cell(unpaired, {"description": "RNA:toy"})


def test_description_must_name_one_released_biosample():
    mixed = track_rows([("ENCSR000AAA", TOTAL, "stranded"),
                        ("ENCSR000AAB", TOTAL, "stranded",
                         {"biosample_classification": "in vitro differentiated cells"})])
    with pytest.raises(CategoryError, match="several biosamples share this description"):
        build_cohort_cell(mixed, {"description": "RNA:toy"})
    cell = build_cohort_cell(mixed, {"description": "RNA:toy", "experiments": ["ENCSR000AAA"]})
    assert experiments_of(cell["permutation_groups"][0]) == ["ENCSR000AAA"]
    revoked = track_rows([("ENCSR000AAA", TOTAL, "stranded"),
                          ("ENCSR000AAB", TOTAL, "stranded", {"file_status": "revoked"})])
    with pytest.raises(CategoryError, match="not released"):
        build_cohort_cell(revoked, {"description": "RNA:toy"})
    with pytest.raises(CategoryError, match="no Cerberus ENCODE RNA tracks"):
        build_cohort_cell(revoked, {"description": "RNA:other"})
    with pytest.raises(CategoryError, match=r"experiments \['ENCSR999ZZZ'\]"):
        build_cohort_cell(revoked, {"experiments": ["ENCSR999ZZZ"]})


# --- shipped track table --------------------------------------------------------------


@pytest.fixture(scope="module")
def shipped():
    return load_track_table(REFERENCE / "cerberus_rna_tracks.tsv")


def manuscript_candidates():
    return pd.read_csv(REFERENCE / "cerberus_candidate_tracks.tsv", sep="\t", index_col=0)


def test_shipped_table_reproduces_manuscript_candidates(shipped):
    candidates = manuscript_candidates()
    experiments = json.loads((REFERENCE / "cerberus_experiments.json").read_text())
    columns = ["identifier", "strand_pair", "scale", "sum_stat", "description", "file_accession",
               "experiment", "assay_title", "biosample_summary", "strand"]
    for cell, spec in MANUSCRIPT_CELLS.items():
        expected = candidates.loc[candidates.cell.eq(cell), columns]
        observed = shipped.loc[shipped.description.eq(spec["description"]), columns]
        pd.testing.assert_frame_equal(observed, expected, check_dtype=False, check_names=False)
        flags = shipped.loc[observed.index, ["fractionated", "treated", "modified"]]
        assert not flags.to_numpy().any(), cell
        for experiment in set(observed.experiment):
            libraries = experiments[experiment]["libraries"]
            assert not any(lib["fraction"] or lib["treatments"] or lib["modifications"]
                           for lib in libraries)
    assert list(shipped.columns) == TRACK_TABLE_COLUMNS
    assert shipped.identifier.str.startswith("ENCFF").all() and shipped.sum_stat.eq("sum_sqrt").all()
    provenance = json.loads((REFERENCE / "cerberus_rna_tracks.provenance.json").read_text())
    manifest = json.loads((REFERENCE / "cerberus_download_manifest.json").read_text())
    targets = {r["path"]: r["sha256"] for r in manifest["files"]}["targets_human.txt"]
    assert provenance["source"]["targets_sha256"] == targets
    assert provenance["output"]["rows"] == len(shipped)


def test_rule_reproduces_manuscript_categories(shipped):
    """The rule gives the manuscript categories; WTC11 needs its explicit settings."""
    cells, tracks, scales, _ = build_track_config(
        manuscript_candidates(), json.loads((REFERENCE / "cerberus_experiments.json").read_text()))
    for cell, spec in MANUSCRIPT_CELLS.items():
        rows = shipped.loc[shipped.description.eq(spec["description"])]
        gradient, permutation = category_rule(rows)
        assert gradient == spec["gradient"] and permutation == spec["gradient"][-1], cell
        settings = {"description": spec["description"]}
        if spec["permutation_experiments"]:
            settings["experiments"] = sorted(set(rows.experiment))
            settings["permutation_experiments"] = spec["permutation_experiments"]
        selection = build_cohort_cell(shipped, settings)
        assert selection["gradient_groups"] == cells[cell]["gradient_groups"], cell
        assert selection["permutation_groups"] == cells[cell]["permutation_groups"], cell
        assert set(selection["track_indices"]) <= set(tracks)
    assert scales == [0.3] * len(tracks)


# Research Task 16 selections for new biosamples (planning doc and its
# cerberus_cells.json): settings -> (assay, experiments, tracks).
TASK16 = [
    ({"description": "RNA:smooth muscle cell of the coronary artery female adult (53 years) and "
                     "male adult (55 years)"}, TOTAL, ["ENCSR000AAG"], [3107, 3108]),
    ({"description": "RNA:endothelial cell of coronary artery female adult (41 years) and male "
                     "adult (77 years)"}, TOTAL, ["ENCSR000AAF"], [3105, 3106]),
    ({"description": "RNA:mesodermal cell originated from HUES64"}, POLYA,
     ["ENCSR433GXV", "ENCSR500UOD"], [3843, 3844, 3929, 3930]),
    ({"description": "RNA:endothelial cell"}, TOTAL, ["ENCSR429EGC"], [3837, 3838]),
    ({"description": "RNA:astrocyte", "experiments": ["ENCSR233IJT"]}, TOTAL, ["ENCSR233IJT"],
     [3610, 3611]),
]


@pytest.mark.parametrize("settings, assay, experiments, tracks", TASK16)
def test_rule_reproduces_task16_selections(shipped, settings, assay, experiments, tracks):
    cell = build_cohort_cell(shipped, settings)
    assert cell["gradient_categories"] == [[assay, "gene_strand"], [assay, "strand_sum"]]
    assert cell["permutation_groups"] == [cell["gradient_groups"][1]]
    assert experiments_of(cell["permutation_groups"][0]) == experiments
    assert cell["track_indices"] == tracks


def test_astrocyte_description_alone_is_ambiguous(shipped):
    """Task 16 excluded the PGP1-derived ENCSR129VBC; the code asks instead of choosing."""
    with pytest.raises(CategoryError, match="several biosamples") as error:
        build_cohort_cell(shipped, {"description": "RNA:astrocyte"})
    assert "ENCSR129VBC" in str(error.value) and "ENCSR233IJT" in str(error.value)
    with pytest.raises(CategoryError, match="not released"):
        build_cohort_cell(shipped, {"description": "RNA:WTC11"})


# --- lister ---------------------------------------------------------------------------


def run_lister(tmp_path, table, *arguments):
    path = tmp_path / "tracks table.tsv"
    table.to_csv(path, sep="\t")
    command = [sys.executable, str(SCRIPTS / "select_tracks.py"), "--model", "cerberus",
               "--metadata", str(path), "--output", str(tmp_path / "out/tracks.tsv"), *arguments]
    return subprocess.run(command, capture_output=True, text=True), tmp_path / "out"


def test_lister_writes_tracks_and_cell_config(tmp_path):
    other = track_rows([("ENCSR000ZZZ", POLYA, "unstranded", {"description": "RNA:other"})], start=200)
    table = pd.concat([track_rows(WTC11_LIKE), other])
    result, out = run_lister(tmp_path, table, "--description", "RNA:toy", "--permutation-experiments",
                             "ENCSR000AAA", "--methods", "permutation,gradient",
                             "--cell-type", "toy cell", "--cell-output", str(tmp_path / "out/cell.json"))
    assert result.returncode == 0, result.stderr
    listed = pd.read_csv(out / "tracks.tsv", sep="\t", keep_default_na=False)
    assert listed.track_index.tolist() == [100, 101, 102, 103]
    assert listed.gradient_categories.tolist() == [f"{TOTAL}/gene_strand;{TOTAL}/strand_sum"] * 4
    assert listed.permutation_category.tolist() == [f"{TOTAL}/strand_sum"] * 2 + [""] * 2
    cell = json.loads((out / "cell.json").read_text())
    assert cell["cell"] == "toy cell" and cell["track_indices"] == [100, 101, 102, 103]
    assert cell["settings"] == {"description": "RNA:toy", "permutation_experiments": ["ENCSR000AAA"]}
    assert json.loads((out / "provenance.json").read_text())["parameters"]["model"] == "cerberus"


def test_lister_lists_ambiguous_biosamples_and_fails_for_methods(tmp_path):
    table = track_rows([("ENCSR000AAA", TOTAL, "stranded"), ("ENCSR000AAB", POLYA, "stranded")])
    result, out = run_lister(tmp_path, table, "--description", "RNA:toy")
    assert result.returncode == 0, result.stderr
    listed = pd.read_csv(out / "tracks.tsv", sep="\t", keep_default_na=False)
    assert len(listed) == 4 and set(listed.gradient_categories) == {""}
    result, _ = run_lister(tmp_path, table, "--description", "RNA:toy", "--methods", "permutation")
    assert result.returncode != 0
    assert "ambiguous" in result.stderr and "ENCSR000AAB" in result.stderr


# --- pilot ----------------------------------------------------------------------------


def toy_records(n=40):
    rng = random.Random(0)
    genes, records = {}, []
    for i in range(n):
        gene_id = f"ENSG{i % 7:02d}"
        genes[gene_id] = {"start": 1000 * (i % 7), "end": 1000 * (i % 7) + 500 * (i % 7 + 1),
                          "strand": "+-"[i % 2], "chrom": "chr1"}
        status = "missing_annotation" if i == 5 else "ok"
        windows = [] if i in (3, 5) else [{"label": "center", "start": 0}] if i % 3 else [
            {"label": "upstream", "start": 0}, {"label": "downstream", "start": 10}]
        records.append({"pair_id": f"toy|chr1:{i}-{i + 1}|{gene_id}", "gene_id": gene_id,
                        "annotation_status": status, "gradient_windows": windows,
                        "permutation_start": None if i in (2, 5) or rng.random() < 0.1 else 0})
    return records, genes


def test_user_cohort_pilot_selection():
    records, genes = toy_records()
    pilot = select_pilot(records, genes, PILOT_SIZE)
    ids = [r["pair_id"] for r in pilot]
    assert len(ids) == PILOT_SIZE == len(set(ids))
    assert ids == [r["pair_id"] for r in select_pilot(records, genes, PILOT_SIZE)]
    assert any(r["annotation_status"] != "ok" for r in pilot)
    assert any(r["permutation_start"] is None for r in pilot)
    assert {genes[r["gene_id"]]["strand"] for r in pilot if r["gradient_windows"]} == {"+", "-"}
    assert any(len(r["gradient_windows"]) == 2 for r in pilot)
    assert len(select_pilot(records[:3], genes, PILOT_SIZE)) <= 3
    assert (pilot_size("primary_K562"), pilot_size("heldout_WTC11"), pilot_size("my_screen")) == (32, 8, 8)


# --- Snakemake rules ------------------------------------------------------------------


def toy_cerberus_cohorts(root: Path) -> dict:
    (root / "user pairs.tsv").write_text("")
    both = {"pairs": str(root / "user pairs.tsv"), "cell_type": "WTC11 screen",
            "methods": ["cerberus_permutation", "cerberus_gradient"],
            "cerberus": {"description": "RNA:WTC11", "experiments": ["ENCSR450EXF", "ENCSR673UKZ"],
                         "permutation_experiments": ["ENCSR450EXF"]}}
    gradient = {"pairs": str(root / "user pairs.tsv"), "cell_type": "K562",
                "methods": ["ag1_gradient", "cerberus_gradient"],
                "ag1": {"ontology_curie": "EFO:0002067"}, "cerberus": {"description": "RNA:K562"}}
    return {"version": 1, "cohorts": {"toy_wtc11": both, "toy_k562": gradient}}


def write_cohorts(root: Path, data: dict) -> Path:
    path = root / "my cohorts.yaml"
    path.write_text(yaml.safe_dump(data))
    return path


def by_output(jobs):
    return {job.get("output", job["rule"]): job for job in jobs}


def test_cerberus_cohort_rule_rendering(render_scoring):
    root = render_scoring.root
    path = write_cohorts(root, toy_cerberus_cohorts(root))
    jobs, _ = render_scoring(["inference_cohorts"], {"scoring": {"cohorts": str(path)}})
    rules = sorted(job["rule"] for job in jobs)
    assert rules == sorted(
        ["inference_cohort_alphagenome_gradient", "inference_cohorts",
         *["scoring_prepare_cohort_pairs", "scoring_prepare_cohort_cerberus_tracks",
           "scoring_prepare_cohort_cerberus", "inference_cohort_cerberus_pilot"] * 2,
         *["inference_cohort_cerberus_scores"] * 3, "scoring_prepare_cohort_tracks"])
    jobs = by_output(jobs)
    cohort = f"{SCORE}/cohorts/toy_wtc11/cerberus"
    tracks = [j for k, j in jobs.items() if k.startswith(f"{cohort}/tracks.tsv")][0]["shell"]
    settings = {"description": "RNA:WTC11", "experiments": ["ENCSR450EXF", "ENCSR673UKZ"],
                "permutation_experiments": ["ENCSR450EXF"]}
    assert "--cerberus-settings " + shlex.quote(json.dumps(settings, sort_keys=True)) in tracks
    assert "--cell-type 'WTC11 screen' --methods permutation,gradient" in tracks
    assert "--metadata <REPO>/resources/reference/scoring/cerberus_rna_tracks.tsv " in tracks
    prepare = shlex.split(jobs[f"{cohort}/prepared/run_config.json"]["shell"])
    assert prepare[prepare.index("--cohort") + 1] == f"toy_wtc11={SCORE}/cohorts/toy_wtc11/inputs/pairs.tsv"
    assert prepare[prepare.index("--cell-config") + 1] == f"{cohort}/cell.json"
    assert prepare.count("--checkpoint") == 8 and prepare[-1] == f"{cohort}/prepared"
    assert f"{SCORE}/cohorts/toy_k562/cerberus/inference/production/toy_k562/permutation/scores.tsv" \
        not in jobs
    for method in ("permutation", "gradient"):
        job = jobs[f"{cohort}/inference/production/toy_wtc11/{method}/scores.tsv"]
        assert job["resources"] == "gpu=1, runtime=240, mem_mb=65536, mem=65.54 GB, mem_mib=62500"
        assert job["shell"].endswith(f"--mode {method} --cohort toy_wtc11 --output '{cohort}/inference'")


def test_cerberus_cohort_commands_match_manuscript_commands(render_scoring):
    """Cohort Cerberus prepare/pilot/scores match the manuscript commands up to paths."""
    root = render_scoring.root
    path = write_cohorts(root, toy_cerberus_cohorts(root))
    jobs, _ = render_scoring(["inference_cohorts"], {"scoring": {"cohorts": str(path)}})
    jobs = by_output(jobs)
    expected = by_output(json.loads((REPO / "tests/expected/scoring/manuscript_scoring_jobs.json")
                                    .read_text())["jobs"])
    cohort = f"{SCORE}/cohorts/toy_wtc11/cerberus"

    def options(shell, drop):
        tokens = shlex.split(shell)
        return [t for i, t in enumerate(tokens) if t not in drop and tokens[i - 1] not in drop]

    common = {"--cohort", "--output-dir", "--output", "--config", "--candidate-tracks",
              "--experiments", "--cell-config", "--track-table"}
    manuscript = options(expected[f"{SCORE}/cerberus/prepared/run_config.json"]["shell"], common)
    user = options(jobs[f"{cohort}/prepared/run_config.json"]["shell"], common)
    assert user == manuscript
    pilot = shlex.split(jobs[f"{cohort}/inference/jobs/pilot/complete.json"]["shell"])
    reference = shlex.split(expected[f"{SCORE}/cerberus/inference/jobs/pilot/complete.json"]["shell"])
    replace = {f"{cohort}/prepared/run_config.json": f"{SCORE}/cerberus/prepared/run_config.json",
               f"{cohort}/inference": f"{SCORE}/cerberus/inference"}
    assert [replace.get(t, t) for t in pilot] == reference
    scores = shlex.split(jobs[f"{cohort}/inference/production/toy_wtc11/gradient/scores.tsv"]["shell"])
    reference = shlex.split(
        expected[f"{SCORE}/cerberus/inference/production/heldout_WTC11/gradient/scores.tsv"]["shell"])
    replace["toy_wtc11"] = "heldout_WTC11"
    assert [replace.get(t, t) for t in scores] == reference


def test_manuscript_preset_unchanged_with_cerberus_cohorts(render_scoring, check_manuscript_preset):
    root = render_scoring.root
    path = write_cohorts(root, toy_cerberus_cohorts(root))
    check_manuscript_preset({"scoring": {"cohorts": str(path)}})


def test_cerberus_command_replaces_the_interpreter(render_scoring):
    root = render_scoring.root
    path = write_cohorts(root, toy_cerberus_cohorts(root))
    local = render_scoring.write_config()
    software = yaml.safe_load(local.read_text())["software"]
    command = "apptainer exec --nv cerberus.sif venv/bin/python"
    jobs, _ = render_scoring(
        ["inference_cohorts", "inference_cerberus_pilot"],
        {"scoring": {"cohorts": str(path)}, "software": {**software, "cerberus_command": command}})
    cerberus = [j for j in jobs if "cerberus_score.py" in j.get("shell", "")]
    assert len(cerberus) == 6
    assert all(f"MKL_NUM_THREADS=1 {command} " in j["shell"] for j in cerberus)
    assert not [j for j in jobs if "INFERENCE_PYTHON" in j.get("shell", "") and "cerberus" in j["rule"]]
    alphagenome = [j for j in jobs if j["rule"] == "inference_cohort_alphagenome_gradient"]
    assert alphagenome and "INFERENCE_PYTHON" in alphagenome[0]["shell"]


# --- CPU preparation ------------------------------------------------------------------


def toy_genome(root: Path) -> tuple[Path, Path]:
    """A 2 Mb random chr1 with two genes and its GENCODE-style parquet."""
    rng = random.Random(1)
    sequence = "".join(rng.choice("ACGT") for _ in range(2_000_000))
    fasta = root / "toy.fa"
    lines = [sequence[i:i + 60] for i in range(0, len(sequence), 60)]
    fasta.write_text(">chr1\n" + "\n".join(lines) + "\n")
    (root / "toy.fa.fai").write_text(f"chr1\t{len(sequence)}\t6\t60\t61\n")
    rows = []
    for gene_id, name, start, end, strand in [("ENSG01.1", "GENEA", 900_000, 920_000, "+"),
                                              ("ENSG02.1", "GENEB", 1_050_000, 1_060_000, "-")]:
        rows.append(("chr1", "gene", start, end, strand, gene_id, name))
        rows.append(("chr1", "exon", start, start + 500, strand, gene_id, name))
        rows.append(("chr1", "exon", end - 500, end, strand, gene_id, name))
    columns = ["Chromosome", "Feature", "Start", "End", "Strand", "gene_id", "gene_name"]
    annotation = root / "annotation.parquet"
    pd.DataFrame(rows, columns=columns).to_parquet(annotation)
    return fasta, annotation


def test_cerberus_cohort_preparation_runs_on_cpu(tmp_path, snakemake_bin):
    """Real Snakemake run of scoring_prepare_cohorts for a Cerberus cohort."""
    root = tmp_path / "cerberus run"
    root.mkdir()
    fasta, annotation = toy_genome(root)
    pairs = pd.DataFrame({"chrom": ["chr1"] * 3, "chromStart": [950_000, 1_000_000, 1_100_000],
                          "chromEnd": [950_500, 1_000_400, 1_100_200],
                          "name": ["e1", "e2", "e3"],
                          "measuredGeneEnsemblId": ["ENSG01", "ENSG02", "ENSG02"]})
    pairs.to_csv(root / "pairs.tsv", sep="\t", index=False)
    data = {"version": 1, "cohorts": {"toy": {
        "pairs": str(root / "pairs.tsv"), "cell_type": "K562 screen",
        "methods": ["cerberus_permutation", "cerberus_gradient"],
        "cerberus": {"description": "RNA:K562"}}}}
    (root / "cohorts.yaml").write_text(yaml.safe_dump(data))
    manifest = json.loads((REFERENCE / "cerberus_download_manifest.json").read_text())
    for row in manifest["files"]:
        if row["path"].endswith("model_best.pth"):
            (root / "cerberus" / row["path"]).parent.mkdir(parents=True, exist_ok=True)
            (root / "cerberus" / row["path"]).write_text("")
    (root / "baskerville").mkdir()
    for name in ["seqnn.py", "dataset.py", "blocks.py", "layers.py"]:
        (root / "baskerville" / name).write_text(f"# {name}\n")
    local = {"results_dir": str(root / "results"), "data_dir": str(root / "data"),
             "software": {"python": sys.executable, "baskerville_src": str(root / "baskerville")},
             "reference": {"gencode_v46_annotation": str(annotation), "hg38_fasta": str(fasta)},
             "checkpoints": {"cerberus_dir": str(root / "cerberus")},
             "scoring": {"cohorts": str(root / "cohorts.yaml")}}
    (root / "local.yaml").write_text(yaml.safe_dump(local))
    env = os.environ | {"SMB_LOCAL_CONFIG": str(root / "local.yaml"), "OMP_NUM_THREADS": "1",
                        "PYTHONDONTWRITEBYTECODE": "1"}
    result = subprocess.run(
        [str(snakemake_bin), "-s", str(REPO / "workflow/Snakefile"), "-c1",
         "--directory", str(root / "workdir"), "scoring_prepare_cohorts"],
        cwd=REPO, env=env, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    out = root / "results/predictions/scoring/cohorts/toy/cerberus"
    config = json.loads((out / "prepared/run_config.json").read_text())
    k562 = MANUSCRIPT_CELLS["K562"]
    assert list(config["cells"]) == ["K562 screen"]
    cell = config["cells"]["K562 screen"]
    assert [(g["assay"], g["stranded"]) for g in cell["gradient_groups"]] == \
        [(a, kind == "gene_strand") for a, kind in k562["gradient"]]
    manuscript, _, _, _ = build_track_config(
        manuscript_candidates(), json.loads((REFERENCE / "cerberus_experiments.json").read_text()))
    assert cell == manuscript["K562"]
    assert config["cohorts"]["toy"]["cell"] == "K562 screen"
    assert (config["n_permutations"], config["permute_width"], config["seed"]) == (10, 2000, 42)
    assert config["input_length"] == 786432 and len(config["checkpoints"]) == 8
    assert set(config["scales"]) == {0.3}
    rows = json.loads((out / "prepared/toy.json").read_text())
    assert [r["cell"] for r in rows] == ["K562 screen"] * 3
    assert [r["gene_symbol"] for r in rows] == ["GENEA", "GENEB", "GENEB"]
    assert rows[0]["permutation_start"] is not None and rows[0]["gradient_windows"]
    pilot = json.loads((out / "prepared/toy_pilot.json").read_text())
    assert 1 <= len(pilot) <= 3
    listed = pd.read_csv(out / "tracks.tsv", sep="\t", keep_default_na=False)
    assert set(listed.track_index) == set(config["track_indices"])
