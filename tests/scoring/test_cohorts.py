"""User cohorts: configuration, track rule, generic pairs and rule rendering (CPU)."""

from __future__ import annotations

import json
import os
import shlex
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

from scoring import cohorts
from scoring.pairs import PairsError, prepare_generic_pairs, resolve_gene_symbols
from scoring.tracks import TrackInfo, TrackSelectionError, gradient_strands_served, permutation_rule

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow/scripts/scoring"


def cohort_file(**overrides):
    body = {"pairs": "pairs.tsv", "cell_type": "K562",
            "methods": ["ag1_permutation", "ag1_gradient"],
            "ag1": {"ontology_curie": "EFO:0002067"}}
    body.update(overrides)
    return {"version": 1, "cohorts": {"toy": body}}


def toy_annotation(path: Path) -> Path:
    rows = []
    genes = [("ENSG01.3", "GENEA", "chr1", 10_000, 20_000, "+"),
             ("ENSG02.1", "GENEB", "chr1", 50_000, 60_000, "-"),
             ("ENSG03.1", "DUP", "chr2", 10_000, 12_000, "+"),
             ("ENSG04.1", "DUP", "chr3", 10_000, 12_000, "+")]
    for gene_id, name, chrom, start, end, strand in genes:
        rows.append((chrom, "gene", start, end, strand, gene_id, name))
        rows.append((chrom, "exon", start, start + 500, strand, gene_id, name))
        rows.append((chrom, "exon", end - 500, end, strand, gene_id, name))
    columns = ["Chromosome", "Feature", "Start", "End", "Strand", "gene_id", "gene_name"]
    pd.DataFrame(rows, columns=columns).to_parquet(path)
    return path


def toy_metadata(path: Path) -> Path:
    rows = [  # (index, output_type, ontology, strand)
        (0, "rna_seq", "EFO:0002067", "+"), (1, "rna_seq", "EFO:0002067", "-"),
        (2, "rna_seq", "EFO:0002067", "."), (3, "cage", "EFO:0002067", "."),
        (4, "rna_seq", "CL:0000001", "+"), (5, "rna_seq", "CL:0000001", "+"),
        (6, "rna_seq", "CL:0000001", "-"),
        (7, "rna_seq", "UBERON:0000001", "."), (8, "rna_seq", "UBERON:0000001", "."),
        (9, "rna_seq", "CL:0000002", "+"),
    ]
    frame = pd.DataFrame(rows, columns=["track_index", "output_type", "ontology_curie", "strand"])
    frame["assay_title"] = "polyA plus RNA-seq"
    frame["biosample_name"] = "toy"
    frame.to_parquet(path)
    return path


def epcrispr(**extra):
    table = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr1"], "chromStart": [30_000, 31_000, 40_000],
        "chromEnd": [30_500, 31_400, 40_200], "name": ["e1|GENEA", "e2|GENEA", "e3|GENEB"],
        "measuredGeneSymbol": ["GENEA", "GENEA", "GENEB"],
        "measuredGeneEnsemblId": ["ENSG01.3", "ENSG01.3", "ENSG02.1"],
    })
    for key, value in extra.items():
        table[key] = value
    return table


# --- configuration -------------------------------------------------------------------


def test_example_cohort_file_is_valid():
    parsed = cohorts.load(REPO / "config/scoring/cohorts.example.yaml")
    cohort = parsed["example_k562"]
    assert cohort.methods == ("ag1_permutation", "ag1_gradient", "cerberus_permutation",
                              "cerberus_gradient")
    assert cohort.ag1 == cohorts.Ag1Settings("EFO:0002067", None, True)
    assert cohort.runs("ag1") == ["permutation", "gradient"]
    assert cohort.cerberus == cohorts.CerberusSettings(description="RNA:K562")
    assert cohort.runs("cerberus") == ["permutation", "gradient"]


def test_cohort_options_parse():
    data = cohort_file(methods=["ag1_gradient"],
                       ag1={"ontology_curie": "CL:0000001", "gradient_nan_out_of_context": False})
    assert cohorts.validate(data)["toy"].ag1 == cohorts.Ag1Settings("CL:0000001", None, False)
    data = cohort_file(methods=["ag1_permutation"],
                       ag1={"ontology_curie": "CL:0000001", "permutation_tracks": [4, 6]})
    assert cohorts.validate(data)["toy"].ag1.permutation_tracks == (4, 6)


@pytest.mark.parametrize("data, message", [
    ({"cohorts": {}}, "missing required keys ['version']"),
    ({"version": 2, "cohorts": {"a": {}}}, "version must be 1"),
    ({"version": 1, "cohorts": {}}, "non-empty mapping"),
    ({"version": 1, "cohorts": {"a": {}}, "extra": 1}, "unknown keys ['extra']"),
    ({"version": 1, "cohorts": {"bad/name": {}}}, "names use letters"),
    (cohort_file(colour="red"), "unknown keys ['colour']"),
    (cohort_file(pairs=None), "pairs must be a non-empty string"),
    (cohort_file(cell_type="K562 "), "edge whitespace"),
    (cohort_file(methods=[]), "non-empty list"),
    (cohort_file(methods=["ag1_cage"]), "unknown ['ag1_cage']"),
    (cohort_file(methods=["ag1_gradient", "ag1_gradient"]), "duplicates"),
    (cohort_file(ag1=None), "must be a mapping"),
    (cohort_file(ag1={}), "missing required keys ['ontology_curie']"),
    (cohort_file(ag1={"ontology_curie": "K562"}), "is not a CURIE"),
    (cohort_file(ag1={"ontology_curie": "EFO:0002067", "proxy": "x"}), "unknown keys ['proxy']"),
    (cohort_file(ag1={"ontology_curie": "EFO:0002067", "permutation_tracks": []}), "non-empty list"),
    (cohort_file(ag1={"ontology_curie": "EFO:0002067", "permutation_tracks": [1, 1]}), "duplicate"),
    (cohort_file(ag1={"ontology_curie": "EFO:0002067", "permutation_tracks": [True]}), "track indices"),
    (cohort_file(methods=["ag1_gradient"], ag1={"ontology_curie": "EFO:0002067", "permutation_tracks": [1]}),
     "ag1_permutation is not requested"),
    (cohort_file(methods=["ag1_permutation"],
                 ag1={"ontology_curie": "EFO:0002067", "gradient_nan_out_of_context": True}),
     "ag1_gradient is not requested"),
    (cohort_file(ag1={"ontology_curie": "EFO:0002067", "gradient_nan_out_of_context": "yes"}), "true or false"),
    (cohort_file(cerberus={"description": "RNA:K562"}), "no cerberus_* method requested"),
    (cohort_file(ag2={"arms": ["proxy_rna"], "condition": "EFO:0002067"}),
     "'ag2' section given but no ag2_* method requested"),
    (cohort_file(methods=["ag1_gradient", "ag2_permutation"]), "methods ['ag2_permutation'] need an 'ag2' section"),
])
def test_invalid_cohort_files(data, message):
    with pytest.raises(cohorts.CohortConfigError, match=None) as error:
        cohorts.validate(data)
    assert message in str(error.value)


def test_missing_model_section_and_unused_section():
    data = cohort_file()
    del data["cohorts"]["toy"]["ag1"]
    with pytest.raises(cohorts.CohortConfigError, match="need an 'ag1' section"):
        cohorts.validate(data)


def test_duplicate_yaml_keys_are_rejected(tmp_path):
    path = tmp_path / "cohorts.yaml"
    path.write_text("version: 1\ncohorts:\n  a: {pairs: x, cell_type: K562, methods: [ag1_gradient],"
                    " ag1: {ontology_curie: 'EFO:1'}}\n  a: {pairs: y}\n")
    with pytest.raises(cohorts.CohortConfigError, match="Duplicate key 'a'"):
        cohorts.load(path)
    with pytest.raises(cohorts.CohortConfigError, match="not found"):
        cohorts.load(tmp_path / "absent.yaml")


# --- track rule -----------------------------------------------------------------------


def info(index, strand):
    return TrackInfo(index, strand, "polyA plus RNA-seq", "X:1")


def test_permutation_rule_reproduces_manuscript_and_strand_fallback():
    k562 = [info(119, "+"), info(120, "+"), info(390, "-"), info(391, "-"), info(571, ".")]
    assert permutation_rule(k562) == ([571], "single_unstranded")
    stranded = [info(5, "+"), info(4, "+"), info(6, "-")]
    assert permutation_rule(stranded) == ([4, 5, 6], "gene_strand")


@pytest.mark.parametrize("tracks, message", [
    ([info(7, "."), info(8, ".")], "Several unstranded"),
    ([info(9, "+")], "['-']-strand"),
    ([], "['+', '-']-strand"),
])
def test_permutation_rule_refuses_to_choose(tracks, message):
    with pytest.raises(TrackSelectionError) as error:
        permutation_rule(tracks)
    assert message in str(error.value)
    assert "explicitly" in str(error.value)


def test_gradient_strand_coverage():
    gradient_strands_served([info(7, "."), info(8, ".")])
    with pytest.raises(TrackSelectionError, match="-strand"):
        gradient_strands_served([info(9, "+")])


def run_select(tmp_path, *args):
    metadata = toy_metadata(tmp_path / "metadata.parquet")
    output = tmp_path / "out/tracks.tsv"
    command = [sys.executable, str(SCRIPTS / "select_tracks.py"), "--metadata", str(metadata),
               "--output", str(output), "--permutation-output", str(tmp_path / "out/perm.txt"), *args]
    result = subprocess.run(command, capture_output=True, text=True,
                            env=os.environ | {"OMP_NUM_THREADS": "1"})
    return result, output


def test_select_tracks_lists_only_the_requested_ontology(tmp_path):
    result, output = run_select(tmp_path, "--ontology-curie", "EFO:0002067",
                                "--methods", "permutation,gradient")
    assert result.returncode == 0, result.stderr
    table = pd.read_csv(output, sep="\t")
    assert table["track_index"].tolist() == [0, 1, 2]  # CAGE and other ontologies excluded
    assert table["permutation_plus_strand_genes"].tolist() == [False, False, True]
    assert table["permutation_minus_strand_genes"].tolist() == [False, False, True]
    assert table["gradient_plus_strand_genes"].tolist() == [True, False, True]
    assert table["gradient_minus_strand_genes"].tolist() == [False, True, True]
    assert (tmp_path / "out/perm.txt").read_text() == "2\n"
    record = json.loads((tmp_path / "out/provenance.json").read_text())
    assert record["parameters"]["permutation_rule"] == "single_unstranded"


def test_select_tracks_gene_strand_and_override(tmp_path):
    result, output = run_select(tmp_path, "--ontology-curie", "CL:0000001", "--methods", "permutation")
    assert result.returncode == 0, result.stderr
    table = pd.read_csv(output, sep="\t")
    assert table["permutation_plus_strand_genes"].tolist() == [True, True, False]
    assert table["permutation_minus_strand_genes"].tolist() == [False, False, True]
    assert (tmp_path / "out/perm.txt").read_text() == "4,5,6\n"
    result, output = run_select(tmp_path, "--ontology-curie", "CL:0000001",
                                "--methods", "permutation", "--permutation-tracks", "4,6")
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "out/perm.txt").read_text() == "4,6\n"
    result, _ = run_select(tmp_path, "--ontology-curie", "CL:0000001",
                           "--methods", "permutation", "--permutation-tracks", "2")
    assert result.returncode != 0 and "not CL:0000001 RNA-seq tracks" in result.stderr


def test_select_tracks_ambiguous_ontology(tmp_path):
    result, _ = run_select(tmp_path, "--ontology-curie", "UBERON:0000001", "--methods", "permutation")
    assert result.returncode != 0
    assert "Several unstranded RNA-seq tracks [7, 8]" in result.stderr
    # Listing and gradient-only runs still succeed; permutation stays unselected.
    result, output = run_select(tmp_path, "--ontology-curie", "UBERON:0000001", "--methods", "gradient")
    assert result.returncode == 0, result.stderr
    table = pd.read_csv(output, sep="\t")
    assert not table["permutation_plus_strand_genes"].any()
    assert table["gradient_minus_strand_genes"].all()
    assert (tmp_path / "out/perm.txt").read_text() == "\n"
    result, _ = run_select(tmp_path, "--ontology-curie", "EFO:9999999")
    assert result.returncode != 0 and "No AG1 RNA-seq tracks for EFO:9999999" in result.stderr


# --- generic pairs --------------------------------------------------------------------


def test_symbol_resolution(tmp_path):
    annotation = toy_annotation(tmp_path / "annotation.parquet")
    ids, report = resolve_gene_symbols(pd.Series(["GENEB", "GENEA", "GENEB"]), annotation)
    assert ids.tolist() == ["ENSG02", "ENSG01", "ENSG02"]
    assert report == {"gene_source": "measuredGeneSymbol", "n_symbols": 2, "n_symbols_resolved": 2}
    with pytest.raises(PairsError) as error:
        resolve_gene_symbols(pd.Series(["GENEA", "DUP", "OLDNAME", "OTHER"]), annotation)
    text = str(error.value)
    assert "2 symbols absent from the annotation: OLDNAME, OTHER" in text
    assert "1 symbols name several genes: DUP -> ENSG03/ENSG04" in text
    with pytest.raises(PairsError, match="no measuredGeneSymbol"):
        resolve_gene_symbols(pd.Series(["GENEA", None]), annotation)


def test_generic_ensembl_table_without_labels(tmp_path):
    annotation = toy_annotation(tmp_path / "annotation.parquet")
    table = epcrispr(CellType="K562")
    pairs, report = prepare_generic_pairs(table, annotation, "K562")
    assert list(pairs.columns[: table.shape[1]]) == list(table.columns)
    assert pairs["gene_id"].tolist() == ["ENSG01", "ENSG01", "ENSG02"]
    assert pairs["element_id"].tolist() == table["name"].tolist()
    assert report["gene_source"] == "measuredGeneEnsemblId"
    assert report["genes_absent_from_annotation"] == 0 and report["elements"] == 3
    with pytest.raises(PairsError, match="differ from the cohort cell type 'HCT116'"):
        prepare_generic_pairs(table, annotation, "HCT116")


def test_generic_symbol_table(tmp_path):
    annotation = toy_annotation(tmp_path / "annotation.parquet")
    table = epcrispr().drop(columns="measuredGeneEnsemblId")
    pairs, report = prepare_generic_pairs(table, annotation)
    assert pairs["gene_id"].tolist() == ["ENSG01", "ENSG01", "ENSG02"]
    assert report["n_symbols_resolved"] == 2
    with pytest.raises(PairsError, match="needs --annotation"):
        prepare_generic_pairs(table)


def test_generic_scorer_table_and_errors(tmp_path):
    annotation = toy_annotation(tmp_path / "annotation.parquet")
    scorer = pd.DataFrame({"element_chr": ["chr1", "chr1"], "element_start": [30_000, 40_000],
                           "element_end": [30_500, 40_200], "element_id": ["a", "b"],
                           "gene_id": ["ENSG01.3", "ENSG99"], "label": [1, 0]})
    pairs, report = prepare_generic_pairs(scorer, annotation)
    assert report["input_format"] == "scorer" and report["n_gene_id_versions_stripped"] == 1
    assert report["genes_absent_from_annotation"] == 1 and report["rows_with_absent_genes"] == 1
    assert pairs["label"].tolist() == [1, 0]
    cases = [
        (scorer.drop(columns="gene_id"), "Partial scorer columns"),
        (pd.concat([scorer, scorer.iloc[[0]]]), "1 element-gene pairs occur more than once"),
        (scorer.assign(element_start=[30_000.5, 40_000]), "are not integers"),
        (scorer.assign(element_end=[29_000, 40_200]), "0 <= start <= end"),
        (scorer.assign(gene_id=[None, "ENSG01"]), "Missing values"),
        (scorer.assign(gene_id=["X1", "X2"]), "No gene ID is in"),
        (scorer.iloc[:0], "no rows"),
        (epcrispr().drop(columns=["measuredGeneEnsemblId", "measuredGeneSymbol"]),
         "Need measuredGeneEnsemblId or measuredGeneSymbol"),
        (epcrispr().drop(columns="chromEnd"), "Missing columns ['chromEnd']"),
    ]
    for table, message in cases:
        with pytest.raises(PairsError) as error:
            prepare_generic_pairs(table, annotation)
        assert message in str(error.value), (message, str(error.value))


def test_generic_cli_writes_pairs_and_provenance(tmp_path):
    annotation = toy_annotation(tmp_path / "annotation.parquet")
    source = tmp_path / "pairs.tsv"
    epcrispr().drop(columns="measuredGeneEnsemblId").to_csv(source, sep="\t", index=False)
    output = tmp_path / "out/pairs.tsv"
    command = [sys.executable, str(SCRIPTS / "prepare_crispri_pairs.py"), "--generic",
               "--benchmark", str(source), "--annotation", str(annotation), "--output", str(output)]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert pd.read_csv(output, sep="\t")["gene_id"].tolist() == ["ENSG01", "ENSG01", "ENSG02"]
    record = json.loads((tmp_path / "out/provenance.json").read_text())
    assert record["parameters"]["gene_source"] == "measuredGeneSymbol"
    bad = tmp_path / "bad.tsv"
    epcrispr(measuredGeneSymbol=["GENEA", "DUP", "GENEB"]).drop(
        columns="measuredGeneEnsemblId").to_csv(bad, sep="\t", index=False)
    result = subprocess.run(command[:4] + [str(bad)] + command[5:], capture_output=True, text=True)
    assert result.returncode != 0 and "DUP -> ENSG03/ENSG04" in result.stderr


# --- Snakemake rules ------------------------------------------------------------------


def write_cohorts(root: Path, data: dict) -> Path:
    path = root / "my cohorts.yaml"
    path.write_text(yaml.safe_dump(data))
    return path


def toy_cohorts(root: Path) -> dict:
    (root / "user pairs.tsv").write_text("")
    k562 = cohort_file(pairs=str(root / "user pairs.tsv"), cell_type="K562 CRISPRi")["cohorts"]["toy"]
    k562["ag1"]["permutation_tracks"] = [571]
    gradient_only = {"pairs": str(root / "user pairs.tsv"), "cell_type": "HCT116",
                     "methods": ["ag1_gradient"],
                     "ag1": {"ontology_curie": "EFO:0002824", "gradient_nan_out_of_context": False}}
    return {"version": 1, "cohorts": {"toy_k562": k562, "toy_hct116": gradient_only}}


def by_output(jobs):
    return {job.get("output", job["rule"]): job for job in jobs}


def test_toy_cohort_rule_rendering(render_scoring):
    root = render_scoring.root
    path = write_cohorts(root, toy_cohorts(root))
    jobs, _ = render_scoring(["inference_cohorts"], {"scoring": {"cohorts": str(path)}})
    rules = sorted(job["rule"] for job in jobs)
    assert rules == ["inference_cohort_alphagenome_gradient", "inference_cohort_alphagenome_gradient",
                     "inference_cohort_alphagenome_permutation", "inference_cohorts",
                     "scoring_prepare_cohort_pairs", "scoring_prepare_cohort_pairs",
                     "scoring_prepare_cohort_tracks", "scoring_prepare_cohort_tracks"]
    jobs = by_output(jobs)
    cohort = "<ROOT>/results/predictions/scoring/cohorts"
    prepare = jobs[f"{cohort}/toy_k562/inputs/pairs.tsv"]["shell"]
    assert "--generic --benchmark '<ROOT>/user pairs.tsv'" in prepare
    assert "--expect-cell-type 'K562 CRISPRi'" in prepare
    tracks = [j for k, j in jobs.items() if k.startswith(f"{cohort}/toy_k562/alphagenome/tracks.tsv")][0]
    assert "--ontology-curie EFO:0002067 --methods permutation,gradient --permutation-tracks 571" in tracks["shell"]
    hct = [j for k, j in jobs.items() if k.startswith(f"{cohort}/toy_hct116/alphagenome/tracks.tsv")][0]
    assert "--ontology-curie EFO:0002824 --methods gradient --output" in hct["shell"]
    assert f"{cohort}/toy_hct116/alphagenome/permutation/scores.tsv" not in jobs
    gradient = jobs[f"{cohort}/toy_hct116/alphagenome/gradient/scores.tsv"]["shell"]
    assert gradient.endswith("--dual-window --output "
                             f"'{cohort}/toy_hct116/alphagenome/gradient/scores.tsv'")
    assert jobs[f"{cohort}/toy_k562/alphagenome/gradient/scores.tsv"]["resources"] == \
        "gpu=1, runtime=240, mem_mb=65536, mem=65.54 GB, mem_mib=62500"


def test_cohort_commands_match_manuscript_commands(render_scoring):
    """A K562 cohort renders the manuscript primary commands up to its own paths."""
    root = render_scoring.root
    path = write_cohorts(root, toy_cohorts(root))
    jobs, _ = render_scoring(["inference_cohorts"], {"scoring": {"cohorts": str(path)}})
    jobs = by_output(jobs)
    expected = by_output(json.loads((REPO / "tests/expected/scoring/manuscript_scoring_jobs.json")
                                    .read_text())["jobs"])
    score = "<ROOT>/results/predictions/scoring"
    for method in ("permutation", "gradient"):
        cohort = shlex.split(jobs[f"{score}/cohorts/toy_k562/alphagenome/{method}/scores.tsv"]["shell"])
        manuscript = shlex.split(expected[f"{score}/alphagenome/{method}/primary_K562/scores.tsv"]["shell"])
        replace = {f"{score}/cohorts/toy_k562/inputs/pairs.tsv": f"{score}/inputs/primary_K562.tsv",
                   f"{score}/cohorts/toy_k562/alphagenome/{method}/scores.tsv":
                       f"{score}/alphagenome/{method}/primary_K562/scores.tsv",
                   "K562 CRISPRi": "K562",
                   f"$(cat '{score}/cohorts/toy_k562/alphagenome/permutation_tracks.txt')": "571"}
        cohort = [replace.get(token, token) for token in cohort]
        if method == "gradient":  # cohort default NaN; the manuscript K562 primary route used 0.
            cohort.remove("--nan-out-of-context")
        assert cohort == manuscript, method


def test_manuscript_preset_unchanged_with_cohorts(render_scoring, check_manuscript_preset):
    root = render_scoring.root
    path = write_cohorts(root, toy_cohorts(root))
    check_manuscript_preset({"scoring": {"cohorts": str(path)}})


def test_cohort_targets_need_a_cohort_file(render_scoring):
    _, output = render_scoring(["inference_cohorts"], expect_failure=True)
    assert "No user cohorts: set scoring.cohorts" in output
    root = render_scoring.root
    bad = write_cohorts(root, cohort_file(ag1={"ontology_curie": "K562"}))
    _, output = render_scoring(["example"], {"scoring": {"cohorts": str(bad)}}, expect_failure=True)
    assert "is not a CURIE" in output
    _, output = render_scoring(["example"], {"scoring": {"cohort": str(bad)}}, expect_failure=True)
    assert "accepts only 'cohorts'" in output


def test_publication_targets_never_use_cohort_or_inference_outputs(render_scoring):
    from snakemake.api import OutputSettings, ResourceSettings, SnakemakeApi

    root = render_scoring.root
    path = write_cohorts(root, toy_cohorts(root))
    config_path = render_scoring.write_config({"scoring": {"cohorts": str(path)}})
    previous = os.environ.get("SMB_LOCAL_CONFIG")
    os.environ["SMB_LOCAL_CONFIG"] = str(config_path)
    try:
        with SnakemakeApi(OutputSettings(quiet=True)) as api:
            workflow = api.workflow(resource_settings=ResourceSettings(),
                                    snakefile=REPO / "workflow/Snakefile", workdir=root / "workdir")
            rules = workflow._workflow._rules
            producers = [r for name, r in rules.items() if name.startswith("inference_")]
            control = root / "results/predictions/scoring/cohorts/toy_k562/alphagenome/gradient/scores.tsv"
            assert rules["inference_cohort_alphagenome_gradient"].is_producer(str(control))
            for target in ("paper_statistics", "paper_figures", "deposited_statistics", "example"):
                files = [str(f) for f in rules[target].input]
                assert files, target
                cohort_root = str(root / "results/predictions/scoring")
                assert not [f for f in files if f.startswith(cohort_root)], target
                for rule in producers:
                    assert not [f for f in files if rule.is_producer(f)], (target, rule.name)
    finally:
        if previous is None:
            del os.environ["SMB_LOCAL_CONFIG"]
        else:
            os.environ["SMB_LOCAL_CONFIG"] = previous


def test_cohort_preparation_runs_on_cpu(tmp_path, snakemake_bin):
    """Real Snakemake run of scoring_prepare_cohorts on toy references."""
    root = tmp_path / "cohort run"
    root.mkdir()
    annotation = toy_annotation(root / "annotation.parquet")
    metadata = toy_metadata(root / "metadata.parquet")
    epcrispr().drop(columns="measuredGeneEnsemblId").to_csv(root / "pairs.tsv", sep="\t", index=False)
    data = cohort_file(pairs=str(root / "pairs.tsv"))
    (root / "cohorts.yaml").write_text(yaml.safe_dump(data))
    local = {"results_dir": str(root / "results"), "data_dir": str(root / "data"),
             "software": {"python": sys.executable},
             "reference": {"gencode_v46_annotation": str(annotation),
                           "alphagenome_track_metadata_human": str(metadata)},
             "scoring": {"cohorts": str(root / "cohorts.yaml")}}
    (root / "local.yaml").write_text(yaml.safe_dump(local))
    env = os.environ | {"SMB_LOCAL_CONFIG": str(root / "local.yaml"), "OMP_NUM_THREADS": "1",
                        "PYTHONDONTWRITEBYTECODE": "1"}
    result = subprocess.run(
        [str(snakemake_bin), "-s", str(REPO / "workflow/Snakefile"), "-c1",
         "--directory", str(root / "workdir"), "scoring_prepare_cohorts"],
        cwd=REPO, env=env, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    out = root / "results/predictions/scoring/cohorts/toy"
    assert pd.read_csv(out / "inputs/pairs.tsv", sep="\t")["gene_id"].tolist() == ["ENSG01", "ENSG01", "ENSG02"]
    assert (out / "alphagenome/permutation_tracks.txt").read_text() == "2\n"
    assert pd.read_csv(out / "alphagenome/tracks.tsv", sep="\t")["track_index"].tolist() == [0, 1, 2]
    assert (out / "inputs/provenance.json").exists() and (out / "alphagenome/provenance.json").exists()


# --- released data and local references -----------------------------------------------


@pytest.mark.requires_data
@pytest.mark.parametrize("artifact, filename", [
    ("crispri_k562_benchmark_v1", "k562_crispri_benchmark.tsv.gz"),
    ("crispri_heldout_benchmark_v1", "heldout_crispri_benchmark.tsv.gz"),
])
def test_generic_mode_reproduces_manuscript_inputs(release_dir, artifact, filename):
    from common import config
    from scoring.pairs import prepare_pairs, split_by_cell_type

    path = config.artifact_path(config.load(), artifact, filename)
    manuscript = prepare_pairs(path)
    groups = split_by_cell_type(manuscript) if "heldout" in artifact else {"K562": manuscript}
    table = pd.read_csv(path, sep="\t")
    for cell, expected in groups.items():
        source = table.loc[expected.index]
        generic, report = prepare_generic_pairs(source, None, cell)
        assert report["input_format"] == "epcrispr"
        assert generic.to_csv(sep="\t", index=False) == expected.to_csv(sep="\t", index=False), cell


def test_track_rule_reproduces_manuscript_tracks():
    from common import config
    from scoring.tracks import rna_tracks

    metadata = (config.load().get("reference") or {}).get("alphagenome_track_metadata_human")
    if not metadata or not config.resolve(metadata).exists():
        pytest.skip("AG1 track metadata not configured")
    routes = yaml.safe_load((REPO / "config/scoring/runs.yaml").read_text())["cell_types"]
    unstranded = {"K562": 571, "GM12878": 573, "HCT116": 577, "Jurkat": 566, "WTC11": 586}
    for cell, route in routes.items():
        tracks = rna_tracks(config.resolve(metadata), route["ontology"])
        assert permutation_rule(tracks) == ([unstranded[cell]], "single_unstranded")
        assert unstranded[cell] in route["permutation_tracks"]
        # Heldout raw permutation runs used every RNA-seq track of the ontology.
        if cell != "K562":
            assert sorted(route["permutation_tracks"]) == sorted(t.index for t in tracks)
