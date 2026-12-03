"""AlphaGenome 2 user cohorts: the ag2 section, presets, lister and rule rendering (CPU)."""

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

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow/scripts/scoring"
COND = {"anndata": "cells.h5ad", "cells": "all"}


def ag2_file(methods=("ag2_permutation", "ag2_gradient"), **section):
    body = {"pairs": "pairs.tsv", "cell_type": "K562", "methods": list(methods),
            "ag2": section or {"arms": ["proxy_rna"], "condition": "EFO:0002067",
                               "proxy_rna_track": {"protocol": "polyA plus RNA-seq-encode-paired-ended",
                                                   "strand": "."}}}
    return {"version": 1, "cohorts": {"toy": body}}


TRACK = {"protocol": "polyA plus RNA-seq-encode-paired-ended", "strand": "."}


def test_ag2_section_parses():
    data = ag2_file(arms=["cond_den", "proxy_sc", "proxy_rna", "cond_rna", "cond_sc"],
                    condition="UBERON:0002257_CL:0002592",
                    conditioning={"anndata": "cells.h5ad", "layer": "counts",
                                  "cells": {"obs_column": "day", "values": ["d0", 2]}},
                    proxy_rna_track=TRACK, cond_rna_track={"protocol": "total RNA-seq-encode-paired-ended",
                                                           "strand": "gene"}, shards=8)
    ag2 = cohorts.validate(data)["toy"].ag2
    assert ag2.arms == ("proxy_rna", "cond_rna", "proxy_sc", "cond_sc", "cond_den")
    assert ag2.conditioning == cohorts.Ag2Conditioning("cells.h5ad", ("obs_column", "day", ("d0", "2")),
                                                       "toy", "counts", None)
    assert ag2.as_dict() == {
        "arms": ["proxy_rna", "cond_rna", "proxy_sc", "cond_sc", "cond_den"], "shards": 8,
        "condition": "UBERON:0002257_CL:0002592", "conditioning_name": "toy",
        "proxy_rna_track": TRACK,
        "cond_rna_track": {"protocol": "total RNA-seq-encode-paired-ended", "strand": "gene"}}
    assert ag2.conditioning.cells_json() == '{"obs_column": "day", "values": ["d0", "2"]}'
    gradient_only = ag2_file(methods=["ag2_gradient"], arms=["proxy_sc"], condition="CL:0000115")
    assert cohorts.validate(gradient_only)["toy"].ag2.proxy_rna_track is None
    barcodes = ag2_file(methods=["ag2_gradient"], arms=["cond_sc"],
                        conditioning={"anndata": "a.h5ad", "cells": {"barcodes": "b.txt"}, "name": "d0"})
    parsed = cohorts.validate(barcodes)["toy"].ag2.conditioning
    assert parsed.cells == ("barcodes", "b.txt") and parsed.name == "d0"


@pytest.mark.parametrize("section, message", [
    ({}, "missing required keys ['arms']"),
    ({"arms": []}, "non-empty list"),
    ({"arms": ["proxy_cage"]}, "non-empty list from"),
    ({"arms": ["proxy_rna", "proxy_rna"], "condition": "EFO:1"}, "duplicates"),
    ({"arms": ["proxy_rna"], "proxy_rna_track": TRACK}, "need 'condition'"),
    ({"arms": ["proxy_rna"], "condition": "K562", "proxy_rna_track": TRACK}, "is not an AG2 condition"),
    ({"arms": ["cond_sc"]}, "need 'conditioning'"),
    ({"arms": ["cond_sc"], "conditioning": {"anndata": "a.h5ad"}}, "missing required keys ['cells']"),
    ({"arms": ["cond_sc"], "conditioning": {"anndata": "a.h5ad", "cells": "some"}}, "your decision"),
    ({"arms": ["cond_sc"], "conditioning": {**COND, "colour": 1}}, "unknown keys ['colour']"),
    ({"arms": ["cond_sc"], "conditioning": {**COND, "name": "a b"}}, "name uses letters"),
    ({"arms": ["cond_sc"], "conditioning": COND, "condition": "EFO:1"}, "no proxy_* arm"),
    ({"arms": ["proxy_sc"], "condition": "EFO:1", "conditioning": COND}, "no cond_* arm"),
    ({"arms": ["proxy_rna"], "condition": "EFO:1"}, "needs 'proxy_rna_track'"),
    ({"arms": ["cond_rna"], "conditioning": COND}, "needs 'cond_rna_track'"),
    ({"arms": ["proxy_sc"], "condition": "EFO:1", "proxy_rna_track": TRACK}, "is not requested"),
    ({"arms": ["proxy_rna"], "condition": "EFO:1", "proxy_rna_track": {"protocol": "x", "strand": "+"}},
     "strand must be"),
    ({"arms": ["proxy_rna"], "condition": "EFO:1", "proxy_rna_track": TRACK, "shards": 0}, "positive"),
    ({"arms": ["proxy_rna"], "condition": "EFO:1", "proxy_rna_track": TRACK, "tracks": [1]}, "unknown keys"),
    ({"preset": "K562"}, "not a manuscript preset"),
    ({"preset": "primary_K562", "condition": "EFO:1"}, "fixes every setting"),
])
def test_invalid_ag2_sections(section, message):
    with pytest.raises(cohorts.CohortConfigError) as error:
        cohorts.validate(ag2_file(**section) if section else
                         {"version": 1, "cohorts": {"toy": {**ag2_file()["cohorts"]["toy"], "ag2": {}}}})
    assert message in str(error.value)


def test_gradient_only_cohort_rejects_permutation_keys():
    with pytest.raises(cohorts.CohortConfigError, match="shards is set but ag2_permutation"):
        cohorts.validate(ag2_file(methods=["ag2_gradient"], arms=["proxy_sc"], condition="EFO:1", shards=2))


def test_manuscript_presets_are_the_deposited_settings():
    presets = cohorts.ag2_presets()
    expected = {"primary_K562": ("EFO:0002067", "polyA plus RNA-seq-encode-paired-ended"),
                "heldout_GM12878": ("EFO:0002784", "polyA plus RNA-seq-encode-paired-ended"),
                "heldout_HCT116": ("EFO:0002824", "polyA plus RNA-seq-encode-paired-ended"),
                "heldout_Jurkat": ("CLO:0007045", "polyA plus RNA-seq-encode-single-ended"),
                "heldout_WTC11": ("EFO:0009747", "total RNA-seq-encode-paired-ended")}
    assert {k: (v["condition"], v["proxy_rna_track"]["protocol"]) for k, v in presets.items()} == expected
    assert all(v["arms"] == ["proxy_rna"] and v["proxy_rna_track"]["strand"] == "." for v in presets.values())
    ag2 = cohorts.validate(ag2_file(preset="heldout_Jurkat", shards=4))["toy"].ag2
    assert ag2 == cohorts.Ag2Settings(("proxy_rna",), "CLO:0007045", None,
                                      ("polyA plus RNA-seq-encode-single-ended", "."), None, 4,
                                      "heldout_Jurkat")
    gradient = cohorts.validate(ag2_file(methods=["ag2_gradient"], preset="primary_K562"))["toy"].ag2
    assert gradient.proxy_rna_track is None and gradient.condition == "EFO:0002067"


# --- lister -------------------------------------------------------------------------------------


def run_lister(tmp_path, settings, *extra):
    out = tmp_path / "ag2_tracks.tsv"
    result = subprocess.run([sys.executable, str(SCRIPTS / "select_tracks.py"), "--model", "ag2",
                             "--ag2-settings", json.dumps(settings), "--output", str(out), *extra],
                            text=True, capture_output=True)
    return result, out


def test_lister_reports_request_local_identities(tmp_path):
    settings = {"arms": ["proxy_rna", "cond_rna", "proxy_sc", "cond_den"], "condition": "EFO:0002067",
                "conditioning_name": "d0", "proxy_rna_track": TRACK,
                "cond_rna_track": {"protocol": "total RNA-seq-encode-paired-ended", "strand": "gene"}}
    result, out = run_lister(tmp_path, settings, "--methods", "permutation,gradient")
    assert result.returncode == 0, result.stderr
    table = pd.read_csv(out, sep="\t", keep_default_na=False)
    perm = table[table.method.eq("permutation")].set_index("arm")
    assert perm.loc["proxy_rna", "track_name"] == "EFO:0002067_polyA plus RNA-seq-encode-paired-ended"
    assert perm.loc["cond_rna", ["track_name", "track_strand"]].tolist() == [
        "total RNA-seq-encode-paired-ended_d0", "gene"]
    assert perm.loc["cond_den", "endpoint"] == "predict_variant"
    assert "denoised channel on the gene strand" in perm.loc["cond_den", "identity"]
    assert set(table.loc[table.method.eq("gradient"), "endpoint"]) == {"predict_interval_gradients"}
    assert set(perm["checked"]) == {"at call time"}
    assert json.loads((tmp_path / "provenance.json").read_text())["step"] == "scoring.select_tracks"


def test_lister_checks_proxy_track_against_observed_metadata(tmp_path):
    meta = pd.DataFrame({"name": ["EFO:0002067_polyA plus RNA-seq-encode-paired-ended"] * 3
                         + ["EFO:0002067_total RNA-seq-encode-paired-ended"] * 2,
                         "strand": [".", "+", "-", "+", "-"], "biosample_curie": "EFO:0002067",
                         "imputation_mode": "observed"})
    meta.to_csv(tmp_path / "observed.tsv", sep="\t", index=False)
    settings = {"arms": ["proxy_rna"], "condition": "EFO:0002067", "proxy_rna_track": TRACK}
    result, out = run_lister(tmp_path, settings, "--metadata", str(tmp_path / "observed.tsv"))
    assert result.returncode == 0, result.stderr
    table = pd.read_csv(out, sep="\t", keep_default_na=False)
    assert table.loc[table.method.eq("permutation"), "checked"].tolist() == ["observed metadata"]
    assert table.method.eq("candidate").sum() == 5
    settings["proxy_rna_track"] = {"protocol": "total RNA-seq-encode-paired-ended", "strand": "."}
    result, _ = run_lister(tmp_path, settings, "--metadata", str(tmp_path / "observed.tsv"),
                           "--methods", "permutation")
    assert result.returncode != 0 and "Candidates" in result.stderr
    settings["proxy_rna_track"]["strand"] = "gene"
    result, _ = run_lister(tmp_path, settings, "--metadata", str(tmp_path / "observed.tsv"))
    assert result.returncode == 0, result.stderr


# --- rule rendering ---------------------------------------------------------------------------


def ag2_cohorts(root: Path) -> dict:
    (root / "user pairs.tsv").write_text("x\n")
    (root / "cells.h5ad").write_text("")
    full = {"pairs": str(root / "user pairs.tsv"), "cell_type": "WTC11 d0",
            "methods": ["ag2_permutation", "ag2_gradient"],
            "ag2": {"arms": ["proxy_rna", "cond_rna", "proxy_sc", "cond_sc", "cond_den"],
                    "condition": "EFO:0009747",
                    "conditioning": {"anndata": str(root / "cells.h5ad"), "cells": "all", "name": "d0"},
                    "proxy_rna_track": {"protocol": "total RNA-seq-encode-paired-ended", "strand": "."},
                    "cond_rna_track": {"protocol": "total RNA-seq-encode-paired-ended", "strand": "."},
                    "shards": 2}}
    preset = {"pairs": str(root / "user pairs.tsv"), "cell_type": "K562",
              "methods": ["ag2_permutation", "ag2_gradient"], "ag2": {"preset": "primary_K562"}}
    return {"version": 1, "cohorts": {"toy_full": full, "toy_k562": preset}}


def render_ag2(render_scoring, local=None):
    root = render_scoring.root
    path = root / "cohorts.yaml"
    path.write_text(yaml.safe_dump(ag2_cohorts(root)))
    update = {"scoring": {"cohorts": str(path)},
              "alphagenome2": {"api_key_files": [str(root / "keys/key one"), "~/k2"]},
              "software": {"python": "PYTHON", "inference_python": "INFERENCE_PYTHON",
                           "rscript": "RSCRIPT", "alphagenome2_python": "AG2_PYTHON",
                           "baskerville_src": str(root / "baskerville")}}
    update.update(local or {})
    return render_scoring(["inference_cohorts"], update)


def test_ag2_cohort_rule_rendering(render_scoring):
    jobs, _ = render_ag2(render_scoring)
    counts = pd.Series([j["rule"] for j in jobs]).value_counts().to_dict()
    assert counts == {
        "scoring_prepare_cohort_pairs": 2, "scoring_prepare_cohort_alphagenome2_tracks": 2,
        "scoring_prepare_cohort_alphagenome2_conditioning": 1,
        "scoring_prepare_cohort_alphagenome2_permutation_plan": 2,
        "inference_cohort_alphagenome2_permutation_calls": 4 * 2 + 1,
        "inference_cohort_alphagenome2_permutation_reduce": 5 + 1,
        "inference_cohort_alphagenome2_gradient_calls": 5 + 1,
        "inference_cohort_alphagenome2_gradient_reduce": 5 + 1, "inference_cohorts": 1}
    by_output = {j.get("output", j["rule"]): j for j in jobs}
    root = "<ROOT>/results/predictions/scoring/cohorts"
    calls = by_output[f"{root}/toy_full/alphagenome2/permutation/calls/cond_sc/shard_1/complete.json"]
    shell = shlex.split(calls["shell"])
    assert shell[3] == "AG2_PYTHON" and shell[5] == "call"
    assert shell[shell.index("--callset") + 1] == "cond_sc" and shell[shell.index("--shard") + 1] == "1"
    assert shell[shell.index("--conditioning") + 1] == f"{root}/toy_full/alphagenome2/conditioning/cells.h5ad"
    keys = [shell[i + 1] for i, t in enumerate(shell) if t == "--api-key-file"]
    assert keys == ["<ROOT>/keys/key one", str(Path("~/k2").expanduser())]
    assert "mem_mb=6144" in calls["resources"] and "runtime=240" in calls["resources"]
    assert "gpu" not in calls["resources"]
    proxy = shlex.split(by_output[f"{root}/toy_full/alphagenome2/permutation/calls/proxy_rna/shard_0/"
                                  "complete.json"]["shell"])
    assert "--conditioning" not in proxy
    grad = shlex.split(by_output[f"{root}/toy_full/alphagenome2/gradient/calls/cond_den/complete.json"]["shell"])
    settings = json.loads(grad[grad.index("--settings") + 1])
    written = yaml.safe_load((render_scoring.root / "cohorts.yaml").read_text())
    assert settings == cohorts.validate(written)["toy_full"].ag2.as_dict()
    assert grad[grad.index("--arm") + 1] == "cond_den" and "--conditioning" in grad
    reduce = shlex.split(by_output[f"{root}/toy_full/alphagenome2/permutation/cond_den/scores.tsv"]["shell"])
    assert reduce[3] == "PYTHON" and reduce[reduce.index("--cell-type") + 1] == "WTC11 d0"
    reduce_inputs = by_output[f"{root}/toy_full/alphagenome2/permutation/cond_den/scores.tsv"]["input"]
    assert "calls/cond_sc/shard_0/complete.json" in reduce_inputs
    assert "calls/cond_sc/shard_1/complete.json" in reduce_inputs
    preset = shlex.split(by_output[f"{root}/toy_k562/alphagenome2/permutation/plan/plan.json"]["shell"])
    assert json.loads(preset[preset.index("--settings") + 1]) == {
        "arms": ["proxy_rna"], "shards": 1, "condition": "EFO:0002067", "preset": "primary_K562",
        "proxy_rna_track": {"protocol": "polyA plus RNA-seq-encode-paired-ended", "strand": "."}}


def test_manuscript_preset_unchanged_with_ag2_cohorts(render_scoring, check_manuscript_preset):
    root = render_scoring.root
    path = root / "cohorts.yaml"
    path.write_text(yaml.safe_dump(ag2_cohorts(root)))
    check_manuscript_preset({"scoring": {"cohorts": str(path)},
                             "alphagenome2": {"api_key_files": [str(root / "k")]}})


def test_bad_alphagenome2_local_config_stops(render_scoring):
    _, output = render_scoring(["example"], {"alphagenome2": {"api_keys": ["x"]}}, expect_failure=True)
    assert "accepts only 'api_key_files'" in output
    _, output = render_scoring(["example"], {"alphagenome2": {"api_key_files": "k"}}, expect_failure=True)
    assert "must be a list of paths" in output


def test_publication_targets_never_use_ag2_outputs(render_scoring):
    from snakemake.api import OutputSettings, ResourceSettings, SnakemakeApi

    root = render_scoring.root
    path = root / "cohorts.yaml"
    path.write_text(yaml.safe_dump(ag2_cohorts(root)))
    config_path = render_scoring.write_config({"scoring": {"cohorts": str(path)}})
    previous = os.environ.get("SMB_LOCAL_CONFIG")
    os.environ["SMB_LOCAL_CONFIG"] = str(config_path)
    try:
        with SnakemakeApi(OutputSettings(quiet=True)) as api:
            workflow = api.workflow(resource_settings=ResourceSettings(),
                                    snakefile=REPO / "workflow/Snakefile", workdir=root / "workdir")
            rules = workflow._workflow._rules
            ag2 = [r for name, r in rules.items() if "alphagenome2" in name]
            assert len(ag2) == 7 and all("cohort" in r.name for r in ag2)
            for target in ("paper_statistics", "paper_figures", "deposited_statistics", "example"):
                files = [str(f) for f in rules[target].input]
                for rule in ag2:
                    assert not [f for f in files if rule.is_producer(f)], (target, rule.name)
    finally:
        if previous is None:
            del os.environ["SMB_LOCAL_CONFIG"]
        else:
            os.environ["SMB_LOCAL_CONFIG"] = previous


# --- CPU preparation run ------------------------------------------------------------------------


def toy_references(root: Path):
    rng = random.Random(5)
    seq = "".join(rng.choice("ACGT") for _ in range(400_000))
    fasta = root / "genome.fa"
    fasta.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    (root / "genome.fa.fai").write_text("chr1\t400000\t6\t60\t61\n")
    rows = [("chr1", "gene", 200_000, 202_000, "+", "ENSG00000000001.2", "GENEA", "protein_coding"),
            ("chr1", "exon", 200_000, 200_400, "+", "ENSG00000000001.2", "GENEA", "protein_coding"),
            ("chr1", "exon", 201_600, 202_000, "+", "ENSG00000000001.2", "GENEA", "protein_coding")]
    annotation = root / "annotation.parquet"
    pd.DataFrame(rows, columns=["Chromosome", "Feature", "Start", "End", "Strand", "gene_id",
                                "gene_name", "gene_type"]).to_parquet(annotation)
    return fasta, annotation


def test_ag2_cohort_preparation_runs_on_cpu(tmp_path, snakemake_bin):
    root = tmp_path / "ag2 run"
    root.mkdir()
    fasta, annotation = toy_references(root)
    pd.DataFrame({"chrom": ["chr1", "chr1"], "chromStart": [205_000, 230_000],
                  "chromEnd": [205_400, 230_300], "name": ["e1", "e2"],
                  "measuredGeneEnsemblId": ["ENSG00000000001.2"] * 2}).to_csv(
        root / "pairs.tsv", sep="\t", index=False)
    data = {"version": 1, "cohorts": {"toy": {
        "pairs": str(root / "pairs.tsv"), "cell_type": "K562",
        "methods": ["ag2_permutation", "ag2_gradient"],
        "ag2": {"arms": ["proxy_rna", "proxy_sc"], "condition": "EFO:0002067",
                "proxy_rna_track": TRACK, "shards": 3}}}}
    (root / "cohorts.yaml").write_text(yaml.safe_dump(data))
    local = {"results_dir": str(root / "results"), "data_dir": str(root / "data"),
             "software": {"python": sys.executable},
             "reference": {"gencode_v46_annotation": str(annotation), "hg38_fasta": str(fasta)},
             "scoring": {"cohorts": str(root / "cohorts.yaml")}}
    (root / "local.yaml").write_text(yaml.safe_dump(local))
    env = os.environ | {"SMB_LOCAL_CONFIG": str(root / "local.yaml"), "OMP_NUM_THREADS": "1",
                        "PYTHONDONTWRITEBYTECODE": "1"}
    result = subprocess.run([str(snakemake_bin), "-s", str(REPO / "workflow/Snakefile"), "-c1",
                             "--directory", str(root / "workdir"), "scoring_prepare_cohorts"],
                            cwd=REPO, env=env, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    out = root / "results/predictions/scoring/cohorts/toy/alphagenome2"
    plan = json.loads((out / "permutation/plan/plan.json").read_text())
    assert plan["scoreable"] == 2 and plan["n_shards"] == 3
    tasks = pd.read_parquet(out / "permutation/plan/tasks_proxy_rna.parquet")
    assert sorted(tasks["shard"].unique()) == [0, 1, 2] and len(tasks) == 22
    tracks = pd.read_csv(out / "tracks.tsv", sep="\t")
    assert set(tracks["arm"]) == {"proxy_rna", "proxy_sc"}
    assert (out / "permutation/plan/provenance.json").exists() and (out / "provenance.json").exists()
