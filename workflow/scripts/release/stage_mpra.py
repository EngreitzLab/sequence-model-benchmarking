#!/usr/bin/env python3
"""Author-side staging of MPRA release artifacts.

Reads the research workspace through ``research_root`` and the source map in
``config/release/mpra.yaml``; writes ``<data_dir>/<artifact_id>/`` and the
manifest fragment ``resources/manifest_fragments/mpra.tsv``. Staging selects
rows, columns and file formats. It does not change scientific values. The
only derived sequences are the two shuffled reporter flanks, which are
regenerated from hg38 with the scorer's deterministic procedure and accepted
only when their SHA-256 matches the scorer run record.

    python workflow/scripts/release/stage_mpra.py [--artifacts ID ...]
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import random
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import config  # noqa: E402
from common.provenance import sha256  # noqa: E402

AREA = "mpra"
VERSION = "v1"
ARTIFACTS = {
    "mpra_reporter_observations_v1": "observation",
    "mpra_reporter_constructs_v1": "reference",
    "mpra_reporter_alphagenome_v1": "prediction",
    "mpra_ingenome_alphagenome_v1": "prediction",
    "mpra_promoter_annotations_v1": "reference",
}
SIZE_LIMIT = 500 * 1024**2


def _write_tsv(frame: pd.DataFrame, path: Path) -> None:
    if path.suffix == ".gz":
        # mtime=0 keeps gzip output byte-identical across runs.
        with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as handle:
            handle.write(frame.to_csv(sep="\t", index=False).encode())
    else:
        frame.to_csv(path, sep="\t", index=False)


def _sha_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


class Stager:
    def __init__(self, cfg: dict, source_map: dict):
        self.root = Path(cfg["research_root"])
        self.data = Path(cfg["data_dir"])
        self.cfg = cfg
        self.map = source_map
        self.rows: list[dict] = []
        self.records: dict[str, dict] = {}

    def src(self, key: str) -> Path:
        path = (self.root / self.map["sources"][key]).resolve()
        if not path.exists():
            raise FileNotFoundError(f"{key}: {path}")
        return path

    def rel(self, key: str) -> str:
        return self.map["sources"][key]

    def out(self, artifact: str, name: str) -> Path:
        directory = self.data / artifact
        directory.mkdir(parents=True, exist_ok=True)
        return directory / name

    def record(self, artifact: str, name: str, description: str, sources: list[str],
               selection: str) -> None:
        path = self.out(artifact, name)
        size = path.stat().st_size
        if size > SIZE_LIMIT:
            raise RuntimeError(f"{path} exceeds 500 MB; ask before staging")
        self.rows.append(dict(
            artifact_id=artifact, version=VERSION, file=name, kind=ARTIFACTS[artifact],
            sha256=sha256(path), bytes=size, description=description,
            staging_source=";".join(self.rel(s) for s in sources),
            release_location="UNRESOLVED"))
        entry = self.records.setdefault(artifact, {"artifact_id": artifact, "files": {}})
        entry["files"][name] = dict(
            description=description, selection=selection,
            sources={self.rel(s): sha256(self.src(s)) for s in sources})

    def copy(self, artifact, key, name, description):
        shutil.copyfile(self.src(key), self.out(artifact, name))
        self.record(artifact, name, description, [key], "verbatim copy")

    # ------------------------------------------------------------------ reporter
    def reporter_observations(self) -> None:
        art = "mpra_reporter_observations_v1"
        manifest = pd.read_csv(self.src("reporter_pair_manifest"), sep="\t",
                               keep_default_na=False, na_values=[""])
        assert manifest.pair_uid.is_unique and len(manifest) == 17067
        labels = []
        for library in ["203Ex78P", "30Ex500P"]:
            expr = pd.read_csv(self.src(f"expression_{library}"), sep="\t",
                               keep_default_na=False, na_values=["", "NA"])
            expr["expression_source_line_number"] = np.arange(len(expr)) + 2
            expr["library"] = library
            if "enhancer_altname" not in expr:
                expr["enhancer_altname"] = pd.NA
            labels.append(expr[["library", "expression_source_line_number", "enhancer",
                                "enhancer_altname", "promoter", "BC_count",
                                "median_log2p1_bc_score"]])
        labels = pd.concat(labels)
        pairs = manifest.merge(labels, on=["library", "expression_source_line_number"],
                               how="left", validate="one_to_one", suffixes=("", "_src"))
        # The join must reproduce the scorer's identifiers and values exactly.
        assert (pairs.enhancer == pairs.enhancer_id).all()
        assert (pairs.promoter == pairs.promoter_id).all()
        assert (pairs.BC_count == pairs.BC_count_src).all()
        # Three rows differ by at most one unit in the last place (scorer TSV round trip);
        # the scorer manifest values are the ones the published analysis used and are kept.
        np.testing.assert_allclose(pairs.median_log2p1_bc_score,
                                   pairs.median_log2p1_bc_score_src, rtol=0, atol=1e-12)
        columns = ["pair_uid", "library", "expression_source_line_number", "enhancer_id",
                   "enhancer_altname", "promoter_id", "gene_name", "BC_count",
                   "median_bc_score", "median_log2p1_bc_score", "presp", "basal",
                   "responsiveness_source_line_number"]
        _write_tsv(pairs[columns], self.out(art, "pairs.tsv.gz"))
        self.record(art, "pairs.tsv.gz",
                    "One row per assayed enhancer-promoter pair (17,067): IDs, barcode count, "
                    "median log2 barcode score, source presp/basal (combined source fit)",
                    ["reporter_pair_manifest", "expression_203Ex78P", "expression_30Ex500P"],
                    "pair-manifest columns without sequences; enhancer_altname joined by "
                    "library and source line number")
        self.copy(art, "responsiveness_source", "promoter_responsiveness_source.tsv",
                  "Source per-promoter presp and basal from Expression ~ Pbasal * EActivity^Presp "
                  "(one value per promoter, combined across libraries)")
        for library in ["203Ex78P", "30Ex500P"]:
            self.copy(art, f"expression_{library}", f"processed_expression_{library}.tsv",
                      f"Source processed reporter expression, {library}")

    def reporter_constructs(self) -> None:
        art = "mpra_reporter_constructs_v1"
        run = json.loads(self.src("reporter_run_metadata").read_text())
        manifest = pd.read_csv(self.src("reporter_pair_manifest"), sep="\t",
                               keep_default_na=False, na_values=[""])
        inserts = []
        for role in ["enhancer", "promoter"]:
            cols = {f"{role}_id": "insert_id", f"{role}_sequence": "sequence",
                    f"{role}_sequence_source_file": "source_file",
                    f"{role}_sequence_source_line_number": "source_line_number",
                    f"{role}_sequence_join_method": "join_method",
                    f"{role}_sequence_join_detail": "join_detail"}
            frame = manifest[["library", *cols]].rename(columns=cols).drop_duplicates()
            assert not frame.duplicated(["library", "insert_id"]).any(), role
            frame.insert(0, "role", role)
            inserts.append(frame)
        inserts = pd.concat(inserts, ignore_index=True)
        inserts["sequence"] = inserts.sequence.str.upper()
        inserts["length"] = inserts.sequence.str.len()
        inserts["sequence_sha256"] = inserts.sequence.map(_sha_text)
        changes = pd.read_csv(self.src("sequence_changes"), sep="\t")
        inserts["sequence_corrected_2026_11_10"] = (
            inserts.role.eq("enhancer") & inserts.insert_id.isin(changes.enhancer_id))
        changed = inserts.loc[inserts.sequence_corrected_2026_11_10]
        assert changed.insert_id.nunique() == 8
        check = changed.merge(changes[["enhancer_id", "sequence"]], left_on="insert_id",
                              right_on="enhancer_id", suffixes=("", "_changed"))
        assert (check.sequence == check.sequence_changed.str.upper()).all()
        _write_tsv(inserts, self.out(art, "inserts.tsv.gz"))
        self.record(art, "inserts.tsv.gz",
                    "Exact assayed insert sequences per library, role and ID, with the 2026-11-10 "
                    "correction flag", ["reporter_pair_manifest", "sequence_changes"],
                    "unique (library, role, insert_id) rows of the scorer pair manifest")
        self.copy(art, "sequence_changes", "sequence_changes_2026-11-10.tsv",
                  "Eight enhancer identities whose inserts were replaced by exact assay "
                  "sequences (492 pairs)")
        self.copy(art, "construct_template", "construct_template.gb",
                  "Annotated GenBank reporter template (insertion sites and exon features)")
        cm = pd.read_csv(self.src("reporter_construct_manifest"), sep="\t")
        cm.to_parquet(self.out(art, "construct_manifest.parquet"), index=False)
        self.record(art, "construct_manifest.parquet",
                    "Per pair and construct condition: construct length, SHA-256 and insert/barcode "
                    "coordinates", ["reporter_construct_manifest"], "format conversion TSV -> parquet")
        left, right = self.flanks(run)
        fasta = (f">left_flank length={len(left)} sha256={_sha_text(left)}\n{left}\n"
                 f">right_flank length={len(right)} sha256={_sha_text(right)}\n{right}\n")
        self.out(art, "flanks.fa").write_text(fasta)
        self.record(art, "flanks.fa",
                    "Dinucleotide-shuffled hg38 chr1 gene-desert flanks (seed 20260526); "
                    "model input = left[:6212] + construct + right[:16384-6212-len]",
                    ["reporter_run_metadata"],
                    "regenerated from hg38 with the scorer procedure; SHA-256 equals the run record")
        keys = ["barcode_seq", "batch_size", "conditions", "construct_offset", "construct_strand",
                "coordinate_recovery_enabled", "enhancer_table_sha256", "flank_seed",
                "flank_shuffle_mode", "left_flank_length", "left_flank_sha256",
                "left_flank_source_sha256", "max_construct_length", "min_construct_length",
                "model_sha256", "metadata_sha256", "neutral_interval_chr", "neutral_interval_start",
                "neutral_interval_end", "neutral_required_length", "regions",
                "right_flank_max_length", "right_flank_sha256", "right_flank_source_sha256",
                "script", "seed", "sequence_length", "template_sha256", "track_config"]
        geometry = {k: run[k] for k in keys}
        geometry["scorer_snapshot_sha256"] = sha256(self.src("reporter_scorer_snapshot"))
        geometry["environment"] = json.loads(self.src("reporter_environment").read_text())
        geometry["score_validation"] = json.loads(self.src("reporter_score_validation").read_text())
        self.out(art, "geometry.json").write_text(json.dumps(geometry, indent=2) + "\n")
        self.record(art, "geometry.json",
                    "Reporter construct geometry, seeds, model and scorer hashes",
                    ["reporter_run_metadata", "reporter_scorer_snapshot", "reporter_environment",
                     "reporter_score_validation"], "selected run-record fields")

    def flanks(self, run: dict) -> tuple[str, str]:
        """Rebuild the two shuffled flanks exactly as score_mpra_constructs.py does."""
        fasta = Path(self.cfg["reference"]["hg38_fasta"])
        start = run["neutral_interval_start"]
        source = _fetch(fasta, run["neutral_interval_chr"], start, start + run["neutral_required_length"])
        cut = run["left_flank_length"]
        left_src, right_src = source[:cut], source[cut:]
        assert _sha_text(left_src) == run["left_flank_source_sha256"]
        assert _sha_text(right_src) == run["right_flank_source_sha256"]
        left = _dinucleotide_shuffle(left_src, _stable_int_seed(run["flank_seed"], "left_flank"))
        right = _dinucleotide_shuffle(right_src, _stable_int_seed(run["flank_seed"], "right_flank"))
        assert _sha_text(left) == run["left_flank_sha256"], "left flank mismatch"
        assert _sha_text(right) == run["right_flank_sha256"], "right flank mismatch"
        return left, right

    def reporter_predictions(self) -> None:
        art = "mpra_reporter_alphagenome_v1"
        track = self.map["reporter_track"]
        columns = ["pair_uid", "library", "construct_condition", "construct_length",
                   "construct_sha256", "model_sequence_length", "construct_offset_in_model_window",
                   "construct_within_model_window", "head", "track_index", "region_name",
                   "region_intervals_construct_0based", "region_bp", "region_basis", "score_sum"]
        scores = pd.read_parquet(self.src("reporter_scores"), columns=columns, filters=[
            ("head", "=", track["head"]), ("track_index", "=", track["track_index"]),
            ("construct_condition", "=", "full_construct"),
            ("region_name", "=", "reporter_exon_union_with_barcode")])
        assert not scores.duplicated(["pair_uid", "construct_condition", "region_name"]).any()
        assert scores.pair_uid.nunique() == 17067 and np.isfinite(scores.score_sum).all()
        scores.to_parquet(self.out(art, "rna_track571_scores.parquet"), index=False)
        self.record(art, "rna_track571_scores.parquet",
                    "AlphaGenome K562 polyA+ RNA-seq track 571 sums per pair, construct condition "
                    "and reporter region, before log transform and alignment",
                    ["reporter_scores"], "17067 full_construct reporter_exon_union_with_barcode sums, head rna_seq track 571")
        self.copy(art, "reporter_track_report", "track_report.tsv",
                  "Track metadata for the scored reporter tracks")

    # ------------------------------------------------------------------ in-genome
    def ingenome(self) -> None:
        art = "mpra_ingenome_alphagenome_v1"
        inv = pd.read_csv(self.src("ingenome_pair_inventory"), sep="\t", low_memory=False)
        columns = ["library", "enhancer_id", "promoter_id", "pair_uid", "gene_name", "BC_count",
                   "presp", "basal", "median_log2p1_bc_score", "category", "locus", "element_name",
                   "verified_chrom", "verified_start", "verified_end", "assay_orientation",
                   "host_id", "host_gene", "host_gene_id", "host_transcript_id", "host_strand",
                   "host_tss", "enhancer_tss_distance", "host_evidence_tier", "host_evidence_detail",
                   "donor_gene_name", "promoter_sequence_sha256", "promoter_length",
                   "promoter_tss_offset", "promoter_tss_resolution", "enhancer_context_id",
                   "endogenous_pair_uid", "donor_cache_key", "sequence_id",
                   "donor_edit_overlaps_selected_enhancer", "exclusion_reason",
                   "construction_exclusion", "parameter_eligible_prior", "primary_exclusion"]
        inv = inv[columns].rename(columns={"sequence_id": "donor_sequence_id",
                                           "exclusion_reason": "reporter_exclusion_reason"})
        assert not inv.duplicated(["library", "enhancer_id", "promoter_id"]).any()
        _write_tsv(inv, self.out(art, "pair_inventory.tsv.gz"))
        self.record(art, "pair_inventory.tsv.gz",
                    "In-genome pairs (12,424 observed): host assignment, verified enhancer "
                    "coordinates, donor promoter placement and exclusion flags",
                    ["ingenome_pair_inventory"], "selected columns; sequence_id renamed donor_sequence_id")
        links = pd.read_csv(self.src("ingenome_pair_to_sequence"), sep="\t")
        _write_tsv(links, self.out(art, "pair_replicates.tsv.gz"))
        self.record(art, "pair_replicates.tsv.gz",
                    "Per pair and shuffle replicate: enhancer-present (focal) and matched background "
                    "sequence IDs", ["ingenome_pair_to_sequence"], "verbatim rows")
        seqs = pd.read_csv(self.src("ingenome_sequence_manifest"), sep="\t", low_memory=False,
                           usecols=["sequence_id", "sequence_length", "condition", "context",
                                    "host_id", "host_gene", "old_sequence_id", "replicate",
                                    "sequence_sha256", "shard"])
        scored = pd.concat([
            pd.read_parquet(self.src(f"ingenome_scores_{i}"),
                            columns=["sequence_id", "sequence_sha256", "head", "track_index",
                                     "resolution", "region_name", "region_intervals_0based",
                                     "region_bp", "score_sum"]).assign(score_source=f"production_shard_{i}")
            for i in range(3)], ignore_index=True)
        reused = pd.read_csv(self.src("ingenome_reused_scores"), sep="\t")
        reused = reused[["sequence_id", "sequence_sha256", "score_sum"]].assign(
            head="rna_seq", track_index=571, resolution=1, region_name="target_exon_union",
            score_source="reused_end_cont_presp_exact_hash")
        scores = pd.concat([scored, reused], ignore_index=True)
        assert scores.sequence_id.is_unique and np.isfinite(scores.score_sum).all()
        merged = seqs.merge(scores, on="sequence_id", how="outer", validate="one_to_one",
                            indicator=True, suffixes=("", "_score"))
        # Reused sequences (exact-hash matches to the earlier end_cont_presp run) are absent
        # from the new-sequence manifest; their role comes from pair_replicates.
        assert not merged._merge.eq("left_only").any()
        both = merged._merge.eq("both")
        assert (merged.loc[both, "sequence_sha256"] == merged.loc[both, "sequence_sha256_score"]).all()
        merged["sequence_sha256"] = merged.sequence_sha256.fillna(merged.sequence_sha256_score)
        roles = pd.concat([links[["focal_sequence_id"]].rename(columns={"focal_sequence_id": "sequence_id"}).assign(role="enhancer_present"),
                           links[["background_sequence_id"]].rename(columns={"background_sequence_id": "sequence_id"}).assign(role="background")]).drop_duplicates()
        assert roles.sequence_id.is_unique
        merged = merged.merge(roles, on="sequence_id", how="left", validate="one_to_one")
        assert merged.role.notna().all()
        merged = merged.drop(columns=["_merge", "sequence_sha256_score"])
        _write_tsv(merged, self.out(art, "sequence_scores.tsv.gz"))
        self.record(art, "sequence_scores.tsv.gz",
                    "AlphaGenome track 571 exon-union sums for every in-genome sequence "
                    "(enhancer-present and background, three shuffles), before log transform",
                    ["ingenome_sequence_manifest", "ingenome_scores_0", "ingenome_scores_1",
                     "ingenome_scores_2", "ingenome_reused_scores"],
                    "sequence metadata joined to score sums; reused scores matched by exact DNA hash")
        self.copy(art, "ingenome_host_manifest", "hosts.tsv",
                  "Host windows (1,048,576 bp), screened enhancer intervals and target exons")
        blocks = pd.read_csv(self.src("ingenome_shuffle_blocks"), sep="\t")
        _write_tsv(blocks, self.out(art, "shuffle_blocks.tsv.gz"))
        self.record(art, "shuffle_blocks.tsv.gz",
                    "Per host, block and replicate: seed, reference and shuffled sequence",
                    ["ingenome_shuffle_blocks"], "verbatim rows")
        self.copy(art, "ingenome_build_report", "build_report.json",
                  "Build counts, seeds (base 20261013) and input hashes")

    # ------------------------------------------------------------------ annotations
    def annotations(self) -> None:
        art = "mpra_promoter_annotations_v1"
        self.copy(art, "motif_annotations", "promoter_motif_annotations.tsv",
                  "ProCapNet ENCFF070AVM motif families per assayed promoter insert, with mapping "
                  "blocks and coverage")
        self.copy(art, "motif_instances", "motif_instances.tsv",
                  "Motif instances overlapping mapped inserts and whether each transfers exactly")
        self.copy(art, "motif_reference_checks", "reference_sequence_checks.tsv",
                  "SHA-256 of mapped hg38 reference segments")
        self.copy(art, "motif_manifest", "motif_annotation_manifest.json",
                  "Annotation parameters, sources and checksums")
        spec = self.map["gene_class"]
        field = spec["feature_column"]
        features = pd.read_csv(self.src("gene_features"), sep="\t",
                               usecols=["TargetGene", "TargetGeneEnsemblID", "CellType", field])
        features = features.loc[features.CellType.eq(spec["cell_type"])].copy()
        features["feature_gene_id"] = features.TargetGeneEnsemblID.astype("string").str.split(".").str[0]
        grouped = features.groupby("TargetGene")
        assert grouped[field].nunique(dropna=False).eq(1).all()
        assert grouped.feature_gene_id.nunique(dropna=False).eq(1).all()
        genes = grouped.agg(feature_gene_id=("feature_gene_id", "first"),
                            ubiquitous_expressed_gene=(field, "first"),
                            feature_rows=(field, "size")).reset_index()
        genes = genes.rename(columns={"TargetGene": "gene_name"})
        _write_tsv(genes, self.out(art, "gene_class_labels.tsv"))
        self.record(art, "gene_class_labels.tsv",
                    "K562 ubiquitousExpressedGene.Feature per gene symbol (1 housekeeping, "
                    "0 non-housekeeping)", ["gene_features"],
                    "K562 rows; one row per TargetGene after checking one flag and one Ensembl ID")

    def finish(self, fragment: Path) -> None:
        for artifact, entry in list(self.records.items()):
            path = self.out(artifact, "staging_record.json")
            path.write_text(json.dumps(entry, indent=2) + "\n")
            self.rows.append(dict(
                artifact_id=artifact, version=VERSION, file=path.name, kind=ARTIFACTS[artifact],
                sha256=sha256(path), bytes=path.stat().st_size,
                description="Per-file source checksums and row/column selections applied by staging",
                staging_source="workflow/scripts/release/stage_mpra.py",
                release_location="UNRESOLVED"))
        manifest = pd.DataFrame(self.rows)
        if fragment.exists():
            previous = pd.read_csv(fragment, sep="\t")
            previous = previous.loc[~previous.artifact_id.isin(manifest.artifact_id)]
            manifest = pd.concat([previous, manifest], ignore_index=True)
        manifest = manifest.sort_values(["artifact_id", "file"])
        manifest.to_csv(fragment, sep="\t", index=False)
        print(manifest[["artifact_id", "file", "bytes"]].to_string(index=False))


# Frozen publication tables copied into figures/*/source_data/ for comparison.
# (destination, source relative to figures_root, columns kept; None keeps all)
FIGURES_ROOT = "sp_analysis/sp_AlphaGenome/figures"
F2, S3 = "figures/figure_2/source_data", "figures/supplementary/figure_s3/source_data"
XY = ["x", "y"]
FROZEN = [
    (f"{F2}/2e_mpra_equal_compatibility.tsv", "figure_2/2e/source_data.tsv",
     ["pair_uid", "highlight", *XY]),
    (f"{F2}/2e_statistics.tsv", "figure_2/2e/statistics.tsv", None),
    (f"{F2}/2f_enhancer_activity.tsv", "figure_2/2f/source_data.tsv", None),
    (f"{F2}/2f_statistics.tsv", "figure_2/2f/statistics.tsv", None),
    (f"{F2}/2g_basal_strength.tsv", "figure_2/2g/source_data.tsv", None),
    (f"{F2}/2g_statistics.tsv", "figure_2/2g/statistics.tsv", None),
    (f"{F2}/2h_residualized_responsiveness.tsv", "figure_2/2h/source_data.tsv", None),
    (f"{F2}/2h_regressions.tsv", "figure_2/2h/regressions.tsv", None),
    (f"{F2}/2h_statistics.tsv", "figure_2/2h/statistics.tsv", None),
    (f"{F2}/2i_ag_equal_compatibility.tsv", "figure_2/2i/source_data.tsv",
     ["pair_uid", "highlight", *XY]),
    (f"{F2}/2i_statistics.tsv", "figure_2/2i/statistics.tsv", None),
    (f"{S3}/S3b_expression.tsv", "supplementary/S_3/S3b/source_data.tsv", ["context", "pair_uid", *XY]),
    (f"{S3}/S3c_basal_response.tsv", "supplementary/S_3/S3c/source_data.tsv",
     ["library", "sequence_id", "assay", "x_value", "y_value"]),
    *[(f"{S3}/S3{p}_{m}.tsv", f"supplementary/S_3/S3{p}/source_data.tsv",
       ["pair_uid", "promoter_id", "highlight", "basal_log2", "enhancer_activity_log2",
        "responsiveness", *XY] if p in "dg" else ["pair_uid", *XY])
      for p, m in zip("defghi", ["mpra_equal_compatibility", "mpra_responsiveness", "mpra_inverse_basal",
                                 "ag_equal_compatibility", "ag_responsiveness", "ag_inverse_basal"])],
    (f"{S3}/S3j_enhancer_activity.tsv", "supplementary/S_3/S3j/source_data.tsv", ["library", "enhancer_id", *XY]),
    (f"{S3}/S3k_host_basal.tsv", "supplementary/S_3/S3k/source_data.tsv",
     ["library", "promoter_id", "host_id", "host_gene", *XY]),
    (f"{S3}/S3l_residualized_responsiveness.tsv", "supplementary/S_3/S3l/source_data.tsv",
     ["library", "promoter_id", "mpra_basal_log2", "observed_presp", "ag_basal_log2", "ag_responsiveness",
      "mpra_residual", "endogenous_residual"]),
    (f"{S3}/S3l_regressions.tsv", "supplementary/S_3/S3l/regressions.tsv", None),
    (f"{S3}/S3m_basal_response.tsv", "supplementary/S_3/S3m/source_data.tsv", ["library", "promoter_id", "assay", *XY]),
    (f"{S3}/S3n_mean_basal.tsv", "supplementary/S_3/S3n/source_data.tsv",
     ["library", "promoter_id", "n_hosts", *XY]),
    (f"{S3}/S3o_locus_colors.tsv", "supplementary/S_3/S3o/locus_colors.tsv", None),
    (f"{S3}/S3p_gene_class.tsv", "supplementary/S_3/S3p/source_data.tsv",
     ["library", "promoter_id", "gene_name", "gene_class", "assay", "responsiveness"]),
    (f"{S3}/S3q_motif_class.tsv", "supplementary/S_3/S3q/source_data.tsv",
     ["library", "sequence_id", "motif_families", "assay", "value"]),
    *[(f"{S3}/S3{p}_statistics.tsv", f"supplementary/S_3/S3{p}/statistics.tsv", None) for p in "bcdefghijklmnopq"],
]


def freeze_source_data(cfg: dict) -> None:
    root = Path(cfg["research_root"]) / FIGURES_ROOT
    rows = []
    for dest, src, columns in FROZEN:
        source = root / src
        frame = pd.read_csv(source, sep="\t", dtype=str, keep_default_na=False)
        if columns:
            frame = frame[columns]
        target = config.REPO_ROOT / dest
        target.parent.mkdir(parents=True, exist_ok=True)
        # Values are copied as text, so no float is re-rendered.
        frame.to_csv(target, sep="\t", index=False)
        rows.append(dict(file=Path(dest).name, source=f"{FIGURES_ROOT}/{src}", source_sha256=sha256(source),
                         columns="all" if columns is None else ",".join(columns), rows=len(frame)))
    table = pd.DataFrame(rows)
    for directory in {Path(d).parent for d, _, _ in FROZEN}:
        names = {Path(d).name for d, _, _ in FROZEN if Path(d).parent == directory}
        table.loc[table.file.isin(names)].to_csv(config.REPO_ROOT / directory / "SOURCES.tsv", sep="\t", index=False)
    print(table[["file", "rows"]].to_string(index=False))


def _stable_int_seed(*parts) -> int:
    return int(hashlib.sha256("|".join(str(p) for p in parts).encode()).hexdigest()[:16], 16)


def _dinucleotide_shuffle(seq: str, seed: int) -> str:
    """Altschul-Erickson shuffle as implemented in score_mpra_constructs.py."""
    rng = random.Random(seed)
    if len(seq) <= 2:
        return seq
    seq = seq.upper()
    edges: dict[str, list[str]] = {}
    for i in range(len(seq) - 1):
        edges.setdefault(seq[i], []).append(seq[i + 1])
    for source in edges:
        rng.shuffle(edges[source])
    index = {source: 0 for source in edges}
    stack, path = [seq[0]], []
    while stack:
        source = stack[-1]
        if source in edges and index[source] < len(edges[source]):
            stack.append(edges[source][index[source]])
            index[source] += 1
        else:
            path.append(stack.pop())
    path.reverse()
    if len(path) != len(seq):
        result = list(seq)
        rng.shuffle(result)
        return "".join(result)
    return "".join(path)


def _fetch(fasta: Path, chrom: str, start: int, end: int) -> str:
    """Fetch 0-based half-open sequence using the .fai index."""
    index = {}
    for line in Path(str(fasta) + ".fai").read_text().splitlines():
        name, length, offset, bases, width = line.split("\t")[:5]
        index[name] = (int(length), int(offset), int(bases), int(width))
    length, offset, bases, width = index[chrom]
    assert 0 <= start < end <= length
    first = offset + (start // bases) * width + start % bases
    last = offset + ((end - 1) // bases) * width + (end - 1) % bases
    with open(fasta, "rb") as handle:
        handle.seek(first)
        raw = handle.read(last - first + 1).decode()
    seq = raw.replace("\n", "").replace("\r", "")
    assert len(seq) == end - start
    return seq.upper()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source-map", default=str(config.REPO_ROOT / "config/release/mpra.yaml"))
    parser.add_argument("--fragment", default=str(config.REPO_ROOT / "resources/manifest_fragments/mpra.tsv"))
    parser.add_argument("--artifacts", nargs="*", default=list(ARTIFACTS))
    parser.add_argument("--freeze-source-data", action="store_true",
                        help="copy frozen publication tables into figures/*/source_data/ and stop")
    args = parser.parse_args()
    cfg = config.load()
    if args.freeze_source_data:
        freeze_source_data(cfg)
        return
    if not cfg.get("research_root"):
        raise SystemExit("research_root must be set in config/local.yaml")
    stager = Stager(cfg, yaml.safe_load(Path(args.source_map).read_text()))
    steps = {"mpra_reporter_observations_v1": stager.reporter_observations,
             "mpra_reporter_constructs_v1": stager.reporter_constructs,
             "mpra_reporter_alphagenome_v1": stager.reporter_predictions,
             "mpra_ingenome_alphagenome_v1": stager.ingenome,
             "mpra_promoter_annotations_v1": stager.annotations}
    for artifact in args.artifacts:
        steps[artifact]()
    stager.finish(Path(args.fragment))


if __name__ == "__main__":
    main()
