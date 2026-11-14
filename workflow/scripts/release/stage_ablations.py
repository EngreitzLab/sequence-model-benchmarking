"""Stage the sequence-ablation release artifacts from the research workspace.

Author-side only. Reads ``research_root`` and ``config/release/ablations.yaml``
and writes ``<out>/<artifact_id>/...``. Every staged value is copied as text
from the scorer outputs; staging selects rows and columns and adds condition
labels, but never recomputes or rounds a value.

Artifacts
---------
ablations_regional_k562_v1
    labels.tsv.gz       pair labels and gene IDs (CRISPRi benchmark table)
    scores.tsv.gz       one row per pair x condition (native + 15 edited)
    mask_geometry.tsv.gz  exon-protected regional mask intervals per pair
    run_metadata.json   scorer settings per condition and source checksums
ablations_feature_k562_v1
    labels.tsv.gz, scores.tsv.gz (native_n3 + 12 x [actual + 4 translated]),
    conditions.tsv, run_metadata.json
ablations_composition_k562_v1
    labels.tsv.gz (all benchmark pairs), scores.tsv.gz (native score,
    reference-only native RNA and 32 compositions, all scored rows),
    conditions.tsv, run_metadata.json

Usage::

    python workflow/scripts/release/stage_ablations.py \
        --source-map config/release/ablations.yaml --out results/release
    python workflow/scripts/release/stage_ablations.py --frozen-only ...
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))
from common import config as smb_config  # noqa: E402

SCORE_COLUMNS = [
    "pair_id",
    "condition",
    "failure_reason",
    "is_within_context",
    "context_window",
    "track_index",
    "permute_width",
    "n_permutations",
    "mean_lfc",
    "score_oriented",
    "perm_mean_lfcs",
    "ref_log2_sum",
    "mean_alt_log2_sum",
    "reference_target_sum",
    "focal_permutation_seeds",
    "background_replicate",
    "reference_shuffle_seed",
    "mask_condition",
    "control_replicate",
    "identity_perturbation",
    "mask_bp",
    "actual_mask_bp",
    "translated_mask_bp",
    "translated_offset",
    "feature_control_intersection_bp",
    "reference_changed_bp",
    "bp_perturbed",
    "internal_bp_available",
    "internal_bp_perturbed",
    "Regulated",
    "ValidConnection",
]
RUN_KEYS = [
    "center_strategy",
    "fixed_context",
    "track_config",
    "n_permutations",
    "permute_width",
    "shuffle_mode",
    "seed",
    "seed_policy",
    "shuffle_engine",
    "focal_seed_namespace",
    "reference_seed_namespace",
    "perturbation_as_reference",
    "perturbation_condition",
    "score_reference_only",
    "target_mode",
    "target_aggregation",
    "target_transform",
    "target_epsilon",
    "scorer_source_sha256",
    "perturbation_manifest_sha256",
    "compact_perturbation_spec_sha256",
    "compact_perturbation_engine_version",
]


def sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def pair_id(frame, chrom, start, end, gene):
    return (
        frame[chrom].astype(str)
        + ":"
        + frame[start].astype(str)
        + "-"
        + frame[end].astype(str)
        + "|"
        + frame[gene].astype(str)
    )


class Writer:
    """Append string tables to one gzip TSV with a fixed column order."""

    def __init__(self, path: Path, columns):
        self.path, self.columns, self.rows = path, list(columns), 0
        path.parent.mkdir(parents=True, exist_ok=True)
        self.handle = gzip.GzipFile(path, "wb", mtime=0)
        self.handle.write(("\t".join(self.columns) + "\n").encode())

    def add(self, frame: pd.DataFrame):
        frame = frame.reindex(columns=self.columns).fillna("")
        text = frame.to_csv(sep="\t", index=False, header=False, lineterminator="\n")
        self.handle.write(text.encode())
        self.rows += len(frame)

    def close(self):
        self.handle.close()


def read_scores(path: Path, condition: str, labels: pd.DataFrame | None = None):
    """Read a scorer TSV as text, keep SCORE_COLUMNS and attach condition."""
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "pair_id" not in frame:
        frame["pair_id"] = pair_id(frame, "chr", "start", "end", "TargetGeneEnsemblID")
    assert frame.pair_id.is_unique, path
    frame["condition"] = condition
    if labels is not None:
        common = frame.pair_id.isin(labels.index)
        for column in ["Regulated", "ValidConnection"]:
            mine = frame.loc[common, column].str.lower()
            gold = labels.loc[frame.loc[common, "pair_id"], column].str.lower().to_numpy()
            assert (mine.to_numpy() == gold).all(), (path, column)
    keep = [c for c in SCORE_COLUMNS if c in frame]
    return frame[keep]


def run_record(path: Path, root: Path) -> dict:
    sidecar = Path(str(path) + ".run.json")
    record = {"source": str(path.relative_to(root)), "sha256": sha256(path)}
    if sidecar.exists():
        run = json.loads(sidecar.read_text())
        record["run"] = {k: run.get(k) for k in RUN_KEYS if k in run}
        record["sidecar_sha256"] = sha256(sidecar)
    return record


def load_labels(root: Path, source: dict) -> pd.DataFrame:
    gold = pd.read_csv(root / source["labels"], sep="\t", dtype=str, keep_default_na=False)
    gold["pair_id"] = pair_id(gold, "chrom", "chromStart", "chromEnd", "measuredGeneEnsemblId")
    gold = gold.set_index("pair_id", verify_integrity=True)
    return gold


def write_labels(gold: pd.DataFrame, ids, path: Path):
    cols = ["chrom", "chromStart", "chromEnd", "measuredGeneEnsemblId", "measuredGeneSymbol",
            "Regulated", "ValidConnection", "Significant", "EffectSize", "distanceToTSS"]
    table = gold.loc[sorted(ids), cols].rename(columns={"measuredGeneEnsemblId": "gene_id"})
    table.index.name = "pair_id"
    table.reset_index().to_csv(path, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})


def stage_regional(root, source, gold, out):
    spec = source["regional"]
    folder = out / spec["artifact_id"]
    folder.mkdir(parents=True, exist_ok=True)
    writer = Writer(folder / "scores.tsv.gz", SCORE_COLUMNS)
    records = {}
    native = read_scores(root / spec["native"], "native", gold)
    writer.add(native)
    records["native"] = run_record(root / spec["native"], root)
    for region in spec["regions"]:
        for rep in spec["backgrounds"]:
            condition = f"{region}_b{rep}"
            path = root / spec["edited_dir"] / f"{condition}.tsv"
            frame = read_scores(path, condition, gold)
            assert set(frame.pair_id) == set(native.pair_id), condition
            writer.add(frame)
            records[condition] = run_record(path, root)
    writer.close()
    geometry = pd.read_csv(root / spec["geometry"], sep="\t", dtype=str, keep_default_na=False)
    assert set(geometry.pair_id) == set(native.pair_id)
    geometry.to_csv(folder / "mask_geometry.tsv.gz", sep="\t", index=False,
                    compression={"method": "gzip", "mtime": 0})
    write_labels(gold, native.pair_id, folder / "labels.tsv.gz")
    meta = dict(artifact_id=spec["artifact_id"], conditions=records,
                geometry=dict(source=spec["geometry"], sha256=sha256(root / spec["geometry"])),
                labels=dict(source=source["labels"], sha256=sha256(root / source["labels"])),
                selection="All rows of the native and 15 edited scorer outputs; columns in SCORE_COLUMNS; "
                          "geometry copied whole; labels restricted to the 9,512 cohort pairs")
    (folder / "run_metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    return folder


def stage_feature(root, source, gold, out):
    spec = source["feature"]
    base = root / spec["root"]
    folder = out / spec["artifact_id"]
    folder.mkdir(parents=True, exist_ok=True)
    plan = pd.read_csv(base / spec["plan"], sep="\t")
    writer = Writer(folder / "scores.tsv.gz", SCORE_COLUMNS)
    records = {}
    native = read_scores(base / spec["native"], "native_n3", gold)
    writer.add(native)
    records["native_n3"] = run_record(base / spec["native"], root)
    rows = []
    for item in plan.itertuples():
        path = Path(item.output_path)
        assert path.is_relative_to(base), path
        frame = read_scores(path, item.condition, gold)
        assert len(frame) == item.n_pairs, item.condition
        writer.add(frame)
        records[item.condition] = run_record(path, root)
        parts = item.condition.split("__")
        rows.append(dict(condition=item.condition, group=item.group, feature=item.feature_class,
                         spatial_range=item.spatial_range, mask_condition=parts[2],
                         control=parts[3] if parts[2] == "translated" else "",
                         background=parts[-1], n_pairs=item.n_pairs,
                         pairs_sha256=item.pairs_sha256, manifest_sha256=item.manifest_sha256))
    writer.close()
    pd.DataFrame(rows).to_csv(folder / "conditions.tsv", sep="\t", index=False)
    write_labels(gold, native.pair_id, folder / "labels.tsv.gz")
    meta = dict(artifact_id=spec["artifact_id"], conditions=records,
                plan=dict(source=str(Path(spec["root"]) / spec["plan"]), sha256=sha256(base / spec["plan"])),
                labels=dict(source=source["labels"], sha256=sha256(root / source["labels"])),
                selection="All rows of native_n3 and the 60 production outputs listed in active_conditions.tsv; "
                          "pairs absent from an actual output had empty actual masks and were not scored")
    (folder / "run_metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    return folder


def stage_composition(root, source, gold, out):
    spec = source["composition"]
    t5 = root / spec["task5"]
    folder = out / spec["artifact_id"]
    folder.mkdir(parents=True, exist_ok=True)
    writer = Writer(folder / "scores.tsv.gz", SCORE_COLUMNS)
    records, rows = {}, []
    for name, rel in [("native", spec["native_score"]), ("native_rna", spec["native_rna"])]:
        writer.add(read_scores(t5 / rel, name, gold))
        records[name] = run_record(t5 / rel, root)
    for name, rel in spec["historical"].items():
        layout, style, fraction = name.split("_")
        writer.add(read_scores(t5 / rel, name, gold))
        records[name] = run_record(t5 / rel, root)
        rows.append(dict(condition=name, layout=layout, style=style, fraction=int(fraction), round="historical"))
    batch = json.loads((root / spec["batch"]).read_text())
    for item in batch["conditions"]:
        layout, kind = item["group"].split("_")
        style = "permutation" if kind == "random" else "uniform"
        name = f"{layout}_{style}_{item['fraction']}"
        path = root / spec["batch_root"] / batch["result_dir"] / item["output"]
        writer.add(read_scores(path, name, gold))
        records[name] = run_record(path, root)
        rows.append(dict(condition=name, layout=layout, style=style, fraction=item["fraction"], round="round4"))
    writer.close()
    pd.DataFrame(rows).to_csv(folder / "conditions.tsv", sep="\t", index=False)
    write_labels(gold, gold.index, folder / "labels.tsv.gz")
    meta = dict(artifact_id=spec["artifact_id"], conditions=records,
                batch=dict(source=spec["batch"], sha256=sha256(root / spec["batch"])),
                labels=dict(source=source["labels"], sha256=sha256(root / source["labels"])),
                selection="All rows of the 34 scorer outputs (including failed or out-of-context rows); "
                          "pair_id built as chr:start-end|TargetGeneEnsemblID where absent; labels for every benchmark pair")
    (folder / "run_metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    return folder


def copy_frozen(root, source):
    copied = {}
    for mapping in ["frozen_tables", "assets"]:
        for dest, src in source.get(mapping, {}).items():
            target = REPO / dest
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / src, target)
            copied[dest] = dict(source=src, sha256=sha256(target))
    (REPO / "figures/supplementary/figure_s2/source_data/ablations_sources.json").write_text(
        json.dumps(copied, indent=2) + "\n")
    return copied


def manifest_rows(folders, source_map):
    rows = []
    for folder in folders:
        artifact = folder.name
        for path in sorted(folder.iterdir()):
            kind = "observation" if path.name.startswith("labels") else (
                "reference" if path.name.startswith("mask_geometry") else (
                    "intermediate" if path.suffix == ".json" or path.name == "conditions.tsv" else "prediction"))
            rows.append(dict(artifact_id=artifact, version=artifact.rsplit("_", 1)[-1], file=path.name,
                             kind=kind, sha256=sha256(path), bytes=path.stat().st_size,
                             description=DESCRIPTIONS.get((artifact.split("_")[1], path.name), ""),
                             staging_source=f"config/release/ablations.yaml:{artifact.split('_')[1]}",
                             release_location="UNRESOLVED"))
    return pd.DataFrame(rows)


DESCRIPTIONS = {
    ("regional", "scores.tsv.gz"): "Pair x condition AlphaGenome permutation scores (mean and per-shuffle focal LFC) and reference RNA exon sums, native plus 5 regions x 3 reference shuffles",
    ("regional", "mask_geometry.tsv.gz"): "Exon-protected regional mask intervals, original intervals, target-gene exon union and focal-window overlaps per pair",
    ("regional", "labels.tsv.gz"): "CRISPRi labels and target genes for the 9,512-pair regional cohort",
    ("regional", "run_metadata.json"): "Scorer settings and source checksums per condition",
    ("feature", "scores.tsv.gz"): "Pair x condition scores and reference RNA for native_n3 and 12 feature/range actual masks with 4 translated controls each",
    ("feature", "conditions.tsv"): "Feature-specific condition map (feature, range, actual/translated, background)",
    ("feature", "labels.tsv.gz"): "CRISPRi labels and target genes for the 9,516 native pairs",
    ("feature", "run_metadata.json"): "Scorer settings and source checksums per condition",
    ("composition", "scores.tsv.gz"): "All scored rows for the native permutation run, reference-only native RNA and 32 composition-control backgrounds",
    ("composition", "conditions.tsv"): "Composition condition map (layout, method, fraction, round)",
    ("composition", "labels.tsv.gz"): "CRISPRi labels and validity for all K562 benchmark pairs",
    ("composition", "run_metadata.json"): "Scorer settings and source checksums per condition",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--source-map", default=str(REPO / "config/release/ablations.yaml"))
    parser.add_argument("--out", default=None, help="release directory (default: data_dir)")
    parser.add_argument("--manifest", default=str(REPO / "resources/manifest_fragments/ablations.tsv"))
    parser.add_argument("--only", nargs="*", choices=["regional", "feature", "composition"])
    parser.add_argument("--frozen-only", action="store_true")
    args = parser.parse_args()
    cfg = smb_config.load()
    root = Path(cfg["research_root"])
    source = yaml.safe_load(Path(args.source_map).read_text())
    copy_frozen(root, source)
    if args.frozen_only:
        return
    out = Path(args.out) if args.out else Path(cfg["data_dir"])
    gold = load_labels(root, source)
    steps = {"regional": stage_regional, "feature": stage_feature, "composition": stage_composition}
    for name in args.only or steps:
        folder = steps[name](root, source, gold, out)
        print(f"staged {folder}", flush=True)
    folders = [out / source[k]["artifact_id"] for k in steps if (out / source[k]["artifact_id"]).exists()]
    manifest_rows(folders, source).to_csv(args.manifest, sep="\t", index=False)


if __name__ == "__main__":
    main()
