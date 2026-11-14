"""Stage exact ablation pair inputs and reference masks/specs for rescoring.

Scientific masks and row order are preserved. Files are compressed without
parsing and deduplicated by source-content hash. This is author-side staging.
"""
import argparse
import gzip
import hashlib
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import config, provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    cfg = config.load()
    research = Path(cfg["research_root"])
    release = Path(cfg["data_dir"])
    out = args.out or release / "ablations_inference_designs_v1"
    (out / "inputs").mkdir(parents=True, exist_ok=True)
    cache, rows, files = {}, [], {}

    def stage(path):
        path = Path(path)
        if path in cache:
            return cache[path]
        sha = provenance.sha256(path)
        rel = f"inputs/{sha}.tsv.gz"
        dest = out / rel
        if not dest.exists():
            with path.open("rb") as src, dest.open("wb") as raw:
                with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as compressed:
                    shutil.copyfileobj(src, compressed, length=4 * 1024**2)
        cache[path] = rel
        files[rel] = {"source": str(path.relative_to(research)), "source_sha256": sha,
                      "sha256": provenance.sha256(dest), "bytes": dest.stat().st_size}
        return rel

    for family in ("regional", "feature", "composition"):
        runs = json.loads((release / f"ablations_{family}_k562_v1/run_metadata.json").read_text())["conditions"]
        for condition, record in runs.items():
            score = research / record["source"]
            meta = json.loads(Path(str(score) + ".run.json").read_text())
            pair_path = meta.get("pairs_path") or research / "sp_analysis/data/CRISPRi/K562_pairs_input.tsv"
            row = dict(family=family, condition=condition, engine="composition" if family == "composition" and meta.get("compact_perturbation_engine_version") == "internal_composition_v1" else "standard",
                       pairs=stage(pair_path), settings=meta,
                       source_sidecar=str(Path(str(score) + ".run.json").relative_to(research)))
            for key in ("perturbation_intervals_path", "compact_perturbation_spec_path"):
                if meta.get(key):
                    row[key] = stage(meta[key])
            # Runtime paths are external configuration; retain only source provenance here.
            row["settings"] = {k: v for k, v in meta.items() if not k.endswith("_path") and k != "command"}
            first = pd.read_csv(pair_path, sep="\t", nrows=3)
            keys = {(str(r.element_chr), int(r.element_start), int(r.element_end), str(r.gene_id).split(".")[0]) for r in first.itertuples()}
            examples = []
            for chunk in pd.read_csv(score, sep="\t", chunksize=1000):
                for r in chunk.to_dict("records"):
                    key = (str(r["chr"]), int(r["start"]), int(r["end"]), str(r["TargetGeneEnsemblID"]).split(".")[0])
                    if key in keys:
                        examples.append({k: r[k] for k in ["chr", "start", "end", "TargetGeneEnsemblID", "failure_reason", "context_window", "ref_sequence_sha256", "focal_sequence_sha256s", "focal_permutation_seeds"] if k in r and pd.notna(r[k])})
                if len(examples) == len(keys):
                    break
            row["preparation_examples"] = examples
            rows.append(row)
            print(f"staged {family}/{condition}", flush=True)
    recipe = out / "conditions.json"
    recipe.write_text(json.dumps({"conditions": rows, "files": files}, indent=2) + "\n")
    files[recipe.name] = {"source": "config/release/ablations.yaml", "sha256": provenance.sha256(recipe),
                          "bytes": recipe.stat().st_size}
    manifest = []
    for name, record in files.items():
        manifest.append(dict(artifact_id="ablations_inference_designs_v1", version="v1", file=name,
                             kind="reference", sha256=record["sha256"], bytes=record["bytes"],
                             description="Exact pair-order/mask/spec input for ablation rescoring" if name != "conditions.json" else "Per-condition scoring settings and exact input checksums",
                             staging_source=record["source"], release_location="UNRESOLVED"))
    pd.DataFrame(manifest).to_csv(config.REPO_ROOT / "resources/manifest_fragments/ablations_inference.tsv", sep="\t", index=False)
    print(f"{len(rows)} conditions; {len(files)-1} unique input files")


if __name__ == "__main__":
    main()
