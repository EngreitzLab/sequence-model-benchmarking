"""Collect freshly inferred ablation conditions into downstream release schemas."""
import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import config, provenance
from release.stage_ablations import SCORE_COLUMNS, RUN_KEYS, Writer, read_scores


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family", choices=["regional", "feature", "composition"], required=True)
    parser.add_argument("--designs", type=Path, required=True)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    recipes = json.loads((args.designs / "conditions.json").read_text())["conditions"]
    recipes = [row for row in recipes if row["family"] == args.family]
    args.out.mkdir(parents=True, exist_ok=True)
    inputs, runs, comparison_identity = {}, {}, None
    for row in recipes:
        condition = row["condition"]
        path = args.predictions / args.family / condition / "scores.tsv"
        sidecar = Path(str(path) + ".run.json")
        guard = Path(str(path) + ".resume.json")
        identity = json.loads(guard.read_text())
        if identity["family"] != args.family or identity["condition"] != condition:
            raise ValueError("Resume identity does not match the requested condition")
        shared = {"checkpoint_sha256": identity["checkpoint_sha256"],
                  "inputs": {k: identity["inputs"][k] for k in ["designs", "annotation", "metadata"]},
                  "fasta": identity["fasta"], "adapter": identity["code"]["adapter"]}
        if comparison_identity is not None and shared != comparison_identity:
            raise ValueError("Ablation conditions use different checkpoint, reference, design or adapter identities")
        comparison_identity = shared
        inputs[condition], inputs[condition + "_run"], inputs[condition + "_resume"] = path, sidecar, guard
        settings = json.loads(sidecar.read_text())
        runs[condition] = {"source": str(path.relative_to(config.REPO_ROOT)) if path.is_relative_to(config.REPO_ROOT) else path.name,
                           "sha256": provenance.sha256(path), "sidecar_sha256": provenance.sha256(sidecar),
                           "run": {k: settings.get(k) for k in RUN_KEYS} |
                                  {"checkpoint_sha256": identity["checkpoint_sha256"]},
                           "resume_identity_sha256": provenance.sha256(guard), "resume_identity": identity}
    writer = Writer(args.out / "scores.tsv.gz", SCORE_COLUMNS)
    try:
        for row in recipes:
            writer.add(read_scores(args.predictions / args.family / row["condition"] / "scores.tsv", row["condition"]))
    finally:
        writer.close()
    outputs = {"scores": args.out / "scores.tsv.gz"}
    names = ["labels.tsv.gz", "mask_geometry.tsv.gz" if args.family == "regional" else "conditions.tsv"]
    for name in names:
        inputs[name], outputs[name] = args.reference / name, args.out / name
        shutil.copyfile(inputs[name], outputs[name])
    outputs["metadata"] = args.out / "run_metadata.json"
    outputs["metadata"].write_text(json.dumps({"conditions": runs, "source": "new repository inference"}, indent=2) + "\n")
    provenance.write(args.out, step=f"ablations_collect_{args.family}", inputs=inputs,
                     outputs=outputs, parameters={"conditions": len(recipes)}, code=[__file__])


if __name__ == "__main__":
    main()
