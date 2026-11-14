#!/usr/bin/env python3
"""Reduce native saved profiles to per-member sums using the Task12 readouts."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance
import seqedits
from verify_reduction import head_transforms, track_metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["manifest", "associations", "profiles", "observations", "annotation", "config", "out-dir"]:
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    run = json.loads(args.manifest.read_text())
    associations = json.loads(args.associations.read_text())
    annotation = json.loads(args.annotation.read_text())
    cfg = yaml.safe_load(args.config.read_text())
    study, model = run["study"], run["model"]
    name = "variant_effects_alleles.tsv" if study == "ve" else "swap_seq_constructs.tsv"
    alleles = pd.read_csv(args.observations / name, sep="\t", dtype=str, keep_default_na=False).set_index("allele_id")
    meta, rows, profiles_read = track_metadata(run), [], {}
    fingerprint = provenance.sha256(args.manifest)
    for a in associations:
        allele = alleles.loc[a["allele_id"]]
        start = int(allele.hg38_start) - a["reference_start"]
        ref_len = len(allele.hg38_ref)
        alt_len = len(allele.hg38_alt if study == "ve" else allele.cassette)
        cage = cfg["readouts"]["cage"]["interval"]
        masks = {"cage": [(cage[1] - a["reference_start"], cage[2] - a["reference_start"])]}
        if model != "enformer":
            masks["rna"] = [(s-a["reference_start"], e-a["reference_start"]) for s,e in annotation["hg38_exon_union"]]
        for checkpoint in range(len(run["checkpoints"])):
            for orientation in run["orientations"]:
                sums = {}
                for role in ["reference", "alternate"]:
                    uid = a[role + "_sequence_id"]
                    path = args.profiles / "profiles" / str(checkpoint) / orientation / uid[:2] / (uid + ".npz")
                    if str(path) not in profiles_read:
                        profiles_read[str(path)] = dict(bytes=path.stat().st_size, sha256=provenance.sha256(path))
                    with np.load(path, allow_pickle=False) as profile:
                        metadata = json.loads(str(profile["metadata"]))
                        for column, expected in [("sequence_id", uid), ("checkpoint", checkpoint), ("orientation", orientation),
                                                 ("manifest_sha256", fingerprint), ("purpose", "profile")]:
                            if metadata[column] != expected:
                                raise ValueError(f"Profile identity mismatch: {path}, {column}")
                        for readout, mask in masks.items():
                            head = ("rna_seq" if readout == "rna" else "cage") if model == "ag" else "human"
                            tracks = run["tracks"][head]
                            values = profile[head]
                            if values.shape != (run["output_bins"], len(tracks)) or not np.isfinite(values).all():
                                raise ValueError(f"Invalid native profile: {path}, {head}")
                            columns, inverse = head_transforms(model, head, tracks, meta)
                            if orientation == "reverse_complement":
                                values = seqedits.restore_reverse_complement(values, columns)
                            if inverse:
                                values = inverse(values)
                            if role == "alternate" and a["edit_in_wrapper_input"]:
                                total = seqedits.aligned_integrate(values, mask, run["output_crop_bp"], run["bin_width"], start, ref_len, alt_len)
                            else:
                                total = seqedits.integrate(values, mask, run["output_crop_bp"], run["bin_width"])
                            selected = [tracks.index(t) for t in cfg["readouts"][readout]["tracks"][model]]
                            sums[role, readout] = float(total[selected].sum())
                for readout, mask in masks.items():
                    rows.append(dict(dataset=study+"_"+model, study=study, model=model, genome="hg38",
                        allele_id=a["allele_id"], edit_id=a["edit_id"], shift=0, checkpoint=checkpoint,
                        orientation=orientation, readout=readout, reference_sum=sums["reference",readout],
                        alternate_sum=sums["alternate",readout], reference_mask_bp=sum(e-s for s,e in mask),
                        reference_tss=annotation["tss"]["hg38"], eligible=a["edit_in_effective_context"],
                        observed_construct=a["observed"], tss_deleted=a["tss_deleted"],
                        reference_sequence_id=a["reference_sequence_id"], alternate_sequence_id=a["alternate_sequence_id"]))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    output = args.out_dir / "member_sums.tsv.gz"
    pd.DataFrame(rows).to_csv(output, sep="\t", index=False)
    audit = args.out_dir / "profiles_audit.json"
    audit.write_text(json.dumps(profiles_read, indent=2) + "\n")
    provenance.write(args.out_dir, step="sequence_edits_reduce_profiles",
        inputs={"manifest": args.manifest, "associations": args.associations, "config": args.config,
            "annotation": args.annotation, "alleles": args.observations / name},
        outputs={"member_sums": output, "profiles_audit": audit}, parameters={"manifest_sha256": fingerprint},
        code=[__file__, HERE / "verify_reduction.py", HERE / "seqedits.py"])


if __name__ == "__main__":
    main()
