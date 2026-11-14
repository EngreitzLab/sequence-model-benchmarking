#!/usr/bin/env python3
"""Reconstruct hg38 zero-shift Task12 inputs from released allele definitions.

Inputs retain their left boundary across length changes. The released native
track metadata fixes model geometry and output tracks. No model is loaded.
"""

import argparse
import gzip
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance
from scoring.explicit_sequences import IndexedFasta
from native_sequence import assemble, digest_bytes


def build(observations, runs_path, annotation_path, fasta, dataset, out,
          checkpoints=(), params=None, allele_ids=()):
    study, model = dataset.split("_")
    run = json.loads(Path(runs_path).read_text())["runs"][dataset]
    annotation = json.loads(Path(annotation_path).read_text())
    name = "variant_effects_alleles.tsv" if study == "ve" else "swap_seq_constructs.tsv"
    alleles = pd.read_csv(Path(observations) / name, sep="\t", dtype=str, keep_default_na=False)
    if allele_ids:
        alleles = alleles[alleles.allele_id.isin(allele_ids)]
        if set(alleles.allele_id) != set(allele_ids):
            raise ValueError("Unknown allele ID")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    length, effective = run["input_length"], run["effective_input_length"]
    unique, rows = {}, []

    def add(sequence):
        uid = digest_bytes(sequence.encode())
        if uid not in unique:
            relative = Path("sequences") / uid[:2] / (uid + ".txt.gz")
            path = out / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as handle:
                handle.write(sequence.encode())
            unique[uid] = dict(sequence_id=uid, path=str(relative), length=len(sequence))
        return uid

    with IndexedFasta(fasta) as genome:
        fetch = lambda a, b: genome.fetch("chr10", a, b)
        for allele in alleles.to_dict("records"):
            a, ref = int(allele["hg38_start"]), allele["hg38_ref"]
            alt = allele["hg38_alt"] if study == "ve" else allele["cassette"]
            center = int(allele["anchor_hg38"]) if study == "ve" and allele["kind"] == "promoter" else annotation["tss"]["hg38"]
            start = center - length // 2
            reference = fetch(start, start + length)
            ref_id = add(reference)
            effective_start = start + (length - effective) // 2
            visible = effective_start <= a and a + len(ref) <= effective_start + effective
            contained = start <= a and a + len(ref) <= start + length - (len(alt) - len(ref))
            if contained:
                identity, _ = assemble(fetch, start, length, a, ref, ref)
                if identity != reference:
                    raise ValueError("Identity assembly changed the reference")
                alternate, mapping = assemble(fetch, start, length, a, ref, alt)
                alt_id = add(alternate)
            else:
                alt_id, mapping = ref_id, {"reference_start": start, "reference_end": start + length,
                    "segments": [[start, start + length, 0, length]], "edit_delta": 0}
            rows.append(dict(dataset=dataset, allele_id=allele["allele_id"], edit_id=allele["edit_id"],
                reference_start=start, reference_sequence_id=ref_id, alternate_sequence_id=alt_id,
                edit_in_effective_context=visible, edit_in_wrapper_input=contained,
                profile_is_reference_only=not contained, input_mapping=mapping,
                tss_deleted=contained and a <= annotation["tss"]["hg38"] < a + len(ref) and len(ref) != len(alt),
                observed=allele.get("observed", "True") == "True"))
    manifest = {k: run[k] for k in ["model", "study", "input_length", "effective_input_length",
        "output_bins", "output_crop_bp", "bin_width", "tracks", "selected_tracks"]}
    manifest.update(shifts=[0], orientations=["forward", "reverse_complement"],
        checkpoints=list(map(str, checkpoints)), sequences=list(unique.values()))
    if params:
        manifest[model + "_params"] = str(params)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (out / "associations.json").write_text(json.dumps(rows, indent=2) + "\n")
    provenance.write(out, step="sequence_edits_prepare_inference",
        inputs={"alleles": Path(observations) / name, "runs": runs_path, "annotation": annotation_path},
        outputs={"manifest": out / "manifest.json", "associations": out / "associations.json"},
        parameters={"dataset": dataset, "shift": 0, "reference_fasta": str(fasta),
            "reference_index_sha256": provenance.sha256(str(fasta) + ".fai"), "selected_alleles": list(allele_ids)},
        code=[__file__, HERE / "native_sequence.py"])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["observations", "runs", "annotation", "fasta", "dataset", "out-dir"]:
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--checkpoint", action="append", default=[])
    parser.add_argument("--params")
    parser.add_argument("--allele-id", action="append", default=[])
    parser.add_argument("--compare-associations", help="Released associations.tsv.gz; verify exact sequence hashes")
    args = parser.parse_args()
    rows = build(args.observations, args.runs, args.annotation, args.fasta, args.dataset,
        args.out_dir, args.checkpoint, args.params, args.allele_id)
    if args.compare_associations:
        expected = pd.read_csv(args.compare_associations, sep="\t").set_index(["dataset", "allele_id"])
        for row in rows:
            saved = expected.loc[(args.dataset, row["allele_id"])]
            for column in ["reference_start", "reference_sequence_id", "alternate_sequence_id",
                           "edit_in_effective_context", "edit_in_wrapper_input", "tss_deleted"]:
                if row[column] != saved[column]:
                    raise ValueError(f"Sequence assembly differs for {row['allele_id']} {column}")
        print(f"Exact saved sequence hashes and geometry match: {args.dataset}, {len(rows)} constructs")


if __name__ == "__main__":
    main()
