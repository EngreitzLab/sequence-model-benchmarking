#!/usr/bin/env python3
"""Reconstruct hg38 zero-shift Task12 inputs from released allele definitions.

Inputs retain their left boundary across length changes. The released native
track metadata fixes model geometry and output tracks. No model is loaded.

Modes:

- Manuscript (``--observations``, ``--runs``, ``--annotation``,
  ``--dataset <study>_<model>``): the PPIF Variant-EFFECTS and SWAP-seq
  inputs. ``--dataset <study>_ag2`` writes the AG2 call manifest on the AG1
  inputs, with the request tracks of ``--ag2-tracks`` (the deposited
  ``<study>_selected_tracks.tsv``).
- User edit set (``--edits``, ``--genes``, ``--model``, ``--edit-tracks``):
  the output of ``prepare_edits.py`` with the same assembly, geometry and
  orientations, and the target gene's GENCODE v46 exon union as the readout.
"""

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import provenance
from scoring.explicit_sequences import IndexedFasta
from native_sequence import assemble, digest_bytes
import seqedits

# Manuscript geometry (inference_runs.json ve_ag/swap_ag and ve_cerberus/swap_cerberus;
# AG2 takes the AG1 inputs). Checked against the released runs in the tests.
GEOMETRY = {
    "ag": {"input_length": 1048576, "effective_input_length": 1048576, "output_bins": 1048576,
           "output_crop_bp": 0, "bin_width": 1},
    "cerberus": {"input_length": 786432, "effective_input_length": 786432, "output_bins": 24576,
                 "output_crop_bp": 0, "bin_width": 32},
    "ag2": {"input_length": 1048576, "effective_input_length": 1048576, "output_bins": 1048576,
            "output_crop_bp": 0, "bin_width": 1},
}
HEADS = {"ag": "rna_seq", "cerberus": "human"}
ORIENTATIONS = ["forward", "reverse_complement"]


class SequenceWriter:
    """Unique gzipped sequences under ``sequences/<id[:2]>/<id>.txt.gz`` (mtime 0)."""

    def __init__(self, out, write=True):
        self.out, self.write, self.unique = Path(out), write, {}

    def __call__(self, sequence):
        uid = digest_bytes(sequence.encode())
        if uid not in self.unique:
            relative = Path("sequences") / uid[:2] / (uid + ".txt.gz")
            if self.write:
                path = self.out / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as handle:
                    handle.write(sequence.encode())
            self.unique[uid] = dict(sequence_id=uid, path=str(relative), length=len(sequence))
        return uid


def edit_inputs(fetch, center, length, effective, a, ref, alt, add):
    """Reference and alternate inputs of one edit centred on ``center``.

    The window starts at ``center - length // 2``. A contained edit (the
    replacement and the native right flank fit the input) is assembled with a
    fixed left boundary after the identity-edit check; otherwise the
    alternate is the reference (reference-only diagnostics).
    """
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
    return start, ref_id, alt_id, mapping, visible, contained


def build(observations, runs_path, annotation_path, fasta, dataset, out,
          checkpoints=(), params=None, allele_ids=(), ag2_tracks=None):
    study, model = dataset.split("_")
    run = json.loads(Path(runs_path).read_text())["runs"][study + "_ag" if model == "ag2" else dataset]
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
    add, rows = SequenceWriter(out), []

    with IndexedFasta(fasta) as genome:
        fetch = lambda a, b: genome.fetch("chr10", a, b)
        for allele in alleles.to_dict("records"):
            a, ref = int(allele["hg38_start"]), allele["hg38_ref"]
            alt = allele["hg38_alt"] if study == "ve" else allele["cassette"]
            center = int(allele["anchor_hg38"]) if study == "ve" and allele["kind"] == "promoter" else annotation["tss"]["hg38"]
            start, ref_id, alt_id, mapping, visible, contained = edit_inputs(
                fetch, center, length, effective, a, ref, alt, add)
            rows.append(dict(dataset=dataset, allele_id=allele["allele_id"], edit_id=allele["edit_id"],
                reference_start=start, reference_sequence_id=ref_id, alternate_sequence_id=alt_id,
                edit_in_effective_context=visible, edit_in_wrapper_input=contained,
                profile_is_reference_only=not contained, input_mapping=mapping,
                tss_deleted=contained and a <= annotation["tss"]["hg38"] < a + len(ref) and len(ref) != len(alt),
                observed=allele.get("observed", "True") == "True"))
    if model == "ag2":
        manifest = ag2_manuscript_manifest(study, run, ag2_tracks, list(add.unique.values()))
    else:
        manifest = {k: run[k] for k in ["model", "study", "input_length", "effective_input_length",
            "output_bins", "output_crop_bp", "bin_width", "tracks", "selected_tracks"]}
        manifest.update(shifts=[0], orientations=["forward", "reverse_complement"],
            checkpoints=list(map(str, checkpoints)), sequences=list(add.unique.values()))
        if params:
            manifest[model + "_params"] = str(params)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (out / "associations.json").write_text(json.dumps(rows, indent=2) + "\n")
    inputs = {"alleles": Path(observations) / name, "runs": runs_path, "annotation": annotation_path}
    if ag2_tracks:
        inputs["ag2_tracks"] = ag2_tracks
    provenance.write(out, step="sequence_edits_prepare_inference",
        inputs=inputs,
        outputs={"manifest": out / "manifest.json", "associations": out / "associations.json"},
        parameters={"dataset": dataset, "shift": 0, "reference_fasta": str(fasta),
            "reference_index_sha256": provenance.sha256(str(fasta) + ".fai"), "selected_alleles": list(allele_ids)},
        code=[__file__, HERE / "native_sequence.py"])
    return rows


# ------------------------------------------------------------------ AG2 manuscript


def ag2_manuscript_conditions(selected_tracks) -> dict:
    """Request conditions of the deposited ``<study>_selected_tracks.tsv``, in file order."""
    tracks = pd.read_csv(selected_tracks, sep="\t", dtype=str, keep_default_na=False)
    conditions = {}
    for label, group in tracks.groupby("condition_label", sort=False):
        heads = list(dict.fromkeys(group["head"].str.upper()))
        conditions[label] = {"condition": group["condition"].iloc[0], "heads": heads, "tracks": {
            h: [f"{r['name']}|{r['strand']}" for r in group[group["head"].str.upper() == h]
                .sort_values("column", key=lambda c: c.astype(int)).to_dict("records")]
            for h in heads}}
    return conditions


def ag2_manuscript_manifest(study, run, selected_tracks, sequences) -> dict:
    """Task 15 AG2 manifest on the AG1 inputs (research ``build_task15_ag2_manifests.py``)."""
    if not selected_tracks:
        raise ValueError("--dataset <study>_ag2 needs --ag2-tracks (<study>_selected_tracks.tsv)")
    if run["input_length"] != GEOMETRY["ag2"]["input_length"] or run["bin_width"] != 1:
        raise ValueError("AG2 uses the 1,048,576 bp AG1 inputs at 1 bp")
    conditions = ag2_manuscript_conditions(selected_tracks)
    return {"study": study, "model": "ag2", **{k: GEOMETRY["ag2"][k] for k in GEOMETRY["ag2"]},
            "orientations": ORIENTATIONS, "shifts": [0], "output_resolution": 1,
            "float_dtype": "float32",
            "profile_orientation": "native; reverse-complement arrays are not reversed or strand-swapped",
            "conditions": conditions, "identity_sequence_id": sequences[0]["sequence_id"],
            "calls_expected": len(conditions) * (len(sequences) * len(ORIENTATIONS) + 2),
            "sequences": sequences}


# ------------------------------------------------------------------ user edit sets


def readout_in_output(mask, start, a, ref_len, alt_len, geometry, contained, zeros):
    """Whether the reducer can integrate ``mask`` on the reference and the alternate."""
    relative = [(s - start, e - start) for s, e in mask]
    crop, width = geometry["output_crop_bp"], geometry["bin_width"]
    try:
        seqedits.integrate(zeros, relative, crop, width)
        if contained:
            seqedits.aligned_integrate(zeros, relative, crop, width, a - start, ref_len, alt_len)
    except ValueError:
        return False
    return True


def build_user(edits_path, genes_path, model, tracks_path, fasta, out, cohort, anchor,
               checkpoints=(), params=None, conditioning_name=None, write_sequences=True,
               geometry=None):
    """Manifest and associations of one user edit set and model (``ag``, ``cerberus``, ``ag2``).

    ``failure_reason`` per edit: ``missing_annotation`` (gene not in GENCODE
    v46), ``window_outside_chromosome`` (an input would leave the
    chromosome), ``readout_outside_input`` (part of the exon union, or its
    aligned alternate image, is outside the model output), ``edit_outside_input``
    (out of wrapper: reference-only diagnostics), else ``scored``. Only
    ``scored`` edits are eligible.
    """
    geometry = geometry or GEOMETRY[model]
    edits = pd.read_csv(edits_path, sep="\t", dtype=str, keep_default_na=False)
    genes = json.loads(Path(genes_path).read_text())
    tracks = json.loads(Path(tracks_path).read_text())
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    add = SequenceWriter(out, write_sequences)
    length, effective = geometry["input_length"], geometry["effective_input_length"]
    zeros = np.zeros((geometry["output_bins"], 1), dtype=np.float32)
    rows, undetermined = [], []
    with IndexedFasta(fasta) as genome:
        for edit in edits.to_dict("records"):
            a, ref, alt, chrom = int(edit["start"]), edit["ref"], edit["alt"], edit["chrom"]
            base = dict(dataset=f"{cohort}_{model}", cohort=cohort, model=model, edit_id=edit["edit_id"],
                        gene_id=edit["gene_id"], chrom=chrom, edit_start=a, ref_length=len(ref),
                        alt_length=len(alt))
            if edit["failure_reason"] == "missing_annotation":
                rows.append({**base, "failure_reason": "missing_annotation", "eligible": False})
                continue
            gene = genes[edit["gene_id"]]
            if model != "ag2":
                selected = tracks["readout_tracks"][gene["strand"]]
                if not isinstance(selected, list):
                    undetermined.append(f"{edit['edit_id']} ({gene['gene_id']}, {gene['strand']}): {selected}")
            center = int(edit["anchor_position"])
            start = center - length // 2
            right = start + length + max(0, len(ref) - len(alt))
            chrom_length = genome.records[chrom].length
            mask = [tuple(e) for e in gene["exon_union"]]
            base.update(gene_strand=gene["strand"], gene_tss=gene["tss"], anchor=anchor,
                        anchor_position=center, readout_mask=[list(e) for e in mask],
                        readout_mask_bp=sum(e - s for s, e in mask))
            if start < 0 or right > chrom_length:
                rows.append({**base, "reference_start": start, "failure_reason": "window_outside_chromosome",
                             "eligible": False})
                continue
            fetch = lambda x, y, c=chrom: genome.fetch(c, x, y)
            start, ref_id, alt_id, mapping, visible, contained = edit_inputs(
                fetch, center, length, effective, a, ref, alt, add)
            inside = gene["chrom"] == chrom and readout_in_output(
                mask, start, a, len(ref), len(alt), geometry, contained, zeros)
            if not inside:
                reason = "readout_outside_input"
            elif not (visible and contained):
                reason = "edit_outside_input"
            else:
                reason = "scored"
            rows.append({**base, "reference_start": start, "reference_sequence_id": ref_id,
                         "alternate_sequence_id": alt_id, "edit_in_effective_context": visible,
                         "edit_in_wrapper_input": contained, "profile_is_reference_only": not contained,
                         "readout_in_output": inside, "input_mapping": mapping,
                         "tss_deleted": contained and a <= gene["tss"] < a + len(ref) and len(ref) != len(alt),
                         "failure_reason": reason, "eligible": reason == "scored"})
    if undetermined:
        raise ValueError(f"The {tracks.get('rule')} track rule gives no track for {len(undetermined)} edits: "
                         + "; ".join(undetermined[:5]) + ". List the tracks explicitly.")
    sequences = list(add.unique.values())
    if not sequences:
        counts = pd.Series([r["failure_reason"] for r in rows]).value_counts().to_dict()
        raise ValueError(f"No edit of {cohort} can be prepared for {model}: {counts}")
    settings = {"name": cohort, "anchor": anchor, "readout": "rna", "edits_sha256": provenance.sha256(edits_path),
                "genes_sha256": provenance.sha256(genes_path)}
    if model == "ag2":
        manifest = {"study": cohort, "model": "ag2", **geometry, "orientations": ORIENTATIONS,
                    "shifts": [0], "output_resolution": geometry["bin_width"], "float_dtype": "float32",
                    "profile_orientation": "native; reverse-complement arrays are not reversed or strand-swapped",
                    "conditions": {}, "readouts": {}}
        for arm, spec in tracks["arms"].items():
            manifest["conditions"][arm] = {
                "condition": spec["condition"], "conditioned": spec["conditioned"],
                "conditioning_name": spec["conditioning_name"], "heads": [spec["head"]],
                "tracks": {spec["head"]: spec["saved"]}}
            manifest["readouts"][arm] = {"head": spec["head"].lower(), **spec["readout"]}
        manifest.update(identity_sequence_id=sequences[0]["sequence_id"],
                        calls_expected=len(tracks["arms"]) * (len(sequences) * len(ORIENTATIONS) + 2),
                        edit_cohort=settings, sequences=sequences)
    else:
        head = HEADS[model]
        manifest = {"model": model, "study": cohort, **geometry,
                    "tracks": {head: tracks["output_tracks"]}, "selected_tracks": tracks["selected_tracks"],
                    "shifts": [0], "orientations": ORIENTATIONS, "checkpoints": list(map(str, checkpoints)),
                    "readout_tracks": {s: v for s, v in tracks["readout_tracks"].items() if isinstance(v, list)},
                    "edit_cohort": {**settings, "track_rule": tracks["rule"], "biosample": tracks["biosample"]},
                    "sequences": sequences}
        if params:
            manifest[model + "_params"] = str(params)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (out / "associations.json").write_text(json.dumps(rows, indent=2) + "\n")
    counts = pd.Series([r["failure_reason"] for r in rows]).value_counts().to_dict()
    provenance.write(out, step="sequence_edits_prepare_edit_cohort",
        inputs={"edits": edits_path, "genes": genes_path, "tracks": tracks_path},
        outputs={"manifest": out / "manifest.json", "associations": out / "associations.json"},
        parameters={"cohort": cohort, "model": model, "anchor": anchor, "shift": 0,
                    "geometry": geometry, "failure_reason": counts, "sequences": len(sequences),
                    "reference_fasta": str(fasta),
                    "reference_index_sha256": provenance.sha256(str(fasta) + ".fai")},
        code=[__file__, HERE / "native_sequence.py", HERE / "seqedits.py"])
    return rows, manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["observations", "runs", "annotation", "dataset", "edits", "genes", "edit-tracks",
                 "cohort", "ag2-tracks"]:
        parser.add_argument("--" + name)
    parser.add_argument("--model", choices=sorted(GEOMETRY))
    parser.add_argument("--anchor", choices=["edit", "tss"])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--checkpoint", action="append", default=[])
    parser.add_argument("--params")
    parser.add_argument("--allele-id", action="append", default=[])
    parser.add_argument("--compare-associations", help="Released associations.tsv.gz; verify exact sequence hashes")
    args = parser.parse_args()
    if args.edits:
        missing = [n for n in ["genes", "edit_tracks", "model", "cohort", "anchor"] if not getattr(args, n)]
        if missing:
            parser.error("--edits needs " + ", ".join("--" + n.replace("_", "-") for n in missing))
        rows, _ = build_user(args.edits, args.genes, args.model, args.edit_tracks, args.fasta,
                             args.out_dir, args.cohort, args.anchor, args.checkpoint, args.params)
        counts = pd.Series([r["failure_reason"] for r in rows]).value_counts().to_dict()
        print(json.dumps({"cohort": args.cohort, "model": args.model, "edits": len(rows), "failure_reason": counts}))
        return
    missing = [n for n in ["observations", "runs", "annotation", "dataset"] if not getattr(args, n)]
    if missing:
        parser.error("the manuscript mode needs " + ", ".join("--" + n for n in missing))
    rows = build(args.observations, args.runs, args.annotation, args.fasta, args.dataset,
        args.out_dir, args.checkpoint, args.params, args.allele_id, args.ag2_tracks)
    if args.compare_associations:
        expected = pd.read_csv(args.compare_associations, sep="\t").set_index(["dataset", "allele_id"])
        dataset = args.dataset.replace("_ag2", "_ag")
        for row in rows:
            saved = expected.loc[(dataset, row["allele_id"])]
            for column in ["reference_start", "reference_sequence_id", "alternate_sequence_id",
                           "edit_in_effective_context", "edit_in_wrapper_input", "tss_deleted"]:
                if row[column] != saved[column]:
                    raise ValueError(f"Sequence assembly differs for {row['allele_id']} {column}")
        print(f"Exact saved sequence hashes and geometry match: {args.dataset}, {len(rows)} constructs")


if __name__ == "__main__":
    main()
