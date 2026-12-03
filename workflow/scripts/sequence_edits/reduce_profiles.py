#!/usr/bin/env python3
"""Reduce native saved profiles to per-member sums using the Task12 readouts.

Modes:

- Manuscript AG1, Cerberus, Borzoi and Enformer (``--observations``,
  ``--annotation``, ``--config``): THP-1 CAGE and PPIF exon-union RNA member
  sums, ``member_sums.tsv.gz``.
- Manuscript AG2 (a ``model: ag2`` manifest and ``--selected-tracks``, the
  deposited ``<study>_selected_tracks.tsv``): the Task 15 reduction of the
  THP-1 CAGE and CD14 RNA calls, ``member_sums.parquet`` in the deposited
  ``ag2_prime_editing_v1`` schema.
- User edit set (``--edits``, the ``prepare_edits.py`` table): RNA member sums
  over each edit's target-gene exon union and one effect row per edit,
  ``member_sums.tsv.gz`` and ``effects.tsv``. AG2 reduces one arm
  (``--label``).

All modes restore reverse-complement profiles (reverse bins, exchange strand
partners), apply the model inverse transform, integrate the reference mask
with fractional edge bins and align alternate profiles to reference
coordinates (``seqedits.aligned_integrate``).
"""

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

RNA_PSEUDOCOUNT_PER_BASE = 0.001
ORIENTATIONS = ("forward", "reverse_complement")


def manuscript_main(args):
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


# ------------------------------------------------------------------ AG2 profiles


def ag2_rc_columns(tracks: list[str]) -> list[int]:
    """Column permutation exchanging ``name|+`` and ``name|-`` (research ``AG2Profiles``)."""
    swap = {"+": "-", "-": "+", ".": "."}
    keys = [tuple(t.rsplit("|", 1)) for t in tracks]
    order = []
    for name, strand in keys:
        hits = [i for i, k in enumerate(keys) if k == (name, swap[strand])]
        if len(hits) != 1:
            raise ValueError(f"Track {name}|{strand} has no strand partner among {tracks}")
        order.append(hits[0])
    return order


class AG2Profiles:
    """AG2 profiles ``profiles/<label>/<orientation>/<id[:2]>/<id>.npz`` (research Task 15 schema).

    Each file holds one float32 array per head (lower case) shaped (bins,
    tracks) and ``metadata.provenance`` binding it to the manifest, the
    condition label, the sequence, the orientation and ``purpose: profile``.
    Reverse-complement arrays are reversed and their stranded columns
    exchanged. No inverse transform applies.
    """

    def __init__(self, root: Path, manifest: dict, manifest_sha: str):
        self.root, self.manifest, self.sha = Path(root), manifest, manifest_sha
        self.read, self.cache = {}, {}

    def tracks(self, label: str, head: str) -> list[str]:
        return self.manifest["conditions"][label]["tracks"][head.upper()]

    def get(self, label: str, head: str, uid: str, orientation: str) -> np.ndarray:
        key = (label, head, uid, orientation)
        if key in self.cache:
            return self.cache[key]
        path = self.root / "profiles" / label / orientation / uid[:2] / f"{uid}.npz"
        with np.load(path, allow_pickle=False) as data:
            record = json.loads(str(data["metadata"]))["provenance"]
            for column, expected in [("manifest_sha256", self.sha), ("sequence_id", uid),
                                     ("orientation", orientation), ("purpose", "profile"),
                                     ("condition_label", label)]:
                if record[column] != expected:
                    raise ValueError(f"Profile identity mismatch: {path}, {column}")
            array = data[head]
        tracks = self.tracks(label, head)
        if (array.shape != (self.manifest["output_bins"], len(tracks)) or array.dtype != np.float32
                or not np.isfinite(array).all()):
            raise ValueError(f"Invalid AG2 profile: {path}, {head}")
        if orientation == "reverse_complement":
            array = seqedits.restore_reverse_complement(array, ag2_rc_columns(tracks))
        if str(path) not in self.read:
            self.read[str(path)] = dict(bytes=path.stat().st_size, sha256=provenance.sha256(path))
        if len(self.cache) > 8:
            self.cache.pop(next(iter(self.cache)))
        self.cache[key] = array
        return array


def ag2_manuscript_readouts(selected_tracks: Path, cfg: dict) -> dict:
    """CAGE and RNA readout tracks: the AG2 tracks whose AG1 equivalents are the manuscript AG1 tracks."""
    tracks = pd.read_csv(selected_tracks, sep="\t", dtype=str, keep_default_na=False)
    out = {}
    for readout, head in [("cage", "cage"), ("rna", "rna_seq")]:
        wanted = [str(t) for t in cfg["readouts"][readout]["tracks"]["ag"]]
        rows = tracks[tracks["head"].eq(head) & tracks["ag1_equivalent"].isin(wanted)]
        if sorted(rows["ag1_equivalent"]) != sorted(wanted) or rows["condition_label"].nunique() != 1:
            raise ValueError(f"{selected_tracks.name} lacks one {head} track per AG1 track {wanted}")
        out[readout] = {"label": rows["condition_label"].iloc[0], "head": head,
                        "tracks": [f"{r['name']}|{r['strand']}" for r in rows.to_dict("records")]}
    return out


def ag2_manuscript_main(args):
    """Research ``task15_ag2_task12.reduce_study``: member sums in the deposited schema."""
    run = json.loads(args.manifest.read_text())
    associations = json.loads(args.associations.read_text())
    annotation = json.loads(args.annotation.read_text())
    cfg = yaml.safe_load(args.config.read_text())
    study = run["study"]
    name = "variant_effects_alleles.tsv" if study == "ve" else "swap_seq_constructs.tsv"
    alleles = pd.read_csv(args.observations / name, sep="\t", dtype=str, keep_default_na=False).set_index("allele_id")
    readouts = ag2_manuscript_readouts(args.selected_tracks, cfg)
    fingerprint = provenance.sha256(args.manifest)
    reader = AG2Profiles(args.profiles, run, fingerprint)
    crop, width, tss = run["output_crop_bp"], run["bin_width"], annotation["tss"]["hg38"]
    cage = cfg["readouts"]["cage"]["interval"]
    rows = []
    for orientation in run["orientations"]:
        for a in associations:
            allele = alleles.loc[a["allele_id"]]
            start = int(allele.hg38_start) - a["reference_start"]
            ref_len = len(allele.hg38_ref)
            alt_len = len(allele.hg38_alt if study == "ve" else allele.cassette)
            masks = {"cage": [(cage[1] - a["reference_start"], cage[2] - a["reference_start"])],
                     "rna": [(s - a["reference_start"], e - a["reference_start"])
                             for s, e in annotation["hg38_exon_union"]]}
            sums = {}
            for role in ["reference", "alternate"]:
                for readout, mask in masks.items():
                    spec = readouts[readout]
                    values = reader.get(spec["label"], spec["head"], a[role + "_sequence_id"], orientation)
                    if role == "alternate" and a["edit_in_wrapper_input"]:
                        total = seqedits.aligned_integrate(values, mask, crop, width, start, ref_len, alt_len)
                    else:
                        total = seqedits.integrate(values, mask, crop, width)
                    tracks = reader.tracks(spec["label"], spec["head"])
                    sums[role, readout] = float(total[[tracks.index(t) for t in spec["tracks"]]].sum())
            for readout, mask in masks.items():
                rows.append(dict(study=study, model="ag2", genome="hg38", allele_id=a["allele_id"],
                                 edit_id=a["edit_id"], shift=0, checkpoint=0, orientation=orientation,
                                 readout=readout, reference_sum=sums["reference", readout],
                                 alternate_sum=sums["alternate", readout],
                                 reference_mask_bp=sum(e - s for s, e in mask), reference_tss=tss,
                                 eligible=a["edit_in_effective_context"], observed_construct=a["observed"],
                                 tss_deleted=a["tss_deleted"], reference_sequence_id=a["reference_sequence_id"],
                                 alternate_sequence_id=a["alternate_sequence_id"]))
    frame = pd.DataFrame(rows)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    output = args.out_dir / "member_sums.parquet"
    frame.to_parquet(output, index=False)
    audit = args.out_dir / "profiles_audit.json"
    audit.write_text(json.dumps(reader.read, indent=2) + "\n")
    provenance.write(args.out_dir, step="sequence_edits_reduce_profiles_ag2",
        inputs={"manifest": args.manifest, "associations": args.associations, "config": args.config,
                "annotation": args.annotation, "alleles": args.observations / name,
                "selected_tracks": args.selected_tracks},
        outputs={"member_sums": output, "profiles_audit": audit},
        parameters={"manifest_sha256": fingerprint, "readouts": readouts},
        code=[__file__, HERE / "seqedits.py"], packages=("numpy", "pandas", "pyarrow"))
    return frame


# ------------------------------------------------------------------ user edit sets


class NativeProfiles:
    """AG1 and Cerberus profiles of ``score_profiles.py``, restored and inverse-transformed."""

    def __init__(self, root: Path, run: dict, manifest_sha: str):
        self.root, self.run, self.sha = Path(root), run, manifest_sha
        self.head = {"ag": "rna_seq", "cerberus": "human"}[run["model"]]
        self.tracks = run["tracks"][self.head]
        self.columns, self.inverse = head_transforms(run["model"], self.head, self.tracks, track_metadata(run))
        self.read, self.cache = {}, {}

    def get(self, checkpoint: int, uid: str, orientation: str) -> np.ndarray:
        key = (checkpoint, uid, orientation)
        if key in self.cache:
            return self.cache[key]
        path = self.root / "profiles" / str(checkpoint) / orientation / uid[:2] / (uid + ".npz")
        with np.load(path, allow_pickle=False) as profile:
            metadata = json.loads(str(profile["metadata"]))
            for column, expected in [("sequence_id", uid), ("checkpoint", checkpoint), ("orientation", orientation),
                                     ("manifest_sha256", self.sha), ("purpose", "profile")]:
                if metadata[column] != expected:
                    raise ValueError(f"Profile identity mismatch: {path}, {column}")
            values = profile[self.head]
        if values.shape != (self.run["output_bins"], len(self.tracks)) or not np.isfinite(values).all():
            raise ValueError(f"Invalid native profile: {path}, {self.head}")
        if orientation == "reverse_complement":
            values = seqedits.restore_reverse_complement(values, self.columns)
        if self.inverse:
            values = self.inverse(values)
        if str(path) not in self.read:
            self.read[str(path)] = dict(bytes=path.stat().st_size, sha256=provenance.sha256(path))
        if len(self.cache) > 4:
            self.cache.pop(next(iter(self.cache)))
        self.cache[key] = values
        return values


EFFECT_COLUMNS = ["edit_id", "gene_id", "model", "arm", "n_members", "reference_sum", "alternate_sum",
                  "pseudocount", "ln_fc", "effect_percent", "eligible", "failure_reason", "tss_deleted",
                  "reference_mask_bp", "reference_start", "reference_sequence_id", "alternate_sequence_id"]


def edit_effects(members: pd.DataFrame, associations: list[dict], edits: pd.DataFrame, model: str,
                 arm: str, n_members: int) -> pd.DataFrame:
    """One row per edit: member-averaged sums, effect and failure reason, then the input columns.

    Reference and alternate sums are averaged separately over the members
    (``seqedits.construct_effects``), ``eps = 0.001 * reference exon bases``
    and ``effect_percent = 100 * expm1(log((alt + eps) / (ref + eps)))``.
    The effect is reported for ``failure_reason == scored`` only; an
    out-of-wrapper edit keeps its reference-only sums as diagnostics.
    """
    constructs = pd.DataFrame(columns=["edit_id"])
    if len(members):
        frame = members.assign(study=members["cohort"], genome="hg38", allele_id=members["edit_id"],
                               observed_construct=True)
        constructs = seqedits.construct_effects(frame, {model: n_members},
                                                {"rna": RNA_PSEUDOCOUNT_PER_BASE})
    by_edit = constructs.set_index("edit_id") if len(constructs) else None
    rows = []
    for a in associations:
        row = {"edit_id": a["edit_id"], "gene_id": a["gene_id"], "model": model, "arm": arm,
               "n_members": 0, "reference_sum": np.nan, "alternate_sum": np.nan,
               "pseudocount": np.nan, "ln_fc": np.nan, "effect_percent": np.nan,
               "eligible": bool(a["eligible"]), "failure_reason": a["failure_reason"],
               "tss_deleted": a.get("tss_deleted"), "reference_mask_bp": a.get("readout_mask_bp"),
               "reference_start": a.get("reference_start"),
               "reference_sequence_id": a.get("reference_sequence_id"),
               "alternate_sequence_id": a.get("alternate_sequence_id")}
        if by_edit is not None and a["edit_id"] in by_edit.index:
            c = by_edit.loc[a["edit_id"]]
            row.update(n_members=int(c["n_members"]), reference_sum=float(c["reference_sum"]),
                       alternate_sum=float(c["alternate_sum"]),
                       pseudocount=RNA_PSEUDOCOUNT_PER_BASE * int(a["readout_mask_bp"]))
            if a["failure_reason"] == "scored":
                row.update(ln_fc=float(c["ln_fc"]), effect_percent=float(c["predicted_percent"]))
        rows.append(row)
    effects = pd.DataFrame(rows, columns=EFFECT_COLUMNS)
    passthrough = edits.drop(columns=[c for c in edits.columns if c in EFFECT_COLUMNS and c != "edit_id"])
    out = effects.merge(passthrough, on="edit_id", how="left", validate="one_to_one")
    if len(out) != len(edits) or list(out["edit_id"]) != list(edits["edit_id"]):
        raise ValueError("Associations do not match the edit table")
    return out


def edit_cohort_main(args):
    run = json.loads(args.manifest.read_text())
    associations = json.loads(args.associations.read_text())
    edits = pd.read_csv(args.edits, sep="\t", dtype=str, keep_default_na=False)
    if run["edit_cohort"]["edits_sha256"] != provenance.sha256(args.edits):
        raise ValueError("The edit table differs from the one the manifest was prepared from")
    model, fingerprint = run["model"], provenance.sha256(args.manifest)
    crop, width = run["output_crop_bp"], run["bin_width"]
    if model == "ag2":
        if args.label not in run["conditions"]:
            raise ValueError(f"--label must be one of {sorted(run['conditions'])}")
        reader = AG2Profiles(args.profiles, run, fingerprint)
        spec = run["readouts"][args.label]
        tracks = reader.tracks(args.label, spec["head"])
        members = [(0, o) for o in run["orientations"]]
        fetch = lambda checkpoint, uid, orientation: reader.get(args.label, spec["head"], uid, orientation)
        select = lambda strand: [tracks.index(spec[strand])]
        arm = args.label
    else:
        reader = NativeProfiles(args.profiles, run, fingerprint)
        members = [(c, o) for c in range(len(run["checkpoints"])) for o in run["orientations"]]
        fetch = reader.get
        select = lambda strand: [reader.tracks.index(t) for t in run["readout_tracks"][strand]]
        arm = ""
    if not members:
        raise ValueError("The manifest lists no model members")
    rows = []
    for a in associations:
        if not a.get("reference_sequence_id") or not a.get("readout_in_output"):
            continue
        mask = [(s - a["reference_start"], e - a["reference_start"]) for s, e in a["readout_mask"]]
        start = a["edit_start"] - a["reference_start"]
        columns = select(a["gene_strand"])
        for checkpoint, orientation in members:
            sums = {}
            for role in ["reference", "alternate"]:
                values = fetch(checkpoint, a[role + "_sequence_id"], orientation)
                if role == "alternate" and a["edit_in_wrapper_input"]:
                    total = seqedits.aligned_integrate(values, mask, crop, width, start,
                                                       a["ref_length"], a["alt_length"])
                else:
                    total = seqedits.integrate(values, mask, crop, width)
                sums[role] = float(total[columns].sum())
            rows.append(dict(cohort=run["study"], model=model, arm=arm, edit_id=a["edit_id"],
                             gene_id=a["gene_id"], gene_strand=a["gene_strand"], checkpoint=checkpoint,
                             orientation=orientation, readout="rna", reference_sum=sums["reference"],
                             alternate_sum=sums["alternate"], reference_mask_bp=a["readout_mask_bp"],
                             eligible=a["eligible"], failure_reason=a["failure_reason"],
                             tss_deleted=a["tss_deleted"], reference_sequence_id=a["reference_sequence_id"],
                             alternate_sequence_id=a["alternate_sequence_id"]))
    members_frame = pd.DataFrame(rows)
    effects = edit_effects(members_frame, associations, edits, model, arm, len(members))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    member_path, effect_path = args.out_dir / "member_sums.tsv.gz", args.out_dir / "effects.tsv"
    members_frame.to_csv(member_path, sep="\t", index=False)
    effects.to_csv(effect_path, sep="\t", index=False)
    audit = args.out_dir / "profiles_audit.json"
    audit.write_text(json.dumps(reader.read, indent=2) + "\n")
    summary = {"edits": len(effects), "scored": int(effects.failure_reason.eq("scored").sum()),
               "failure_reason": {k: int(v) for k, v in effects.failure_reason.value_counts().items()}}
    print(json.dumps(summary))
    provenance.write(args.out_dir, step="sequence_edits_reduce_edit_cohort",
        inputs={"manifest": args.manifest, "associations": args.associations, "edits": args.edits},
        outputs={"member_sums": member_path, "effects": effect_path, "profiles_audit": audit},
        parameters={"manifest_sha256": fingerprint, "model": model, "arm": arm, "members": len(members),
                    "pseudocount_per_reference_base": RNA_PSEUDOCOUNT_PER_BASE,
                    "effect": "100 * expm1(log((alt + eps) / (ref + eps)))", **summary},
        code=[__file__, HERE / "verify_reduction.py", HERE / "seqedits.py"])
    return effects


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["manifest", "associations", "profiles", "out-dir"]:
        parser.add_argument("--" + name, required=True, type=Path)
    for name in ["observations", "annotation", "config", "selected-tracks", "edits"]:
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--label", help="AG2 condition label (user edit sets: the arm)")
    args = parser.parse_args(argv)
    if args.edits:
        return edit_cohort_main(args)
    missing = [n for n in ["observations", "annotation", "config"] if getattr(args, n) is None]
    if missing:
        parser.error("the manuscript mode needs " + ", ".join("--" + n for n in missing))
    if json.loads(args.manifest.read_text())["model"] == "ag2":
        if args.selected_tracks is None:
            parser.error("an AG2 manifest needs --selected-tracks")
        return ag2_manuscript_main(args)
    return manuscript_main(args)


if __name__ == "__main__":
    main()
