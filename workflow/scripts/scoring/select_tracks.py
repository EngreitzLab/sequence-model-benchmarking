#!/usr/bin/env python
"""List one biosample's RNA-seq tracks and the manuscript track selection (CPU).

    python workflow/scripts/scoring/select_tracks.py --model ag1 \
        --metadata track_metadata_human.parquet --ontology-curie EFO:0002067 \
        --output tracks.tsv
    python workflow/scripts/scoring/select_tracks.py --model cerberus \
        --description 'RNA:K562' --output cerberus_tracks.tsv
    python workflow/scripts/scoring/select_tracks.py --model ag2 \
        --ag2-settings '{"arms": ["proxy_rna"], "condition": "EFO:0002067", ...}' \
        [--metadata observed_rna_seq.parquet] --output ag2_tracks.tsv

Cerberus: the biosample is the user's Cerberus target description and/or
ENCODE experiments (``--description``, ``--experiments``; or the cohort
section as JSON in ``--cerberus-settings``), listed from the shipped
``resources/reference/scoring/cerberus_rna_tracks.tsv`` (default
``--metadata``). Categories follow ``cerberus.prepare.category_rule`` unless
overridden; the TSV has one row per track of the biosample with its
``gradient_categories`` and ``permutation_category``. ``--cell-output``
writes the categories for ``cerberus_prepare.py --cell-config``. No other
biosample is searched or ranked.

AG1:

The ontology is the user's choice; this script never searches or ranks other
ontologies. Within it, permutation uses the single unstranded track, else the
gene-strand tracks (``tracks.permutation_rule``); ``--permutation-tracks``
overrides that rule and is validated against the ontology. Gradients use the
unstranded plus gene-strand tracks (``tracks.strand_matched``), as in the
manuscript. Each row of the output TSV is one track; boolean columns state
whether plus- and minus-strand genes use it for each method.

AG2:

AG2 track identities are request-local: the server returns track metadata
with each response, conditioned tracks are named after the conditioning set,
and gradient tracks are chosen by the server. ``--model ag2`` therefore lists,
for each arm and method of the cohort ``ag2`` section (``--ag2-settings``),
the request and the identity the reducer will match: the permutation
``RNA_SEQ`` track name and strand (``<condition>_<protocol>`` for a reference
condition, ``<protocol>_<conditioning name>`` for cell conditioning), the
single-cell channels, or the server's gradient track rule. With
``--metadata`` (the ``RNA_SEQ`` table of the client's ``observed_metadata()``,
parquet or TSV) the proxy permutation track is checked against the observed
tracks of the condition and their candidates are listed; otherwise every
identity is checked at call time, where a name and strand that do not match
exactly one response track stop the call stage.

Sequence edits (``--edit-output``): the readout tracks of a user edit set
(``edit_cohorts``; ``sequence_edits/edit_cohorts.py``). For AG1 and Cerberus,
``--edit-tracks`` is ``gene_strand``, ``unstranded`` or track indices; the
TSV marks the tracks read for plus- and minus-strand genes and the saved
strand partners, and the JSON is the input of ``prepare_inference.py
--edit-tracks``. For AG2 it records each arm's saved and summed ``RNA_SEQ``
identities.

``--methods`` names the methods that will run: an undetermined selection for
a named method is an error. ``--permutation-output`` writes the comma-separated
permutation indices for ``alphagenome_permutation.py --track-indices`` (empty
when permutation is undetermined and not requested).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path[0] = str(Path(__file__).resolve().parents[1])

import pandas as pd  # noqa: E402

from common import provenance  # noqa: E402
from scoring.cerberus.prepare import (  # noqa: E402
    CategoryError,
    build_cohort_cell,
    load_track_table,
)
from scoring.tracks import (  # noqa: E402
    TrackSelectionError,
    gradient_strands_served,
    permutation_gene_tracks,
    permutation_rule,
    rna_tracks,
    select_tracks,
    strand_matched,
)

METHODS = ("permutation", "gradient")
CERBERUS_TABLE = Path(__file__).resolve().parents[3] / "resources/reference/scoring/cerberus_rna_tracks.tsv"


def ag1_selection(metadata: Path, ontology: str, override: list[int] | None,
                  methods: list[str]) -> tuple[pd.DataFrame, list[int], dict]:
    """Track table, permutation indices and a summary for one AG1 ontology."""
    tracks = rna_tracks(metadata, ontology)
    if not tracks:
        raise SystemExit(f"No AG1 RNA-seq tracks for {ontology} in {metadata.name}; check the CURIE")
    summary = {"ontology_curie": ontology, "n_rna_seq_tracks": len(tracks)}
    permutation, perm_info = [], {}
    try:
        if override:
            perm_info = select_tracks(metadata, ontology, override)
            summary["permutation_rule"] = "user"
        else:
            indices, rule = permutation_rule(tracks)
            perm_info = select_tracks(metadata, ontology, indices)
            summary["permutation_rule"] = rule
        permutation = sorted(perm_info)
    except (TrackSelectionError, ValueError) as error:
        if "permutation" in methods:
            raise SystemExit(f"{ontology} permutation tracks: {error}. Candidate tracks:\n"
                             + table(tracks, {}, tracks).to_string(index=False)) from None
        summary["permutation_rule"] = f"undetermined: {error}"
    try:
        gradient_strands_served(tracks)
        summary["gradient_rule"] = "unstranded_plus_gene_strand"
    except TrackSelectionError as error:
        if "gradient" in methods:
            raise SystemExit(f"{ontology} gradient tracks: {error}") from None
        summary["gradient_rule"] = f"undetermined: {error}"
    gradient = tracks if not summary["gradient_rule"].startswith("undetermined") else []
    summary["permutation_tracks"] = permutation
    return table(tracks, perm_info, gradient), permutation, summary


def table(tracks, perm_info, gradient) -> pd.DataFrame:
    rows = []
    for t in tracks:
        row = {"model": "ag1", "ontology_curie": t.ontology_curie, "track_index": t.index,
               "strand": t.strand, "assay_title": t.assay_title, "biosample_name": t.biosample_name}
        for strand, label in (("+", "plus"), ("-", "minus")):
            used = permutation_gene_tracks(perm_info, strand) if perm_info else []
            row[f"permutation_{label}_strand_genes"] = t.index in used
        for strand, label in (("+", "plus"), ("-", "minus")):
            row[f"gradient_{label}_strand_genes"] = t.index in strand_matched(gradient, strand)
        rows.append(row)
    return pd.DataFrame(rows)


def category_label(category) -> str:
    return f"{category[0]}/{category[1]}"


def cerberus_selection(metadata: Path, settings: dict, cell: str,
                       methods: list[str]) -> tuple[pd.DataFrame, dict | None, dict]:
    """Track table, cell configuration (``None`` if undetermined) and summary."""
    table = load_track_table(metadata)
    summary = {"model": "cerberus", "settings": settings, "cell": cell}
    try:
        selection = build_cohort_cell(table, settings)
    except CategoryError as error:
        if methods:
            raise SystemExit(f"Cerberus categories for {cell!r}: {error}") from None
        rows = table
        if settings.get("description"):
            rows = rows.loc[rows.description.eq(settings["description"])]
        if settings.get("experiments"):
            rows = rows.loc[rows.experiment.isin(settings["experiments"])]
        if rows.empty:
            raise SystemExit(str(error)) from None
        summary["categories"] = f"undetermined: {error}".splitlines()[0]
        return cerberus_table(rows, {}, None), None, summary
    groups = {category_label(c): g for c, g in zip(selection["gradient_categories"],
                                                    selection["gradient_groups"])}
    permutation = (category_label(selection["permutation_category"]),
                   selection["permutation_groups"][0])
    summary.update({k: selection[k] for k in ("gradient_categories", "permutation_category",
                                              "gradient_rule", "permutation_rule", "track_indices")})
    cell_config = {"cell": cell, "settings": settings,
                   "track_table_sha256": provenance.sha256(metadata),
                   **{k: v for k, v in selection.items() if k != "rows"}}
    return cerberus_table(selection["rows"], groups, permutation), cell_config, summary


def cerberus_table(rows: pd.DataFrame, groups: dict, permutation) -> pd.DataFrame:
    def members(group):
        return {i for e in group["experiments"] for m in e["members"]
                for indices in m.values() for i in indices}

    used = {label: members(group) for label, group in groups.items()}
    out = rows.reset_index()[["track_index", "identifier", "strand", "assay_title", "experiment",
                              "file_accession", "biosample_summary", "biosample_classification",
                              "file_status", "fractionated", "treated", "modified"]]
    out.insert(0, "model", "cerberus")
    out["gradient_categories"] = [";".join(label for label, idx in used.items() if i in idx)
                                  for i in out.track_index]
    out["permutation_category"] = [permutation[0] if permutation and i in members(permutation[1])
                                   else "" for i in out.track_index]
    return out


def ag1_main(p, args, methods):
    if not args.ontology_curie:
        p.error("--model ag1 needs --ontology-curie")
    override = [int(i) for i in args.permutation_tracks.split(",")] if args.permutation_tracks else None
    return ag1_selection(args.metadata, args.ontology_curie, override, methods)


def cerberus_main(p, args, methods):
    if args.cerberus_settings:
        if args.description or args.experiments or args.permutation_experiments:
            p.error("--cerberus-settings replaces --description/--experiments/--permutation-experiments")
        settings = json.loads(args.cerberus_settings)
    else:
        settings = {}
        if args.description:
            settings["description"] = args.description
        for key in ("experiments", "permutation_experiments"):
            if getattr(args, key):
                settings[key] = getattr(args, key).split(",")
    if not settings.get("description") and not settings.get("experiments"):
        p.error("--model cerberus needs --description and/or --experiments")
    metadata = args.metadata or CERBERUS_TABLE
    cell = args.cell_type or settings.get("description") or ",".join(settings["experiments"])
    frame, cell_config, summary = cerberus_selection(metadata, settings, cell, methods)
    if args.cell_output:
        if cell_config is None:
            p.error("--cell-output needs determined categories")
        args.cell_output.parent.mkdir(parents=True, exist_ok=True)
        args.cell_output.write_text(json.dumps(cell_config, indent=2) + "\n")
    args.metadata = metadata
    return frame, None, summary


AG2_GRADIENT_TRACKS = {
    "RNA_SEQ": "server-selected: the condition's RNA_SEQ tracks on the gene strand plus unstranded",
    "SC_GENE_EXPRESSION": "server-selected single-cell gene-expression channels",
    "SC_GENE_EXPRESSION_DENOISED": "server-selected denoised single-cell channels",
}
AG2_SC_REDUCTION = {
    "SC_GENE_EXPRESSION": "target gene row by unversioned Ensembl ID; mean of the 7 protocol "
                          "channels on the gene strand",
    "SC_GENE_EXPRESSION_DENOISED": "target gene row by unversioned Ensembl ID; the denoised "
                                   "channel on the gene strand",
}


def read_ag2_metadata(path: Path) -> pd.DataFrame:
    frame = pd.read_parquet(path) if path.suffix == ".parquet" else pd.read_csv(path, sep="\t")
    missing = {"name", "strand", "biosample_curie"} - set(frame.columns)
    if missing:
        raise SystemExit(f"{path.name} lacks AG2 observed-metadata columns {sorted(missing)}")
    if "imputation_mode" in frame:
        frame = frame[frame["imputation_mode"].astype(str).eq("observed")]
    return frame


def ag2_selection(settings: dict, metadata: Path | None, methods: list[str]) -> tuple[pd.DataFrame, dict]:
    """Request-local AG2 identities per arm and method; checked against ``metadata`` if given."""
    from scoring.alphagenome2.arms import ARMS, rna_track_name

    observed = read_ag2_metadata(metadata) if metadata is not None else None
    condition, name = settings.get("condition"), settings.get("conditioning_name")
    run = methods or list(METHODS)
    rows, candidates = [], []
    for arm_name in settings["arms"]:
        arm = ARMS[arm_name]
        base = {"model": "ag2", "arm": arm_name,
                "conditioning": f"cells:{name}" if arm.conditioned else condition}
        if "gradient" in run:
            rows.append({**base, "method": "gradient", "endpoint": "predict_interval_gradients",
                         "requested_outputs": arm.readout, "track_name": "",
                         "track_strand": "", "identity": AG2_GRADIENT_TRACKS[arm.readout],
                         "checked": "recorded per gene in gradient/<arm>/genes.tsv"})
        if "permutation" not in run:
            continue
        row = {**base, "method": "permutation", "endpoint": arm.endpoint,
               "requested_outputs": ",".join(arm.outputs)}
        if not arm.rna:
            rows.append({**row, "track_name": "", "track_strand": "gene",
                         "identity": AG2_SC_REDUCTION[arm.readout], "checked": "at call time"})
            continue
        spec = settings.get(f"{arm_name}_track")
        if not spec:
            raise SystemExit(f"{arm_name} permutation needs ag2.{arm_name}_track")
        track = rna_track_name(arm, spec["protocol"], condition, name)
        checked = "at call time"
        if observed is not None and not arm.conditioned:
            tracks = observed[observed["biosample_curie"].astype(str).eq(condition)]
            candidates.append(tracks.assign(model="ag2", arm=arm_name))
            hits = set(tracks.loc[tracks["name"].astype(str).eq(track), "strand"].astype(str))
            wanted = {"."} if spec["strand"] == "." else {"+", "-"}
            if not wanted <= hits:
                raise SystemExit(f"{track!r} (strand {spec['strand']}) is not an observed RNA_SEQ "
                                 f"track of {condition}. Candidates:\n"
                                 + tracks[["name", "strand"]].to_string(index=False))
            checked = "observed metadata"
        rows.append({**row, "track_name": track, "track_strand": spec["strand"],
                     "identity": "RNA_SEQ track summed over the exon union", "checked": checked})
    frame = pd.DataFrame(rows)
    if candidates:
        listed = pd.concat(candidates, ignore_index=True)
        listed = listed.assign(method="candidate", endpoint="", requested_outputs="RNA_SEQ",
                               conditioning=listed["biosample_curie"],
                               track_name=listed["name"], track_strand=listed["strand"],
                               identity="observed RNA_SEQ track of the condition", checked="")
        frame = pd.concat([frame, listed[frame.columns]], ignore_index=True)
    summary = {"model": "ag2", "settings": settings, "methods": run,
               "metadata": metadata.name if metadata is not None else None}
    return frame, summary


def ag2_main(p, args, methods):
    if not args.ag2_settings:
        p.error("--model ag2 needs --ag2-settings (the cohort ag2 section as JSON)")
    frame, summary = ag2_selection(json.loads(args.ag2_settings), args.metadata, methods)
    return frame, None, summary


# Model -> selection entry point ``(parser, args, methods) -> (frame, permutation, summary)``.
# AG2 track identities are request-local and do not reuse AG1 indices.
SELECTORS = {"ag1": ag1_main, "cerberus": cerberus_main, "ag2": ag2_main}


# ------------------------------------------------------------ sequence edits
# ``--edit-output`` lists the readout tracks of a user edit set (the
# ``edit_cohorts`` section; ``sequence_edits/edit_cohorts.py``): per target-gene
# strand, the tracks summed over the exon union, and the native output tracks
# saved for reverse-complement restoration. The rule is the user's.


def parse_edit_rule(text: str):
    from sequence_edits.edit_cohorts import TRACK_RULES

    if text in TRACK_RULES:
        return text
    try:
        return tuple(int(i) for i in text.split(","))
    except ValueError:
        raise SystemExit(f"--edit-tracks must be one of {list(TRACK_RULES)} or comma-separated "
                         "track indices") from None


def edit_selection(model: str, candidates: list[dict], rule, biosample: dict) -> tuple[pd.DataFrame, dict]:
    """Track table and readout record of one AG1 ontology or Cerberus biosample."""
    from sequence_edits import edit_cohorts as ec

    try:
        readout = ec.resolve_tracks(candidates, rule)
        if not any(isinstance(v, list) for v in readout.values()):
            raise ec.EditTrackError(readout["+"])
        partner = {c["index"]: c["partner"] for c in candidates if c["partner"] is not None}
        saved = ec.output_tracks(readout, partner)
    except ec.EditTrackError as error:
        listing = pd.DataFrame(candidates)[["index", "strand", *[c for c in ("track_name", "assay_title",
                               "identifier", "experiment", "file_status") if c in candidates[0]]]]
        raise SystemExit(f"{model} edit tracks: {error}. Candidate tracks:\n"
                         + listing.to_string(index=False)) from None
    rows = []
    for c in candidates:
        row = {"model": model, "track_index": c["index"], "strand": c["strand"],
               "partner": c["partner"]}
        for key in ("track_name", "assay_title", "biosample_name", "identifier", "description",
                    "experiment", "file_accession", "file_status"):
            if key in c:
                row[key] = c[key]
        for strand, label in (("+", "plus"), ("-", "minus")):
            row[f"edit_{label}_strand_genes"] = (isinstance(readout[strand], list)
                                                 and c["index"] in readout[strand])
        row["saved_output"] = c["index"] in saved
        rows.append(row)
    keep = {"ag1": ("track_index", "track_name", "output_type", "strand", "ontology_curie",
                    "biosample_name", "assay_title"),
            "cerberus": ("track_index", "identifier", "strand_pair", "scale", "sum_stat",
                         "description", "strand", "experiment", "assay_title")}[model]
    by_index = {c["index"]: c for c in candidates}
    record = {"model": model, "rule": rule if isinstance(rule, str) else list(rule),
              "biosample": biosample, "readout_tracks": readout, "output_tracks": saved,
              "selected_tracks": [{k: by_index[i][k] for k in keep if k in by_index[i]} for i in saved]}
    return pd.DataFrame(rows), record


def ag2_edit_record(settings: dict) -> dict:
    """Request-local AG2 ``RNA_SEQ`` identities of each edit arm (saved and summed)."""
    from scoring.alphagenome2.arms import ARMS, rna_track_name

    arms = {}
    for arm_name in settings["arms"]:
        arm = ARMS[arm_name]
        spec = settings[f"{arm_name}_track"]
        name = rna_track_name(arm, spec["protocol"], settings.get("condition"),
                              settings.get("conditioning_name"))
        strands = ["."] if spec["strand"] == "." else ["+", "-"]
        arms[arm_name] = {
            "conditioned": arm.conditioned, "condition": None if arm.conditioned else settings["condition"],
            "conditioning_name": settings.get("conditioning_name") if arm.conditioned else None,
            "head": "RNA_SEQ", "track_name": name, "strand_rule": spec["strand"],
            "saved": [f"{name}|{s}" for s in strands],
            "readout": {g: f"{name}|{'.' if spec['strand'] == '.' else g}" for g in ("+", "-")}}
    return {"model": "ag2", "arms": arms}


def edit_main(p, args):
    from sequence_edits import edit_cohorts as ec

    if args.model == "ag2":
        if not args.ag2_settings:
            p.error("--model ag2 needs --ag2-settings (the edit set's ag2 section as JSON)")
        settings = json.loads(args.ag2_settings)
        frame, summary = ag2_selection(settings, args.metadata, ["permutation"])
        frame.loc[frame["method"].eq("permutation"), "method"] = "edit_profile"
        return frame, ag2_edit_record(settings), summary
    if not args.edit_tracks:
        p.error("--edit-output needs --edit-tracks (gene_strand, unstranded or track indices)")
    rule = parse_edit_rule(args.edit_tracks)
    if args.model == "ag1":
        if not args.ontology_curie or args.metadata is None:
            p.error("--model ag1 needs --ontology-curie and --metadata")
        candidates = ec.ag1_candidates(args.metadata, args.ontology_curie)
        if not candidates:
            raise SystemExit(f"No AG1 RNA-seq tracks for {args.ontology_curie} in "
                             f"{args.metadata.name}; check the CURIE")
        biosample = {"ontology_curie": args.ontology_curie}
    else:
        biosample = {}
        if args.description:
            biosample["description"] = args.description
        if args.experiments:
            biosample["experiments"] = args.experiments.split(",")
        if not biosample:
            p.error("--model cerberus needs --description and/or --experiments")
        args.metadata = args.metadata or CERBERUS_TABLE
        try:
            candidates = ec.cerberus_candidates(args.metadata, biosample)
        except ec.EditTrackError as error:
            raise SystemExit(str(error)) from None
    frame, record = edit_selection(args.model, candidates, rule, biosample)
    summary = {"model": args.model, "biosample": biosample, "rule": record["rule"],
               "readout_tracks": record["readout_tracks"], "output_tracks": record["output_tracks"]}
    return frame, record, summary


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--model", choices=sorted(SELECTORS), default="ag1")
    p.add_argument("--metadata", type=Path, default=None,
                   help="AG1 track metadata parquet; Cerberus track table (default: shipped "
                        "table); optional AG2 observed RNA_SEQ metadata")
    p.add_argument("--output", type=Path, required=True, help="Track table TSV")
    p.add_argument("--methods", default="",
                   help="Comma-separated methods that will run; their selection must be determined")
    ag1 = p.add_argument_group("ag1")
    ag1.add_argument("--ontology-curie")
    ag1.add_argument("--permutation-tracks", default=None,
                     help="Comma-separated explicit permutation track indices (overrides the rule)")
    ag1.add_argument("--permutation-output", type=Path, default=None)
    cerberus = p.add_argument_group("cerberus")
    cerberus.add_argument("--description", help="Cerberus RNA target description, e.g. 'RNA:K562'")
    cerberus.add_argument("--experiments", help="Comma-separated ENCODE experiment accessions")
    cerberus.add_argument("--permutation-experiments",
                          help="Comma-separated experiments kept in the permutation category")
    cerberus.add_argument("--cerberus-settings", help="Cohort cerberus section as JSON")
    cerberus.add_argument("--cell-type", help="Cell key written to --cell-output")
    cerberus.add_argument("--cell-output", type=Path, default=None,
                          help="Categories JSON for cerberus_prepare.py --cell-config")
    ag2 = p.add_argument_group("ag2")
    ag2.add_argument("--ag2-settings", help="Cohort ag2 section as JSON (Ag2Settings.as_dict)")
    edits = p.add_argument_group("sequence edits")
    edits.add_argument("--edit-tracks", help="Edit-set track rule: gene_strand, unstranded or "
                                             "comma-separated track indices (ag1, cerberus)")
    edits.add_argument("--edit-output", type=Path, default=None,
                       help="Readout-track JSON for prepare_inference.py --edit-tracks")
    args = p.parse_args(argv)
    if args.edit_output is not None:
        return write_edit_selection(p, args)

    methods = [m for m in args.methods.split(",") if m]
    unknown = sorted(set(methods) - set(METHODS))
    if unknown:
        p.error(f"unknown methods {unknown}")
    if args.model == "ag1" and args.metadata is None:
        p.error("--model ag1 needs --metadata")
    frame, permutation, summary = SELECTORS[args.model](p, args, methods)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output, sep="\t", index=False)
    outputs = {"tracks": args.output}
    if args.model == "cerberus" and args.cell_output:
        outputs["cell"] = args.cell_output
    if args.model == "ag1" and args.permutation_output:
        args.permutation_output.parent.mkdir(parents=True, exist_ok=True)
        args.permutation_output.write_text(",".join(map(str, permutation)) + "\n")
        outputs["permutation_tracks"] = args.permutation_output
    print(frame.to_string(index=False))
    print(summary)
    parameters = {"model": args.model, "methods": methods, **summary}
    if args.model == "ag1":
        parameters["permutation_override"] = (
            [int(i) for i in args.permutation_tracks.split(",")] if args.permutation_tracks else None)
    code = [Path(__file__), Path(__file__).parent / "tracks.py",
            Path(__file__).parent / "cerberus/prepare.py",
            Path(__file__).parent / "alphagenome2/arms.py"]
    provenance.write(
        args.output.parent,
        step="scoring.select_tracks",
        inputs={"metadata": args.metadata} if args.metadata is not None else {},
        outputs=outputs,
        parameters=parameters,
        code=code,
        packages=("pandas",),
    )


def write_edit_selection(p, args):
    frame, record, summary = edit_main(p, args)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output, sep="\t", index=False)
    args.edit_output.parent.mkdir(parents=True, exist_ok=True)
    args.edit_output.write_text(json.dumps(record, indent=2, default=str) + "\n")
    print(frame.to_string(index=False))
    print(summary)
    code = [Path(__file__), Path(__file__).parents[1] / "sequence_edits/edit_cohorts.py",
            Path(__file__).parent / "alphagenome2/arms.py"]
    provenance.write(
        args.output.parent, step="scoring.select_tracks.edits",
        inputs={"metadata": args.metadata} if args.metadata is not None else {},
        outputs={"tracks": args.output, "edit_tracks": args.edit_output},
        parameters={"model": args.model, **summary}, code=code, packages=("pandas",))


if __name__ == "__main__":
    main()
