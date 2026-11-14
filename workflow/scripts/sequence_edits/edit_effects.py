#!/usr/bin/env python3
"""Edit-level observed and predicted effects, cohorts and distance groups.

Variant-EFFECTS: one alternate per edit; observed effects from Table S3
(219 alleles) or 100 * IGVF effect_size (3 promoter substitutions).
SWAP-seq: construct predictions combined in percent space with the
experimental construct weights; observed effects are the full-precision
experimental edit effects. Cohort: all seven series eligible and finite,
minus biological exclusions. Distance groups: proximal <= 10 kb.

    python edit_effects.py --observations <release>/sequence_edits_observations_v1 \
        --construct-effects results/sequence_edits/construct_effects/construct_effects.tsv \
        --construct-weights results/sequence_edits/swap_weights/construct_weights.tsv \
        --annotation resources/reference/sequence_edits_ppif_annotation.json \
        --config config/benchmarks/sequence_edits.yaml --out-dir results/sequence_edits/edit_effects
"""

from __future__ import annotations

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
from common import provenance  # noqa: E402
import seqedits  # noqa: E402

PANEL_SERIES_ORDER = ["ag_cage", "ag_rna", "borzoi_cage", "borzoi_rna",
                      "cerberus_cage", "cerberus_rna", "enformer_cage"]


def read_text(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def element_id(name: str) -> str:
    """Targeted element label from a SWAP-seq edit name (display annotation)."""
    if name.startswith("TP_"):
        return "Peak88 enhancer" if "PPIFenh" in name else "PPIF promoter"
    label = name.split("_", 1)[1].rsplit("_", 1)[0]
    if "PPIF_promoter_" not in label and label == "PPIF_promoter":
        return "PPIF promoter"
    if label == "Nasser_enhancer_Peak88":
        return "Peak88 enhancer"
    return (label.replace("Nasser_enhancer_", "").replace("CRISPRi_negative_", "")
            .replace("PPIF_intergenic_negative_", "").replace("_", " "))


def variant_effects_observations(obs: Path) -> pd.DataFrame:
    alleles = read_text(obs / "variant_effects_alleles.tsv")
    table = read_text(obs / "variant_effects_table_s3.tsv").set_index("VariantID")
    igvf = read_text(obs / "variant_effects_igvf_measurements.tsv")
    rows = []
    for allele in alleles.itertuples():
        if allele.allele_id in table.index:
            observed = float(table.loc[allele.allele_id, "% change to PPIF expression"])
            source, published = "Cell Table S3 (mmc4.xlsx)", True
        else:
            match = igvf[igvf.VariantID_h19.eq(allele.allele_id)]
            if len(match) != 1:
                raise ValueError(f"{allele.allele_id}: {len(match)} IGVF records")
            observed = 100 * float(match.effect_size.iloc[0])
            source, published = match.source_accession.iloc[0], False
        ref, alt = allele.hg38_ref, allele.hg38_alt
        edit_type = "substitution" if len(ref) == len(alt) else ("insertion" if len(alt) > len(ref) else "deletion")
        rows.append({"edit_id": allele.allele_id, "kind": allele.kind, "edit_type": edit_type,
                     "observed_percent": observed, "observed_source": source,
                     "in_published_predictions": published, "edit_start_hg38": int(allele.hg38_start),
                     "ref": ref, "alt": alt})
    return pd.DataFrame(rows)


def swap_observations(obs: Path) -> pd.DataFrame:
    model_table = read_text(obs / "swap_seq_model_table.tsv")
    effects = read_text(obs / "swap_seq_edit_effects.tsv").set_index("Swap-seq edit name (per edit)")
    rows = []
    for record in model_table.to_dict("records"):
        edit = record["Swap-seq edit name"]
        effect = effects.loc[edit]
        distance = abs(float(record["Distance to PPIF TSS (kb)"]))
        rows.append({"edit_id": edit, "observed_percent": float(effect.mean_effect_percent),
                     "published_model_table_observed_percent": float(record["Swap-seq effect (%)"]),
                     "observed_source": "media-4.xlsx, edit effects", "distance_kb": distance,
                     "significant_source": float(record["Swap-seq significant (BH<0.001)"]) == 1,
                     "design_category": record["Design categories"],
                     "source_effects_category": record["Effects categories"],
                     "element": element_id(edit), "bh_p_value": float(effect.BH_p_value),
                     "n_observed_experimental_replicates": int(effect.n_replicates)})
    return pd.DataFrame(rows)


def attach(observations: pd.DataFrame, scores: pd.DataFrame, study: str, series: list[str],
           exclusions: dict[str, str]) -> pd.DataFrame:
    table = observations.copy()
    selected = scores[scores.study.eq(study) & scores.construct_set.eq("observed")]
    for name in PANEL_SERIES_ORDER:
        model, readout = name.split("_")
        group = selected[selected.model.eq(model) & selected.readout.eq(readout)]
        columns = group[["edit_id", "predicted_percent", "eligible", "n_constructs"]].rename(columns={
            "predicted_percent": name, "eligible": name + "_eligible", "n_constructs": name + "_n_constructs"})
        table = table.merge(columns, on="edit_id", how="left", validate="one_to_one")
        if table[name + "_eligible"].isna().any() or not np.isfinite(table[name]).all():
            raise ValueError(f"Missing {study} predictions for {name}")
        table[name + "_eligible"] = table[name + "_eligible"].astype(bool)
        table[name + "_diagnostic_incomplete_context"] = table[name].where(~table[name + "_eligible"])
        table.loc[~table[name + "_eligible"], name] = np.nan
    table["shared_all"] = (table[[s + "_eligible" for s in series]].all(axis=1)
                           & np.isfinite(table[series]).all(axis=1))
    table["biological_exclusion"] = table.edit_id.map(exclusions).fillna("") if study == "swap" else ""
    table["figure_included"] = table.shared_all & table.biological_exclusion.eq("")
    table["study"] = study
    return table


def mask_overlaps(obs: Path, annotation: dict, cage: list) -> pd.DataFrame:
    """Reference bases of each edit that overlap the CAGE window or exon mask."""
    exons = [tuple(x) for x in annotation["hg38_exon_union"]]
    window = [(int(cage[1]), int(cage[2]))]
    rows = []
    constructs = read_text(obs / "swap_seq_constructs.tsv")
    for c in constructs.itertuples():
        start, end = int(c.hg38_start), int(c.hg38_start) + len(c.hg38_ref)
        rows.append(dict(study="swap", allele_id=c.allele_id, edit_id=c.edit_id, observed=c.observed == "True",
                         ref_start=start, ref_end=end, edit_delta=len(c.cassette) - len(c.hg38_ref)))
    for a in read_text(obs / "variant_effects_alleles.tsv").itertuples():
        start, end = int(a.hg38_start), int(a.hg38_start) + len(a.hg38_ref)
        rows.append(dict(study="ve", allele_id=a.allele_id, edit_id=a.edit_id, observed=True,
                         ref_start=start, ref_end=end, edit_delta=len(a.hg38_alt) - len(a.hg38_ref)))
    frame = pd.DataFrame(rows)
    frame["cage_overlap_bp"] = [seqedits.interval_overlap(s, e, window) for s, e in zip(frame.ref_start, frame.ref_end)]
    frame["exon_overlap_bp"] = [seqedits.interval_overlap(s, e, exons) for s, e in zip(frame.ref_start, frame.ref_end)]
    frame["cage_overlap_fraction"] = frame.cage_overlap_bp / (window[0][1] - window[0][0])
    frame["exon_overlap_fraction"] = frame.exon_overlap_bp / sum(b - a for a, b in exons)
    tss = annotation["tss"]["hg38"]
    frame["tss_in_reference_allele"] = (frame.ref_start <= tss) & (tss < frame.ref_end)
    return frame


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--observations", required=True, help="sequence_edits_observations_v1 directory")
    parser.add_argument("--construct-effects", required=True)
    parser.add_argument("--construct-weights", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    annotation = json.loads(Path(args.annotation).read_text())
    obs = Path(args.observations)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    series = cfg["series"]
    tss = annotation["tss"]["hg38"]
    threshold = cfg["distance_threshold_bp"]

    constructs = seqedits.read_table(args.construct_effects)
    weights = seqedits.read_table(args.construct_weights)
    ve_scores = seqedits.single_construct_edits(constructs[constructs.study.eq("ve")])
    swap_constructs = constructs[constructs.study.eq("swap")]
    swap_scores = seqedits.aggregate_swap(swap_constructs, weights)
    scores = pd.concat([ve_scores, swap_scores], ignore_index=True)

    exclusions = cfg["swap_seq"]["biological_exclusions"]
    ve = attach(variant_effects_observations(obs), scores, "ve", series, {})
    ve["distance_bp"] = (ve.edit_start_hg38 + ve.ref.str.len() / 2 - tss).abs()
    ve["distance_group"] = np.where(ve.distance_bp <= threshold, "Proximal", "Distal")
    swap = attach(swap_observations(obs), scores, "swap", series, exclusions)
    swap["distance_group"] = np.where(swap.distance_kb * 1000 <= threshold, "Proximal", "Distal")
    if not (ve.kind.eq("promoter") == ve.distance_group.eq("Proximal")).all():
        raise ValueError("Variant-EFFECTS promoter/enhancer kinds do not match distance groups")

    pooled = pd.concat([ve[ve.figure_included], swap[swap.figure_included]], ignore_index=True)
    if pooled.duplicated(["study", "edit_id"]).any():
        raise ValueError("Duplicate pooled edits")
    counts = {"ve": ve[ve.figure_included].distance_group.value_counts().to_dict(),
              "swap": swap[swap.figure_included].distance_group.value_counts().to_dict(),
              "pooled": pooled.distance_group.value_counts().to_dict()}
    for study, expected in cfg["expected_counts"].items():
        if counts[study] != expected:
            raise ValueError(f"{study} counts {counts[study]} != {expected}")

    excluded = swap_constructs[swap_constructs.observed_construct & ~swap_constructs.allele_id.isin(weights.allele_id)]
    overlaps = mask_overlaps(obs, annotation, cfg["readouts"]["cage"]["interval"])
    outputs = {
        "variant_effects_edits": out / "variant_effects_edits.tsv",
        "swap_seq_edits": out / "swap_seq_edits.tsv",
        "pooled_edits": out / "pooled_edits.tsv",
        "edit_scores": out / "edit_scores.tsv",
        "excluded_construct_predictions": out / "excluded_construct_predictions.tsv",
        "construct_mask_overlap": out / "construct_mask_overlap.tsv",
    }
    for key, table in [("variant_effects_edits", ve), ("swap_seq_edits", swap), ("pooled_edits", pooled),
                       ("edit_scores", scores), ("excluded_construct_predictions", excluded),
                       ("construct_mask_overlap", overlaps)]:
        table.to_csv(outputs[key], sep="\t", index=False)
    print(json.dumps(counts))
    provenance.write(out, step="sequence_edits_edit_effects",
                     inputs={"construct_effects": args.construct_effects, "construct_weights": args.construct_weights,
                             "annotation": args.annotation, "config": args.config,
                             **{f.name: f for f in sorted(obs.glob("*.tsv*"))}},
                     outputs=outputs,
                     parameters={"series": series, "distance_threshold_bp": threshold,
                                 "biological_exclusions": list(exclusions), "counts": counts},
                     code=[__file__, HERE / "seqedits.py"], data_dir=args.data_dir)


if __name__ == "__main__":
    main()
