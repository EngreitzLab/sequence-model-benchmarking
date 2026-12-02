#!/usr/bin/env python3
"""Export and check Tables S5/S6 using the existing table workbook styles."""

import csv
import hashlib
import itertools
import json
import math
import platform
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

OUT = Path(__file__).resolve().parent
TABLES = OUT.parent.parent
FIGURES = TABLES.parent.parent
FIGURE = FIGURES / "figure_1_cerb"
MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS = {"m": MAIN}
LABELS = {
    "ag_rna_gradient_dual": "AlphaGenome RNA-gradient",
    "ag_permutation_midpoint": "AlphaGenome permutation",
    "cerberus_rna_gradient": "Cerberus RNA-gradient",
    "cerberus_permutation": "Cerberus permutation",
    "re2g_extended": "ENCODE-rE2G Extended",
    "re2g_dnase": "ENCODE-rE2G DNase",
    "abc_extended": "ABC Extended",
    "abc_dnase": "ABC DNase",
    "distance_to_tss": "Distance to TSS",
}
GROUPS = {
    "all": "All distances",
    "0_20kb": "0-20 kb",
    "20_100kb": "20-100 kb",
    "100kb_1mb": "100 kb-1 Mb",
    "heldout": "All distances",
}
HEADERS = [
    "Distance group",
    "Predictor A",
    "Predictor B",
    "AUPRC A",
    "AUPRC B",
    "AUPRC difference (A - B)",
    "95% CI lower",
    "95% CI upper",
    "P value (unadjusted)",
    "P value display",
    "Below P-value resolution",
    "Links",
    "Positive links",
    "Negative links",
    "Case weighted",
    "Bootstrap draws",
    "Seed",
    "Multiple-testing correction",
]


def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def excel_column(number):
    result = ""
    while number:
        number, remainder = divmod(number - 1, 26)
        result = chr(65 + remainder) + result
    return result


def export_xlsx(path, sheet_name, rows):
    ET.register_namespace("", MAIN)
    ET.register_namespace("r", REL)
    q = lambda name: f"{{{MAIN}}}{name}"
    sheet = ET.Element(q("worksheet"))
    last = f"{excel_column(len(HEADERS))}{len(rows) + 1}"
    ET.SubElement(sheet, q("dimension"), ref=f"A1:{last}")
    view = ET.SubElement(
        ET.SubElement(sheet, q("sheetViews")), q("sheetView"), workbookViewId="0"
    )
    ET.SubElement(
        view, q("pane"), xSplit="1", ySplit="1", topLeftCell="B2",
        activePane="bottomRight", state="frozen"
    )
    ET.SubElement(
        view, q("selection"), pane="bottomRight", activeCell="B2", sqref="B2"
    )
    columns = ET.SubElement(sheet, q("cols"))
    for i, header in enumerate(HEADERS, 1):
        width = 32 if header in ("Predictor A", "Predictor B") else 24
        ET.SubElement(
            columns, q("col"), min=str(i), max=str(i),
            width=str(width), customWidth="1"
        )
    data = ET.SubElement(sheet, q("sheetData"))
    for i, values in enumerate([HEADERS] + rows, 1):
        row = ET.SubElement(data, q("row"), r=str(i))
        for j, value in enumerate(values, 1):
            style = "2" if i == 1 else str(i % 2)
            cell = ET.SubElement(
                row, q("c"), r=f"{excel_column(j)}{i}", t="inlineStr", s=style
            )
            ET.SubElement(ET.SubElement(cell, q("is")), q("t")).text = value
    ET.SubElement(sheet, q("autoFilter"), ref=f"A1:{last}")
    workbook = ET.Element(q("workbook"))
    ET.SubElement(ET.SubElement(workbook, q("bookViews")), q("workbookView"))
    sheets = ET.SubElement(workbook, q("sheets"))
    ET.SubElement(
        sheets, q("sheet"), name=sheet_name, sheetId="1",
        attrib={f"{{{REL}}}id": "rId1"}
    )
    template = TABLES / "Table_S1_software.xlsx"
    with (
        zipfile.ZipFile(template) as source,
        zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as target,
    ):
        for name in (
            "[Content_Types].xml", "_rels/.rels",
            "xl/_rels/workbook.xml.rels", "xl/styles.xml"
        ):
            target.writestr(name, source.read(name))
        target.writestr(
            "xl/workbook.xml",
            ET.tostring(workbook, encoding="utf-8", xml_declaration=True),
        )
        target.writestr(
            "xl/worksheets/sheet1.xml",
            ET.tostring(sheet, encoding="utf-8", xml_declaration=True),
        )


def check_xlsx(path, rows):
    with zipfile.ZipFile(path) as archive:
        assert archive.testzip() is None
        for name in archive.namelist():
            ET.fromstring(archive.read(name))
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        assert len(workbook.find("m:sheets", NS)) == 1
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
        assert not sheet.findall(".//m:f", NS)
        assert sheet.find("m:mergeCells", NS) is None
        observed = [
            [cell.find("m:is/m:t", NS).text or "" for cell in row]
            for row in sheet.find("m:sheetData", NS)
        ]
        assert observed == [HEADERS] + rows
        assert all(
            cell.attrib["t"] == "inlineStr" for cell in sheet.findall(".//m:c", NS)
        )
        last = f"{excel_column(len(HEADERS))}{len(rows) + 1}"
        assert sheet.find("m:autoFilter", NS).attrib["ref"] == f"A1:{last}"


def check_statistics(records):
    assert len(records) == 165
    checks = []
    for group in GROUPS:
        selected = [row for row in records if row["group_id"] == group]
        panel = "1d" if group == "heldout" else "1c"
        config = json.loads((FIGURE / panel / "config.json").read_text())
        expected = set(itertools.combinations(config["series"], 2))
        observed = [(row["model_a"], row["model_b"]) for row in selected]
        assert len(observed) == len(set(observed))
        assert set(observed) == expected
        saved = read_tsv(FIGURE / panel / "statistics.tsv")
        if group != "heldout":
            saved = [row for row in saved if row["group_id"] == group]
        saved = {row["model_id"]: row for row in saved}
        for row in selected:
            a, b = row["model_a"], row["model_b"]
            for side, model in (("a", a), ("b", b)):
                difference = float(row[f"auprc_{side}"]) - float(saved[model]["auprc"])
                assert abs(difference) < 1e-12
            for key in (
                "auprc_a", "auprc_b", "delta_auprc", "ci_lower", "ci_upper", "p_raw"
            ):
                assert math.isfinite(float(row[key]))
            delta = float(row["auprc_a"]) - float(row["auprc_b"])
            assert abs(float(row["delta_auprc"]) - delta) < 1e-12
            assert float(row["ci_lower"]) <= float(row["ci_upper"])
            assert 0.0001 <= float(row["p_raw"]) <= 1
            assert row["below_resolution"] in ("TRUE", "FALSE")
            if row["below_resolution"] == "TRUE":
                assert float(row["p_raw"]) == 0.0001
            assert int(row["n_pairs"]) == int(row["n_positive"]) + int(row["n_negative"])
            for key in ("n_pairs", "n_positive", "n_negative"):
                assert int(row[key]) == int(saved[a][key])
            assert row["weighted"] == ("TRUE" if group == "heldout" else "FALSE")
            assert row["n_bootstrap"] == "10000" and row["seed"] == "42"
            assert row["correction"] == "none"
        checks.append({"group_id": group, "comparisons": len(selected), "passed": True})
    return checks


def publication_row(row):
    below = row["below_resolution"] == "TRUE"
    p = f"{float(row['p_raw']):.4f}"
    return [
        GROUPS[row["group_id"]], LABELS[row["model_a"]], LABELS[row["model_b"]],
        row["auprc_a"], row["auprc_b"], row["delta_auprc"], row["ci_lower"], row["ci_upper"],
        p, "<0.0001" if below else p, "Yes" if below else "No",
        row["n_pairs"], row["n_positive"], row["n_negative"],
        "Yes" if row["weighted"] == "TRUE" else "No",
        row["n_bootstrap"], row["seed"], "None",
    ]


def main():
    before = json.loads((OUT / "inputs_before.json").read_text())
    changed = [
        name for name, digest in before["sha256"].items()
        if sha256(FIGURES / name) != digest
    ]
    if changed:
        raise RuntimeError(f"Inputs or preserved files changed: {changed}")
    records = read_tsv(OUT / "pairwise_statistics.tsv")
    checks = check_statistics(records)
    outputs = {}
    for stem, sheet_name, heldout in (
        ("Table_S5_K562_pairwise_AUPRC", "K562 pairwise AUPRC", False),
        ("Table_S6_heldout_pairwise_AUPRC", "Held-out pairwise AUPRC", True),
    ):
        rows = [
            publication_row(row) for row in records
            if (row["group_id"] == "heldout") == heldout
        ]
        tsv = TABLES / f"{stem}.tsv"
        xlsx = TABLES / f"{stem}.xlsx"
        with tsv.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerows([HEADERS] + rows)
        export_xlsx(xlsx, sheet_name, rows)
        check_xlsx(xlsx, rows)
        with tsv.open(newline="") as handle:
            assert list(csv.reader(handle, delimiter="\t")) == [HEADERS] + rows
        assert len(HEADERS) == len(set(HEADERS))
        outputs[stem] = {"rows": len(rows), "columns": len(HEADERS), "worksheets": 1,
            "tsv_sha256": sha256(tsv), "xlsx_sha256": sha256(xlsx)}
    report = {
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "cohort": "Figure 1 Cerberus shared-all cohorts",
        "method": {"metric": "Primary trapezoidal AUPRC", "resampling_unit": "enhancer-gene link",
            "paired": True, "predictions_fixed": True, "iterations": 10000, "seed": 42,
            "p_value": "Two-sided percentile-bootstrap confidence-interval inversion",
            "correction": "none", "resolution": 0.0001,
            "heldout_weight_column": "direct_vs_indirect_negative"},
        "execution": before["resources"] | {"slurm_job_id": before["slurm_job_id"],
            "groups": read_tsv(OUT / "execution.tsv")},
        "validation": {"group_checks": checks, "preserved_files": len(before["sha256"]),
            "tsv_xlsx_exact_match": True, "single_sheet_no_formulas_no_merged_cells": True,
            "r_checks": ["All panel point estimates and marginal intervals match within 1e-12",
                "Historical K562 and held-out draws match within 1e-12",
                "All 14 historical contrasts match in differences, intervals, p-values and resolution flags"],
            "pilot": "20 draws per cohort; all paired contrasts match the vendored source function"},
        "python": {"version": platform.python_version(), "executable": sys.executable,
            "xlsx_export": "Python standard library; Table S1 workbook styles"},
        "inputs_sha256": before["sha256"],
        "outputs": outputs,
        "provenance_sha256": {p.name: sha256(p) for p in sorted(OUT.iterdir())
            if p.is_file() and p.name != "manifest.json"},
    }
    (OUT / "manifest.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"outputs": outputs, "checks": checks, "preserved_files": len(before["sha256"])}, indent=2))


if __name__ == "__main__":
    main()
