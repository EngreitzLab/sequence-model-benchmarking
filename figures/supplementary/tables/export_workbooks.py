#!/usr/bin/env python3
"""Export the curated TSV tables as single-sheet workbooks."""

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

HERE = Path(__file__).resolve().parent
MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS = {"m": MAIN}
ET.register_namespace("", MAIN)
ET.register_namespace("r", REL)


def tag(name):
    return f"{{{MAIN}}}{name}"


def column(number):
    result = ""
    while number:
        number, remainder = divmod(number - 1, 26)
        result = chr(65 + remainder) + result
    return result


# Version numbers, accessions, track names and formatted P values stay as text.
NUMERIC_COLUMNS = {
    "Track index (0-based)", "Bin width (bp)", "AUPRC A", "AUPRC B",
    "AUPRC difference (A - B)", "95% CI lower", "95% CI upper",
    "P value (unadjusted)", "BH-adjusted P value", "Tests in BH family",
    "Links", "Positive links", "Negative links", "Bootstrap draws", "Seed",
    "Pearson r (all links)", "Spearman rho (all links)",
    "Pearson r (positive links)", "Spearman rho (positive links)",
}
PRIVATE_REFERENCE = re.compile(
    r"/(?:oak|scratch|lscratch|home|Users|Volumes|projects|gpfs)/|"
    r"\bsp_analysis/|\btask[ _-]*\d+\b|\br\d+_20\d{6}\b", re.IGNORECASE
)


def export(path, rows, template):
    sheet = ET.Element(tag("worksheet"))
    last = f"{column(len(rows[0]))}{len(rows)}"
    ET.SubElement(sheet, tag("dimension"), ref=f"A1:{last}")
    view = ET.SubElement(
        ET.SubElement(sheet, tag("sheetViews")), tag("sheetView"),
        workbookViewId="0",
    )
    ET.SubElement(
        view, tag("pane"), xSplit="1", ySplit="1", topLeftCell="B2",
        activePane="bottomRight", state="frozen",
    )
    cols = ET.SubElement(sheet, tag("cols"))
    for i, heading in enumerate(rows[0], 1):
        width = 60 if heading in {"Application", "Track selection and readout", "Availability and use", "Public source", "Path in Zenodo 24738764"} else 32
        ET.SubElement(
            cols, tag("col"), min=str(i), max=str(i), width=str(width), customWidth="1",
        )
    data = ET.SubElement(sheet, tag("sheetData"))
    for i, values in enumerate(rows, 1):
        row = ET.SubElement(data, tag("row"), r=str(i))
        for j, value in enumerate(values, 1):
            numeric = i > 1 and rows[0][j - 1] in NUMERIC_COLUMNS and value not in ("", "NA")
            cell = ET.SubElement(
                row, tag("c"), r=f"{column(j)}{i}", t="n" if numeric else "inlineStr",
                s="2" if i == 1 else str(i % 2),
            )
            if numeric:
                float(value)
                ET.SubElement(cell, tag("v")).text = value
            else:
                ET.SubElement(ET.SubElement(cell, tag("is")), tag("t")).text = value
    ET.SubElement(sheet, tag("autoFilter"), ref=f"A1:{last}")
    book = ET.Element(tag("workbook"))
    ET.SubElement(
        ET.SubElement(book, tag("sheets")), tag("sheet"), name=path.stem[:31],
        sheetId="1", attrib={f"{{{REL}}}id": "rId1"},
    )
    parts = dict(template)
    styles = ET.fromstring(parts["xl/styles.xml"])
    for style in list(styles.find("m:cellXfs", NS))[:2]:
        style.set("numFmtId", "0")
    parts["xl/styles.xml"] = ET.tostring(styles, encoding="utf-8", xml_declaration=True)
    parts["xl/workbook.xml"] = ET.tostring(book, encoding="utf-8", xml_declaration=True)
    parts["xl/worksheets/sheet1.xml"] = ET.tostring(
        sheet, encoding="utf-8", xml_declaration=True,
    )
    with zipfile.ZipFile(path, "w") as archive:
        for name, content in parts.items():
            entry = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            entry.compress_type = zipfile.ZIP_DEFLATED
            archive.writestr(entry, content)


def check(path, rows):
    with zipfile.ZipFile(path) as archive:
        assert archive.testzip() is None, path
        book = ET.fromstring(archive.read("xl/workbook.xml"))
        assert len(book.find("m:sheets", NS)) == 1, path
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
        assert not sheet.findall(".//m:f", NS), path
        assert sheet.find("m:mergeCells", NS) is None, path
        actual = [
            [cell.findtext("m:v" if cell.get("t") == "n" else "m:is/m:t", namespaces=NS) or "" for cell in row]
            for row in sheet.find("m:sheetData", NS)
        ]
        assert rows == actual, f"TSV/workbook mismatch: {path}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check without writing")
    parser.add_argument("--tables", nargs="+", help="Export or check only the specified table IDs")
    args = parser.parse_args()
    with zipfile.ZipFile(HERE / "Table_S1_software.xlsx") as archive:
        template = {name: archive.read(name) for name in (
            "[Content_Types].xml", "_rels/.rels",
            "xl/_rels/workbook.xml.rels", "xl/styles.xml",
        )}
    manifest_path = HERE / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    if args.tables and set(args.tables) - {table["table"] for table in manifest["tables"]}:
        parser.error("Unknown table ID")
    for table in manifest["tables"]:
        if args.tables and table["table"] not in args.tables:
            continue
        tsv = HERE / next(f["file"] for f in table["files"] if f["file"].endswith(".tsv"))
        with tsv.open(newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        assert rows and all(len(row) == len(rows[0]) for row in rows), tsv
        for i, row in enumerate(rows, 1):
            for field, value in zip(rows[0], row):
                if PRIVATE_REFERENCE.search(value):
                    raise ValueError(f"{tsv.name}, row {i}, {field}: private path or run identifier")
        xlsx = tsv.with_suffix(".xlsx")
        if not args.check and table.get("status") != "retired":
            export(xlsx, rows, template)
            table.update(rows=len(rows) - 1, columns=len(rows[0]))
        check(xlsx, rows)
        assert (table["rows"], table["columns"]) == (len(rows) - 1, len(rows[0])), tsv
        for record in table["files"]:
            path = HERE / record["file"]
            values = dict(bytes=path.stat().st_size, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
            if args.check:
                assert all(record[k] == v for k, v in values.items()), path
            else:
                record.update(values)
        print(f"{table['table']}: {len(rows) - 1} rows; workbook matches TSV")
    if not args.check:
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
