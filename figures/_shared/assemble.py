"""Assemble panel SVGs into a full figure from a layout in ``config.yaml``.

Layout format (``figures/<figure>/config.yaml``)::

    figure: figure_1
    width_mm: 180
    height_mm: 200
    panels:
      - id: 1a
        svg: figures/figure_1/assets/panel_1a.svg       # tracked artwork, or
      - id: 1b1
        svg: results/figures/figure_1/1b1.svg           # rendered output
        x_mm: 0
        y_mm: 0
        letter: b              # optional; omitted for unlabelled sub-panels
        letter_dx_mm: 0        # optional letter offset from the panel origin
        letter_dy_mm: 0

Panels are placed at their native physical size, so text sizes set at render
time are preserved. IDs inside each panel are prefixed to keep references
unique. Usage::

    python figures/_shared/assemble.py figures/figure_1/config.yaml \
        --out results/figures/figure_1/figure_1
"""

from __future__ import annotations

import argparse
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import style  # noqa: E402

SVG_NS = "http://www.w3.org/2000/svg"
XLINK_NS = "http://www.w3.org/1999/xlink"
ET.register_namespace("", SVG_NS)
ET.register_namespace("xlink", XLINK_NS)

PT_PER_MM = 72 / 25.4
_UNITS = {"pt": 1.0, "px": 0.75, "mm": PT_PER_MM, "cm": 10 * PT_PER_MM, "in": 72.0, "": 0.75}


def _length_pt(value: str) -> float:
    match = re.fullmatch(r"\s*([0-9.eE+-]+)\s*([a-z]*)\s*", value or "")
    if not match:
        raise ValueError(f"unsupported SVG length {value!r}")
    return float(match.group(1)) * _UNITS[match.group(2)]


def _prefix_ids(root: ET.Element, prefix: str) -> None:
    ids = {el.get("id") for el in root.iter() if el.get("id")}
    if not ids:
        return
    pattern = re.compile(r"url\(#([^)]+)\)")
    href = f"{{{XLINK_NS}}}href"
    for el in root.iter():
        if el.get("id"):
            el.set("id", f"{prefix}{el.get('id')}")
        for key, value in list(el.attrib.items()):
            if key in (href, "href") and value.startswith("#") and value[1:] in ids:
                el.set(key, f"#{prefix}{value[1:]}")
            elif "url(#" in value:
                el.set(key, pattern.sub(lambda m: f"url(#{prefix}{m.group(1)})"
                                        if m.group(1) in ids else m.group(0), value))
        if el.tag == f"{{{SVG_NS}}}style" and el.text:
            el.text = re.sub(r"#([A-Za-z_][\w.-]*)",
                             lambda m: f"#{prefix}{m.group(1)}" if m.group(1) in ids else m.group(0),
                             el.text)


def _panel(path: Path, prefix: str) -> tuple[ET.Element, float, float]:
    root = ET.parse(path).getroot()
    width, height = _length_pt(root.get("width")), _length_pt(root.get("height"))
    if not root.get("viewBox"):
        root.set("viewBox", f"0 0 {width / 0.75:g} {height / 0.75:g}")
    _prefix_ids(root, prefix)
    return root, width, height


def assemble(config_path: Path, out_stem: Path, png: bool = True, results_dir=None) -> dict:
    cfg = yaml.safe_load(Path(config_path).read_text())
    family = style.font_family()
    width_pt, height_pt = cfg["width_mm"] * PT_PER_MM, cfg["height_mm"] * PT_PER_MM
    canvas = ET.Element(f"{{{SVG_NS}}}svg", {
        "width": f"{cfg['width_mm']}mm", "height": f"{cfg['height_mm']}mm",
        "viewBox": f"0 0 {width_pt:.4f} {height_pt:.4f}", "version": "1.1",
    })
    ET.SubElement(canvas, f"{{{SVG_NS}}}rect", {"width": "100%", "height": "100%", "fill": "white"})
    report = {"figure": cfg.get("figure"), "font_family": family, "panels": []}
    panel_inputs = {"layout": Path(config_path)}
    for item in cfg["panels"]:
        path = Path(item["svg"])
        if results_dir is not None and path.parts[0] == "results":
            path = Path(results_dir).joinpath(*path.parts[1:])
        path = path if path.is_absolute() else REPO / path
        if not path.exists():
            raise FileNotFoundError(f"panel {item['id']}: {path}")
        panel_inputs[item["id"]] = path
        prefix = re.sub(r"\W", "_", f"p{item['id']}_")
        root, w, h = _panel(path, prefix)
        if "width_mm" in item:
            scale = item["width_mm"] * PT_PER_MM / w
            w, h = w * scale, h * scale
        x, y = item.get("x_mm", 0) * PT_PER_MM, item.get("y_mm", 0) * PT_PER_MM
        root.set("x", f"{x:.4f}")
        root.set("y", f"{y:.4f}")
        root.set("width", f"{w:.4f}")
        root.set("height", f"{h:.4f}")
        canvas.append(root)
        overflow = (x + w > width_pt + 0.5) or (y + h > height_pt + 0.5)
        report["panels"].append({"id": item["id"], "width_mm": round(w / PT_PER_MM, 2),
                                 "height_mm": round(h / PT_PER_MM, 2), "overflow": overflow})
        if item.get("letter"):
            text = ET.SubElement(canvas, f"{{{SVG_NS}}}text", {
                "x": f"{x + item.get('letter_dx_mm', 0) * PT_PER_MM:.4f}",
                "y": f"{y + (item.get('letter_dy_mm', 0) * PT_PER_MM) + style.PANEL_LETTER_PT:.4f}",
                "font-family": family, "font-size": f"{style.PANEL_LETTER_PT}",
                "font-weight": "bold", "fill": "black",
            })
            text.text = item["letter"]
    out_stem = Path(out_stem)
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    svg_path = out_stem.with_suffix(".svg")
    ET.ElementTree(canvas).write(svg_path, encoding="utf-8", xml_declaration=True)
    report["svg"] = str(svg_path)
    if png:
        report.update(rasterize(svg_path, out_stem.with_suffix(".png")))
    from common import provenance

    outputs = {"svg": svg_path}
    if png:
        outputs["png"] = out_stem.with_suffix(".png")
    provenance.write(
        out_stem.parent, step="figure_assembly", inputs=panel_inputs, outputs=outputs,
        parameters={"figure": cfg.get("figure"), "font_family": family,
                    "panels": report["panels"]}, code=[__file__, style.__file__],
        filename="assembly_provenance.json",
    )
    return report


def rasterize(svg_path: Path, png_path: Path) -> dict:
    """Rasterize with CairoSVG, resolving fonts from the configured directory.

    Runs in a subprocess so that ``FONTCONFIG_FILE`` takes effect before
    fontconfig initializes.
    """
    import os
    import subprocess

    font_dir = style.font_directory()
    cache = Path(png_path).parent / ".cache"
    cache.mkdir(parents=True, exist_ok=True)
    fontconfig = cache / "fontconfig.xml"
    fontconfig.write_text(f"<fontconfig><dir>{font_dir}</dir>"
                          f"<cachedir>{cache / 'fontconfig'}</cachedir></fontconfig>\n")
    env = {**os.environ, "FONTCONFIG_FILE": str(fontconfig)}
    from common import config

    extra = config.load().get("software", {}).get("extra_pythonpath")
    if extra:
        env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(config.resolve(extra)), env.get("PYTHONPATH")]))
    code = ("import sys, cairosvg; from PIL import Image; "
            "cairosvg.svg2png(url=sys.argv[1], write_to=sys.argv[2], dpi=float(sys.argv[3]), "
            "background_color='white'); im = Image.open(sys.argv[2]); "
            "im.convert('RGB').save(sys.argv[2], dpi=(float(sys.argv[3]),) * 2)")
    result = subprocess.run([sys.executable, "-B", "-c", code, str(svg_path), str(png_path),
                             str(style.DPI)], env=env, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(result.stderr)
    return {"png": str(png_path), "png_font_dir": str(font_dir)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="output path without suffix")
    parser.add_argument("--no-png", action="store_true")
    parser.add_argument("--results-dir", type=Path, help="Override the generated panel directory root")
    args = parser.parse_args()
    report = assemble(args.config, args.out, png=not args.no_png, results_dir=args.results_dir)
    for panel in report["panels"]:
        if panel["overflow"]:
            print(f"warning: panel {panel['id']} extends beyond the canvas", file=sys.stderr)
    print(yaml.safe_dump(report, sort_keys=False))


if __name__ == "__main__":
    main()
