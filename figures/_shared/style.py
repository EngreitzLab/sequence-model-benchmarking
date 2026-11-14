"""Shared presentation settings for paper panels.

Typography follows the paper figures: Arial, 9 pt bold lowercase panel
letters, 6 pt axes/ticks/titles, 5 pt keys and annotations, black text,
white background, no gridlines. Exports are editable SVG and 450 dpi RGB PNG.

Arial is proprietary and is not distributed here. Set ``arial_font_dir`` in
``config/local.yaml`` (or ``SMB_ARIAL_FONT_DIR``) to a directory containing
``Arial.TTF``/``Arialbd.TTF``/``Ariali.TTF``/``Arialbi.TTF``. Without it the
bundled Liberation Sans (SIL OFL, metric-compatible) is used and
``font_family()`` reports the substitution.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

PANEL_LETTER_PT = 9
AXIS_PT = 6
KEY_PT = 5
SUPPORT_PT = 4
DPI = 450
MM = 1 / 25.4

_FAMILY = None


def _arial_dir() -> Path | None:
    value = os.environ.get("SMB_ARIAL_FONT_DIR")
    if not value:
        try:
            from common import config

            value = (config.load().get("software") or {}).get("arial_font_dir")
        except Exception:  # configuration is optional for rendering
            value = None
    return Path(value) if value else None


def font_directory() -> Path:
    """Directory holding the fonts used for rendering (Arial or bundled fallback)."""
    arial = _arial_dir()
    if arial and arial.is_dir() and any(arial.glob("Arial*.[Tt][Tt][Ff]")):
        return arial
    return HERE / "fonts"


def font_family() -> str:
    """Register fonts once and return the family used for rendering."""
    global _FAMILY
    if _FAMILY:
        return _FAMILY
    arial = _arial_dir()
    files = sorted(arial.glob("Arial*.[Tt][Tt][Ff]")) if arial and arial.is_dir() else []
    if files:
        for path in files:
            font_manager.fontManager.addfont(str(path))
        _FAMILY = "Arial"
    else:
        for path in sorted((HERE / "fonts").glob("LiberationSans-*.ttf")):
            font_manager.fontManager.addfont(str(path))
        _FAMILY = "Liberation Sans"
    return _FAMILY


def apply() -> str:
    """Apply paper rcParams; returns the font family in use."""
    family = font_family()
    plt.rcParams.update({
        "font.family": family,
        "font.size": AXIS_PT,
        "axes.titlesize": AXIS_PT,
        "axes.labelsize": AXIS_PT,
        "xtick.labelsize": AXIS_PT,
        "ytick.labelsize": AXIS_PT,
        "legend.fontsize": KEY_PT,
        "axes.grid": False,
        "axes.edgecolor": "black",
        "axes.labelcolor": "black",
        "text.color": "black",
        "xtick.color": "black",
        "ytick.color": "black",
        "axes.linewidth": 0.5,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "lines.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })
    return family


def save(fig, stem: str | os.PathLike) -> dict[str, Path]:
    """Write ``<stem>.svg`` and a 450 dpi RGB ``<stem>.png``."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    svg, png = stem.with_suffix(".svg"), stem.with_suffix(".png")
    fig.savefig(svg, format="svg")
    fig.savefig(png, format="png", dpi=DPI)
    try:
        from PIL import Image

        with Image.open(png) as image:
            image.convert("RGB").save(png, dpi=(DPI, DPI))
    except ImportError:
        pass
    return {"svg": svg, "png": png}
