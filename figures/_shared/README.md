# Shared presentation helpers

| File | Purpose |
|---|---|
| `style.py` | Paper typography (9 pt bold panel letters, 6 pt axes and titles, 5 pt keys), black text, no gridlines, font registration, and `save()` for SVG plus 450 dpi RGB PNG. |
| `assemble.py` | Places panel SVGs at native size on a millimetre canvas from a figure's `config.yaml`, prefixes SVG IDs per panel, adds panel letters and rasterizes the result. |
| `fonts/` | Liberation Sans (SIL Open Font License, `LICENSE.LiberationSans`), used only when Arial is unavailable. |

Rendering scripts call `style.apply()` before drawing and `style.save(fig, stem)`
to export. They read numerical outputs from `results/` and perform no analysis.

## Fonts

The published figures use Arial, which cannot be redistributed here. Set
`software.arial_font_dir` in `config/local.yaml`, or the environment variable
`SMB_ARIAL_FONT_DIR`, to a directory containing `Arial.TTF`, `Arialbd.TTF`,
`Ariali.TTF` and `Arialbi.TTF` (for example, extracted from the Microsoft Core
Fonts `arial32.exe` package without executing it). Without that directory,
rendering uses Liberation Sans, which has the same metrics, and
`assemble.py` records the family in its report. Matplotlib registers the
font files directly; CairoSVG rasterization runs with a generated fontconfig
file pointing to the same directory.

## Assembly

```bash
python figures/_shared/assemble.py figures/<figure>/config.yaml \
    --out results/figures/<figure>/<figure>
```

PNG output requires `cairosvg` (listed in `workflow/envs/analysis.yaml`).
Without it, only the SVG is written. Panels keep the physical size at which
they were rendered; the assembler reports any panel that extends beyond
the canvas.
