#!/usr/bin/env python3
"""Write provenance.json for a step run outside Python (the R contrast step).

    python record_provenance.py --out-dir DIR --step NAME \
        --input key=path ... --output key=path ... --code path ... [--param key=value ...]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance  # noqa: E402


def pairs(values):
    return dict(v.split("=", 1) for v in values or [])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--step", required=True)
    parser.add_argument("--input", action="append")
    parser.add_argument("--output", action="append")
    parser.add_argument("--code", action="append", default=[])
    parser.add_argument("--param", action="append")
    parser.add_argument("--notes")
    args = parser.parse_args()
    provenance.write(args.out_dir, step=args.step, inputs=pairs(args.input), outputs=pairs(args.output),
                     parameters=pairs(args.param), code=args.code, packages=(), notes=args.notes)


if __name__ == "__main__":
    main()
