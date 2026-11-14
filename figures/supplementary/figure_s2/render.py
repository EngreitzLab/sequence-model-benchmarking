"""Assemble generated panel SVGs using this figure's layout."""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = next(p for p in HERE.parents if (p / "workflow/Snakefile").is_file())
sys.path.insert(0, str(REPO / "figures/_shared"))
sys.path.insert(0, str(REPO / "workflow/scripts"))
from assemble import assemble
from common import config

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=Path(config.load()["results_dir"]))
    parser.add_argument("--no-png", action="store_true")
    args = parser.parse_args()
    report = assemble(HERE / "config.yaml", args.results_dir / "figures" / HERE.name / HERE.name,
                      png=not args.no_png, results_dir=args.results_dir)
    print(json.dumps(report, indent=2))
