"""Merge area registries without discarding distinct model or track settings."""

import argparse
import csv
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
SPECS = {
    "resources/manifest.tsv": ("resources/manifest_fragments/*.tsv", ("artifact_id", "file")),
    "config/datasets.tsv": ("config/fragments/*_datasets.tsv", ("dataset_id",)),
    "config/models.tsv": ("config/fragments/*_models.tsv", None),
    "config/tracks.tsv": ("config/fragments/*_tracks.tsv", None),
    "docs/figure_map.tsv": ("docs/fragments/*_figure_map.tsv", ("figure", "panel")),
}


def merge(root, output, pattern, keys, check=False):
    header, rows, seen = None, [], {}
    for path in sorted(root.glob(pattern)):
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if header is not None and reader.fieldnames != header:
                raise ValueError(f"inconsistent columns: {path}")
            header = reader.fieldnames
            for row in reader:
                key = tuple(row[k] for k in (keys or header))
                if key in seen:
                    if seen[key] != row:
                        raise ValueError(f"conflicting record {key}: {path}")
                    continue
                seen[key] = row
                rows.append(row)
    if not header:
        raise ValueError(f"no fragments for {output}")
    import io

    text = io.StringIO(newline="")
    writer = csv.DictWriter(text, fieldnames=header, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    path = root / output
    if check:
        if not path.exists() or path.read_text() != text.getvalue():
            raise ValueError(f"registry needs merging: {path}")
    else:
        path.write_text(text.getvalue())
    print(f"{output}: {len(rows)} records")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for output, (pattern, keys) in SPECS.items():
        merge(REPO, output, pattern, keys, args.check)


if __name__ == "__main__":
    main()
