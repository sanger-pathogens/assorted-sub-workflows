#!/usr/bin/env python3
"""
This script relabels GPSC lineage labels in a given --gpsc-col within the given --metadata CSV in the following way:
1. A label containing ";" (GPS merge history, e.g. "1215;5" or "GPSC1215;GPSC5") becomes its smallest number, keeping the label's GPSC prefix if it has one ("GPSC1215;5" -> "GPSC5").
2. The one exception is 235 with 9, in any order or prefix form, which is kept as its own group "235_9" ("GPSC235_9" with the prefix): it's a mixture of GPSC9 and GPSC235, but current evidence doesn't suggest it's appropriate to merge them.

A multi-lineage label (containing the --lineage-sep separator) that contains a lineage that isn't a whole number (or GPSC-prefixed whole number) stops the run. Every bad label will be listed in a *invalid_labels.txt file.
"""


import argparse
import re
import sys
from pathlib import Path

import pandas as pd


# One part of a GPSC ";" label: an optional GPSC prefix and a whole number.
GPSC_PART = re.compile(r"(?i)(gpsc)?(\d+)")

#TODO Probably best to allow the user to customise this!
# GPSC235;9 is a mixture of GPSC9 and GPSC235, but there's no evidence to merge the
# two lineages, so it's kept as its own group instead of taking the smallest number.
GPSC_UNMERGED = [{9, 235}]

def parse_args():
    p = argparse.ArgumentParser(description="Parse and relabel GPSC group identifiers.")
    p.add_argument("--metadata", required=True, type=Path, help="Path to the metadata CSV.")
    p.add_argument("--gpsc-col", required=True, type=str, help="Metadata column containing GPSC lineage labels.")
    p.add_argument("--lineage-sep", type=str, default=";", help="Separator between different lineage assignments in GPSC labels.")
    p.add_argument("--output-dir", type=Path, default=".", help="Directory to write the output files into.")
    return p.parse_args()

def resolve_multi_lineage_label(raw: str, lineage_sep: str) -> tuple[str, str | None]:
    """Resolve a final label to be used in the metadata table

    Raises a ValueError for a raw label whose parts aren't all whole numbers
    or GPSC-prefixed numbers.
    """
    parts = [GPSC_PART.fullmatch(p.strip()) for p in raw.split(lineage_sep)]
    if None in parts:
        raise ValueError(raw)
    numbers = {int(m.group(2)) for m in parts}
    prefix = parts[0].group(1) or ""
    if numbers in GPSC_UNMERGED:
        return f"{prefix}{'_'.join(numbers)}"
    return f"{prefix}{min(numbers)}"

def main():
    args = parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    
    # All text, no pandas NA guessing: labels are exactly what's in the file.
    metadata = pd.read_csv(args.metadata, dtype=str, keep_default_na=False)

    gpsc_col = args.gpsc_col.strip()
    metadata[gpsc_col] = metadata[gpsc_col].str.strip()

    # Resolve each distinct raw label once.
    resolved, bad_multi = {}, []
    for raw in metadata[gpsc_col].unique():
        try:
            resolved[raw] = resolve_multi_lineage_label(raw, args.lineage_sep)
        except ValueError:
            bad_multi.append(raw)
    if bad_multi:
        bad_label_file = args.output_dir / f"{args.metadata.stem}_invalid_labels.txt"
        with open(bad_label_file, "w") as f:
            for bad_label in sorted(bad_multi):
                f.write(f"{bad_label}\n")
        sys.exit(
            f"Error: Lineages in multi-lineage GPSC labels must be whole numbers (optionally GPSC-prefixed). "
            f"Invalid labels have been written to '{bad_label_file}'. Please fix them in the metadata."
        )

    metadata[gpsc_col] = metadata[gpsc_col].map(lambda r: resolved[r])

    metadata.to_csv(args.output_dir / f"{args.metadata.stem}_relabelled.csv", index=False, header=True)

if __name__ == "__main__":
    main()