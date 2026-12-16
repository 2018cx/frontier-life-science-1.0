#!/usr/bin/env python3
"""Parse GEO series-matrix metadata into one row per sample."""

from __future__ import annotations

import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path


def read_matrix(path: Path):
    series = defaultdict(list)
    sample = defaultdict(list)
    with gzip.open(path, "rt", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            fields = line.split("\t")
            key = fields[0]
            values = fields[1:]
            if key.startswith("!Series_"):
                series[key].extend(values)
            elif key.startswith("!Sample_"):
                sample[key].append(values)
    return series, sample


def main(paths):
    rows = []
    summaries = []
    for path in paths:
        series, sample = read_matrix(path)
        summaries.append(
            {
                "file": path.name,
                "title": " | ".join(series.get("!Series_title", [])),
                "summary": " | ".join(series.get("!Series_summary", [])),
                "overall_design": " | ".join(
                    series.get("!Series_overall_design", [])
                ),
            }
        )
        keys = list(sample)
        n = max((len(v) for values in sample.values() for v in values), default=0)
        for i in range(n):
            row = {"matrix_file": path.name}
            for key in keys:
                values = sample[key]
                # Repeated characteristic rows are retained as numbered fields.
                selected = []
                for occurrence, vals in enumerate(values):
                    if i < len(vals):
                        value = vals[i].strip('"')
                        if value:
                            selected.append(value)
                row[key] = " || ".join(selected)
            rows.append(row)
    return rows, summaries


if __name__ == "__main__":
    out = Path(sys.argv[1])
    paths = [Path(p) for p in sys.argv[2:]]
    rows, summaries = main(paths)
    out.mkdir(parents=True, exist_ok=True)
    if rows:
        fields = list(dict.fromkeys(k for row in rows for k in row))
        with open(out / "samples.csv", "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    with open(out / "series.csv", "w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["file", "title", "summary", "overall_design"]
        )
        writer.writeheader()
        writer.writerows(summaries)
    print(f"wrote {len(rows)} samples and {len(summaries)} series records to {out}")
