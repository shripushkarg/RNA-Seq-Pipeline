#!/usr/bin/env python
"""Merge per-sample count files into one gene x sample CSV.

Reads featureCounts output (default) or two-column VERSE output.
"""
import argparse
from pathlib import Path

import pandas as pd


def read_counts(path, fmt="featurecounts"):
    """Return one sample's counts as a Series indexed by gene ID."""
    if fmt == "featurecounts":
        # First line is a '#' comment; the count is always the last column.
        df = pd.read_csv(path, sep="\t", comment="#", index_col=0)
        counts = df.iloc[:, -1]
    elif fmt == "verse":
        df = pd.read_csv(path, sep="\t", header=0, names=["gene", "count"], index_col="gene")
        counts = df["count"]
    else:
        raise ValueError(f"unknown format: {fmt}")
    counts.index.name = "gene"
    return counts


def merge(paths, samples, fmt="featurecounts"):
    if len(paths) != len(samples):
        raise ValueError(f"{len(paths)} files but {len(samples)} sample names")
    if len(set(samples)) != len(samples):
        raise ValueError("sample names must be unique")
    columns = [read_counts(p, fmt).rename(s) for p, s in zip(paths, samples)]
    first = columns[0].index
    for path, col in zip(paths[1:], columns[1:]):
        if set(col.index) != set(first):
            raise ValueError(f"{path} has a different gene set; was it counted with another GTF?")
    return pd.concat(columns, axis=1).astype(int)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", "--input", nargs="+", required=True, help="count files, one per sample")
    p.add_argument("-s", "--samples", nargs="+", help="sample names, same order (default: file stem)")
    p.add_argument("-f", "--format", choices=["featurecounts", "verse"], default="featurecounts")
    p.add_argument("-o", "--output", required=True)
    args = p.parse_args()
    samples = args.samples or [Path(f).name.split(".")[0] for f in args.input]
    merge(args.input, samples, args.format).to_csv(args.output)


if __name__ == "__main__":
    main()
