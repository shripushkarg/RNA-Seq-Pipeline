#!/usr/bin/env python
"""Drop genes with too few reads to test.

Keeps genes with at least --min-count reads in at least --min-samples samples.
Set --min-samples to the size of your smallest group.
"""
import argparse

import pandas as pd


def filter_counts(counts, min_count=10, min_samples=2):
    if min_samples > counts.shape[1]:
        raise ValueError(f"min_samples={min_samples} but there are only {counts.shape[1]} samples")
    return counts.loc[(counts >= min_count).sum(axis=1) >= min_samples]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", "--input", required=True)
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--min-count", type=int, default=10)
    p.add_argument("--min-samples", type=int, default=2)
    args = p.parse_args()
    counts = pd.read_csv(args.input, index_col=0)
    kept = filter_counts(counts, args.min_count, args.min_samples)
    print(f"kept {len(kept):,} of {len(counts):,} genes")
    kept.to_csv(args.output)


if __name__ == "__main__":
    main()
