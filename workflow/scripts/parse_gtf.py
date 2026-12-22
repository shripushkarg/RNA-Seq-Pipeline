#!/usr/bin/env python
"""Extract a gene_id -> gene_name table (TSV, no header) from a GTF."""
import argparse
import gzip
import re

GENE_ID = re.compile(r'gene_id "([^"]+)"')
GENE_NAME = re.compile(r'gene_name "([^"]+)"')


def parse_gtf(lines):
    """Map gene_id to gene_name, falling back to the ID when a gene has no name."""
    names = {}
    for line in lines:
        if line.startswith("#"):
            continue
        gene_id = GENE_ID.search(line)
        if not gene_id:
            continue
        gene_id = gene_id.group(1)
        name = GENE_NAME.search(line)
        if name:
            if names.get(gene_id, gene_id) == gene_id:
                names[gene_id] = name.group(1)
        else:
            names.setdefault(gene_id, gene_id)
    return names


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", "--input", required=True, help="GTF, optionally gzipped")
    p.add_argument("-o", "--output", required=True)
    args = p.parse_args()
    opener = gzip.open if args.input.endswith(".gz") else open
    with opener(args.input, "rt") as handle:
        names = parse_gtf(handle)
    with open(args.output, "w") as out:
        out.writelines(f"{gid}\t{name}\n" for gid, name in names.items())


if __name__ == "__main__":
    main()
