#!/usr/bin/env python
"""Turn workflow results into the small files dashboard/index.html loads.

genes.csv     one row per tested gene: fold change and padj per comparison, normalized counts
pathways.csv  gene sets with padj < 0.05 in at least one comparison
meta.json     samples, library sizes, PCA, comparisons
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def pca(vst, n_top=500):
    """PCA on the n_top most variable genes, as DESeq2::plotPCA does."""
    top = vst.loc[vst.var(axis=1).nlargest(n_top).index]
    x = top.sub(top.mean(axis=1), axis=0).T.to_numpy()
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    coords = u * s
    coords *= np.sign(coords[-1])  # SVD signs are arbitrary; fix them so rebuilds match
    return coords[:, :2], (s**2 / (s**2).sum())[:2]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--results", type=Path, default=Path("results"))
    p.add_argument("--samples", default="config/samples.tsv")
    p.add_argument("--raw", help="unfiltered counts CSV (default: <results>/counts/counts.csv)")
    p.add_argument("--reference", required=True)
    p.add_argument("--out", type=Path, default=Path(__file__).parent)
    a = p.parse_args()

    samples = pd.read_csv(a.samples, sep="\t", dtype=str)
    names = samples["sample"].tolist()
    groups = samples["condition"].unique().tolist()
    tested = [g for g in groups if g != a.reference]
    raw = pd.read_csv(a.raw or a.results / "counts/counts.csv", index_col=0)[names]
    vst = pd.read_csv(a.results / "deseq2/vst.csv", index_col=0)[names]
    norm = pd.read_csv(a.results / "deseq2/normalized_counts.csv", index_col=0)[names]

    genes = None
    for g in tested:
        de = pd.read_csv(a.results / f"deseq2/{g}_vs_{a.reference}.csv").set_index("gene")
        if genes is None:
            genes = de[["symbol"]].copy()
            genes["mean"] = de["baseMean"].round(1)
        genes[f"lfc_{g}"] = de["log2FoldChange"].round(2)
        genes[f"p_{g}"] = de["padj"].map(lambda v: "" if pd.isna(v) else f"{v:.2g}")
    genes = genes.join(norm.round(0).astype(int)).sort_values("mean", ascending=False)
    genes.to_csv(a.out / "genes.csv")

    sets = None
    for g in tested:
        e = pd.read_csv(a.results / f"gsea/{g}_vs_{a.reference}.csv").set_index("pathway")
        part = pd.DataFrame({"size": e["size"], f"nes_{g}": e["NES"].round(2), f"p_{g}": e["padj"]})
        sets = part if sets is None else sets.join(part.drop(columns="size"))
    padj = [f"p_{g}" for g in tested]
    sets = sets[(sets[padj] < 0.05).any(axis=1)].sort_index()
    sets[padj] = sets[padj].map(lambda v: "" if pd.isna(v) else f"{v:.2g}")
    sets.to_csv(a.out / "pathways.csv")

    coords, explained = pca(vst)
    meta = {
        "reference": a.reference,
        "groups": groups,
        "genes_total": len(raw),
        "genes_tested": len(genes),
        "pca_explained": [round(float(v), 4) for v in explained],
        "samples": [
            {"name": s, "group": c, "reads": int(raw[s].sum()), "detected": int((raw[s] > 0).sum()),
             "pc": [round(float(v), 2) for v in coords[i]]}
            for i, (s, c) in enumerate(zip(names, samples["condition"]))
        ],
    }
    (a.out / "meta.json").write_text(json.dumps(meta, indent=1) + "\n")


if __name__ == "__main__":
    main()
