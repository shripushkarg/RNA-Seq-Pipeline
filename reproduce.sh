#!/usr/bin/env bash
# Rebuild the mouse heart results and dashboard data from the committed count matrix.
# Skips alignment, so it takes minutes on a laptop. Needs workflow/envs/r.yaml plus pandas and numpy.
set -euo pipefail
cd "$(dirname "$0")"

mkdir -p results/counts
python workflow/scripts/filter_counts.py -i data/counts.csv -o results/counts/counts_filtered.csv
Rscript workflow/scripts/deseq2.R --counts results/counts/counts_filtered.csv \
  --samples config/samples.tsv --gene-names data/id2gene.tsv --reference P0 --outdir results/deseq2
mkdir -p results/gsea
for group in P4 P7 AD; do
  Rscript workflow/scripts/gsea.R --de "results/deseq2/${group}_vs_P0.csv" \
    --gmt resources/m2.all.v2023.2.Mm.symbols.gmt --output "results/gsea/${group}_vs_P0.csv"
done
python dashboard/build_data.py --results results --samples config/samples.tsv --raw data/counts.csv --reference P0
