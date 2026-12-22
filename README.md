# Bulk RNA-seq pipeline and dashboard

A Snakemake workflow from paired FASTQ files to differential expression and pathway enrichment, plus an interactive dashboard. The example data is mouse heart ventricle at birth (P0), day 4, day 7 and adulthood.

```
FASTQ -> fastp -> STAR -> featureCounts -> DESeq2 -> fgsea -> dashboard
```

## What the example shows

Compared with P0, 4,122 genes change at least 2-fold by adulthood (adjusted p < 0.05), against 241 at day 4 and 926 at day 7. Cell-cycle pathways fall and respiration pathways rise, as expected when heart muscle cells stop dividing after birth. *Tnni1*, the fetal troponin I, drops about 900-fold.

## Open the dashboard

```bash
cd dashboard && python -m http.server
```

Then go to http://localhost:8000. Pick a comparison, set cutoffs, and click any gene. It is a static page, so GitHub Pages can host it as is.

## Rebuild the example from counts

`data/counts.csv` holds the gene counts, so this skips alignment and takes minutes:

```bash
conda env create -n rnaseq-r -f workflow/envs/r.yaml && conda activate rnaseq-r
conda install -c conda-forge pandas numpy
./reproduce.sh
```

## Run it on your own data

1. `conda env create -f environment.yaml && conda activate rnaseq`
2. List samples in `config/samples.tsv` (`sample`, `condition`, `r1`, `r2`).
3. Set the genome, reference condition and strandedness in `config/config.yaml`.
4. Preview, then run:

```bash
snakemake -s workflow/Snakefile --software-deployment-method conda --cores 16 --dry-run
snakemake -s workflow/Snakefile --software-deployment-method conda --cores 16
```

STAR needs about 40 GB of memory for a mouse or human genome. On an SGE cluster, install `snakemake-executor-plugin-cluster-generic` and add `--executor cluster-generic --jobs 32 --cluster-generic-submit-cmd "qsub -P YOUR_PROJECT -pe omp {threads}"`.

To view your results in the dashboard:

```bash
python dashboard/build_data.py --results YOUR_OUTDIR --samples YOUR_SAMPLES.tsv --reference YOUR_REFERENCE
```

`build_data.py` reads GSEA tables from `gsea/` and DESeq2 tables from `deseq2/`, which is where the workflow writes them. The headline, intro and suggested genes in `dashboard/index.html` describe the mouse heart data, so edit those too.

## Choices worth knowing

- **Filter:** genes need 10 reads in 2 samples. The earlier rule, reads in all 8 samples, dropped genes that switch fully on or off.
- **Direction:** positive fold change means higher than the reference condition.
- **GSEA** ranks genes by the DESeq2 Wald statistic, which accounts for noise, instead of raw fold change.
- **Two replicates per group** limits power for modest changes.

## Tests

`pytest tests` checks the helper scripts. `python tests/make_toy_data.py toy` simulates a small dataset with 10 changed genes for a full run. CI does both.

## Layout

| Path | Contents |
|---|---|
| `workflow/` | Snakefile, scripts, pinned environments |
| `config/` | Samples and settings |
| `dashboard/` | Dashboard page and its data |
| `data/`, `resources/` | Example counts, gene names, MSigDB mouse gene sets |
| `coursework/` | The original BF528 class files, kept for reference |
