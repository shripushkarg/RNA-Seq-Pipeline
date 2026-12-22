#!/usr/bin/env Rscript
# Differential expression of every group against a reference group.
# Writes <outdir>/<group>_vs_<reference>.csv, vst.csv, normalized_counts.csv, sessionInfo.txt
suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--counts", help = "filtered gene x sample count CSV"),
  make_option("--samples", help = "TSV with 'sample' and 'condition' columns"),
  make_option("--gene-names", dest = "gene_names", help = "gene_id<TAB>gene_name, no header"),
  make_option("--reference", help = "condition every other group is compared with"),
  make_option("--alpha", type = "double", default = 0.05),
  make_option("--outdir", default = "results/deseq2")
)))

counts <- as.matrix(read.csv(opt$counts, row.names = 1, check.names = FALSE))
samples <- read.delim(opt$samples, colClasses = "character")

# Match on names, never on column position.
missing <- setdiff(samples$sample, colnames(counts))
if (length(missing)) stop("samples missing from the count matrix: ", toString(missing))
counts <- counts[, samples$sample]
if (!opt$reference %in% samples$condition) stop("reference '", opt$reference, "' is not a condition")

groups <- unique(samples$condition)
samples$condition <- factor(samples$condition, levels = c(opt$reference, setdiff(groups, opt$reference)))
rownames(samples) <- samples$sample

names_df <- read.delim(opt$gene_names, header = FALSE, col.names = c("gene", "symbol"), quote = "")
symbol <- setNames(names_df$symbol, names_df$gene)

dds <- DESeq(DESeqDataSetFromMatrix(counts, samples, ~condition), quiet = TRUE)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

for (group in setdiff(levels(samples$condition), opt$reference)) {
  coef <- resultsNames(dds)[match(group, levels(samples$condition))]
  res <- results(dds, name = coef, alpha = opt$alpha)
  shrunk <- lfcShrink(dds, coef = coef, res = res, type = "apeglm", quiet = TRUE)
  out <- data.frame(gene = rownames(res), symbol = unname(symbol[rownames(res)]), as.data.frame(res))
  out$log2FoldChangeShrunk <- shrunk$log2FoldChange
  out <- out[order(out$pvalue), ]
  write.csv(out, file.path(opt$outdir, paste0(group, "_vs_", opt$reference, ".csv")),
            row.names = FALSE, quote = FALSE)
  message(sprintf("%s vs %s: %d up, %d down (padj < %g)", group, opt$reference,
                  sum(res$padj < opt$alpha & res$log2FoldChange > 0, na.rm = TRUE),
                  sum(res$padj < opt$alpha & res$log2FoldChange < 0, na.rm = TRUE), opt$alpha))
}

# vst() samples 1000 genes to fit the trend; small matrices need the full version.
transform <- if (nrow(dds) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds, blind = TRUE)
write.csv(round(assay(transform), 4), file.path(opt$outdir, "vst.csv"), quote = FALSE)
write.csv(round(counts(dds, normalized = TRUE), 2), file.path(opt$outdir, "normalized_counts.csv"), quote = FALSE)
writeLines(capture.output(sessionInfo()), file.path(opt$outdir, "sessionInfo.txt"))
