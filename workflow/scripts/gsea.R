#!/usr/bin/env Rscript
# Pre-ranked GSEA on a DESeq2 table, ranked by the Wald statistic.
suppressPackageStartupMessages({
  library(optparse)
  library(fgsea)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--de", help = "CSV written by deseq2.R"),
  make_option("--gmt", help = "gene sets, using the same symbols as the DE table"),
  make_option("--min-size", dest = "min_size", type = "integer", default = 15),
  make_option("--max-size", dest = "max_size", type = "integer", default = 500),
  make_option("--seed", type = "integer", default = 1),
  make_option("--output")
)))

de <- read.csv(opt$de)
de <- de[!is.na(de$stat) & !is.na(de$symbol) & de$symbol != "", ]
# One value per symbol: keep the best-expressed gene when a symbol repeats.
de <- de[order(-de$baseMean), ]
de <- de[!duplicated(de$symbol), ]
ranks <- sort(setNames(de$stat, de$symbol), decreasing = TRUE)

set.seed(opt$seed)
res <- fgsea(gmtPathways(opt$gmt), ranks, minSize = opt$min_size, maxSize = opt$max_size,
             BPPARAM = BiocParallel::SerialParam(progressbar = FALSE))
res <- as.data.frame(res[order(res$pval), ])
res$leadingEdge <- vapply(res$leadingEdge, paste, "", collapse = ";")
write.csv(res, opt$output, row.names = FALSE, quote = FALSE)
message(sprintf("%d gene sets tested, %d with padj < 0.05", nrow(res), sum(res$padj < 0.05, na.rm = TRUE)))
