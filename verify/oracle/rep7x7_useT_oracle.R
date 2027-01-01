# PW01: rep7x7 (14 samples = 7 control "C" + 7 treated "T") through the real
# DESeq2 1.34.0 pipeline with useT=TRUE. The design cell has 7 >=
# minReplicatesForReplace replicates, so outlier replacement and the refit run;
# the refit's nbinomWaldTest call carries no useT, so the replaced genes'
# stored WaldPvalue is the normal tail while the untouched genes keep the t
# tail, and results() reports the stored columns (results.R 437-445).
#
# Files per output directory (row-major big-endian binary64, the layout of
# general_reference.R):
#   rep7x7-useT-results.rows / .cols / .bits
#
# Usage: Rscript rep7x7_useT_oracle.R CORPUS_ROOT OUTDIR
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]), getRversion() == "4.1.2",
          packageVersion("DESeq2") == "1.34.0", Sys.info()[["sysname"]] == "Linux")
case_dir <- file.path(args[[1]], "rep7x7")

counts <- as.matrix(read.csv(file.path(case_dir, "counts.csv"),
                             row.names = 1, check.names = FALSE))
storage.mode(counts) <- "integer"
si <- read.csv(file.path(case_dir, "sample_info.csv"), stringsAsFactors = FALSE)
groups <- si$group
names(groups) <- si$sample
stopifnot(setequal(names(groups), colnames(counts)))
counts <- counts[, names(groups)]

g1 <- unique(groups)[1]  # control (first in sample_info order)
g2 <- setdiff(unique(groups), g1)
stopifnot(length(g2) == 1)
g2 <- g2[[1]]

coldata <- data.frame(condition = factor(groups, levels = c(g1, g2)),
                      row.names = colnames(counts))
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata,
                              design = ~condition)
dds <- DESeq(dds, useT = TRUE)
res <- results(dds)
stopifnot(sum(mcols(dds)$replace %in% TRUE) > 0)   # the refit must have run

outdir <- file.path(args[[2]])
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
stopifnot(!length(list.files(outdir, all.files = TRUE, no.. = TRUE)))
prefix <- file.path(outdir, "rep7x7-useT-results")
writeLines(enc2utf8(rownames(res)), paste0(prefix, ".rows"), useBytes = TRUE)
writeLines(c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"),
           paste0(prefix, ".cols"), useBytes = TRUE)
tab <- cbind(res$baseMean, res$log2FoldChange, res$lfcSE, res$stat, res$pvalue, res$padj)
writeBin(as.double(t(tab)), paste0(prefix, ".bits"), size = 8L, endian = "big")
cat(sprintf("REP7X7 USET ORACLE OK (%d genes, %d replaced)\n",
            nrow(res), sum(mcols(dds)$replace %in% TRUE)))
