# R reference for the rep7x7 corpus case (14 samples = 7 control "C" + 7
# treated "T", sample_info.csv in the case dir). DESeq() automatically
# triggers replaceOutliers/refitWithoutOutliers because the design cell has
# 7 >= minReplicatesForReplace replicates.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
case <- if (length(args) >= 1) args[[1]] else "rep7x7"
case_dir <- file.path("verify", "corpus", case)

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
dds <- DESeq(dds)
res <- results(dds)

outdir <- file.path(case_dir, "ref")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
fmt <- function(x) formatC(x, format = "g", digits = 17)

df <- data.frame(
  gene = rownames(res),
  baseMean = fmt(res$baseMean),
  log2FoldChange = fmt(res$log2FoldChange),
  lfcSE = fmt(res$lfcSE),
  stat = fmt(res$stat),
  pvalue = fmt(res$pvalue),
  padj = fmt(res$padj),
  stringsAsFactors = FALSE)
# Output names must match the Java parameterized-layout mode, which names the
# single comparison "<group2>_vs_<group1>" (DESeqAnalysis.java); the comparator
# auto-discovers comparisons from ref/*_results.csv, so a mismatch silently
# SKIPs the whole case (it used to write the literal "group2_vs_group1").
comp <- paste0(g2, "_vs_", g1)
write.csv(df, file.path(outdir, paste0(comp, "_results.csv")),
          row.names = FALSE, quote = FALSE, na = "")

disp <- data.frame(
  gene = rownames(dds),
  dispGeneEst = fmt(mcols(dds)$dispGeneEst),
  dispFit = fmt(mcols(dds)$dispFit),
  dispMAP = fmt(mcols(dds)$dispMAP),
  dispOutlier = ifelse(mcols(dds)$dispOutlier %in% TRUE, "TRUE", "FALSE"),
  stringsAsFactors = FALSE)
write.csv(disp, file.path(outdir, paste0(comp, "_dispersions.csv")),
          row.names = FALSE, quote = FALSE, na = "")

sf <- data.frame(sample = names(sizeFactors(dds)),
                 sizeFactors = fmt(sizeFactors(dds)), stringsAsFactors = FALSE)
write.csv(sf, file.path(outdir, paste0(comp, "_size_factors.csv")),
          row.names = FALSE, quote = FALSE, na = "")
cat(sprintf("REP7X7_REF_OK (%d genes, %d replaced)\n",
            nrow(res), sum(mcols(dds)$replace %in% TRUE)))
