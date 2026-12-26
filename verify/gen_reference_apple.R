#!/usr/bin/env Rscript
# R reference for the 4 per-stage apple cases (apple85/107/128/145).
# Each case: 6 samples (BLO ctrl x3 first, KID trt x3 last), comparison
# KID_vs_BLO (log2(KID/BLO)), mirroring DESeqAnalysis.runComparison.
#
# Usage: Rscript gen_reference_apple.R            # all 4 cases (mtime-cached)
#        Rscript gen_reference_apple.R apple107   # single case

suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
scriptArg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (length(scriptArg)) normalizePath(file.path(dirname(sub("^--file=", "", scriptArg)), ".."), winslash = "/") else getwd()

if (length(args) >= 2 && args[[1]] == "--root") {
  root <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
  args <- args[-c(1, 2)]
}
allCases <- c("apple85", "apple107", "apple128", "apple145")
if (length(args) > 1 || (length(args) && !args[[1]] %in% allCases)) {
  stop("Usage: gen_reference_apple.R [--root data_root] [apple{85,107,128,145}]")
}
cases <- if (length(args)) args else allCases

write_outputs <- function(outdir, dds, res, sampleOrder) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  fmt <- function(x) formatC(x, format = "g", digits = 17)
  df <- data.frame(gene = rownames(res),
                   baseMean = fmt(res$baseMean),
                   log2FoldChange = fmt(res$log2FoldChange),
                   lfcSE = fmt(res$lfcSE),
                   stat = fmt(res$stat),
                   pvalue = fmt(res$pvalue),
                   padj = fmt(res$padj))
  write.csv(df, file.path(outdir, "KID_vs_BLO_results.csv"), row.names = FALSE, na = "")
  mc <- mcols(dds)
  disp <- data.frame(gene = rownames(dds),
                     dispGeneEst = fmt(mc$dispGeneEst),
                     dispFit = fmt(mc$dispFit),
                     dispMAP = fmt(mc$dispMAP),
                     dispOutlier = mc$dispOutlier)
  write.csv(disp, file.path(outdir, "KID_vs_BLO_dispersions.csv"), row.names = FALSE, na = "")
  sf <- data.frame(sample = sampleOrder, sizeFactors = fmt(sizeFactors(dds)[sampleOrder]))
  write.csv(sf, file.path(outdir, "KID_vs_BLO_size_factors.csv"), row.names = FALSE)
}

for (case in cases) {
  caseDir <- file.path(root, "verify/corpus", case)
  outdir <- file.path(caseDir, "ref")
  countsFile <- file.path(caseDir, "counts.csv")
  siFile <- file.path(caseDir, "sample_info.csv")
  if (!file.exists(countsFile) || !file.exists(siFile)) stop("Missing counts or sample metadata: ", case)
  # cached only when ALL three outputs are present and newer than the inputs
  # (a results-only cache check silently skipped cases whose dispersions file
  # had been deleted, which the comparator then reports as SKIP).
  outFiles <- file.path(outdir, paste0("KID_vs_BLO_", c("results", "dispersions", "size_factors"), ".csv"))
  if (all(file.exists(outFiles)) &&
      min(file.mtime(outFiles)) > max(file.mtime(countsFile), file.mtime(siFile))) {
    cat("SKIP (cached):", case, "\n")
    next
  }
  si <- read.csv(siFile, colClasses = "character")
  si[] <- lapply(si, trimws)
  countsRaw <- read.csv(countsFile, row.names = 1, check.names = FALSE)
  counts <- as.matrix(as.data.frame(lapply(countsRaw, function(col) {
    as.integer(trimws(as.character(col)))
  })))
  colnames(counts) <- trimws(colnames(countsRaw))
  rownames(counts) <- rownames(countsRaw)
  sampleOrder <- trimws(si$sample)
  counts <- counts[, sampleOrder]
  # group levels in sample_info order: control (BLO) first, treated (KID)
  # second; the contrast is treated vs control (KID_vs_BLO) whatever the
  # labels (prep_apple.py writes BLO/KID, older layouts wrote ctrl/trt).
  groups <- trimws(si$group)
  lv <- unique(groups)
  stopifnot(length(lv) == 2, !anyNA(groups))
  cond <- factor(groups, levels = lv)
  coldata <- data.frame(condition = cond, row.names = colnames(counts))
  dds <- DESeqDataSetFromMatrix(counts, coldata, ~condition)
  dds <- estimateSizeFactors(dds)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("condition", lv[2], lv[1]))
  write_outputs(outdir, dds, res, sampleOrder)
  cat(sprintf("DONE %s: %d genes, KID_vs_BLO\n", case, nrow(dds)))
}
