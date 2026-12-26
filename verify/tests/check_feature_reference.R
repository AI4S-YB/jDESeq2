#!/usr/bin/env Rscript
# Fail-closed versions of the recipes in verify/work/{vst,rlog,shrink}_ref*.R.
# No cached outputs, source-tree writes, or package installation.
# Usage: Rscript check_feature_reference.R counts.csv current_run_dir feature
# Coverage: VST/rlog matrices, matrix-level POSCOUNTS, shrink LFC and posterior SE.
# This is tolerance parity, not bitwise parity; normal-shrink stat/p are NOT R-checked.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("expected counts.csv, current run directory, feature")
suppressPackageStartupMessages(library(DESeq2))
feature <- args[[3]]
if (!feature %in% c("vst", "rlog", "poscounts", "shrink_normal", "shrink_apeglm")) {
  stop("unknown feature: ", feature)
}
if (feature == "shrink_apeglm" && !requireNamespace("apeglm", quietly = TRUE)) {
  stop("apeglm unavailable: R parity was requested and cannot be skipped")
}
read_strict <- function(path) {
  if (!file.exists(path) || dir.exists(path)) stop("missing regular file: ", path)
  value <- read.csv(path, row.names = 1, check.names = FALSE)
  if (!nrow(value) || !ncol(value) || anyDuplicated(rownames(value)) ||
      !all(vapply(value, is.numeric, logical(1))) || !all(is.finite(as.matrix(value)))) {
    stop("invalid rows/numeric values: ", path)
  }
  value
}
full <- as.matrix(read_strict(args[[1]]))
if (ncol(full) != 12L || any(full < 0 | full != floor(full))) stop("invalid 12-sample counts")
storage.mode(full) <- "integer"
comparisons <- list(J15_vs_J21 = 1:6, T15_vs_T21 = 7:12,
                    J15_vs_T15 = c(1:3, 7:9), J21_vs_T21 = c(4:6, 10:12))
check <- function(actual, expected, label, atol, rtol = 0) {
  if (!identical(dim(actual), dim(expected)) ||
      !identical(dimnames(actual), dimnames(expected)) ||
      !all(is.finite(actual)) || !all(is.finite(expected))) {
    stop(label, ": shape/keys/non-finite mismatch")
  }
  delta <- abs(actual - expected)
  if (any(delta > atol + rtol * abs(expected))) {
    stop(sprintf("%s: numerical mismatch max_abs=%.9g atol=%g rtol=%g",
                 label, max(delta), atol, rtol))
  }
  cat(sprintf("R CHECK PASS %s values=%d max_abs=%.9g atol=%g rtol=%g\n",
              label, length(delta), max(delta), atol, rtol))
}
cat(sprintf("R reference DESeq2=%s feature=%s\n", packageVersion("DESeq2"), feature))
for (name in names(comparisons)) {
  counts <- full[, comparisons[[name]], drop = FALSE]
  condition <- factor(rep(c("A", "B"), each = 3), levels = c("A", "B"))
  dds <- DESeqDataSetFromMatrix(counts,
            data.frame(condition = condition, row.names = colnames(counts)), ~condition)
  suffix <- switch(feature, vst = "vst", rlog = "rlog", poscounts = "size_factors",
                   shrink_normal = "shrink", shrink_apeglm = "shrink")
  actual <- read_strict(file.path(args[[2]], feature, paste0(name, "_", suffix, ".csv")))
  label <- paste(feature, name, sep = "/")
  if (feature == "poscounts") {
    # The Java feature implements estimateSizeFactorsForMatrix(type="poscounts"),
    # not the separately centered DESeqDataSet method.
    expected <- matrix(estimateSizeFactorsForMatrix(counts, type = "poscounts"), ncol = 1,
                       dimnames = list(colnames(counts), "sizeFactors"))
    check(as.matrix(actual), expected, label, atol = 1e-12, rtol = 1e-10)
  } else if (feature == "rlog") {
    dds <- estimateSizeFactors(dds)
    expected <- assay(rlog(dds, blind = TRUE))
    check(as.matrix(actual), expected, label, atol = 1e-6)
  } else {
    dds <- DESeq(dds, quiet = TRUE)
    if (feature == "vst") {
      expected <- assay(varianceStabilizingTransformation(dds, blind = FALSE))
      check(as.matrix(actual), expected, label, atol = 1e-6)
    } else {
      type <- sub("shrink_", "", feature)
      result <- lfcShrink(dds, coef = 2, type = type, quiet = TRUE)
      expected <- cbind(lfcShrink = result$log2FoldChange, lfcSEShrink = result$lfcSE)
      rownames(expected) <- rownames(result)
      expected_columns <- c("lfcShrink", "lfcSEShrink")
      if (feature == "shrink_normal") expected_columns <- c(expected_columns, "statShrink", "pvalueShrink")
      if (!identical(colnames(actual), expected_columns)) stop(label, ": unexpected columns")
      # Existing diagnostic thresholds: |dLFC| <= .01; relative SE error <= .001.
      check(as.matrix(actual[, "lfcShrink", drop = FALSE]),
            expected[, "lfcShrink", drop = FALSE], paste0(label, "/LFC"), atol = 0.01)
      check(as.matrix(actual[, "lfcSEShrink", drop = FALSE]),
            expected[, "lfcSEShrink", drop = FALSE], paste0(label, "/SE"), atol = 1e-12, rtol = 1e-3)
    }
  }
}
cat(sprintf("R FEATURE PASS %s comparisons=4\n", feature))
