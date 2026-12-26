#!/usr/bin/env Rscript
# DESeq2 R reference generator for the verify/ differential harness.
#
# Usage:
#   Rscript gen_reference.R --all <root>     # batch: every verify/corpus/<case>, cached by mtime
#   Rscript gen_reference.R <case_dir>       # single case (for debugging)
#
# <case>/counts.csv must be a 12-sample matrix in the litchi layout:
#   cols 1-3 = J15, cols 4-6 = J21, cols 7-9 = T15, cols 10-12 = T21
# Writes <case>/ref/<comp>_{results,dispersions,size_factors}.csv with 17
# significant digits (lossless for double CSV round-trip).
#
# CRITICAL: mirrors DESeqAnalysis.java exactly — for each comparison the
# matrix is SUBSET to 6 samples (control first, then treated), a fresh dds
# is built per comparison, and results() default contrast (level2 vs level1)
# yields log2FC = treated/control = Y/X for "X_vs_Y".
#
# Reference version (locked baseline): DESeq2 1.34.0, R 4.1 (Ubuntu 22.04 apt).

suppressPackageStartupMessages(library(DESeq2))

# formatC digits=17 -> full double precision; NaN/NA handled by the comparator.
fmt <- function(x) formatC(x, format = "g", digits = 17)

# "X_vs_Y" means log2FC = Y/X (Y treated/numerator, X control/reference).
COMPARISONS <- list(
  c("J15_vs_J21", "J15", "J21"),
  c("T15_vs_T21", "T15", "T21"),
  c("J15_vs_T15", "J15", "T15"),
  c("J21_vs_T21", "J21", "T21"))

ref_up_to_date <- function(case_dir) {
  counts <- file.path(case_dir, "counts.csv")
  refs <- file.path(case_dir, "ref",
                    c(sapply(COMPARISONS, function(cmp)
                      paste0(cmp[[1]], c("_results.csv", "_dispersions.csv", "_size_factors.csv")))))
  if (!all(file.exists(refs))) return(FALSE)
  ct <- file.info(counts)$mtime
  all(file.info(refs)$mtime > ct)
}

run_case <- function(case_dir) {
  if (ref_up_to_date(case_dir)) {
    cat(sprintf("SKIP(cached) %s\n", case_dir))
    return(invisible(TRUE))
  }
  cat(sprintf("RUN %s\n", case_dir))
  counts_file <- file.path(case_dir, "counts.csv")
  full <- as.matrix(read.csv(counts_file, row.names = 1, check.names = FALSE))
  if (ncol(full) != 12) stop(sprintf("Expected 12 samples, got %d", ncol(full)))

  outdir <- file.path(case_dir, "ref")
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  for (cmp in COMPARISONS) {
    comp_name <- cmp[[1]]; control <- cmp[[2]]; treated <- cmp[[3]]
    control_samples <- grep(paste0("^", control), colnames(full), value = TRUE)
    treated_samples <- grep(paste0("^", treated), colnames(full), value = TRUE)
    if (length(control_samples) != 3 || length(treated_samples) != 3) {
      stop(sprintf("Expected 3+3 samples for %s/%s, got %d/%d",
                   control, treated, length(control_samples), length(treated_samples)))
    }
    sub <- full[, c(control_samples, treated_samples)]
    storage.mode(sub) <- "integer"
    coldata <- data.frame(
      condition = factor(c(rep(control, 3), rep(treated, 3)),
                         levels = c(control, treated)),
      row.names = colnames(sub))
    dds <- DESeqDataSetFromMatrix(countData = sub, colData = coldata, design = ~condition)
    dds <- DESeq(dds)
    res <- results(dds)

    df <- data.frame(
      gene = rownames(res),
      baseMean = fmt(res$baseMean),
      log2FoldChange = fmt(res$log2FoldChange),
      lfcSE = fmt(res$lfcSE),
      stat = fmt(res$stat),
      pvalue = fmt(res$pvalue),
      padj = fmt(res$padj),
      stringsAsFactors = FALSE)
    write.csv(df, file.path(outdir, paste0(comp_name, "_results.csv")),
              row.names = FALSE, quote = FALSE, na = "")

    disp <- data.frame(
      gene = rownames(dds),
      dispGeneEst = fmt(mcols(dds)$dispGeneEst),
      dispFit = fmt(mcols(dds)$dispFit),
      # mcols()$dispMAP is the shrunken MAP estimate for EVERY gene; the
      # outliers' gene-wise estimates are restored only in $dispersion
      # (core.R:1087-1101), which is what the Wald tests are fitted with.
      # The generator used to write $dispersion under this label, which
      # disagreed with gen_reference_apple.R ($dispMAP) for outlier genes.
      dispMAP = fmt(mcols(dds)$dispMAP),
      dispOutlier = ifelse(mcols(dds)$dispOutlier %in% TRUE, "TRUE", "FALSE"),
      stringsAsFactors = FALSE)
    write.csv(disp, file.path(outdir, paste0(comp_name, "_dispersions.csv")),
              row.names = FALSE, quote = FALSE, na = "")

    sf <- data.frame(sample = names(sizeFactors(dds)),
                     sizeFactors = fmt(sizeFactors(dds)),
                     stringsAsFactors = FALSE)
    write.csv(sf, file.path(outdir, paste0(comp_name, "_size_factors.csv")),
              row.names = FALSE, quote = FALSE, na = "")
  }
  cat(sprintf("REF_OK %s\n", case_dir))
  invisible(TRUE)
}

cat(sprintf("R reference: DESeq2 %s, R %s.%s\n",
            as.character(packageVersion("DESeq2")), R.version$major, R.version$minor))

args <- commandArgs(trailingOnly = TRUE)
ok <- TRUE
if (length(args) == 2 && args[[1]] == "--all") {
  corpus <- file.path(args[[2]], "verify", "corpus")
  cases <- sort(list.dirs(corpus, recursive = FALSE))
  for (d in cases) {
    if (!file.exists(file.path(d, "counts.csv"))) next
    # cases with sample_info.csv use dedicated reference scripts (n>=7 layouts)
    if (file.exists(file.path(d, "sample_info.csv"))) next
    res <- tryCatch({ run_case(d); TRUE },
                    error = function(e) { message(sprintf("REF_ERROR %s: %s", d, conditionMessage(e))); FALSE })
    ok <- ok && res
  }
} else if (length(args) == 1) {
  ok <- tryCatch({ run_case(args[[1]]); TRUE },
                 error = function(e) { message(sprintf("REF_ERROR: %s", conditionMessage(e))); FALSE })
} else {
  stop("Usage: gen_reference.R --all <root> | <case_dir>")
}
if (!ok) quit(status = 1)
