#!/usr/bin/env Rscript
# Independent, uncached reference CLI for the fair benchmark. Every profile
# mirrors the recipe of the locked generator for that corpus profile
# (verify/gen_reference.R, gen_reference_apple.R, gen_reference_rep7x7.R,
# gen_reference_apple_lrt.R) with 17-digit CSVs, but never reads or writes
# the corpus itself and never reuses a cached result.
# Usage: Rscript --vanilla run_fair_reference.R --metadata
#        Rscript --vanilla run_fair_reference.R counts.csv NEW_OUTPUT
#        Rscript --vanilla run_fair_reference.R --pair-quoted counts.csv sample_info.csv NEW_OUTPUT
#        Rscript --vanilla run_fair_reference.R --pair-plain counts.csv sample_info.csv NEW_OUTPUT
#        Rscript --vanilla run_fair_reference.R --factorial counts.csv annotation.csv NEW_OUTPUT
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(DESeq2))
if (as.character(getRversion()) != "4.1.2" ||
    as.character(packageVersion("DESeq2")) != "1.34.0") {
  stop("This benchmark requires R 4.1.2 and DESeq2 1.34.0")
}
options(mc.cores = 1L)
cat("R_SOURCE_VERSION=", as.character(getRversion()), "\n", sep = "")
cat("DESEQ2_SOURCE_VERSION=", as.character(packageVersion("DESeq2")), "\n", sep = "")
if (identical(args, "--metadata")) {
  print(R.version)
  print(sessionInfo())
  print(extSoftVersion())
  print(.libPaths())
  print(packageDescription("DESeq2")[c("Version", "Built", "Repository")])
  cat("DESeq2 location: ", find.package("DESeq2"), "\n", sep = "")
  quit(status = 0L)
}
fmt <- function(x) formatC(x, format = "g", digits = 17)
new_output <- function(path) {
  if (file.exists(path)) stop("output must not exist; cached results are forbidden")
  if (!dir.create(path, recursive = FALSE)) stop("cannot create output directory")
}

if (length(args) && startsWith(args[[1L]], "--")) {
  profile <- args[[1L]]
  args <- args[-1L]
  if (profile %in% c("--pair-quoted", "--pair-plain")) {
    if (length(args) != 3L) stop("expected counts.csv, sample_info.csv and a NEW output directory")
    out <- args[[3L]]
    new_output(out)
    if (profile == "--pair-quoted") {
      # The per-stage apple cases: BLO control first, KID treated second.
      si <- read.csv(args[[2L]], colClasses = "character")
      si[] <- lapply(si, trimws)
      countsRaw <- read.csv(args[[1L]], row.names = 1, check.names = FALSE)
      counts <- as.matrix(as.data.frame(lapply(countsRaw, function(col) {
        as.integer(trimws(as.character(col)))
      })))
      colnames(counts) <- trimws(colnames(countsRaw))
      rownames(counts) <- rownames(countsRaw)
      sampleOrder <- trimws(si$sample)
      counts <- counts[, sampleOrder]
      groups <- trimws(si$group)
      lv <- unique(groups)
      stopifnot(length(lv) == 2L, !anyNA(groups))
      cond <- factor(groups, levels = lv)
      coldata <- data.frame(condition = cond, row.names = colnames(counts))
      dds <- DESeqDataSetFromMatrix(counts, coldata, ~condition)
      dds <- estimateSizeFactors(dds)
      dds <- DESeq(dds, quiet = TRUE)
      res <- results(dds, contrast = c("condition", lv[2L], lv[1L]))
      df <- data.frame(gene = rownames(res),
                       baseMean = fmt(res$baseMean),
                       log2FoldChange = fmt(res$log2FoldChange),
                       lfcSE = fmt(res$lfcSE),
                       stat = fmt(res$stat),
                       pvalue = fmt(res$pvalue),
                       padj = fmt(res$padj))
      write.csv(df, file.path(out, paste0(lv[2L], "_vs_", lv[1L], "_results.csv")),
                row.names = FALSE, na = "")
      mc <- mcols(dds)
      disp <- data.frame(gene = rownames(dds),
                         dispGeneEst = fmt(mc$dispGeneEst),
                         dispFit = fmt(mc$dispFit),
                         dispMAP = fmt(mc$dispMAP),
                         dispOutlier = mc$dispOutlier)
      write.csv(disp, file.path(out, paste0(lv[2L], "_vs_", lv[1L], "_dispersions.csv")),
                row.names = FALSE, na = "")
      sf <- data.frame(sample = sampleOrder, sizeFactors = fmt(sizeFactors(dds)[sampleOrder]))
      write.csv(sf, file.path(out, paste0(lv[2L], "_vs_", lv[1L], "_size_factors.csv")),
                row.names = FALSE)
      cat("FAIR_REFERENCE_OK profile=pair-quoted csv=3\n")
    } else {
      # The 7-against-7 layout: enough replicates for DESeq() to replace outliers.
      counts <- as.matrix(read.csv(args[[1L]], row.names = 1, check.names = FALSE))
      storage.mode(counts) <- "integer"
      si <- read.csv(args[[2L]], stringsAsFactors = FALSE)
      groups <- si$group
      names(groups) <- si$sample
      stopifnot(setequal(names(groups), colnames(counts)))
      counts <- counts[, names(groups)]
      g1 <- unique(groups)[1L]
      g2 <- setdiff(unique(groups), g1)
      stopifnot(length(g2) == 1L)
      g2 <- g2[[1L]]
      coldata <- data.frame(condition = factor(groups, levels = c(g1, g2)),
                            row.names = colnames(counts))
      dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata,
                                    design = ~condition)
      dds <- DESeq(dds)
      res <- results(dds)
      comp <- paste0(g2, "_vs_", g1)
      df <- data.frame(
        gene = rownames(res),
        baseMean = fmt(res$baseMean),
        log2FoldChange = fmt(res$log2FoldChange),
        lfcSE = fmt(res$lfcSE),
        stat = fmt(res$stat),
        pvalue = fmt(res$pvalue),
        padj = fmt(res$padj),
        stringsAsFactors = FALSE)
      write.csv(df, file.path(out, paste0(comp, "_results.csv")),
                row.names = FALSE, quote = FALSE, na = "")
      disp <- data.frame(
        gene = rownames(dds),
        dispGeneEst = fmt(mcols(dds)$dispGeneEst),
        dispFit = fmt(mcols(dds)$dispFit),
        dispMAP = fmt(mcols(dds)$dispMAP),
        dispOutlier = ifelse(mcols(dds)$dispOutlier %in% TRUE, "TRUE", "FALSE"),
        stringsAsFactors = FALSE)
      write.csv(disp, file.path(out, paste0(comp, "_dispersions.csv")),
                row.names = FALSE, quote = FALSE, na = "")
      sf <- data.frame(sample = names(sizeFactors(dds)),
                       sizeFactors = fmt(sizeFactors(dds)), stringsAsFactors = FALSE)
      write.csv(sf, file.path(out, paste0(comp, "_size_factors.csv")),
                row.names = FALSE, quote = FALSE, na = "")
      cat(sprintf("FAIR_REFERENCE_OK profile=pair-plain csv=3 replaced=%d\n",
                  sum(mcols(dds)$replace %in% TRUE)))
    }
  } else if (profile == "--factorial") {
    if (length(args) != 3L) stop("expected counts.csv, annotation.csv and a NEW output directory")
    out <- args[[3L]]
    new_output(out)
    # Stage x genotype: two dispersion chains, three likelihood ratio tests.
    counts <- as.matrix(read.csv(args[[1L]], row.names = 1, check.names = FALSE))
    storage.mode(counts) <- "integer"
    ann <- read.csv(args[[2L]], stringsAsFactors = FALSE)
    for (cc in names(ann)) ann[[cc]] <- trimws(ann[[cc]])
    counts <- counts[, ann$sample]
    coldata <- data.frame(stage = factor(ann$stage), genotype = factor(ann$genotype),
                          row.names = colnames(counts))
    write_lrt <- function(res, name) {
      df_out <- data.frame(gene = rownames(res),
                           lrStat = fmt(mcols(res)$LRTStatistic),
                           pvalue = fmt(mcols(res)$LRTPvalue))
      write.csv(df_out, file.path(out, paste0("lrt_", name, ".csv")),
                row.names = FALSE, na = "")
    }
    dds1 <- DESeqDataSetFromMatrix(counts, coldata, ~ stage + genotype)
    dds1 <- estimateSizeFactors(dds1)
    dds1 <- DESeq(dds1, test = "LRT", full = ~ stage + genotype,
                  reduced = ~ stage, quiet = TRUE)
    write_lrt(dds1, "genotype")
    dds2 <- DESeqDataSetFromMatrix(counts, coldata, ~ stage + genotype)
    dds2 <- estimateSizeFactors(dds2)
    dds2 <- DESeq(dds2, test = "LRT", full = ~ stage + genotype,
                  reduced = ~ genotype, quiet = TRUE)
    write_lrt(dds2, "stage")
    dds3 <- DESeqDataSetFromMatrix(counts, coldata, ~ stage + genotype + stage:genotype)
    dds3 <- estimateSizeFactors(dds3)
    dds3 <- DESeq(dds3, test = "LRT", full = ~ stage + genotype + stage:genotype,
                  reduced = ~ stage + genotype, quiet = TRUE)
    write_lrt(dds3, "interaction")
    cat("FAIR_REFERENCE_OK profile=factorial csv=3\n")
  } else {
    stop("unknown profile: ", profile)
  }
  quit(status = 0L)
}

if (length(args) != 2L) stop("expected counts.csv and a NEW output directory")
if (file.exists(args[[2]])) stop("output must not exist; cached results are forbidden")
full <- as.matrix(read.csv(args[[1]], row.names = 1, check.names = FALSE))
groups <- rep(c("J15", "J21", "T15", "T21"), each = 3L)
if (ncol(full) != 12L || !nrow(full) || anyDuplicated(colnames(full)) ||
    !identical(substr(colnames(full), 1L, 3L), groups) ||
    !is.numeric(full) || any(!is.finite(full)) ||
    any(full < 0 | full > .Machine$integer.max | full != floor(full))) {
  stop("only ordered main-profile 12-sample integer counts are supported")
}
if (!dir.create(args[[2]], recursive = FALSE)) stop("cannot create output directory")
comparisons <- list(
  J15_vs_J21 = c(1:3, 4:6), T15_vs_T21 = c(7:9, 10:12),
  J15_vs_T15 = c(1:3, 7:9), J21_vs_T21 = c(4:6, 10:12))
for (name in names(comparisons)) {
  indices <- comparisons[[name]]
  control <- groups[indices[1L]]
  treated <- groups[indices[4L]]
  sub <- full[, indices, drop = FALSE]
  storage.mode(sub) <- "integer"
  coldata <- data.frame(
    condition = factor(c(rep(control, 3L), rep(treated, 3L)),
                       levels = c(control, treated)), row.names = colnames(sub))
  # A new dataset and a complete DESeq fit for EACH comparison, EVERY process.
  dds <- DESeqDataSetFromMatrix(sub, coldata, ~condition)
  dds <- DESeq(dds, parallel = FALSE)
  res <- results(dds, parallel = FALSE)
  df <- data.frame(gene = rownames(res), baseMean = fmt(res$baseMean),
                   log2FoldChange = fmt(res$log2FoldChange), lfcSE = fmt(res$lfcSE),
                   stat = fmt(res$stat), pvalue = fmt(res$pvalue), padj = fmt(res$padj),
                   stringsAsFactors = FALSE)
  write.csv(df, file.path(args[[2]], paste0(name, "_results.csv")),
            row.names = FALSE, quote = FALSE, na = "")
  disp <- data.frame(gene = rownames(dds), dispGeneEst = fmt(mcols(dds)$dispGeneEst),
                     dispFit = fmt(mcols(dds)$dispFit), dispMAP = fmt(mcols(dds)$dispMAP),
                     dispOutlier = ifelse(mcols(dds)$dispOutlier %in% TRUE, "TRUE", "FALSE"),
                     stringsAsFactors = FALSE)
  write.csv(disp, file.path(args[[2]], paste0(name, "_dispersions.csv")),
            row.names = FALSE, quote = FALSE, na = "")
  sf <- data.frame(sample = names(sizeFactors(dds)), sizeFactors = fmt(sizeFactors(dds)),
                   stringsAsFactors = FALSE)
  write.csv(sf, file.path(args[[2]], paste0(name, "_size_factors.csv")),
            row.names = FALSE, quote = FALSE, na = "")
  cat("COMPARISON_WRITTEN ", name, "\n", sep = "")
}
cat("FAIR_REFERENCE_OK comparisons=4 csv=12\n")
