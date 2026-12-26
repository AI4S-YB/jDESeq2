#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(DESeq2))
# Usage: Rscript gen_reference_apple_lrt.R [data_root]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1) stop("Usage: gen_reference_apple_lrt.R [data_root]")
scriptArg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (length(args)) args[[1]] else file.path(dirname(sub("^--file=", "", scriptArg)), "..")
root <- normalizePath(root, winslash = "/", mustWork = TRUE)
caseDir <- file.path(root, "verify/corpus/apple_factorial")
outdir <- file.path(caseDir, "ref")

counts <- as.matrix(read.csv(file.path(caseDir, "counts.csv"),
                             row.names = 1, check.names = FALSE))
storage.mode(counts) <- "integer"
ann <- read.csv(file.path(caseDir, "annotation.csv"), stringsAsFactors = FALSE)
for (cc in names(ann)) ann[[cc]] <- trimws(ann[[cc]])
counts <- counts[, ann$sample]
coldata <- data.frame(stage = factor(ann$stage), genotype = factor(ann$genotype),
                      row.names = colnames(counts))
fmt <- function(x) formatC(x, format = "g", digits = 17)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write_lrt <- function(res, name, df) {
  df_out <- data.frame(gene = rownames(res),
                       lrStat = fmt(mcols(res)$LRTStatistic),
                       pvalue = fmt(mcols(res)$LRTPvalue))
  write.csv(df_out, file.path(outdir, paste0("lrt_", name, ".csv")),
            row.names = FALSE, na = "")
  cat(sprintf("  lrt_%s: %d genes (df=%d)
", name, nrow(res), df))
}

cat("T1 genotype: full ~stage+genotype, reduced ~stage
")
dds1 <- DESeqDataSetFromMatrix(counts, coldata, ~ stage + genotype)
dds1 <- estimateSizeFactors(dds1)
dds1 <- DESeq(dds1, test = "LRT", full = ~ stage + genotype,
              reduced = ~ stage, quiet = TRUE)
write_lrt(dds1, "genotype", 1)

cat("T2 stage: full ~stage+genotype, reduced ~genotype
")
dds2 <- DESeqDataSetFromMatrix(counts, coldata, ~ stage + genotype)
dds2 <- estimateSizeFactors(dds2)
dds2 <- DESeq(dds2, test = "LRT", full = ~ stage + genotype,
              reduced = ~ genotype, quiet = TRUE)
write_lrt(dds2, "stage", 3)

cat("T3 interaction: full ~stage*genotype, reduced ~stage+genotype
")
dds3 <- DESeqDataSetFromMatrix(counts, coldata, ~ stage + genotype + stage:genotype)
dds3 <- estimateSizeFactors(dds3)
dds3 <- DESeq(dds3, test = "LRT", full = ~ stage + genotype + stage:genotype,
              reduced = ~ stage + genotype, quiet = TRUE)
write_lrt(dds3, "interaction", 3)

cat("PASS: all 3 factorial LRT references written
")

# --- diagnostic dispersion dump (verify/work/, NOT compared) ---
dir.create(file.path(root, "verify/work"), showWarnings = FALSE, recursive = TRUE)
dump_disp <- function(dds, name) {
  df_out <- data.frame(gene = rownames(dds),
                       dispGeneEst = fmt(mcols(dds)$dispGeneEst),
                       dispFit = fmt(mcols(dds)$dispFit),
                       dispMAP = fmt(mcols(dds)$dispMAP))
  write.csv(df_out, file.path(root, "verify/work",
            paste0("apple_factorial_disp_", name, ".csv")),
            row.names = FALSE, na = "")
  sf_out <- data.frame(sample = names(sizeFactors(dds)),
                       sizeFactors = fmt(sizeFactors(dds)))
  write.csv(sf_out, file.path(root, "verify/work",
            paste0("apple_factorial_sf_", name, ".csv")),
            row.names = FALSE)
  cat("  dumped disp:", name, "\n")
}
dump_disp(dds2, "add")
dump_disp(dds3, "int")
