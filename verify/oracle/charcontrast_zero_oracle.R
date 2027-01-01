# CC01: the character-contrast all-zero rule (results.R 902-905 + 969-974 via
# cleanContrast). A three-level factor (base level G1), 15 samples, 3 groups of
# 5, no outlier replacement (groups < minReplicatesForReplace). Gene classes:
#   - "zero13": counts only in G2, G1 and G3 all zero -> contrastAllZeroCharacter
#     fires for every contrast that compares G1 with G3 (log2FoldChange 0,
#     stat 0, pvalue 1; lfcSE untouched; the padj runs genome-wide)
#   - "allzero": all counts zero -> mcols$allZero, NA columns
#   - "zero1": only G1 zero (G3 has counts) -> the rule must NOT fire
#
# Dumped per contrast (row-major big-endian binary64, general_reference.R
# layout): rows / cols / bits.
#
# Usage: Rscript charcontrast_zero_oracle.R OUTDIR
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, !file.exists(args[[1]]), getRversion() == "4.1.2",
          packageVersion("DESeq2") == "1.34.0", Sys.info()[["sysname"]] == "Linux")

set.seed(4242)
G <- 500L
M <- 15L
grp <- factor(rep(c("G1", "G2", "G3"), each = 5))
mm <- model.matrix(~ grp)
beta <- cbind(rnorm(G, 5, 1.2), rnorm(G, 0, 0.8), rnorm(G, 0, 0.8))
disp <- 4 / 2^beta[, 1] + 0.1
mu <- t(exp(mm %*% t(beta)))                   # G x M
sf <- exp(rnorm(M, 0, 0.2)); sf <- sf / mean(sf)
mu <- mu * matrix(sf, G, M, byrow = TRUE)
counts <- matrix(rnbinom(G * M, mu = mu, size = 1 / rep(disp, M)), G, M)
mode(counts) <- "integer"

klass <- rep("normal", G); klass[seq(1, G, 17)] <- "zero13"
klass[seq(5, G, 23)] <- "zero1"
allzero <- seq(9, G, 29)
klass[allzero] <- "allzero"
for (i in which(klass == "zero13")) counts[i, grp != "G2"] <- 0L
for (i in which(klass == "zero1"))  counts[i, grp == "G1"] <- 0L
counts[allzero, ] <- 0L
stopifnot(sum(klass == "zero13") >= 25L, sum(klass == "zero1") >= 15L)
genes <- paste0("CC", sprintf("%04d", seq_len(G)))
rownames(counts) <- genes

coldata <- data.frame(grp, row.names = paste0("S", seq_len(M)))
colnames(counts) <- rownames(coldata)
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~grp)
dds <- DESeq(dds)

outdir <- args[[1]]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
stopifnot(!length(list.files(outdir, all.files = TRUE, no.. = TRUE)))
write.csv(data.frame(gene = genes, counts, check.names = FALSE),
          file.path(outdir, "counts.csv"), row.names = FALSE, quote = FALSE, na = "")
write.csv(data.frame(sample = colnames(counts), grp = as.character(grp)),
          file.path(outdir, "sample_info.csv"), row.names = FALSE, quote = FALSE, na = "")
dump <- function(name, res) {
  tab <- cbind(as.numeric(res$baseMean), as.numeric(res$log2FoldChange),
               as.numeric(res$lfcSE), as.numeric(res$stat),
               as.numeric(res$pvalue), as.numeric(res$padj))
  storage.mode(tab) <- "double"
  prefix <- file.path(outdir, name)
  writeLines(enc2utf8(genes), paste0(prefix, ".rows"), useBytes = TRUE)
  writeLines(c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"),
             paste0(prefix, ".cols"), useBytes = TRUE)
  writeBin(as.double(t(tab)), paste0(prefix, ".bits"), size = 8L, endian = "big")
}
dump("pull-base-num", results(dds, contrast = c("grp", "G1", "G3")))   # numerator is the reference
dump("cross-level",   results(dds, contrast = c("grp", "G2", "G3")))   # numeric-contrast path
cat(sprintf("CC01 OK (%d genes: zero13=%d zero1=%d allzero=%d)\n", G,
            sum(klass == "zero13"), sum(klass == "zero1"), length(allzero)))
