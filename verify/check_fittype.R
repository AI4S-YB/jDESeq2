#!/usr/bin/env Rscript
# Which fitType does DESeq() actually use per fuzz_08 comparison? Print the
# parametricDispersionFit outcome and the resulting dispersion curve samples.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
mat <- read.csv(args[1], row.names = 1, check.names = FALSE)
cnt <- as.matrix(mat)
storage.mode(cnt) <- "integer"
samples <- colnames(cnt)
gr <- sub("_.*", "", samples)
cat("groups:", paste(unique(gr), collapse = ","), "\n")
for (treat in c("T15", "J21", "T21")) {
  ctrl <- "J15"
  if (treat == ctrl) next
  keep <- grepl(paste0("^", ctrl), samples) | grepl(paste0("^", treat), samples)
  sub <- cnt[, keep, drop = FALSE]
  coldata <- data.frame(condition = factor(c(rep(ctrl, 3), rep(treat, 3)), levels = c(ctrl, treat)),
                        row.names = colnames(sub))
  dds <- DESeqDataSetFromMatrix(sub, coldata, ~ condition)
  dds <- estimateSizeFactors(dds)
  ddsGN <- estimateDispersionsGeneEst(dds)
  use <- mcols(ddsGN)$dispGeneEst > 1e-6
  res <- try(parametricDispersionFit(mcols(ddsGN)$baseMean[use],
                                     mcols(ddsGN)$dispGeneEst[use]),
             silent = TRUE)
  cat(sprintf("%s_vs_%s parametric: %s\n", ctrl, treat,
              if (inherits(res, "try-error")) "FAILED->local" else
                sprintf("OK coefs=[%.17g, %.17g]", res[1], res[2])))
  dds <- estimateDispersions(ddsGN)
  cat("  fitType:", attr(dispersionFunction(dds), "fitType"), "\n")
  g45 <- which(rownames(dds) == "G0045")
  if (length(g45) == 1) {
    cat(sprintf("  G0045 baseMean=%.17g dispGeneEst=%.17g dispFit=%.17g\n",
                mcols(dds)$baseMean[g45], mcols(dds)$dispGeneEst[g45],
                mcols(dds)$dispFit[g45]))
  }
}
