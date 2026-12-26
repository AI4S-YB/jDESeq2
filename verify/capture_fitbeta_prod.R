#!/usr/bin/env Rscript
# Ground truth: trace() the production fitBeta inside estimateDispersionsGeneEst
# and dump the exact inputs it receives for gene G0045 (J21_vs_T21).
suppressPackageStartupMessages(library(DESeq2))
ns <- asNamespace("DESeq2")
mat <- read.csv("verify/corpus/fuzz_08/counts.csv", row.names = 1, check.names = FALSE)
cnt <- as.matrix(mat); storage.mode(cnt) <- "integer"
samples <- colnames(cnt)
ctrl <- "J21"; treat <- "T21"
cs <- grep(paste0("^", ctrl), samples, value = TRUE)
ts <- grep(paste0("^", treat), samples, value = TRUE)
sub <- cnt[, c(cs, ts)]
coldata <- data.frame(condition = factor(c(rep(ctrl, 3), rep(treat, 3)),
                                         levels = c(ctrl, treat)),
                      row.names = colnames(sub))
dds <- DESeqDataSetFromMatrix(sub, coldata, ~ condition)
dds <- estimateSizeFactors(dds)

dump <- function() {
  y <- get("ySEXP", envir = parent.frame())
  x <- get("xSEXP", envir = parent.frame())
  nf <- get("nfSEXP", envir = parent.frame())
  ah <- get("alpha_hatSEXP", envir = parent.frame())
  bm <- get("beta_matSEXP", envir = parent.frame())
  lm <- get("lambdaSEXP", envir = parent.frame())
  tol <- get("tolSEXP", envir = parent.frame())
  maxit <- get("maxitSEXP", envir = parent.frame())
  minmu <- get("minmuSEXP", envir = parent.frame())
  saveRDS(list(y = y, x = x, nf = nf, alpha = ah, beta = bm, lambda = lm,
               tol = tol, maxit = maxit, minmu = minmu),
          "/tmp/fitbeta_prod_inputs.rds")
  cat("TRACED fitBeta: y", dim(y)[1], "x", dim(y)[2],
      " alpha[1]=", sprintf("%.17g", ah[1]),
      " tol=", sprintf("%.3g", tol), " maxit=", maxit, " minmu=", sprintf("%.3g", minmu), "\n")
}
trace(what = "fitBeta", tracer = dump, where = ns)
ddsGN <- estimateDispersionsGeneEst(dds)
untrace(what = "fitBeta", where = ns)
i45 <- which(rownames(ddsGN) == "G0045")
cat("R dispGeneEst[G0045]:", sprintf("%.17g", mcols(ddsGN)$dispGeneEst[i45]), "\n")
