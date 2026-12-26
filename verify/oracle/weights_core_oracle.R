#!/usr/bin/env Rscript
# Observation-weight oracle: raw little-endian IEEE dumps of the weighted
# branches of DESeq2 1.34.0 src/DESeq2.cpp (fitBeta, fitDisp, fitDispGrid) and
# of fitNbinomGLMs / fitNbinomGLMsOptim, taken straight from the compiled
# reference package, for WeightsCoreBitsCheck.java.
#
# File layout (all little-endian):
#   int32 numDesigns, int32 G (genes per design), int32 numModes
#   per design: int32 n, p;  double[n*p] x (column-major);  double[p] lambda (log2 scale)
#     per gene: int32 pattern; double[n] y, nf, w;  double alpha, betaStart[p]
#   int32 partB = 3 records per gene:
#     per gene: double[n] mu
#     per record: int32 usePrior, useCR, maxit;  double kappa0, tol, minLogAlpha, sq, thr, la, pm
#                 double[n] wts (as passed)
#                 int32 status (0 = fitted, 1 = armadillo "inv(): matrix is singular")
#                 status 0, fitDisp: double initial_lp, initial_dlp, last_lp, last_dlp, log_alpha,
#                                    last_change;  int32 iter, iter_accept
#                             fitDispGrid: double grid
#   per mode (useOptim=1/forceOptim=0, 1/1, 0/0), per design, per gene: fitNbinomGLMs
#                 double[p] betaMatrix (log2), betaSE; int32 betaConv; double[n] mu;
#                 int32 betaIter; double[n] hat; double logLike
#
# Usage (WSL): Rscript weights_core_oracle.R [out.bin] [seed]
suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
outFile <- if (length(args) >= 1) args[[1]] else "weights_core.bits"
seed <- if (length(args) >= 2) as.integer(args[2]) else 20261215L
set.seed(seed)

con <- file(outFile, "wb")
wi <- function(v) writeBin(as.integer(v), con, endian = "little", size = 4)
wd <- function(v) writeBin(as.double(v), con, endian = "little")

mkGroup <- function(n, p) {
  x <- matrix(0, nrow = n, ncol = p)
  x[, 1] <- 1
  if (p > 1) {
    grp <- floor(seq_len(n) * (p - 1) / n)
    for (j in 2:p) x[grp == (j - 2), j] <- 1
  }
  x
}
designs <- list()
for (np in list(c(4, 2), c(6, 2), c(9, 3), c(8, 4), c(12, 4), c(10, 5), c(12, 5), c(16, 8), c(20, 8))) {
  designs[[length(designs) + 1]] <- mkGroup(np[1], np[2])
}
fac <- data.frame(
  stage = factor(rep(c("s1", "s2", "s3", "s4"), each = 6)),
  geno = factor(rep(rep(c("BLO", "KID"), each = 3), 4))
)
designs[[length(designs) + 1]] <- model.matrix(~ stage * geno, fac)
a <- runif(10); designs[[length(designs) + 1]] <- cbind(1, a)
a <- runif(12); b <- rnorm(12); designs[[length(designs) + 1]] <- cbind(1, a, b, a * b)
designs[[length(designs) + 1]] <- matrix(1, 7, 1)
designs[[length(designs) + 1]] <- matrix(1, 12, 1)

G <- 60L
numModes <- 3L

# Weight patterns, cycling over genes. Each is divided by its row maximum,
# as getAndCheckWeights does.
weightPattern <- function(n, k) {
  r <- (k - 1) %% 7
  w <- switch(r + 1,
    runif(n, 0.05, 1),
    {
      z <- runif(n)
      z[sample.int(n, max(1, n %/% 3))] <- 0
      z
    },
    10^runif(n, -9, 0),
    {
      z <- runif(n, 0.2, 1)
      z[1] <- 1e-6
      if (n >= 2) z[2] <- 1e-3
      if (n >= 3) z[3] <- 0.01
      z
    },
    rep(1, n),
    {
      z <- runif(n, 0.3, 1)
      z[seq_len(min(3, n))] <- 0
      z
    },
    {
      z <- rep(1e-9, n)
      z[1] <- 1
      z
    })
  w / max(w)
}

genes <- list()
for (x in designs) {
  n <- nrow(x); p <- ncol(x)
  gl <- list()
  for (g in seq_len(G)) {
    nf <- as.numeric(exp(rnorm(n, 0, 0.4)))
    betaTrue <- rnorm(p, 1.5, 1.2)
    mu <- as.numeric(nf * exp(x %*% betaTrue))
    alpha <- 10^runif(1, -6, 1)
    y <- rnbinom(n, mu = pmax(mu, 1e-3), size = 1 / alpha)
    if (g %% 11 == 0) y[y > 0][1] <- y[y > 0][1] * 4000   # one outlier count
    w <- weightPattern(n, g)
    betaStart <- if (g %% 5 == 0) rnorm(p, 0, 25) else rnorm(p, 1.5, 1.5)
    gl[[g]] <- list(y = y, nf = nf, alpha = alpha, w = w, betaStart = betaStart, pattern = (g - 1) %% 7)
  }
  genes[[length(genes) + 1]] <- gl
}

wi(c(length(designs), G, numModes))
for (d in seq_along(designs)) {
  x <- designs[[d]]; n <- nrow(x); p <- ncol(x)
  wi(c(n, p)); wd(as.vector(x)); wd(rep(1e-6, p))
  for (g in seq_len(G)) {
    ge <- genes[[d]][[g]]
    wi(ge$pattern); wd(ge$y); wd(ge$nf); wd(ge$w); wd(ge$alpha); wd(ge$betaStart)
  }
}

# ---- part A: fitBeta with weights --------------------------------------------
for (d in seq_along(designs)) {
  x <- designs[[d]]; n <- nrow(x); p <- ncol(x)
  lambdaNat <- rep(1e-6, p) / log(2)^2
  for (g in seq_len(G)) {
    ge <- genes[[d]][[g]]
    res <- DESeq2:::fitBetaWrapper(ySEXP = matrix(ge$y, 1), xSEXP = x,
      nfSEXP = matrix(ge$nf, 1), alpha_hatSEXP = ge$alpha, beta_matSEXP = matrix(ge$betaStart, 1),
      lambdaSEXP = lambdaNat, weightsSEXP = matrix(ge$w, 1), useWeightsSEXP = TRUE,
      tolSEXP = 1e-8, maxitSEXP = 100L, useQRSEXP = TRUE, minmuSEXP = 0.5)
    wd(as.numeric(res$beta_mat[1, ])); wd(as.numeric(res$beta_var_mat[1, ]))
    wd(as.numeric(res$hat_diagonals[1, ]))
    wd(c(res$deviance, res$iter, res$contrast_num, res$contrast_denom))
  }
}

# ---- part B: fitDisp / fitDispGrid with weights ------------------------------
for (d in seq_along(designs)) {
  x <- designs[[d]]; n <- nrow(x); p <- ncol(x)
  for (g in seq_len(G)) {
    ge <- genes[[d]][[g]]
    mu <- pmax(as.numeric(ge$nf * exp(x %*% rep(1, p))), 0.5)
    la <- log(ge$alpha * 10^rnorm(1, 0, 0.5))
    wd(mu)
    for (r in 1:3) {
      usePrior <- as.integer(r != 1); useCR <- as.integer(r != 3)
      thr <- if (r == 2) 1e-3 else 0.01
      sq <- if (r == 2) 0.25 else 1
      pm <- if (r == 2) log(ge$alpha * 10^rnorm(1, 0, 0.3)) else la
      wts <- if (r == 2) ge$w else pmax(ge$w, 1e-6)
      wi(c(usePrior, useCR, 100L)); wd(c(1, 1e-6, log(1e-9), sq, thr, la, pm)); wd(wts)
      # A weight pattern that removes a whole cell leaves the reduced design of
      # the Cox-Reid term short of rank: armadillo then throws "inv(): matrix
      # is singular" (status 1). getAndCheckWeights flags such rows as all-zero
      # before they can reach fitDisp; the oracle keeps them to pin the error.
      res <- tryCatch(
        DESeq2:::fitDispWrapper(ySEXP = matrix(ge$y, 1), xSEXP = x, mu_hatSEXP = matrix(mu, 1),
          log_alphaSEXP = la, log_alpha_prior_meanSEXP = pm, log_alpha_prior_sigmasqSEXP = sq,
          min_log_alphaSEXP = log(1e-9), kappa_0SEXP = 1, tolSEXP = 1e-6, maxitSEXP = 100L,
          usePriorSEXP = as.logical(usePrior), weightsSEXP = matrix(wts, 1), useWeightsSEXP = TRUE,
          weightThresholdSEXP = thr, useCRSEXP = as.logical(useCR)),
        error = function(e) e)
      if (inherits(res, "error")) {
        stopifnot(grepl("singular", conditionMessage(res)))
        wi(1L)
      } else {
        wi(0L)
        wd(c(res$initial_lp, res$initial_dlp, res$last_lp, res$last_dlp, res$log_alpha, res$last_change))
        wi(c(res$iter, res$iter_accept))
        grid <- DESeq2:::fitDispGridWrapper(y = matrix(ge$y, 1), x = x, mu = matrix(mu, 1),
          logAlphaPriorMean = pm, logAlphaPriorSigmaSq = sq, usePrior = as.logical(usePrior),
          weightsSEXP = matrix(wts, 1), useWeightsSEXP = TRUE, weightThresholdSEXP = thr,
          useCRSEXP = as.logical(useCR))
        wd(grid)
      }
    }
  }
}

# ---- part C: fitNbinomGLMs with weights, three optim modes ------------------
modes <- list(c(1L, 0L), c(1L, 1L), c(0L, 0L))
for (m in seq_along(modes)) for (d in seq_along(designs)) {
  x <- designs[[d]]; n <- nrow(x); p <- ncol(x)
  colnames(x) <- paste0("c", seq_len(p))
  counts <- do.call(rbind, lapply(genes[[d]], `[[`, "y"))
  nfmat <- do.call(rbind, lapply(genes[[d]], `[[`, "nf"))
  wmat <- do.call(rbind, lapply(genes[[d]], `[[`, "w"))
  alpha <- vapply(genes[[d]], `[[`, 0, "alpha")
  rownames(counts) <- rownames(nfmat) <- rownames(wmat) <- paste0("g", seq_len(G))
  colnames(counts) <- colnames(nfmat) <- colnames(wmat) <- paste0("s", seq_len(n))
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = DataFrame(row.names = colnames(counts)), design = ~ 1)
  attr(dds, "weightsOK") <- TRUE      # the rank check is covered by the end-to-end oracle
  assays(dds)[["weights"]] <- wmat
  normalizationFactors(dds) <- nfmat
  mcols(dds)$dispersion <- alpha
  fit <- DESeq2:::fitNbinomGLMs(dds, modelMatrix = x, alpha_hat = alpha, lambda = rep(1e-6, p),
    renameCols = FALSE, useOptim = as.logical(modes[[m]][1]), useQR = TRUE,
    forceOptim = as.logical(modes[[m]][2]))
  for (g in seq_len(G)) {
    wd(as.numeric(fit$betaMatrix[g, ])); wd(as.numeric(fit$betaSE[g, ]))
    wi(as.integer(fit$betaConv[[g]])); wd(as.numeric(fit$mu[g, ])); wi(as.integer(fit$betaIter[[g]]))
    wd(as.numeric(fit$hat_diagonals[g, ])); wd(fit$logLike[[g]])
  }
}
close(con)
cat("WEIGHTS_CORE_ORACLE_OK", outFile, "\n")
