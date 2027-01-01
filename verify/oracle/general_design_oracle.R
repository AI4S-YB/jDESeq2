# General-design DESeq() bit oracle: builds DESeqDataSets with optional
# normalizationFactors and observation weights, runs the real DESeq2 1.34.0
# pipeline stage by stage (mirroring DESeq()), and dumps every intermediate
# as raw little-endian IEEE doubles for the Java port.
#
# Files per case (under WORK/golden/):
#   <case>.in.bin   inputs (counts, optional nf / weights, model matrix, options)
#   <case>.out.bin  intermediates + results columns
#
# Usage: Rscript general_design_oracle.R <outdir>

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1L, nzchar(args[1]))
outdir <- args[1]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

wd <- function(con, v) writeBin(as.double(v), con, endian = "little", size = 8)
wi <- function(con, v) writeBin(as.integer(v), con, endian = "little", size = 4)
wmat <- function(con, m) wd(con, as.vector(m))          # column-major like R
# self-describing section: int32 length prefix, then doubles (a NULL/empty
# vector writes length 0, keeping reader/writer alignment when a column is
# absent, e.g. mcols$weightsFail)
wsec <- function(con, v) {
  v <- as.double(v)
  writeBin(as.integer(length(v)), con, endian = "little", size = 4)
  if (length(v) > 0) writeBin(v, con, endian = "little", size = 8)
}
wsecmat <- function(con, m) wsec(con, as.vector(m))

dumpCase <- function(id, counts, coldata, formula, mm, reduced,
                     nf, w, sfGiven, sfType, useT, fitType,
                     variants, heuristic2lvl, seed) {
  set.seed(seed)
  G <- nrow(counts); M <- ncol(counts); p <- ncol(mm)
  lrt <- !is.null(reduced)

  if (!is.null(nf)) { rownames(nf) <- rownames(counts); colnames(nf) <- colnames(counts) }
  if (!is.null(w)) { rownames(w) <- rownames(counts); colnames(w) <- colnames(counts) }

  dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = formula)
  if (!is.null(nf)) normalizationFactors(dds) <- nf
  if (!is.null(sfGiven)) sizeFactors(dds) <- sfGiven
  if (!is.null(w)) assays(dds)[["weights"]] <- w

  # ---- inputs ----
  con <- file(file.path(outdir, paste0(id, ".in.bin")), "wb")
  wi(con, G); wi(con, M); wi(con, p)
  wi(con, if (!is.null(nf)) 1L else 0L)
  wi(con, if (!is.null(w)) 1L else 0L)
  wi(con, if (!is.null(sfGiven)) 1L else 0L)
  wi(con, if (sfType == "poscounts") 1L else 0L)
  wi(con, if (useT) 1L else 0L)
  wi(con, if (lrt) 1L else 0L)
  wi(con, if (fitType == "local") 1L else 0L)
  wi(con, if (heuristic2lvl) 1L else 0L)
  wi(con, length(variants))
  for (v in variants) {
    wi(con, if (is.null(v$coefIndex)) -1L else v$coefIndex)
    wi(con, if (is.null(v$contrast)) 0L else 1L)
    if (!is.null(v$contrast)) wd(con, v$contrast)
    wd(con, if (is.null(v$lfcThreshold)) 0 else v$lfcThreshold)
    wi(con, match(v$altHypothesis %||% "greaterAbs",
                  c("greaterAbs", "lessAbs", "greater", "less")) - 1L)
  }
  wmat(con, counts)
  if (!is.null(nf)) wmat(con, nf)
  if (!is.null(sfGiven)) wd(con, sfGiven)
  if (!is.null(w)) wmat(con, w)
  wmat(con, mm)
  if (lrt) {
    reducedMM <- model.matrix(reduced, data = as.data.frame(coldata))
    wi(con, ncol(reducedMM)); wmat(con, reducedMM)
  }
  close(con)

  # ---- run the pipeline stage by stage (DESeq() semantics) ----
  if (is.null(sizeFactors(dds)) && is.null(normalizationFactors(dds))) {
    dds <- estimateSizeFactors(dds, type = if (sfType == "poscounts") "poscounts" else "ratio",
                               quiet = TRUE)
  }
  dds <- estimateDispersions(dds, fitType = fitType, quiet = TRUE, modelMatrix = mm)
  maxDisp <- max(10, M)
  # R's gene-est computes rough/moments on objectNZ: with an nf matrix the
  # moments xim is mean(1/colMeans(nf(objectNZ))) over the NON-excluded rows
  azNow <- mcols(dds)$allZero
  ddsNZ <- dds[!azNow, ]
  rough <- DESeq2:::roughDispEstimate(counts(ddsNZ, normalized = TRUE), mm)
  moments <- DESeq2:::momentsDispEstimate(ddsNZ)
  alphaInit <- rep(NA_real_, G)
  alphaInit[!azNow] <- pmin(pmax(1e-8, pmin(rough, moments)), maxDisp)
  muGeneEst <- assays(dds)[["mu"]]
  wlist <- DESeq2:::getAndCheckWeights(dds, mm)

  # DESeq() only passes through refitWithoutOutliers when some design cell
  # has minReplicatesForReplace or more samples
  if (any(DESeq2:::nOrMoreInCell(mm, 7))) {
    if (lrt) {
      dds <- nbinomLRT(dds, full = formula, reduced = reduced, quiet = TRUE)
      dds <- DESeq2:::refitWithoutOutliers(dds, test = "LRT", betaPrior = FALSE,
                                  full = formula, reduced = reduced, quiet = TRUE,
                                  minReplicatesForReplace = 7, modelMatrix = mm,
                                  modelMatrixType = "standard")
    } else {
      dds <- nbinomWaldTest(dds, betaPrior = FALSE, quiet = TRUE,
                            modelMatrix = mm, modelMatrixType = "standard",
                            useT = useT)
      dds <- DESeq2:::refitWithoutOutliers(dds, test = "Wald", betaPrior = FALSE,
                                  full = formula, reduced = NULL, quiet = TRUE,
                                  minReplicatesForReplace = 7, modelMatrix = mm,
                                  modelMatrixType = "standard")
    }
  } else if (lrt) {
    dds <- nbinomLRT(dds, full = formula, reduced = reduced, quiet = TRUE)
  } else {
    dds <- nbinomWaldTest(dds, betaPrior = FALSE, quiet = TRUE,
                          modelMatrix = mm, modelMatrixType = "standard",
                          useT = useT)
  }

  # ---- outputs ----
  mc <- mcols(dds)
  coefNames <- resultsNames(dds)
  seNames <- paste0("SE_", coefNames)
  statNames <- if (lrt) NULL else paste0("WaldStatistic_", coefNames)
  pvalNames <- if (lrt) NULL else paste0("WaldPvalue_", coefNames)
  dispFn <- dispersionFunction(dds)
  dispPriorVar <- attr(dispFn, "dispPriorVar")
  varLogDispEsts <- attr(dispFn, "varLogDispEsts")
  nrefit <- if (is.null(mc$replace)) 0L else sum(mc$replace, na.rm = TRUE)
  hasRefit <- !is.null(mc$replace) && nrefit > 0 && !is.null(assays(dds)[["replaceCounts"]])
  robust <- DESeq2:::robustMethodOfMomentsDisp(dds, mm)
  cutoff <- qf(.99, p, M - p)

  con <- file(file.path(outdir, paste0(id, ".out.bin")), "wb")
  wsec(con, if (is.null(sizeFactors(dds))) rep(NA_real_, M) else sizeFactors(dds))
  wsec(con, mc$baseMean); wsec(con, mc$baseVar)
  wsec(con, as.logical(mc$allZero))
  if (!is.null(w)) {
    # mcols$weightsFail exists only when some row failed; when the column is
    # absent every gene passed, so write all-FALSE (the Java side stores a
    # full-length vector too)
    wsec(con, if (!is.null(mc$weightsFail)) as.logical(mc$weightsFail) else rep(FALSE, G))
    wsecmat(con, wlist$weights)
  }
  wsec(con, alphaInit)
  wsecmat(con, muGeneEst)
  wsec(con, mc$dispGeneEst); wsec(con, mc$dispGeneIter)
  wsec(con, mc$dispFit); wsec(con, mc$dispIter); wsec(con, mc$dispMAP)
  wsec(con, as.logical(mc$dispOutlier)); wsec(con, mc$dispersion)
  wsec(con, varLogDispEsts); wsec(con, dispPriorVar)
  wsecmat(con, assays(dds)[["mu"]]); wsecmat(con, assays(dds)[["H"]])
  wsecmat(con, assays(dds)[["cooks"]])
  wsec(con, robust)
  wsec(con, mc$maxCooks)
  for (j in seq_len(p)) {
    wsec(con, mc[[coefNames[j]]]); wsec(con, mc[[seNames[j]]])
  }
  if (!lrt) for (j in seq_len(p)) {
    wsec(con, mc[[statNames[j]]]); wsec(con, mc[[pvalNames[j]]])
  }
  if (lrt) { wsec(con, mc$LRTStatistic); wsec(con, mc$LRTPvalue) }
  wsec(con, if (lrt) mc$fullBetaConv else mc$betaConv); wsec(con, mc$betaIter); wsec(con, mc$deviance)
  if (useT) wsec(con, mc$tDegreesFreedom)
  wi(con, if (hasRefit) 1L else 0L)
  if (hasRefit) {
    wsec(con, cutoff)
    wsec(con, as.logical(mc$replace))
    wsec(con, apply(counts(dds, normalized = TRUE), 1, mean, trim = 0.2))
    wsecmat(con, assays(dds)[["replaceCounts"]])
    wsec(con, as.logical(colData(dds)$replaceable))
  }
  # results variants
  wi(con, length(variants))
  for (v in variants) {
    call <- list(dds)
    if (!is.null(v$contrast)) {
      call$contrast <- v$contrast
      call$lfcThreshold <- if (is.null(v$lfcThreshold)) 0 else v$lfcThreshold
      call$altHypothesis <- v$altHypothesis %||% "greaterAbs"
    } else if (!is.null(v$lfcThreshold) && v$lfcThreshold != 0) {
      call$lfcThreshold <- v$lfcThreshold
      call$altHypothesis <- v$altHypothesis %||% "greaterAbs"
    } else if (!is.null(v$coefIndex) && v$coefIndex >= 0) {
      call$name <- coefNames[v$coefIndex]
    }
    res <- do.call(results, call)
    wsec(con, res$baseMean); wsec(con, res$log2FoldChange); wsec(con, res$lfcSE)
    wsec(con, res$stat); wsec(con, res$pvalue); wsec(con, res$padj)
  }
  close(con)
  cat("dumped", id, "G=", G, "M=", M, "p=", p, "refit=", hasRefit, "\n")
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- case builders ----------------------------------------------------------

genCounts <- function(G, M, coldata, formula, seed, betaSD = 1.0,
                      zeroFrac = 0.02, outlierRows = integer(0),
                      outlierSample = NA_integer_, newAllZeroRows = integer(0)) {
  set.seed(seed + 1)
  mm <- model.matrix(formula, coldata)
  p <- ncol(mm)
  b0 <- rnorm(G, 5, 1.6)
  beta <- matrix(0, G, p)
  beta[, 1] <- b0                     # the intercept term of the model matrix
  if (p >= 2) for (j in 2:p) beta[, j] <- rnorm(G, 0, betaSD)
  disp <- 4 / 2^(b0) + 0.1
  mu <- matrix(0, G, M)
  for (i in seq_len(G)) mu[i, ] <- exp(mm %*% beta[i, ])
  sf <- exp(rnorm(M, 0, 0.25)); sf <- sf / mean(sf)
  mu <- mu * matrix(sf, G, M, byrow = TRUE)
  cnts <- matrix(rnbinom(G * M, mu = mu, size = 1 / disp), G, M)
  zeroMask <- matrix(runif(G * M) < zeroFrac, G, M)
  cnts[zeroMask] <- 0L
  nAllZero <- max(2L, as.integer(G * 0.01))
  cnts[sample.int(G, nAllZero), ] <- 0L
  mode(cnts) <- "integer"
  for (r in outlierRows) cnts[r, outlierSample] <- cnts[r, outlierSample] + 4000L
  for (r in newAllZeroRows) { cnts[r, ] <- 0L; cnts[r, outlierSample] <- 5000L }
  cnts
}

genNF <- function(G, M, seed) {
  set.seed(seed + 2)
  nf <- matrix(exp(rnorm(G * M, 0, 0.3)), G, M)
  nf <- nf / exp(rowMeans(log(nf)))   # row geometric mean 1
  nf
}

genW <- function(G, M, seed, counts, failRows = integer(0), failCols = NULL) {
  set.seed(seed + 3)
  w <- runif(G * M, 0.05, 1)^2
  w[sample.int(G * M, as.integer(G * M * 0.08))] <- 0
  w <- matrix(w, G, M)
  for (r in failRows) w[r, failCols] <- 0
  # guard: if every nonzero-count sample of a gene has weight 0 the weighted
  # baseMean is 0, momentsDisp is NA and R's estimateDispersionsGeneEst
  # ERRORS ("in call to fitBeta, the following arguments contain NA:
  # alpha_hatSEXP"). That is a genuine DESeq2 crash, so the cases avoid it by
  # restoring one positive weight on the largest count.
  for (i in seq_len(G)) {
    pos <- which(counts[i, ] > 0)
    if (length(pos) && all(w[i, pos] == 0)) {
      w[i, pos[which.max(counts[i, pos])]] <- 0.5
    }
  }
  w
}

mkColdata <- function(cond, batch = NULL) {
  cd <- data.frame(condition = factor(cond))
  if (!is.null(batch)) cd$batch <- factor(batch)
  cd
}

twoGroup12 <- function() mkColdata(c(rep("A", 6), rep("B", 6)))
twoGroup16 <- function() mkColdata(c(rep("A", 8), rep("B", 8)))
batchCond12 <- function() mkColdata(rep(c("A", "B"), 6), rep(c("b1", "b2"), each = 6))

# (a) two-group, no matrix, no weights
counts <- genCounts(1200, 12, twoGroup12(), ~ condition, seed = 101)
dumpCase("a_twogroup", counts, twoGroup12(), ~ condition, model.matrix(~ condition, twoGroup12()),
         NULL, NULL, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), TRUE, 101)

# (b) the same counts with a normalization-factor matrix
nf <- genNF(1200, 12, 101)
dumpCase("b_nf", counts, twoGroup12(), ~ condition, model.matrix(~ condition, twoGroup12()),
         NULL, nf, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), TRUE, 101)

# (c) weights only, zeros and rank-failing rows (whole B group zeroed)
w <- genW(1200, 12, 101, counts, failRows = c(5, 9, 17, 401), failCols = 7:12)
dumpCase("c_weights", counts, twoGroup12(), ~ condition, model.matrix(~ condition, twoGroup12()),
         NULL, NULL, w, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), TRUE, 101)

# (d) nf + weights, with a contrast and an lfcThreshold variant
dumpCase("d_nf_weights", counts, twoGroup12(), ~ condition, model.matrix(~ condition, twoGroup12()),
         NULL, nf, w, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L),
              list(coefIndex = -1L, contrast = c(0, -1)),
              list(coefIndex = -1L, lfcThreshold = 0.5, altHypothesis = "greater")),
         TRUE, 101)

# (a2) batch + condition additive design
cd <- batchCond12()
mm <- model.matrix(~ batch + condition, cd)
counts <- genCounts(1000, 12, cd, ~ batch + condition, seed = 202)
dumpCase("a_batch", counts, cd, ~ batch + condition, mm, NULL,
         NULL, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), FALSE, 202)

# (d2) batch + condition with nf + weights
nf2 <- genNF(1000, 12, 202)
w2 <- genW(1000, 12, 202, counts, failRows = c(3, 44, 500), failCols = which(mm[, 3] == 1))
dumpCase("d_batch_nf_weights", counts, cd, ~ batch + condition, mm, NULL,
         nf2, w2, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L),
              list(coefIndex = 1L, contrast = c(0, 1, 0))),
         FALSE, 202)

# continuous covariate with weights
set.seed(303)
cd <- data.frame(z = rnorm(10))
counts <- genCounts(800, 10, cd, ~ z, seed = 303, betaSD = 0.6)
w3 <- genW(800, 10, 303, counts)
dumpCase("e_continuous_w", counts, cd, ~ z, model.matrix(~ z, cd), NULL,
         NULL, w3, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L),
              list(coefIndex = -1L, lfcThreshold = 0.2, altHypothesis = "greater")),
         FALSE, 303)

# interaction design
cd <- batchCond12()
mm <- model.matrix(~ batch * condition, cd)
counts <- genCounts(800, 12, cd, ~ batch * condition, seed = 404, betaSD = 0.8)
dumpCase("f_interaction", counts, cd, ~ batch * condition, mm, NULL,
         NULL, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), FALSE, 404)

# intercept-only design (~1): Wald
set.seed(505)
cd <- data.frame(condition = factor(rep(c("A", "B"), each = 6)))
counts <- genCounts(600, 12, cd, ~ 1, seed = 505)
dumpCase("g_intercept", counts, cd, ~ 1, model.matrix(~ 1, cd), NULL,
         NULL, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), FALSE, 505)

# useT with weights
counts <- genCounts(900, 12, twoGroup12(), ~ condition, seed = 606, betaSD = 1.4)
w4 <- genW(900, 12, 606, counts)
dumpCase("h_useT_weights", counts, twoGroup12(), ~ condition, model.matrix(~ condition, twoGroup12()),
         NULL, NULL, w4, NULL, "ratio", TRUE, "parametric",
         list(list(coefIndex = -1L),
              list(coefIndex = -1L, lfcThreshold = 1.0, altHypothesis = "lessAbs")),
         TRUE, 606)

# useT + outlier replacement + refit: the refit's nbinomWaldTest runs without
# useT, so the replaced genes' stored WaldPvalue is the normal tail while the
# untouched genes keep the t tail, and results() reports the stored columns
# (results.R 437-445). The threshold variant recomputes with the t distribution
# for every row, including the replaced ones.
cd <- twoGroup16()
mm <- model.matrix(~ condition, cd)
counts <- genCounts(500, 16, cd, ~ condition, seed = 717,
                    outlierRows = c(4, 10, 20, 30, 44, 55, 66, 77, 88, 99),
                    outlierSample = 3L,
                    newAllZeroRows = c(150, 250, 350))
dumpCase("m_useT_refit", counts, cd, ~ condition, mm, NULL,
         NULL, NULL, NULL, "ratio", TRUE, "parametric",
         list(list(coefIndex = -1L),
              list(coefIndex = -1L, lfcThreshold = 0.5, altHypothesis = "greater")),
         TRUE, 717)

# outlier replacement + refit: 8v8 with injected outliers (incl. replace-to-zero rows)
cd <- twoGroup16()
mm <- model.matrix(~ condition, cd)
counts <- genCounts(500, 16, cd, ~ condition, seed = 707,
                    outlierRows = c(4, 10, 20, 30, 44, 55, 66, 77, 88, 99),
                    outlierSample = 3L,
                    newAllZeroRows = c(150, 250, 350))
dumpCase("i_refit", counts, cd, ~ condition, mm, NULL,
         NULL, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), TRUE, 707)

# LRT with outlier replacement and refit: replaceOutliers consumes the STORED
# cooks assay, which for an LRT carries the gene-est mu (nbinomLRT computes
# the cooks before overwriting the mu assay, core.R 1872), so the replaced
# set differs from a Wald run on the same counts
cd <- twoGroup16()
mm <- model.matrix(~ condition, cd)
counts <- genCounts(500, 16, cd, ~ condition, seed = 727,
                    outlierRows = c(4, 10, 20, 30, 44, 55, 66, 77, 88, 99),
                    outlierSample = 3L,
                    newAllZeroRows = c(150, 250, 350))
dumpCase("n_lrt_refit", counts, cd, ~ condition, mm, ~ 1,
         NULL, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), TRUE, 727)

# 48-sample four-group LRT on the benchmark package's wide48 matrix (generated
# by gen_synth.py, seed jDESeq2-dev-2026.12, dataset wide48): two genes whose
# maximum Cook's distance sits just above qf(.99, 4, 44), where the replaced
# set decides between the main-chain and the refit dispersions genome-wide.
scriptDir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
counts <- as.matrix(read.csv(file.path(scriptDir, "wide48_lrt_refit_counts.csv"),
                             check.names = FALSE, row.names = 1L))
storage.mode(counts) <- "integer"
cd <- read.csv(file.path(scriptDir, "wide48_lrt_refit_sample_info.csv"),
               check.names = FALSE, stringsAsFactors = FALSE, row.names = 1L)
cd <- cd[colnames(counts), , drop = FALSE]
mm <- model.matrix(~ group, cd)
dumpCase("wide48_lrt_refit", counts, cd, ~ group, mm, ~ 1,
         NULL, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), FALSE, 927)

# LRT unweighted and weighted
cd <- twoGroup12()
counts <- genCounts(900, 12, cd, ~ condition, seed = 808)
dumpCase("j_lrt", counts, cd, ~ condition, model.matrix(~ condition, cd), ~ 1,
         NULL, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), TRUE, 808)

w5 <- genW(900, 12, 808, counts)
dumpCase("k_lrt_weights", counts, cd, ~ condition, model.matrix(~ condition, cd), ~ 1,
         NULL, w5, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), TRUE, 808)

# poscounts size factors
counts <- genCounts(700, 12, twoGroup12(), ~ condition, seed = 909, zeroFrac = 0.2)
dumpCase("l_poscounts", counts, twoGroup12(), ~ condition, model.matrix(~ condition, twoGroup12()),
         NULL, NULL, NULL, NULL, "poscounts", FALSE, "parametric",
         list(list(coefIndex = -1L)), TRUE, 909)

# the Cox-Reid derivative chain: the C++ writes pow(pow(mu, -1) + alpha, -1)
# and pow(..., -2) with real std::pow calls (DESeq2.cpp 36, 73-74) - armadillo
# routes every exponent but 2 through std::pow - not divisions
cd <- data.frame(batch = factor(rep(paste0("k", 1:3), each = 6)),
                 cond = factor(rep(c("A", "B"), each = 3, times = 3)))
mm <- model.matrix(~batch + cond, cd)
counts <- genCounts(3200, 18, cd, ~batch + cond, seed = 828)
dumpCase("o_cr_pow", counts, cd, ~batch + cond, mm, NULL,
         NULL, NULL, NULL, "ratio", FALSE, "parametric",
         list(list(coefIndex = -1L)), FALSE, 828)

cat("ALL CASES DUMPED\n")
