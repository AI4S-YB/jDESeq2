#!/usr/bin/env Rscript
# vst_rlog_oracle.R -- golden capture for the fast vst and the frozen rlog
# contracts (DESeq2 1.34.0 on R 4.1.2, Linux x86_64).
#
# Usage: Rscript vst_rlog_oracle.R <mode> <workDir>
#   mode = prep : generate the shared inputs (counts, size factors, design,
#                 blind dispFit, baseMean, intercept) -> golden/inputs.bin
#   mode = vst  : run every vst scenario -> golden/<id>.bin
#   mode = rlog : run every rlog scenario -> golden/<id>.bin
#
# Golden format (all little-endian): int32 magic 0x56535447, then sections:
#   type 1: int32 n, n binary64 doubles
#   type 2: int32 n, n int32
#   type 3: int32 len, len UTF-8 bytes
#   type 4: int32 rows, int32 cols, rows*cols binary64 (column-major)

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
workDir <- args[2]
goldenDir <- file.path(workDir, "golden")
dir.create(goldenDir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages(library(DESeq2))
stopifnot(getRversion() == "4.1.2",
          as.character(packageVersion("DESeq2")) == "1.34.0")
Sys.setlocale("LC_COLLATE", "C.UTF-8")

wi <- function(con, x) writeBin(as.integer(x), con, size = 4L, endian = "little")
wb <- function(con, x) writeBin(as.double(x), con, size = 8L, endian = "little")
sec_doubles <- function(con, x) { wi(con, 1L); wi(con, length(x)); wb(con, x) }
sec_ints    <- function(con, x) { wi(con, 2L); wi(con, length(x)); wi(con, x) }
sec_string  <- function(con, s) {
  b <- charToRaw(as.character(s)); wi(con, 3L); wi(con, length(b)); writeBin(b, con)
}
sec_matrix  <- function(con, x) {
  wi(con, 4L); wi(con, nrow(x)); wi(con, ncol(x)); wb(con, as.numeric(x))
}
open_golden <- function(name) {
  con <- file(file.path(goldenDir, name), "wb")
  wi(con, 0x56535447L)
  con
}

G <- 2500L
M <- 12L
SET_SEED <- 20261215

# ---------------------------------------------------------------- inputs ----
gen_counts <- function() {
  set.seed(SET_SEED, kind = "Mersenne-Twister", normal.kind = "Inversion")
  cond <- factor(rep(c("A", "B"), each = M / 2), levels = c("A", "B"))
  mu.g <- exp(rnorm(G, 3, 1.5))
  alpha.g <- 0.05 + 1 / mu.g
  cts <- matrix(0L, nrow = G, ncol = M)
  muMat <- matrix(rep(mu.g, times = M), nrow = G, ncol = M)
  muMat[, (M / 2 + 1):M] <- muMat[, (M / 2 + 1):M] * 1.8
  for (i in seq_len(G)) {
    cts[i, ] <- rnbinom(M, mu = muMat[i, ], size = 1 / alpha.g[i])
  }
  zero.rows <- sample(seq_len(G), 150)
  cts[zero.rows, ] <- 0L
  # duplicated rows create tied baseMeans, exercising order()'s tie-break
  dup.src <- sample(seq_len(G), 40)
  dup.dst <- sample(seq_len(G), 40)
  cts[dup.dst, ] <- cts[dup.src, ]
  list(cts = cts, cond = cond)
}

make_dds <- function(cts, cond) {
  coldata <- data.frame(condition = cond)
  colnames(cts) <- sprintf("sample%d", seq_len(M))
  rownames(cts) <- sprintf("gene%d", seq_len(G))
  dds <- DESeqDataSetFromMatrix(cts, coldata, ~condition)
  dds <- estimateSizeFactors(dds)
  dds
}

if (mode == "prep") {
  d <- gen_counts()
  dds <- make_dds(d$cts, d$cond)
  sf <- sizeFactors(dds)

  # blind (~1) dispersion fit on ALL genes: the stored dispFit reused by
  # blind=FALSE rlog, and the source of the frozen intercept vector.
  dds.b <- dds
  design(dds.b) <- ~1
  dds.b <- estimateDispersionsGeneEst(dds.b, quiet = TRUE)
  dds.b <- estimateDispersionsFit(dds.b, quiet = TRUE)
  stopifnot(!is.null(mcols(dds.b)$dispFit))
  dispFit <- mcols(dds.b)$dispFit
  baseMean <- mcols(dds.b)$baseMean
  icpt <- log2(rowMeans(counts(dds.b, normalized = TRUE)))

  con <- open_golden("inputs.bin")
  sec_ints(con, c(G, M))
  sec_ints(con, as.numeric(t(d$cts)))          # row-major counts
  sec_doubles(con, sf)
  sec_matrix(con, model.matrix(~condition, data = data.frame(condition = d$cond)))
  sec_doubles(con, dispFit)
  sec_doubles(con, baseMean)
  sec_doubles(con, icpt)
  close(con)
  cat("prep done: genes=", G, " samples=", M,
      " eligible=", sum(baseMean > 5), "\n", sep = "")
  quit(save = "no", status = 0)
}

# shared inputs
load_inputs <- function() {
  con <- file(file.path(goldenDir, "inputs.bin"), "rb")
  ri <- function() {  # one int32
    readBin(con, integer(), 1L, size = 4L, endian = "little")
  }
  stopifnot(ri() == 0x56535447L)
  stopifnot(ri() == 2L)                       # section type: int32s
  stopifnot(ri() == 2L)                       # n
  gm <- readBin(con, integer(), 2L, size = 4L, endian = "little")
  g <- gm[1]; m <- gm[2]
  stopifnot(ri() == 2L)                       # counts section
  stopifnot(ri() == g * m)
  cnt <- readBin(con, integer(), g * m, size = 4L, endian = "little")
  cts <- matrix(cnt, ncol = m, byrow = TRUE)
  stopifnot(ri() == 1L)                       # sf section: doubles
  stopifnot(ri() == m)
  sf <- readBin(con, double(), m, endian = "little")
  stopifnot(ri() == 4L)                       # design section: matrix
  dr <- ri(); dc <- ri()
  design <- matrix(readBin(con, double(), dr * dc, endian = "little"), nrow = dr)
  stopifnot(ri() == 1L, ri() == g)
  dispFit <- readBin(con, double(), g, endian = "little")
  stopifnot(ri() == 1L, ri() == g)
  baseMean <- readBin(con, double(), g, endian = "little")
  stopifnot(ri() == 1L, ri() == g)
  icpt <- readBin(con, double(), g, endian = "little")
  close(con)
  list(g = g, m = m, cts = cts, sf = sf, design = design,
       dispFit = dispFit, baseMean = baseMean, icpt = icpt)
}

# ------------------------------------------------------------------ vst ----
# vst() replicates its own body verbatim (vst.R 228-275) to expose the stored
# dispersion function; the assay is asserted identical to real vst() output.
vst_replica <- function(object, blind, nsub, fitType) {
  if (nrow(object) < nsub) {
    stop("less than 'nsub' rows,
  it is recommended to use varianceStabilizingTransformation directly")
  }
  if (is.null(colnames(object))) {
    colnames(object) <- seq_len(ncol(object))
  }
  matrixIn <- FALSE
  if (blind) {
    design(object) <- ~1
  }
  if (is.null(sizeFactors(object)) & is.null(normalizationFactors(object))) {
    object <- estimateSizeFactors(object)
  }
  baseMean <- rowMeans(counts(object, normalized = TRUE))
  if (sum(baseMean > 5) < nsub) {
    stop("less than 'nsub' rows with mean normalized count > 5, \n  it is recommended to use varianceStabilizingTransformation directly")
  }
  object.sub <- object[baseMean > 5, ]
  baseMean <- baseMean[baseMean > 5]
  o <- order(baseMean)
  idx <- o[round(seq(from = 1, to = length(o), length = nsub))]
  object.sub <- object.sub[idx, ]
  object.sub <- estimateDispersionsGeneEst(object.sub, quiet = TRUE)
  object.sub <- estimateDispersionsFit(object.sub, fitType = fitType, quiet = TRUE)
  suppressMessages({ dispersionFunction(object) <- dispersionFunction(object.sub) })
  vsd <- varianceStabilizingTransformation(object, blind = FALSE)
  list(vsd = assay(vsd), dispFunc = dispersionFunction(object),
       o = o, idx = idx, baseMeanElig = baseMean,
       subDGE = mcols(object.sub)$dispGeneEst)
}

run_vst_scenarios <- function() {
  inp <- load_inputs()
  dds0 <- make_dds(inp$cts,
                   factor(rep(c("A", "B"), each = inp$m / 2), levels = c("A", "B")))
  sizeFactors(dds0) <- inp$sf
  baseMean0 <- rowMeans(counts(dds0, normalized = TRUE))
  nElig <- sum(baseMean0 > 5)

  scenarios <- list(
    list(id = "vst_b1_p_n100",  blind = TRUE,  nsub = 100L,  fitType = "parametric"),
    list(id = "vst_b1_p_n333",  blind = TRUE,  nsub = 333L,  fitType = "parametric"),
    list(id = "vst_b1_p_n1000", blind = TRUE,  nsub = 1000L, fitType = "parametric"),
    list(id = "vst_b1_p_n1234", blind = TRUE,  nsub = 1234L, fitType = "parametric"),
    list(id = "vst_b0_p_n1000", blind = FALSE, nsub = 1000L, fitType = "parametric"),
    list(id = "vst_b1_l_n1000", blind = TRUE,  nsub = 1000L, fitType = "local"),
    list(id = "vst_b1_m_n1000", blind = TRUE,  nsub = 1000L, fitType = "mean"),
    list(id = "vst_err_eligible", blind = TRUE, nsub = as.integer(nElig + 1L),
         fitType = "parametric"),
    list(id = "vst_err_rows",     blind = TRUE, nsub = as.integer(inp$g + 500L),
         fitType = "parametric")
  )

  for (sc in scenarios) {
    dd <- dds0
    real <- tryCatch(
      vst(dd, blind = sc$blind, nsub = sc$nsub, fitType = sc$fitType),
      error = function(e) e)
    con <- open_golden(paste0(sc$id, ".bin"))
    if (inherits(real, "error")) {
      sec_string(con, "ERROR")
      sec_ints(con, c(if (sc$blind) 1L else 0L, sc$nsub))
      sec_string(con, sc$fitType)
      sec_string(con, conditionMessage(real))
      close(con)
      cat(sc$id, ": ERROR captured: ", conditionMessage(real), "\n", sep = "")
      next
    }
    rep <- vst_replica(dd, sc$blind, sc$nsub, sc$fitType)
    a <- assay(real); b <- rep$vsd
    stopifnot(identical(dim(a), dim(b)),
              identical(as.numeric(a), as.numeric(b)))
    dfun <- rep$dispFunc
    coefs <- attr(dfun, "coefficients"); if (is.null(coefs)) coefs <- numeric(0)
    meanAttr <- attr(dfun, "mean"); if (is.null(meanAttr)) meanAttr <- numeric(0)
    ft <- attr(dfun, "fitType")
    sec_string(con, "OK")
    sec_ints(con, c(if (sc$blind) 1L else 0L, sc$nsub))
    sec_string(con, sc$fitType)
    sec_matrix(con, b)
    sec_doubles(con, coefs)
    sec_doubles(con, meanAttr)
    sec_string(con, ft)
    sec_doubles(con, as.numeric(rep$o))
    sec_doubles(con, as.numeric(rep$idx))
    sec_doubles(con, round(seq(from = 1, to = length(rep$o), length = sc$nsub)))
    sec_doubles(con, rep$baseMeanElig)
    sec_doubles(con, rep$subDGE)
    close(con)
    cat(sc$id, ": OK fitType=", ft,
        " nsub=", sc$nsub,
        " coefs=[", paste(coefs, collapse = ","), "]",
        " mean=", paste(meanAttr, collapse = ","),
        " vsd[1,1]=", format(b[1, 1], digits = 10), "\n", sep = "")
  }
}

# ----------------------------------------------------------------- rlog ----
run_rlog_scenarios <- function() {
  inp <- load_inputs()
  dds0 <- make_dds(inp$cts,
                   factor(rep(c("A", "B"), each = inp$m / 2), levels = c("A", "B")))
  sizeFactors(dds0) <- inp$sf

  # variant 1: the plain blind rlog (blind=TRUE) on a fresh object
  # variant 2..6: run on dds.b, which carries mcols dispFit / baseMean /
  #               allZero from the blind (~1) fit captured in prep
  dds.b <- dds0
  design(dds.b) <- ~1
  dds.b <- estimateDispersionsGeneEst(dds.b, quiet = TRUE)
  dds.b <- estimateDispersionsFit(dds.b, quiet = TRUE)
  stopifnot(isTRUE(all.equal(as.numeric(mcols(dds.b)$dispFit),
                             as.numeric(inp$dispFit), tolerance = 0)),
            isTRUE(all.equal(as.numeric(mcols(dds.b)$baseMean),
                             as.numeric(inp$baseMean), tolerance = 0)))

  scenarios <- list(
    list(id = "rlog_blind_default",  variant = 1L, priorVar = NULL),
    list(id = "rlog_reuse_default",  variant = 2L, priorVar = NULL),
    list(id = "rlog_frozen_icpt",    variant = 3L, priorVar = NULL),
    list(id = "rlog_frozen_icpt_pv", variant = 4L, priorVar = 0.5),
    list(id = "rlog_default_pv025",  variant = 5L, priorVar = 0.25),
    list(id = "rlog_err_length",     variant = 6L, priorVar = NULL)
  )

  for (sc in scenarios) {
    res <- tryCatch({
      if (sc$variant == 1L) {
        dd <- dds0
        design(dd) <- ~1
        rlog(dd, blind = TRUE)
      } else if (sc$variant == 2L) {
        rlog(dds.b, blind = FALSE)
      } else if (sc$variant == 3L) {
        rlog(dds.b, blind = FALSE, intercept = inp$icpt)
      } else if (sc$variant == 4L) {
        rlog(dds.b, blind = FALSE, intercept = inp$icpt, betaPriorVar = 0.5)
      } else if (sc$variant == 5L) {
        rlog(dds.b, blind = FALSE, betaPriorVar = 0.25)
      } else {
        rlog(dds.b, blind = FALSE, intercept = inp$icpt[-1])
      }
    }, error = function(e) e)
    con <- open_golden(paste0(sc$id, ".bin"))
    if (inherits(res, "error")) {
      sec_string(con, "ERROR")
      sec_ints(con, sc$variant)
      sec_string(con, conditionMessage(res))
      close(con)
      cat(sc$id, ": ERROR captured: ", conditionMessage(res), "\n", sep = "")
      next
    }
    mat <- assay(res)
    pv <- attr(res, "betaPriorVar")
    icptAttr <- mcols(res)$rlogIntercept
    if (is.null(icptAttr)) icptAttr <- numeric(0) else icptAttr <- as.numeric(icptAttr)
    sec_string(con, "OK")
    sec_ints(con, sc$variant)
    sec_matrix(con, mat)
    sec_doubles(con, as.numeric(pv))
    sec_doubles(con, icptAttr)
    close(con)
    cat(sc$id, ": OK pv=", format(as.numeric(pv), digits = 10),
        " icptAttr=", length(icptAttr),
        " mat[1,1]=", format(mat[1, 1], digits = 10), "\n", sep = "")
  }
}

if (mode == "vst") {
  run_vst_scenarios()
} else if (mode == "rlog") {
  run_rlog_scenarios()
} else {
  stop("unknown mode")
}
