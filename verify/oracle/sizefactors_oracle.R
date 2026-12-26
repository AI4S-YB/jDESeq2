#!/usr/bin/env Rscript
# SF01: size-factor-family oracle for DESeq2 1.34.0.
# All values raw binary64 LITTLE-ENDIAN; int32 LITTLE-ENDIAN; row-major matrices.
# Layout:
#   int32 magic 0x53464931 ("SF01"), int32 ncases
#   per case: tag (NUL-terminated ASCII), g int32, m int32, counts g*m int32,
#     nctrl int32 + ctrl int32 (R 1-based), nlog int32 + flags int32 (0/1),
#     geoMeans g f64, normMatrix g*m f64, then the case's results in a fixed
#     order (the checker knows it):
#     per result: tag, kind int32 (0 values / 1 error),
#       kind=0: int32 n + f64[n]   (values; the checker knows the expected shape)
#       kind=1: int32 len + UTF-8 message bytes
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L, getRversion() == '4.1.2',
          packageVersion('DESeq2') == '1.34.0', Sys.info()[['sysname']] == 'Linux',
          R.version$arch == 'x86_64', system('getconf GNU_LIBC_VERSION', intern=TRUE) == 'glibc 2.35')
suppressPackageStartupMessages(library(DESeq2))

con <- file(args[1], 'wb')
wi <- function(v) writeBin(as.integer(v), con, size=4L, endian='little')
wd <- function(v) writeBin(as.double(v), con, size=8L, endian='little')
wtag <- function(s) { writeBin(charToRaw(s), con); writeBin(raw(1), con) }
result <- function(name, x) {
  wtag(name)
  if (is.character(x)) {
    wi(1L); b <- charToRaw(x); wi(length(b)); writeBin(b, con)
  } else {
    wi(0L); wi(length(x)); if (length(x) > 0) wd(x); invisible(NULL)
  }
}
err <- function(expr) tryCatch(expr, error=function(e) conditionMessage(e))
resultM <- function(name, x) {  # matrix result, row-major flattening
  wtag(name)
  if (is.character(x)) { wi(1L); b <- charToRaw(x); wi(length(b)); writeBin(b, con) }
  else { wi(0L); wi(length(x)); if (length(x) > 0) wd(t(x)); invisible(NULL) }
}
makeDDS <- function(k) DESeqDataSetFromMatrix(k, DataFrame(sample=seq_len(ncol(k))), ~1)

randomCounts <- function(g, m, seed, zeroFrac=0.0, nAllZero=0) {
  set.seed(seed)
  trueLog2Mean <- rnorm(g, 5, 2.5)
  sfs <- exp(rnorm(m, 0, 0.9))          # varying library sizes
  disps <- 4 / 2^trueLog2Mean + 0.05
  mu <- outer(2^trueLog2Mean, sfs)
  k <- matrix(rnbinom(g*m, mu=mu, size=1/rep(disps, times=m)), g, m)
  if (zeroFrac > 0) {
    drop <- sample.int(g*m, floor(g*m*zeroFrac))
    k[drop] <- 0L
  }
  if (nAllZero > 0) k[1:nAllZero,] <- 0L
  k[g,] <- c(1L, rep(0L, m-1L))          # a single positive count
  if (g > 5) {
    k[g-1,] <- 1L                        # constant row
    k[g-2,] <- sample.int(2e9, m, replace=TRUE)  # heavy counts
  }
  mode(k) <- "integer"
  k
}

errz <- matrix(c(0L,1L,0L,1L,0L,1L,
                 0L,2L,0L,2L,0L,2L,
                 0L,3L,0L,3L,0L,3L), nrow=3, byrow=TRUE)
cases <- list(
  small6x5  = list(k = randomCounts(20, 5, 1011, zeroFrac=0.05, nAllZero=1), kind="full"),
  tiny5     = list(k = randomCounts(15, 5, 1012, zeroFrac=0.0,  nAllZero=0), kind="full"),
  sparse8x7 = list(k = randomCounts(60, 7, 1013, zeroFrac=0.45, nAllZero=2), kind="full"),
  even8     = list(k = randomCounts(40, 8, 1014, zeroFrac=0.25, nAllZero=1), kind="full"),
  wide12    = list(k = randomCounts(100, 12, 1015, zeroFrac=0.15, nAllZero=1), kind="full"),
  big30     = list(k = randomCounts(80, 30, 1016, zeroFrac=0.10, nAllZero=1), kind="full"),
  errorz    = list(k = errz, kind="errz"),
  allzmat   = list(k = matrix(0L, 9, 4), kind="allz")
)

wi(0x53464931L); wi(length(cases))

for (cname in names(cases)) {
  k <- cases[[cname]]$k
  kind <- cases[[cname]]$kind
  g <- nrow(k); m <- ncol(k)
  set.seed(sum(as.integer(charToRaw(cname))))
  geo <- runif(g, 0.01, 3e5)
  geo[1] <- 0; if (g > 3) geo[3] <- Inf; if (g > 4) geo[4] <- NaN
  set.seed(sum(as.integer(charToRaw(cname))) + 7)
  nm <- matrix(runif(g*m, 0.01, 3.0), g, m)
  ctrl <- unique(c(1L, g, sample.int(g, max(3L, g %/% 3L), replace=TRUE)))
  logflag <- rep(FALSE, g); logflag[sample.int(g, min(g, max(4L, g %/% 4L)))] <- TRUE

  wtag(cname); wi(g); wi(m)
  wi(as.vector(t(k)))
  wi(length(ctrl)); for (v in ctrl) wi(v)
  wi(length(logflag)); for (v in logflag) wi(if (isTRUE(v)) 1L else 0L)
  wd(geo); wd(as.vector(t(nm)))

  if (kind == "full") {
    # matrix-level, default median locfunc
    result("ratio",        err(estimateSizeFactorsForMatrix(k)))
    result("ratio.mean",   err(estimateSizeFactorsForMatrix(k, locfunc=mean)))
    result("pos.matrix",   err(estimateSizeFactorsForMatrix(k, type="poscounts")))
    # frozen geoMeans (centering)
    result("frozen",       err(suppressWarnings(estimateSizeFactorsForMatrix(k, geoMeans=geo))))
    result("frozen.mean",  err(suppressWarnings(estimateSizeFactorsForMatrix(k, locfunc=mean, geoMeans=geo))))
    # controlGenes numeric + logical + empty + recycled
    result("ctrl",         err(estimateSizeFactorsForMatrix(k, controlGenes=ctrl)))
    result("ctrl.log",     err(estimateSizeFactorsForMatrix(k, controlGenes=logflag)))
    result("ctrl.empty",   err(suppressWarnings(estimateSizeFactorsForMatrix(k, controlGenes=rep(FALSE, g)))))
    result("ctrl.empty.mean", err(suppressWarnings(estimateSizeFactorsForMatrix(k, locfunc=mean, controlGenes=rep(FALSE, g)))))
    result("frozen.ctrl",  err(suppressWarnings(estimateSizeFactorsForMatrix(k, geoMeans=geo, controlGenes=ctrl))))
    result("pos.ctrl",     err(suppressWarnings(estimateSizeFactorsForMatrix(k, type="poscounts", controlGenes=ctrl))))
    result("pos.geo",      err(suppressWarnings(estimateSizeFactorsForMatrix(k, type="poscounts", geoMeans=geo))))
    result("ctrl.mean",    err(estimateSizeFactorsForMatrix(k, locfunc=mean, controlGenes=ctrl)))
    # normMatrix path
    resultM("nm",          err(DESeq2:::estimateNormFactors(k, normMatrix=nm)))
    resultM("nm.geo",      err(DESeq2:::estimateNormFactors(k, normMatrix=nm, geoMeans=geo)))
    resultM("nm.ctrl",     err(DESeq2:::estimateNormFactors(k, normMatrix=nm, controlGenes=ctrl)))
    resultM("nm.mean",     err(DESeq2:::estimateNormFactors(k, normMatrix=nm, locfunc=mean)))
    resultM("nm.frozen.ctrl", err(DESeq2:::estimateNormFactors(k, normMatrix=nm, geoMeans=geo, controlGenes=ctrl)))
    # dds-level
    result("dds.ratio",    err(sizeFactors(estimateSizeFactors(makeDDS(k)))))
    result("dds.pos",      err(sizeFactors(estimateSizeFactors(makeDDS(k), type="poscounts"))))
    result("dds.pos.mean", err(sizeFactors(estimateSizeFactors(makeDDS(k), type="poscounts", locfunc=mean))))
    result("dds.iterate",  err(sizeFactors(estimateSizeFactors(makeDDS(k), type="iterate"))))
    resultM("dds.nm",      err(normalizationFactors(estimateSizeFactors(makeDDS(k), normMatrix=nm))))
    resultM("dds.nm.ctrl", err(normalizationFactors(estimateSizeFactors(makeDDS(k), normMatrix=nm, controlGenes=ctrl))))
    # iterate internals with explicit niter/Q
    result("it10",         err(DESeq2:::estimateSizeFactorsIterate(makeDDS(k), niter=10, Q=0.05)))
    result("err.iter1",    err(DESeq2:::estimateSizeFactorsIterate(makeDDS(k), niter=1, Q=0.05)))
    # error contract: geoMeans of the wrong length
    result("err.geolen",   err(estimateSizeFactorsForMatrix(k, geoMeans=geo[1:max(1L, g-1L)])))
  } else if (kind == "errz") {
    result("ratio",        err(estimateSizeFactorsForMatrix(k)))
    result("pos.matrix",   err(estimateSizeFactorsForMatrix(k, type="poscounts")))
    result("pos.ctrl.mean", err(estimateSizeFactorsForMatrix(k, type="poscounts", locfunc=mean)))
    result("dds.ratio",    err(sizeFactors(estimateSizeFactors(makeDDS(k)))))
    resultM("nm",          err(DESeq2:::estimateNormFactors(k, normMatrix=nm[1:3,1:6,drop=FALSE])))
    result("dds.iterate",  err(sizeFactors(estimateSizeFactors(makeDDS(k), type="iterate"))))
    result("it10",         err(DESeq2:::estimateSizeFactorsIterate(makeDDS(k), niter=10, Q=0.05)))
    result("err.iter1",    err(DESeq2:::estimateSizeFactorsIterate(makeDDS(k), niter=1, Q=0.05)))
  } else { # allz
    result("ratio",        err(estimateSizeFactorsForMatrix(k)))
    result("pos.matrix",   err(estimateSizeFactorsForMatrix(k, type="poscounts")))
    resultM("nm",          err(DESeq2:::estimateNormFactors(k, normMatrix=nm)))
  }
}
close(con)
cat("oracle written:", args[1], "\n")
