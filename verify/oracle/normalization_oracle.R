#!/usr/bin/env Rscript
# NM01: big-endian int32 dimensions/counts/indices, binary64 other values.
# Matrices are row-major. Each expected result starts with its NUL-terminated name.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1]), getRversion() == '4.1.2',
          packageVersion('DESeq2') == '1.34.0', Sys.info()[['sysname']] == 'Linux',
          R.version$arch == 'x86_64', system('getconf GNU_LIBC_VERSION', intern=TRUE) == 'glibc 2.35')
suppressPackageStartupMessages(library(DESeq2))
set.seed(381534)
con <- file(args[1], 'wb')
ints <- function(x) writeBin(as.integer(x), con, size=4L, endian='big')
doubles <- function(x) writeBin(as.double(if (is.matrix(x)) t(x) else x), con, size=8L, endian='big')
result <- function(name, x) {
  writeBin(name, con)
  doubles(x)
}
makeDDS <- function(k) DESeqDataSetFromMatrix(k, DataFrame(sample=seq_len(ncol(k))), ~1)

# The first fixture distinguishes sum()/n from rowMeans, even after centering,
# and the exp/log round trip changes the low bit in the last sample.
k0 <- matrix(c(0L,0L,0L,0L,0L, 2L,1L,1L,0L,0L, 0L,1L,3L,0L,1L, 1L,0L,2L,1L,3L,
               8L,27L,60L,92L,98L, 32L,54L,83L,81L,57L, 50L,6L,15L,35L,78L,
               60L,32L,9L,81L,31L), ncol=5, byrow=TRUE)
randomCounts <- function(g, m) {
  k <- matrix(sample.int(1000000L, g*m, replace=TRUE), g, m)
  k[sample.int(g*m, g*m %/% 6)] <- 0L
  k[1,] <- 0L
  k[2,] <- c(1L, rep(0L, m-1L))
  k[c(5,7,g),] <- sample.int(1500000000L, 3L*m, replace=TRUE)
  k
}
cases <- list(k0, randomCounts(17, 3), randomCounts(96, 7), randomCounts(257, 16), randomCounts(61, 31))
ints(c(0x4e4d3031, length(cases)))
for (id in seq_along(cases)) {
  k <- cases[[id]]
  g <- nrow(k); m <- ncol(k)
  if (id == 1) {
    ctrl <- c(8L,5L,7L,7L)
    geo <- c(0,2,3,7,9,27,11,5)
    sf <- c(.67,1.33,4.125,.92,1.001)
    bp <- c(151,373,1579,2003,713,3344,131,1023)
    avg <- matrix(seq_len(g*m)*7.25+331.125, g, m, byrow=TRUE)
    nm <- avg / exp(rowMeans(log(avg)))
  } else {
    ctrl <- c(1L,2L,g,7L,5L,sample.int(g, g %/% 3, replace=TRUE))
    geo <- runif(g, .01, 3e5)
    geo[c(1,3,4)] <- c(0, Inf, NaN)
    sf <- runif(m, .125, 3.5)
    bp <- sample.int(15000L, g, replace=TRUE)
    avg <- matrix(runif(g*m, 100, 15000), g, m)
    nm <- matrix(runif(g*m, .01, 3), g, m)
  }
  ints(c(g, m, length(ctrl))); ints(t(k)); ints(ctrl) # one-based R controls
  doubles(geo); doubles(sf); doubles(bp); doubles(avg); doubles(nm)

  dds <- makeDDS(k)
  result('ratio', estimateSizeFactorsForMatrix(k))
  result('pos.matrix', estimateSizeFactorsForMatrix(k, type='poscounts'))
  result('pos.dds', sizeFactors(estimateSizeFactors(dds, type='poscounts')))
  result('ratio.ctrl', estimateSizeFactorsForMatrix(k, controlGenes=ctrl))
  result('pos.ctrl', estimateSizeFactorsForMatrix(k, type='poscounts', controlGenes=ctrl))
  result('dds.ctrl', sizeFactors(estimateSizeFactors(dds, type='poscounts', geoMeans=geo, controlGenes=ctrl)))
  result('frozen', estimateSizeFactorsForMatrix(k, geoMeans=geo))
  result('frozen.ctrl', estimateSizeFactorsForMatrix(k, geoMeans=geo, controlGenes=ctrl))
  result('empty', estimateSizeFactorsForMatrix(k, controlGenes=1L))
  result('frozen.na', estimateSizeFactorsForMatrix(k, geoMeans=geo, controlGenes=2L))
  result('fpm.auto', fpm(dds))
  sizeFactors(dds) <- sf
  mcols(dds)$basepairs <- bp
  result('fpm.robust', fpm(dds))
  result('fpm.raw', fpm(dds, robust=FALSE))
  result('legacy.kb', fpm(dds) / (bp / 1000))
  result('bp.robust', fpkm(dds))
  result('bp.raw', fpkm(dds, robust=FALSE))
  result('transform', assay(normTransform(dds)))
  tx <- dds
  assays(tx)[['avgTxLength']] <- avg
  result('tx.fpm', fpm(tx))
  result('tx.fpm.raw', fpm(tx, robust=FALSE))
  result('tx.robust', fpkm(tx))
  result('tx.raw', fpkm(tx, robust=FALSE))
  result('norm', DESeq2:::estimateNormFactors(k, nm))
  result('norm.frozen', DESeq2:::estimateNormFactors(k, nm, geoMeans=geo, controlGenes=ctrl))
  if (id == 1) {
    stopifnot(any(fpkm(dds) != fpm(dds)/(bp/1000)), any(fpkm(dds) != 1000*fpm(dds)/bp),
              any(fpkm(tx) != fpkm(tx, robust=FALSE)),
              identical(normalizationFactors(estimateSizeFactors(tx, quiet=TRUE)), DESeq2:::estimateNormFactors(k, nm)))
    sparse <- k[1:4,]
    stopifnot(inherits(try(estimateSizeFactorsForMatrix(sparse), silent=TRUE), 'try-error'))
    result('sparse.matrix', estimateSizeFactorsForMatrix(sparse, type='poscounts'))
    result('sparse.dds', sizeFactors(estimateSizeFactors(makeDDS(sparse), type='poscounts')))
  }
}
close(con)
cat('NM01 DESeq2 1.34.0 R 4.1.2 Linux x86_64 glibc 2.35 seed=381534 cases=', length(cases), '\n', sep='')
