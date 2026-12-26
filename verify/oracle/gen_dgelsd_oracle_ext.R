# Extended oracle corpus for the mixsqp SQP direction step (phase 2).
# Keeps the original 140 cases byte-identical at the FRONT of the file and
# appends larger sizes and additional structures.
# Usage: Rscript gen_dgelsd_oracle_ext.R <cppfile> <outdir> <original_bin>
args <- commandArgs(trailingOnly = TRUE)
cppfile <- args[1]; outdir <- args[2]; origbin <- args[3]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
suppressMessages(Rcpp::sourceCpp(cppfile))

con <- file(file.path(outdir, "oracle_cases.bin"), open = "wb")
orig <- readBin(origbin, what = "raw", n = file.info(origbin)$size)
writeBin(orig, con)

sizes <- c(26, 25, 31, 32, 33, 63, 64, 65, 127, 128, 129, 200)
# family codes (extended):
# 1 spd-fast-ok, 2 spd-hard, 3 asym-fast, 4 asym-hard, 5 psd-rankdef,
# 6 LL'-extreme, 7 LL'-extreme-asym,
# 8 exactly-rank-deficient (rank n/2, zero block), 9 tiny-pivots (1e-300 diag),
# 10 scaled-Hessian (1e-260 .. 1e260 spread), 11 SPD-but-pocon-fail (rcond < eps/2)
fams <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11)

randUnitQ <- function(n, k, seed) {
  set.seed(seed)
  M <- matrix(rnorm(n * k), n, k)
  qr.Q(qr(M, complete = FALSE))
}

idx0 <- 140
for (n in sizes) {
  for (fam in fams) {
    idx <- idx0 + 1; idx0 <- idx
    seed <- 20251215 + idx * 7919
    set.seed(seed)
    y <- abs(rnorm(n)) + 0.05
    B <- NULL
    if (fam == 5) {
      k <- max(1, floor(n / 2))
      Q1 <- randUnitQ(n, k, seed + 1)
      w <- 10^(seq(0, log10(1e3), length.out = k))
      B <- tcrossprod(Q1 %*% (w * t(Q1)))
    } else if (fam %in% c(6, 7)) {
      d <- 10^(seq(0, -1.2 * (n - 1), length.out = n))
      Lm <- matrix(0, n, n); diag(Lm) <- d
      Lm[lower.tri(Lm)] <- 1e-20
      B0 <- Lm %*% t(Lm); B <- (B0 + t(B0)) / 2
      if (fam == 7) { Bi <- B; Bi[upper.tri(Bi)] <- Bi[upper.tri(Bi)] * (1 + 1e-9); B <- Bi }
    } else if (fam == 8) {
      k <- max(1, floor(n / 2))
      Q1 <- randUnitQ(n, k, seed + 1)
      w <- 10^(seq(0, log10(1e3), length.out = k))
      B0 <- tcrossprod(Q1 %*% (w * t(Q1)))
      Q2 <- randUnitQ(n, n - k, seed + 2)
      B <- B0  # exact rank deficiency: remaining eigenvalues are zero
    } else if (fam == 9) {
      d <- 10^(seq(0, -300, length.out = n))
      Q <- randUnitQ(n, n, seed + 1)
      B <- tcrossprod(Q %*% (d * t(Q)))
    } else if (fam == 10) {
      d <- 10^(seq(-130, 130, length.out = n))
      Q <- randUnitQ(n, n, seed + 1)
      B <- tcrossprod(Q %*% (d * t(Q)))
    } else if (fam == 11) {
      d <- 10^(seq(0, -24, length.out = n))
      Q <- randUnitQ(n, n, seed + 1)
      B <- tcrossprod(Q %*% (d * t(Q)))
    } else {
      Q <- randUnitQ(n, n, seed + 1)
      if (fam %in% c(1, 3)) lo <- -8 else lo <- -36
      w <- 10^(seq(0, lo, length.out = n))
      B <- tcrossprod(Q %*% (w * t(Q)))
      if (fam == 3 || fam == 4) {
        Bi <- B; Bi[upper.tri(Bi)] <- Bi[upper.tri(Bi)] * (1 + 1e-9); B <- Bi
      }
    }
    H <- B
    or <- mixsqp_direction(H, y, 10.0)
    writeBin(as.integer(n), con, size = 4, endian = "little")
    writeBin(as.integer(fam), con, size = 4, endian = "little")
    writeBin(or$shift, con, endian = "little")
    writeBin(as.integer(2), con, size = 4, endian = "little")
    writeBin(as.integer(0L), con, size = 4, endian = "little")
    writeBin(as.integer(0L), con, size = 4, endian = "little")
    writeBin(as.integer(0L), con, size = 4, endian = "little")
    writeBin(0, con, endian = "little")
    writeBin(0, con, endian = "little")
    writeBin(as.vector(H), con, endian = "little")
    writeBin(as.vector(y), con, endian = "little")
    writeBin(as.vector(or$B), con, endian = "little")
    writeBin(as.vector(or$p), con, endian = "little")
  }
}
close(con)
cat("EXT_ORACLE_GEN_DONE\n")
