# Generate the oracle corpus for the mixsqp SQP direction step.
# Usage: Rscript gen_dgelsd_oracle.R <cppfile> <outdir>
args <- commandArgs(trailingOnly = TRUE)
cppfile <- args[1]; outdir <- args[2]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
suppressMessages(Rcpp::sourceCpp(cppfile))

sizes <- c(12, 16, 20, 24, 25, 26, 30, 33, 40, 47, 50, 55, 61, 63, 64, 65, 66, 70, 77, 80)
# family codes:
# 1 spd-fast-ok   (rcond(B) ~1e-8:  sympd path taken)
# 2 spd-hard      (spectrum to 1e-36: borderline chol/pocon; may reach dgelsd)
# 3 asym-fast     (guess_sympd false, rcond ~1e-8: LU path)
# 4 asym-hard     (guess_sympd false, spectrum to 1e-36: may reach dgelsd)
# 5 psd-rankdef   (chol fails, shift escalation, fast path on B+shift*I)
# 6 LL'-extreme   (spd by construction, spectrum to ~1e-56: dgelsd when chol holds)
# 7 LL'-extreme-asym (like 6 but guess_sympd false)
fams <- c(1, 2, 3, 4, 5, 6, 7)

randUnitQ <- function(n, k, seed) {
  set.seed(seed)
  M <- matrix(rnorm(n * k), n, k)
  qr.Q(qr(M, complete = FALSE))
}

report <- data.frame()
con <- file(file.path(outdir, "oracle_cases.bin"), open = "wb")
writeBin(as.integer(length(sizes) * length(fams)), con, size = 4, endian = "little")
idx <- 0
for (n in sizes) {
  for (fam in fams) {
    idx <- idx + 1
    seed <- 20251215 + idx * 7919
    set.seed(seed)
    y <- abs(rnorm(n)) + 0.05                      # rhs handed to solve() as -y
    if (fam == 5) {
      k <- max(1, floor(n / 2))
      Q1 <- randUnitQ(n, k, seed + 1)
      w <- 10^(seq(0, log10(1e3), length.out = k))
      B <- tcrossprod(Q1 %*% (w * t(Q1)))
    } else if (fam %in% c(6, 7)) {
      d <- 10^(seq(0, -1.2 * (n - 1), length.out = n))
      Lm <- matrix(0, n, n)
      diag(Lm) <- d
      Lm[lower.tri(Lm)] <- 1e-20
      B0 <- Lm %*% t(Lm)
      B <- (B0 + t(B0)) / 2
    } else {
      Q <- randUnitQ(n, n, seed + 1)
      if (fam %in% c(1, 3)) {
        lo <- -8
        w <- 10^(seq(0, lo, length.out = n))
      } else {
        w <- 10^(seq(0, -36, length.out = n))
      }
      B <- tcrossprod(Q %*% (w * t(Q)))
      if (fam == 3 || fam == 4) {
        Bi <- B
        Bi[upper.tri(Bi)] <- Bi[upper.tri(Bi)] * (1 + 1e-9)
        B <- Bi
      }
    }
    H <- B
    or <- mixsqp_direction(H, y, 10.0)
    cl <- classify(or$B)
    writeBin(as.integer(n), con, size = 4, endian = "little")
    writeBin(as.integer(fam), con, size = 4, endian = "little")
    writeBin(or$shift, con, endian = "little")
    writeBin(as.integer(cl$path), con, size = 4, endian = "little")
    writeBin(as.integer(cl$guess_sympd), con, size = 4, endian = "little")
    writeBin(as.integer(cl$potrf_info), con, size = 4, endian = "little")
    writeBin(as.integer(cl$getrf_info), con, size = 4, endian = "little")
    writeBin(as.double(cl$pocon_rcond), con, endian = "little")
    writeBin(as.double(cl$gecon_rcond), con, endian = "little")
    writeBin(as.vector(H), con, endian = "little")       # col-major n*n
    writeBin(as.vector(y), con, endian = "little")       # n
    writeBin(as.vector(or$B), con, endian = "little")    # final B (col-major)
    writeBin(as.vector(or$p), con, endian = "little")    # solution
    report <- rbind(report, data.frame(
      case = idx, n = n, family = fam, shift = or$shift, path = cl$path,
      guess_sympd = cl$guess_sympd, potrf_info = cl$potrf_info,
      pocon_rcond = cl$pocon_rcond, getrf_info = cl$getrf_info,
      gecon_rcond = cl$gecon_rcond))
  }
}
close(con)
write.table(report, file.path(outdir, "oracle_report.txt"),
            row.names = FALSE, quote = FALSE, sep = "\t")
cat("cases:", idx, "\n")
print(table(report$path, report$family))
cat("path names: 0=dpotrf/dpotrs 1=dgetrf/dgetrs 2=dgelsd 10/11/12=band/triu/tril\n")
cat("shifts>0 (chol failed at a=0):", sum(report$shift > 0), "\n")
cat("ORACLE_GEN_DONE\n")
