#!/usr/bin/env Rscript
# R 4.1.2 qf(.99, 2, d), as used by the two-group Cook's filter/refit.
# For d > 400000, qf.c uses qchisq(.99,2)/2 independently of d.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L, !file.exists(args[[1]]), getRversion()=="4.1.2",
          packageVersion("DESeq2")=="1.34.0",
          system("getconf GNU_LIBC_VERSION", intern=TRUE)=="glibc 2.35")
d <- c(seq_len(400001L), .Machine$integer.max)
x <- qf(.99, 2, d)
stopifnot(length(x)==400002L, all(is.finite(x)), all(x>0),
          identical(x[400001L], x[400002L]), identical(x[400001L], qchisq(.99,2)/2))
con <- file(args[[1]], "wb")
writeBin(charToRaw("CF01"), con)
writeBin(as.integer(length(d)), con, size=4L, endian="big")
writeBin(as.double(x), con, size=8L, endian="big")
close(con)
cat(sprintf("COOK_CUTOFF_R cases=%d finite_beta_cases=%d two_chisq_limit_controls=2\n", length(d), 400000L))
