#!/usr/bin/env Rscript
# R math primitives used by VST, rlog, and normalized count utilities.
# TM01: big-endian int32 magic/count, then binary64 (x, log2, asinh, sinh) per row.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L, !file.exists(args[1]), getRversion()=="4.1.2",
          Sys.info()[["sysname"]]=="Linux", R.version$arch=="x86_64",
          identical(system("getconf GNU_LIBC_VERSION", intern=TRUE), "glibc 2.35"))
set.seed(412143, kind="Mersenne-Twister")
n <- 1000000L
near <- 1 + runif(100000L, -.05, .05)
powers <- 2^(-1074:1023)
x <- c(0, -0.0, 1, 2, -1, Inf, -Inf, NA_real_, NaN, 2^-1074, .Machine$double.xmax,
       1 - 0x1.5b51p-5, 1 + 0x1.6ab2p-5, 2^-28, 2^28, 0x1.000002p+1, 0x1.000002p+28,
       22, 709, 710, 711, powers, near, runif(100000L, -712, 712))
x <- c(x, 2^runif(n - length(x), -1074, 1023))
stopifnot(length(x) == n)
con <- file(args[1], 'wb')
writeBin(as.integer(c(0x544d3031, n)), con, size=4L, endian='big')
writeBin(as.double(rbind(x, suppressWarnings(log2(x)), asinh(x), sinh(x))), con, size=8L, endian='big')
close(con)
stopifnot(file.size(args[1]) == 8 + 32 * n)
cat('TRANSFORM MATH rows=', length(x), ' R=', as.character(getRversion()),
    ' Linux x86_64 glibc 2.35 seed=412143\n', sep='')
