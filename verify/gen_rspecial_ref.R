#!/usr/bin/env Rscript
# Re-verify RSpecial lgammafn/digamma against R after the stirlerr stub
# replacement: reads the x column of rspecial_java.csv, emits R values in
# the same order (%.17g round-trip exact).
args <- commandArgs(trailingOnly = TRUE)
inp <- args[1]; out_l <- args[2]; out_d <- args[3]
xs <- read.csv(inp, header = FALSE)$V1
writeLines(sprintf("%.17g", lgamma(xs)), out_l)
writeLines(sprintf("%.17g", digamma(xs)), out_d)
cat("RSPECIAL REF", length(xs), "\n")
