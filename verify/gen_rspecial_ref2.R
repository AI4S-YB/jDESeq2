#!/usr/bin/env Rscript
# args: mode(lg|dg) infile outfile
args <- commandArgs(trailingOnly = TRUE)
xs <- as.numeric(readLines(args[2]))
xs <- xs[!is.na(xs)]
if (args[1] == "lg") {
  writeLines(sprintf("%.17g", lgamma(xs)), args[3])
} else {
  writeLines(sprintf("%.17g", digamma(xs)), args[3])
}
