#!/usr/bin/env Rscript
# Emit the effective runtime profile of the process that loads DESeq2.
# replay_core_reference.py compares this probe against the frozen profile.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
suppressPackageStartupMessages(library(DESeq2))
sinfo <- sessionInfo()

mapped <- readLines("/proc/self/maps", warn = FALSE)
mapped <- unique(sub("^[^/]*", "", mapped[grepl("/", mapped, fixed = TRUE)]))
loaded <- function(name) {
  paths <- mapped[basename(mapped) == name]
  if (length(paths) != 1L) stop("Expected exactly one mapped library: ", name)
  paths
}

packages <- c("DESeq2", "Rcpp", "RcppArmadillo", "Matrix", "locfit", "BiocParallel",
              "genefilter", "S4Vectors", "SummarizedExperiment", "matrixStats")
versions <- vapply(packages, function(p) as.character(packageVersion(p)), character(1))
settings <- c(R = R.version.string, platform = R.version$platform, os = sinfo$running,
              longdouble_digits = .Machine$longdouble.digits,
              longdouble_size = .Machine$sizeof.longdouble,
              rng = paste(RNGkind(), collapse = ","), locale = Sys.getlocale(),
              timezone = Sys.getenv("TZ"))
binaries <- c(R = file.path(R.home("bin"), "exec/R"), libR = loaded("libR.so"),
              libc = loaded("libc.so.6"), libm = loaded("libm.so.6"),
              BLAS = sinfo$BLAS, LAPACK = sinfo$LAPACK,
              DESeq2 = getLoadedDLLs()[["DESeq2"]][["path"]],
              locfit = getLoadedDLLs()[["locfit"]][["path"]],
              Rcpp = getLoadedDLLs()[["Rcpp"]][["path"]])
stopifnot(all(file.exists(binaries)))
binaries <- setNames(normalizePath(binaries, mustWork = TRUE), names(binaries))
writeLines(c(paste("setting", names(settings), settings, sep = "\t"),
             paste("package", names(versions), versions, sep = "\t"),
             paste("binary", names(binaries), binaries, sep = "\t")),
           file.path(args[[1]], "r-profile.tsv"), useBytes = TRUE)
writeLines(c(capture.output(sinfo), "", capture.output(print(.Machine))),
           file.path(args[[1]], "r-session.txt"), useBytes = TRUE)
