#!/usr/bin/env Rscript
# Capture what the unmodified original workflow passes to write.table().
# Processing stays in a separate run: the file gate checks that enabling
# these observations changed neither the R nor the Java output files.
args <- commandArgs(TRUE)
stopifnot(length(args) == 5L, getRversion() == "4.1.2",
          requireNamespace("BiocManager", quietly = TRUE),
          as.character(packageVersion("DESeq2")) == "1.34.0",
          as.character(packageVersion("apeglm")) == "1.16.0",
          as.character(packageVersion("RcppNumerical")) == "0.7.0",
          as.character(packageVersion("RcppEigen")) == "0.3.3.9.1")
script <- normalizePath(Sys.getenv("DESEQ2_ORIGINAL_R"), mustWork = TRUE)
bitsDir <- normalizePath(Sys.getenv("DESEQ2_ORIGINAL_BITS"), mustWork = TRUE)
observed <- new.env(parent = globalenv())
observed$write.table <- function(x, file, ...) {
    stopifnot(is.data.frame(x), identical(names(x), c("gene", "baseMean", "log2FoldChange",
              "lfcSE", "pvalue", "padj")), all(vapply(x[-1], is.double, logical(1))),
              is.character(x[[1]]), !anyNA(x[[1]]), !anyDuplicated(x[[1]]))
    path <- file.path(bitsDir, paste0(basename(file), ".bits"))
    stopifnot(!file.exists(path))
    con <- file(path, "wb")
    on.exit(close(con))
    writeBin(charToRaw("DA01"), con)
    writeBin(as.integer(nrow(x)), con, size = 4L, endian = "big")
    for (id in enc2utf8(x[[1]])) {
        rawId <- charToRaw(id)
        writeBin(as.integer(length(rawId)), con, size = 4L, endian = "big")
        writeBin(rawId, con)
    }
    for (column in x[-1]) writeBin(as.double(column), con, size = 8L, endian = "big")
    utils::write.table(x, file = file, ...)
}
source(script, local = observed)
