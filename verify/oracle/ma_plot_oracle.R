#!/usr/bin/env Rscript
# Standalone DESeqResults plots: no Java tables, fitted coefficients or PDFs
# participate in the reference. Run through run_ma_plot_check.sh with a fixed
# clock for R 4.1.2's devPS.c PDF_startfile.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, getRversion() == "4.1.2",
          packageVersion("DESeq2") == "1.34.0", packageVersion("geneplotter") == "1.72.0",
          extSoftVersion()[["zlib"]] == "1.2.11", Sys.getenv("TZ") == "UTC")
suppressPackageStartupMessages(library(DESeq2))
out <- normalizePath(args[[1]], mustWork = TRUE)
stopifnot(!length(list.files(out, all.files = TRUE, no.. = TRUE)))

emit <- function(label, name, means, lfc, padj) {
    stopifnot(length(means) == length(lfc), length(lfc) == length(padj), length(lfc) > 0L)
    res <- DESeqResults(DataFrame(baseMean = as.double(means), log2FoldChange = as.double(lfc),
                                  padj = as.double(padj)))
    path <- file.path(out, paste0(label, ".pdf"))
    pdf(path)
    # Keep the original call's argument nesting: ylim is an argument to paste0.
    plotMA(res, main = paste0(name, "_MAplot", ylim = c(-10, 10)))
    dev.off()
    con <- file(file.path(out, paste0(label, ".bits")), "wb")
    on.exit(close(con))
    bytes <- charToRaw(enc2utf8(name))
    writeBin(as.integer(c(length(bytes), length(lfc))), con, endian = "big")
    writeBin(bytes, con)
    writeBin(as.double(c(means, lfc, padj)), con, size = 8L, endian = "big")
    cat(label, length(lfc), file.info(path)$size, "bytes\n")
}

emit("mixed", "A_vs_B", c(0, 2, 5, 7, 120, 2500), c(1, -2, 0, 0.5, 1, 2),
     c(NA, 0.1, 0.099, NA, 0.9, 0))
emit("flat", "C_vs_T", rep(10, 4), rep(0, 4), c(0.1, 0.09, NA, 0.8))
emit("tiny", "J15_vs_T15", c(0x1.fc959d25b4841p+1, 5, 7, 20, 0x1.6c0d36fb88dfcp+5),
     c(-1e-6, 0, 0.01e-6, 2e-6, 3e-6), rep(1, 5))
emit("narrow", "J21_vs_T21", c(8011, 8222, 8344, 8477), c(-3, -1, 0, 2.5), c(0, 1, 0, 1))
emit("symbols", "T(1)_vs_AV", c(1:250), c(-30, 30, rep(c(-1, 1), 124)), rep(c(0.01, NA), 125))
emit("wide", "growth_vs_WA", 10^seq(-8, 12, length.out = 257),
     c(rep(c(1, -1), 127), -7, 0, 10), rep(0.1, 257))
emit("missing", "Case_vs_Control", c(0.05, 0.1, 1, 6, 8, 10, 52),
     c(0.1, NA, -0.1, 0, -1, 1, NA), c(0, 0.9, 1, 0.1, 0, NA, NA))
emit("nonlatin", "苹果_vs_KID", 1:7, c(0, -2, 2, -1, 1, -0.2, 0.2), seq(0, 0.6, 0.1))
