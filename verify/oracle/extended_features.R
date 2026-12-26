#!/usr/bin/env Rscript
# Frozen 12-sample comparison reference. Store numeric vectors as raw doubles,
# with independent row and column labels; never derive expected data from Java.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, getRversion() == "4.1.2", packageVersion("DESeq2") == "1.34.0",
          packageVersion("apeglm") == "1.16.0", packageVersion("ashr") == "2.2.63",
          packageVersion("mixsqp") == "0.3.54", packageVersion("RcppNumerical") == "0.7-0")
suppressPackageStartupMessages(library(DESeq2))
set.seed(4121341)
full <- as.matrix(read.csv(args[1], check.names=FALSE, row.names=1L))
stopifnot(ncol(full) == 12L, nrow(full) > 0L, all(is.finite(full)), all(full >= 0 & full == floor(full)))
storage.mode(full) <- "integer"
comparisons <- list(J15_vs_J21=1:6, T15_vs_T21=7:12, J15_vs_T15=c(1:3,7:9), J21_vs_T21=c(4:6,10:12))
out <- normalizePath(args[2], mustWork=TRUE)
stopifnot(!length(list.files(out, all.files=TRUE, no..=TRUE)))
write_result <- function(feature, matrix) {
    stopifnot(is.matrix(matrix), nrow(matrix) > 0L, !is.null(rownames(matrix)), !is.null(colnames(matrix)))
    prefix <- file.path(out, paste0(name, "-", feature))
    writeLines(enc2utf8(rownames(matrix)), paste0(prefix, ".rows"), useBytes=TRUE)
    writeLines(enc2utf8(colnames(matrix)), paste0(prefix, ".cols"), useBytes=TRUE)
    writeBin(as.double(t(matrix)), paste0(prefix, ".bits"), size=8L, endian="big")
}
for (name in names(comparisons)) {
    k <- full[,comparisons[[name]],drop=FALSE]
    condition <- factor(rep(c("A", "B"), each=3L), levels=c("A", "B"))
    dds <- DESeqDataSetFromMatrix(k, data.frame(condition=condition, row.names=colnames(k)), ~condition)
    dds <- estimateSizeFactors(dds)
    write_result("poscounts", matrix(estimateSizeFactorsForMatrix(k, type="poscounts"), ncol=1L,
                                    dimnames=list(colnames(k), "sizeFactors")))
    write_result("rlog", assay(rlog(dds, blind=TRUE)))
    dds <- DESeq(dds, quiet=TRUE)
    write_result("vst", assay(varianceStabilizingTransformation(dds, blind=FALSE)))
    write_result("fpm", fpm(dds))
    write_result("normTransform", assay(normTransform(dds)))
    for (type in c("apeglm", "normal", "ashr")) {
        result <- lfcShrink(dds, coef=2L, type=type, quiet=TRUE)
        # Keep the original DESeq2 vectors, including all-zero rows and the
        # distinct signaling/quiet NA_real_ words. No filtering or NA repair.
        stopifnot(identical(rownames(result), rownames(k)),
                  all(c("log2FoldChange", "lfcSE") %in% names(result)),
                  is.double(result$log2FoldChange), is.double(result$lfcSE))
        m <- cbind(lfcShrink=result$log2FoldChange, lfcSEShrink=result$lfcSE)
        rownames(m) <- rownames(result)
        stopifnot(identical(colnames(m), c("lfcShrink", "lfcSEShrink")))
        write_result(type, m)
    }
}
print(sessionInfo())
cat("EXTENDED REFERENCE COMPLETE cases=4 features=8\n")
