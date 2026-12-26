#!/usr/bin/env Rscript
# Independent apple107 oracle. No Java files, cached fit or frozen output tables.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, getRversion() == "4.1.2", packageVersion("DESeq2") == "1.34.0",
          packageVersion("apeglm") == "1.16.0", packageVersion("ashr") == "2.2.63",
          packageVersion("mixsqp") == "0.3.54", packageVersion("RcppNumerical") == "0.7-0")
suppressPackageStartupMessages(library(DESeq2))
options(warn = 1)
set.seed(4121341)
k <- as.matrix(read.csv(args[1], check.names = FALSE, row.names = 1L))
si <- read.csv(args[2], colClasses = "character", check.names = FALSE)
out <- normalizePath(args[3], mustWork = TRUE)
stopifnot(!length(list.files(out, all.files = TRUE, no.. = TRUE)),
          identical(names(si), c("sample", "group")), identical(si$sample, colnames(k)),
          identical(si$group, rep(c("BLO", "KID"), each = 3L)), !anyDuplicated(si$sample),
          nrow(k) > 0L, all(is.finite(k)), all(k >= 0 & k == floor(k)))
storage.mode(k) <- "integer"
cat("apple107 KID_vs_BLO genes=", nrow(k), " all-zero=", sum(rowSums(k) == 0),
    " samples=", paste(si$sample, collapse = ","), "\n", sep = "")

# Fail each feature independently so a native error (e.g. in a sparse fit)
# cannot hide later results. No retry with a different estimator or subset.
failed <- character()
emit <- function(feature, value) {
    prefix <- file.path(out, paste0("KID_vs_BLO-", feature))
    cat("BEGIN", feature, "\n")
    tryCatch({
        x <- force(value)
        keys <- if (feature == "poscounts") colnames(k) else rownames(k)
        stopifnot(is.matrix(x), is.double(x), identical(rownames(x), keys),
                  ncol(x) > 0L, !is.null(colnames(x)), !anyDuplicated(colnames(x)))
        writeLines(enc2utf8(keys), paste0(prefix, ".rows"), useBytes = TRUE)
        writeLines(enc2utf8(colnames(x)), paste0(prefix, ".cols"), useBytes = TRUE)
        writeBin(as.double(t(x)), paste0(prefix, ".bits"), size = 8L, endian = "big")
        cat("DONE", feature, "values", length(x), "NA", sum(is.na(x) & !is.nan(x)),
            "NaN", sum(is.nan(x)), "\n")
        TRUE
    }, error = function(e) {
        failed <<- c(failed, feature)
        evidence <- c(paste("R ERROR", feature, class(e)[1]), deparse(conditionCall(e)), conditionMessage(e))
        writeLines(evidence, paste0(prefix, ".error"))
        message(paste(evidence, collapse = "\n"))
        FALSE
    })
}

condition <- factor(si$group, levels = c("BLO", "KID"))
dds <- DESeqDataSetFromMatrix(k, data.frame(condition, row.names = si$sample), ~condition)
invisible(emit("poscounts", {
    sf <- estimateSizeFactorsForMatrix(k, type = "poscounts")
    stopifnot(identical(names(sf), si$sample))
    cbind(sizeFactors = sf)
}))
dds <- estimateSizeFactors(dds)
invisible(emit("rlog", assay(rlog(dds, blind = TRUE))))
dds <- DESeq(dds, quiet = TRUE)
stopifnot(identical(resultsNames(dds)[2], "condition_KID_vs_BLO"))
invisible(emit("vst", assay(varianceStabilizingTransformation(dds, blind = FALSE))))
invisible(emit("fpm", fpm(dds)))
invisible(emit("normTransform", assay(normTransform(dds))))

# Keep the complete plot-data schemas, including all-zero genes. R plotMA
# has returnData; plotDispEsts has no such option and subsets for drawing.
# Export its original mcols (dispMAP is not the outlier-replaced dispersion).
invisible(emit("plotMA", {
    res <- results(dds, contrast = c("condition", "KID", "BLO"))
    ma <- plotMA(res, alpha = 0.1, returnData = TRUE)
    stopifnot(identical(rownames(res), rownames(k)), is.logical(ma$isDE),
              identical(ma$mean, res$baseMean), identical(ma$lfc, res$log2FoldChange))
    x <- cbind(baseMean = ma$mean, log2FoldChange = ma$lfc, lfcSE = res$lfcSE,
               stat = res$stat, pvalue = res$pvalue, padj = res$padj,
               `significant(alpha=0.1)` = ma$isDE)
    rownames(x) <- rownames(res)
    x
}))
invisible(emit("plotDispEsts", {
    pdf(NULL)
    tryCatch(plotDispEsts(dds), finally = dev.off())
    mc <- mcols(dds)
    stopifnot(is.logical(mc$dispOutlier))
    x <- cbind(baseMean = mc$baseMean, dispGeneEst = mc$dispGeneEst, dispFit = mc$dispFit,
               dispMAP = mc$dispMAP, dispOutlier = mc$dispOutlier)
    rownames(x) <- rownames(dds)
    x
}))

for (method in c("apeglm", "normal", "ashr")) {
    ok <- emit(method, {
        shr <- lfcShrink(dds, coef = 2L, type = method, quiet = TRUE)
        stopifnot(is.double(shr$log2FoldChange), is.double(shr$lfcSE))
        x <- cbind(lfcShrink = shr$log2FoldChange, lfcSEShrink = shr$lfcSE)
        rownames(x) <- rownames(shr)
        x
    })
    if (ok && method == "normal") {
        # lfcShrink itself retains the original test. For Java's additional
        # *diagnostics*, use the raw Wald columns of the same R prior refit,
        # not the unshrunken test or a p-value masked by results().
        emit("normalDiagnostics", {
            refit <- nbinomWaldTest(dds, betaPrior = TRUE, modelMatrixType = "standard",
                                    betaPriorVar = priorInfo(shr)$betaPriorVar, quiet = TRUE)
            fit <- mcols(refit)
            coef <- resultsNames(dds)[2]
            stopifnot(identical(fit[[coef]], shr$log2FoldChange),
                      identical(fit[[paste0("SE_", coef)]], shr$lfcSE))
            x <- cbind(statShrink = fit[[paste0("WaldStatistic_", coef)]],
                       pvalueShrink = fit[[paste0("WaldPvalue_", coef)]])
            rownames(x) <- rownames(refit)
            x
        })
    }
}
print(sessionInfo())
if (length(failed)) quit(status = 1L)
cat("APPLE REFERENCE COMPLETE\n")
