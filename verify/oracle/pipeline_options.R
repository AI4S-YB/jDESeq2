#!/usr/bin/env Rscript
# End-to-end reference for the command-line options DESeqAnalysis exposes:
# estimateSizeFactors type="iterate", locfunc=mean, user geoMeans and
# controlGenes, vst(nsub) and the frozen rlog contracts (DESeq2 1.34.0 on
# R 4.1.2). Numeric vectors are stored as raw big-endian doubles with
# independent row and column labels; nothing is derived from Java. The option
# files the Java command line consumes are derived from the full matrix once,
# because one Java run handles every comparison with the same files.
# Usage: Rscript pipeline_options.R COUNTS.csv OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, getRversion() == "4.1.2", packageVersion("DESeq2") == "1.34.0",
          Sys.info()[["sysname"]] == "Linux", R.version$arch == "x86_64")
suppressPackageStartupMessages(library(DESeq2))
full <- as.matrix(read.csv(args[1], check.names=FALSE, row.names=1L))
stopifnot(ncol(full) == 12L, nrow(full) > 0L, all(is.finite(full)), all(full >= 0 & full == floor(full)))
storage.mode(full) <- "integer"
comparisons <- list(J15_vs_J21=1:6, T15_vs_T21=7:12, J15_vs_T15=c(1:3,7:9), J21_vs_T21=c(4:6,10:12))
out <- normalizePath(args[2], mustWork=TRUE)
stopifnot(!length(list.files(out, all.files=TRUE, no..=TRUE)))

write_result <- function(stem, matrix) {
    stopifnot(is.matrix(matrix), !is.null(rownames(matrix)), !is.null(colnames(matrix)))
    prefix <- file.path(out, stem)
    writeLines(enc2utf8(rownames(matrix)), paste0(prefix, ".rows"), useBytes=TRUE)
    writeLines(enc2utf8(colnames(matrix)), paste0(prefix, ".cols"), useBytes=TRUE)
    writeBin(as.double(t(matrix)), paste0(prefix, ".bits"), size=8L, endian="big")
}
# The main CSV profile of the port writes the outlier flag as %in% TRUE
# (gen_reference.R), so the reference applies the same rule.
# A setting that R refuses: the port must refuse it with the same message.
write_error <- function(stem, condition) writeLines(conditionMessage(condition), file.path(out, paste0(stem, ".error")), useBytes=TRUE)
try_setting <- function(stem, code) {
    tryCatch(code(), error=function(e) { write_error(stem, e); NULL })
}
named <- function(x, rows, cols) { matrix(x, nrow=length(rows), dimnames=list(rows, cols)) }

# The option files: a geometric mean per gene over the full matrix, every
# third gene as control genes, and the intercept of a full-matrix fit.
genes <- rownames(full)
control <- which(seq_len(nrow(full)) %% 3L == 1L)
geo <- exp(rowMeans(log(full + 0.5)))
full_dds <- DESeqDataSetFromMatrix(full, data.frame(row.names=colnames(full)), ~1)
full_dds <- estimateSizeFactors(full_dds)
icpt <- log2(rowMeans(counts(full_dds, normalized=TRUE)) + .5)
writeLines(format(geo, digits=17), file.path(out, "geoMeans.txt"), useBytes=TRUE)
writeLines(genes[control], file.path(out, "controlGenes.txt"), useBytes=TRUE)
writeLines(format(icpt, digits=17), file.path(out, "rlogIntercept.txt"), useBytes=TRUE)

for (name in names(comparisons)) {
    k <- full[, comparisons[[name]], drop=FALSE]
    condition <- factor(rep(c("A", "B"), each=3L), levels=c("A", "B"))
    samples <- colnames(k)
    make_dds <- function() DESeqDataSetFromMatrix(k, data.frame(condition=condition, row.names=samples), ~condition)
    estimate <- list(
        iterate=function(dds) estimateSizeFactors(dds, type="iterate"),
        mean=function(dds) estimateSizeFactors(dds, locfunc=mean),
        geo=function(dds) estimateSizeFactors(dds, geoMeans=geo),
        ctrl=function(dds) estimateSizeFactors(dds, controlGenes=control))
    for (setting in names(estimate)) {
        stem <- paste0(name, "-", setting)
        try_setting(stem, function() {
            dds <- estimate[[setting]](make_dds())
            write_result(paste0(stem, "-sizeFactors"), named(sizeFactors(dds), samples, "sizeFactors"))
            dds <- DESeq(dds, quiet=TRUE)
            disp <- cbind(dispGeneEst=mcols(dds)$dispGeneEst, dispFit=mcols(dds)$dispFit,
                          dispMAP=mcols(dds)$dispMAP, dispOutlier=as.numeric(mcols(dds)$dispOutlier %in% TRUE))
            rownames(disp) <- rownames(k)
            write_result(paste0(stem, "-dispersions"), disp)
            r <- results(dds)
            res <- cbind(baseMean=r$baseMean, log2FoldChange=r$log2FoldChange, lfcSE=r$lfcSE,
                         stat=r$stat, pvalue=r$pvalue, padj=r$padj)
            rownames(res) <- rownames(k)
            write_result(paste0(stem, "-results"), res)
        })
    }

    # transforms on the standard ratio-factor fit
    dds <- DESeq(make_dds(), quiet=TRUE)
    transforms <- list(
        vst_fast=function() assay(vst(dds)),
        vst_nsub=function() assay(vst(dds, nsub=200)),
        vst_unblind=function() assay(vst(dds, blind=FALSE)),
        rlog_reuse=function() assay(rlog(dds, blind=FALSE)),
        rlog_frozen=function() assay(rlog(dds, blind=FALSE, intercept=icpt)),
        rlog_prior=function() assay(rlog(dds, blind=FALSE, betaPriorVar=0.25)))
    for (setting in names(transforms)) {
        stem <- paste0(name, "-", setting)
        try_setting(stem, function() write_result(stem, transforms[[setting]]()))
    }
}
print(sessionInfo())
cat("PIPELINE OPTIONS REFERENCE COMPLETE\n")
