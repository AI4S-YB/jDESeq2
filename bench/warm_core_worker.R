#!/usr/bin/env Rscript
# Resident peer of WarmCoreWorker.java. No fitting or file output at preload time.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, getRversion() == '4.1.2', packageVersion('DESeq2') == '1.34.0')
suppressPackageStartupMessages(library(DESeq2))
options(mc.cores=1L)
full <- as.matrix(read.csv(args[1], row.names=1L, check.names=FALSE))
stopifnot(ncol(full) == 12L, all(full >= 0 & full == floor(full)))
storage.mode(full) <- 'integer'
indices <- list(J15_vs_J21=1:6, T15_vs_T21=7:12, J15_vs_T15=c(1:3,7:9), J21_vs_T21=c(4:6,10:12))
matrices <- lapply(indices, function(v) full[,v,drop=FALSE])
fit <- function(k) {
    groups <- substr(colnames(k),1,3)
    meta <- data.frame(condition=factor(groups, levels=unique(groups)), row.names=colnames(k))
    dds <- DESeqDataSetFromMatrix(k, meta, ~condition)
    dds <- DESeq(dds, quiet=TRUE, parallel=FALSE)
    list(dds=dds, res=results(dds, parallel=FALSE))
}
write_result <- function(obj, prefix) {
    fmt <- function(x) formatC(x, format='g', digits=17)
    save <- function(table, suffix) write.csv(table, paste0(prefix, suffix), row.names=FALSE, quote=FALSE, na='')
    dds <- obj$dds
    res <- obj$res
    save(data.frame(gene=rownames(res), baseMean=fmt(res$baseMean), log2FoldChange=fmt(res$log2FoldChange),
                    lfcSE=fmt(res$lfcSE), stat=fmt(res$stat), pvalue=fmt(res$pvalue), padj=fmt(res$padj)), '_results.csv')
    save(data.frame(gene=rownames(dds), dispGeneEst=fmt(mcols(dds)$dispGeneEst), dispFit=fmt(mcols(dds)$dispFit),
                    dispMAP=fmt(mcols(dds)$dispMAP), dispOutlier=ifelse(mcols(dds)$dispOutlier %in% TRUE,'TRUE','FALSE')),
         '_dispersions.csv')
    save(data.frame(sample=names(sizeFactors(dds)), sizeFactors=fmt(sizeFactors(dds))), '_size_factors.csv')
}
input <- file('stdin', 'r')
expect <- function(value) stopifnot(identical(readLines(input, n=1, warn=FALSE), value))
ack <- function(value) { cat(value, '\n', sep=''); flush(stdout()) }
ack(paste('READY', nrow(full)))
for (i in seq_len(as.integer(args[3]))-1L) {
    expect(paste('FIT', i))
    fitted <- lapply(matrices, fit)
    ack(paste('FITTED', i))
    expect(paste('WRITE', i))
    dest <- file.path(args[2], as.character(i))
    stopifnot(dir.create(dest))
    for (key in names(fitted)) write_result(fitted[[key]], file.path(dest,key))
    rm(fitted)
    ack(paste('WRITTEN', i))
}
expect('STOP')
close(input)
ack('EXIT')
