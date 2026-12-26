#!/usr/bin/env Rscript
# WD01: real nbinomWaldTest + results on locked counts. Supply fixed dispersions
# and size factors to isolate GLM fitting, contrast construction, Cook's distance,
# all four threshold alternatives, degrees of freedom and independent filtering.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]), getRversion() == '4.1.2',
          packageVersion('DESeq2') == '1.34.0')
suppressPackageStartupMessages(library(DESeq2))
out <- file(args[2], 'wb')
ints <- function(v) writeBin(as.integer(v), out, size=4L, endian='big')
doubles <- function(v) writeBin(as.double(v), out, size=8L, endian='big')
label <- function(x) {
    bytes <- charToRaw(enc2utf8(x))
    ints(length(bytes))
    writeBin(bytes, out)
}
writeBin(charToRaw('WD01'), out)
sets <- c('tiny_rand','sparse_peaks','high_count')
fields <- c('baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj')
ngroups <- nvalues <- 0L
for (dataset in sets) {
    full <- as.matrix(read.csv(file.path(args[1], dataset, 'counts.csv'), row.names=1, check.names=FALSE))
    stopifnot(ncol(full) == 12, nrow(full) > 0, all(full >= 0 & full == floor(full)))
    storage.mode(full) <- 'integer'
    for (p in c(2L, 4L)) {
        n <- 3L*p
        k <- full[,seq_len(n)]
        grp <- factor(rep(LETTERS[seq_len(p)], each=3))
        dds <- DESeqDataSetFromMatrix(k, data.frame(grp, row.names=colnames(k)), ~grp)
        sizeFactors(dds) <- seq_len(n)/16 + .75
        dispersions(dds) <- .01 + (seq_len(nrow(k)) %% 14)/10
        contrasts <- if (p == 2) list(NULL, c(0,1), c(0,-1), c(1,-.5), c(-1,.5)) else
            list(NULL, c(0,0,0,1), c(0,1,0,-1), c(0,-1,0,1), c(0,1,-.5,-.5), c(.125,-.5,0,1.5))
        custom <- rep(c(0,.125,.5,2,3,4,12,250,Inf,NA_real_), length.out=nrow(k))
        label(dataset)
        ints(c(p,nrow(k)))
        for (key in rownames(k)) label(key)
        for (mode in 0:3) {
            fit <- switch(mode+1L, nbinomWaldTest(dds,quiet=TRUE),
                          nbinomWaldTest(dds,quiet=TRUE,useT=TRUE),
                          nbinomWaldTest(dds,quiet=TRUE,useT=TRUE,df=2.5),
                          nbinomWaldTest(dds,quiet=TRUE,useT=TRUE,df=custom))
            if (mode == 0) {
                stopifnot(ncol(coef(fit)) == p, identical(rownames(coef(fit)), rownames(k)))
                doubles(t(coef(fit)))
                stopifnot(inherits(try(results(fit, contrast=rep(0,p)), silent=TRUE), 'try-error'),
                          inherits(try(results(fit, altHypothesis='lessAbs'), silent=TRUE), 'try-error'))
            }
            for (j in seq_along(contrasts)) for (alt in c('greaterAbs','lessAbs','greater','less')) {
                for (thr in c(0,.75)) {
                    if (alt == 'lessAbs' && thr == 0) next
                    contrast <- contrasts[[j]]
                    res <- if (is.null(contrast)) {
                        results(fit, name=resultsNames(fit)[p], altHypothesis=alt, lfcThreshold=thr)
                    } else {
                        results(fit, contrast=contrast, altHypothesis=alt, lfcThreshold=thr)
                    }
                    stopifnot(identical(rownames(res), rownames(k)), identical(colnames(res), fields))
                    ints(c(mode, j-1L))
                    label(alt)
                    doubles(thr)
                    doubles(t(as.matrix(res)))
                    ngroups <- ngroups + 1L
                    nvalues <- nvalues + length(fields)*nrow(k)
                }
            }
        }
        cat(dataset, 'coefficients', p, 'rows', nrow(k), 'contrasts', length(contrasts), '\n')
    }
}
close(out)
stopifnot(ngroups == 924L, nvalues == 351120L)
cat('WD01 groups', ngroups, 'result values', nvalues, '\n')
