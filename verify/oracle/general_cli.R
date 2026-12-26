#!/usr/bin/env Rscript
# DESeq() + results() reference for org.deseq2.GeneralDesignCLI on a locked
# 12-sample corpus matrix (DESeq2 1.34.0, R 4.1.2): the sample table and the
# normalization-factor and weight files the Java command line consumes are
# written here, and every result vector is stored as raw big-endian doubles.
# Usage: Rscript general_cli.R COUNTS.csv OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, getRversion() == "4.1.2", packageVersion("DESeq2") == "1.34.0",
          Sys.info()[["sysname"]] == "Linux", R.version$arch == "x86_64")
suppressPackageStartupMessages(library(DESeq2))
set.seed(715)
full <- as.matrix(read.csv(args[1], check.names = FALSE, row.names = 1L))
stopifnot(ncol(full) == 12L, nrow(full) > 0L, all(is.finite(full)), all(full >= 0 & full == floor(full)))
storage.mode(full) <- "integer"
out <- normalizePath(args[2], mustWork = TRUE)
stopifnot(!length(list.files(out, all.files = TRUE, no.. = TRUE)))
samples <- colnames(full)
stage <- ifelse(grepl("15", samples), "early", "late")
genotype <- ifelse(grepl("^J", samples), "J", "T")
# a copy of stage and a factor that never combines T with v2: both make
# the design matrix singular, which R must refuse and so must the port
batch <- ifelse(stage == "early", "b1", "b2")
vial <- ifelse(genotype == "J", "v2", "v1")
# a three-level factor (the replicate number): contrasts that avoid the
# reference level need one
line <- paste0("L", sub(".*_", "", samples))
dose <- seq_len(12L) / 10
writeLines(c("sample,stage,genotype,dose,batch,vial,line",
             sprintf("%s,%s,%s,%s,%s,%s,%s", samples, stage, genotype, formatC(dose, digits = 17, format = "g"), batch, vial, line)),
           file.path(out, "sample_info.csv"))

genes <- rownames(full)
write_matrix <- function(m, file) {
  cells <- formatC(m, digits = 17, format = "g")
  dim(cells) <- dim(m)
  dimnames(cells) <- dimnames(m)
  write.table(data.frame(gene = rownames(m), cells, check.names = FALSE), file.path(out, file),
              quote = FALSE, sep = ",", row.names = FALSE)
}
nf <- matrix(runif(nrow(full) * 12L, 0.5, 1.5), nrow(full), 12L, dimnames = list(genes, samples))
nf <- nf / exp(rowMeans(log(nf)))
write_matrix(nf, "norm_matrix.csv")
w <- matrix(1, nrow(full), 12L, dimnames = list(genes, samples))
# zero weight on sample 5 only where two other samples carry counts, so the
# weighted base mean never vanishes (R 1.34.0 crashes on that input)
eligible <- which(rowSums(full[, -5, drop = FALSE] > 0L) >= 2L)
touched <- eligible[seq(1L, length(eligible), by = 3L)]
w[touched, 5] <- 0
w[touched, 7] <- 0.5
write_matrix(w, "weights.csv")
# given size factors (sizeFactors(dds) <- sf): 17 digits round-trip exactly
sf <- setNames(exp(sin(seq_len(12L)) / 4), samples)
writeLines(sprintf("%s,%s", samples, formatC(sf, digits = 17, format = "g")), file.path(out, "size_factors.csv"))

write_result <- function(stem, matrix) {
  prefix <- file.path(out, stem)
  writeLines(enc2utf8(rownames(matrix)), paste0(prefix, ".rows"), useBytes = TRUE)
  writeLines(enc2utf8(colnames(matrix)), paste0(prefix, ".cols"), useBytes = TRUE)
  writeBin(as.double(t(matrix)), paste0(prefix, ".bits"), size = 8L, endian = "big")
}
write_error <- function(stem, condition) writeLines(conditionMessage(condition), file.path(out, paste0(stem, ".error")), useBytes = TRUE)
named <- function(x, rows, cols) { matrix(x, nrow = length(rows), dimnames = list(rows, cols)) }

cases <- list(
  list(id = "additive", formula = ~stage + genotype),
  list(id = "interaction_coef", formula = ~stage * genotype, name = "stagelate.genotypeT"),
  list(id = "interaction_contrast", formula = ~stage * genotype, contrast = c(0, 1, 1, 1)),
  list(id = "nointercept", formula = ~0 + stage + genotype),
  list(id = "nf_weights", formula = ~stage + genotype, nf = TRUE, weights = TRUE),
  list(id = "lrt", formula = ~stage * genotype, reduced = ~stage),
  list(id = "twogroup", formula = ~stage),
  list(id = "covariate", formula = ~dose + stage),
  list(id = "threshold", formula = ~stage, lfcThreshold = 0.5, altHypothesis = "greater"),
  list(id = "weights_threshold", formula = ~stage, weights = TRUE, lfcThreshold = 0.5),
  list(id = "poscounts", formula = ~stage + genotype, sfType = "poscounts"),
  list(id = "rank_linear", formula = ~stage + genotype + batch),
  list(id = "rank_zero", formula = ~genotype * vial),
  # character contrasts through cleanContrast: a stored coefficient, its
  # sign flipped, a +1/-1 contrast avoiding the reference level, and the two
  # no-intercept rules (the first variable builds a contrast, any other
  # pulls its varLevel coefficient)
  list(id = "charcontrast_base", formula = ~stage + genotype, contrast = c("stage", "late", "early")),
  list(id = "charcontrast_swap", formula = ~stage + genotype, contrast = c("stage", "early", "late")),
  list(id = "charcontrast_nobase", formula = ~line + stage, contrast = c("line", "L3", "L2")),
  list(id = "nointercept_first", formula = ~0 + stage + genotype, contrast = c("stage", "late", "early")),
  list(id = "nointercept_swap", formula = ~0 + stage + genotype, contrast = c("genotype", "J", "T")),
  list(id = "lrt_contrast", formula = ~stage * genotype, reduced = ~stage, contrast = c("stage", "early", "late")),
  list(id = "lrt_contrast_nobase", formula = ~line + stage, reduced = ~line, contrast = c("line", "L3", "L2")),
  list(id = "lrt_threshold", formula = ~stage * genotype, reduced = ~stage, lfcThreshold = 0.5),
  list(id = "contrast_samelevel", formula = ~stage, contrast = c("stage", "late", "late")),
  list(id = "contrast_badlevel", formula = ~stage + genotype, contrast = c("stage", "late", "nope")),
  list(id = "nointercept_badlevel", formula = ~0 + stage + genotype, contrast = c("stage", "late", "nope")),
  list(id = "contrast_allzero", formula = ~stage, contrast = c(0, 0)),
  # the remaining results() and DESeq() arguments of the command line
  list(id = "fitlocal", formula = ~stage + genotype, fitType = "local"),
  list(id = "fitmean", formula = ~stage + genotype, fitType = "mean"),
  list(id = "cooks_inf", formula = ~stage + genotype, cooksCutoff = Inf),
  list(id = "nofilter", formula = ~stage + genotype, independentFiltering = FALSE),
  list(id = "alpha05", formula = ~stage + genotype, alpha = 0.5),
  list(id = "given_sf", formula = ~stage + genotype, sf = TRUE),
  list(id = "useT_contrast", formula = ~stage * genotype, contrast = c(0, 1, 1, 1), useT = TRUE),
  list(id = "refit", formula = ~stage + genotype, minReplicatesForReplace = 3),
  list(id = "lrt_refit", formula = ~stage * genotype, reduced = ~stage, minReplicatesForReplace = 3),
  # list contrasts: a single numerator, both sides with other listValues, a
  # length-1 list, and the overlap / unknown-name refusals
  list(id = "listcontrast", formula = ~stage * genotype,
       contrast = list("stagelate.genotypeT", "stage_late_vs_early")),
  list(id = "listcontrast_values", formula = ~stage * genotype,
       contrast = list(c("stage_late_vs_early", "genotype_T_vs_J"), "stagelate.genotypeT"), listValues = c(1.5, -1)),
  list(id = "listcontrast_numerator", formula = ~stage * genotype, contrast = list("Intercept")),
  list(id = "listcontrast_overlap", formula = ~stage * genotype, contrast = list("Intercept", "Intercept")),
  list(id = "listcontrast_unknown", formula = ~stage * genotype, contrast = list("nope", "Intercept")))
coldata <- data.frame(stage = stage, genotype = genotype, dose = dose, batch = batch, vial = vial, line = line,
                      row.names = samples)
for (case in cases) {
  stem <- case$id
  tryCatch({
    dds <- DESeqDataSetFromMatrix(full, coldata, case$formula)
    if (isTRUE(case$nf)) normalizationFactors(dds) <- nf
    if (isTRUE(case$weights)) assays(dds)[["weights"]] <- w
    if (isTRUE(case$sf)) sizeFactors(dds) <- sf
    # only the non-default arguments: NULL would not fall back to the defaults
    deseq_args <- list(quiet = TRUE)
    if (!is.null(case$fitType)) deseq_args$fitType <- case$fitType
    if (isTRUE(case$useT)) deseq_args$useT <- TRUE
    if (!is.null(case$minReplicatesForReplace)) {
      deseq_args$minReplicatesForReplace <- case$minReplicatesForReplace
    }
    if (!is.null(case$reduced)) {
      dds <- do.call(DESeq, c(list(object = dds, test = "LRT", reduced = case$reduced), deseq_args))
    } else if (!is.null(case$sfType)) {
      dds <- do.call(DESeq, c(list(object = dds, sfType = case$sfType), deseq_args))
    } else {
      dds <- do.call(DESeq, c(list(object = dds), deseq_args))
    }
    results_args <- list(cooksCutoff = case$cooksCutoff, independentFiltering = case$independentFiltering,
                         alpha = case$alpha, listValues = case$listValues)
    results_args <- results_args[!vapply(results_args, is.null, logical(1))]
    if (!is.null(case$name)) {
      res <- do.call(results, c(list(object = dds, name = case$name), results_args))
    } else if (!is.null(case$contrast)) {
      res <- do.call(results, c(list(object = dds, contrast = case$contrast), results_args))
    } else if (!is.null(case$lfcThreshold)) {
      res <- do.call(results, c(list(object = dds, lfcThreshold = case$lfcThreshold,
                                     altHypothesis = case$altHypothesis), results_args))
    } else {
      res <- do.call(results, c(list(object = dds), results_args))
    }
    if (!is.null(sizeFactors(dds))) {
      write_result(paste0(stem, "-sizeFactors"), named(sizeFactors(dds), samples, "sizeFactors"))
    }
    disp <- cbind(dispGeneEst = mcols(dds)$dispGeneEst, dispFit = mcols(dds)$dispFit,
                  dispMAP = mcols(dds)$dispMAP, dispOutlier = as.numeric(mcols(dds)$dispOutlier %in% TRUE))
    rownames(disp) <- genes
    write_result(paste0(stem, "-dispersions"), disp)
    tab <- cbind(baseMean = res$baseMean, log2FoldChange = res$log2FoldChange, lfcSE = res$lfcSE,
                 stat = res$stat, pvalue = res$pvalue, padj = res$padj)
    rownames(tab) <- genes
    write_result(paste0(stem, "-results"), tab)
  }, error = function(e) write_error(stem, e))
}
print(sessionInfo())
cat("GENERAL CLI REFERENCE COMPLETE\n")
