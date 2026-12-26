#!/usr/bin/env Rscript
# model.matrix and DESeq2's coefficient names for the formula grammar
# ModelFormula.java compiles (R 4.1.2). One line per formula:
#   formula <TAB> colnames(model.matrix) joined with '|' <TAB> resultsNames
#   joined with '|' <TAB> the matrix, rows joined with ';' and cells with ','
#   at 17 significant digits.
# Usage: Rscript model_matrix_oracle.R SAMPLE_INFO.csv OUT.tsv
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, getRversion() == "4.1.2")
suppressPackageStartupMessages(library(DESeq2))
info <- read.csv(args[1], stringsAsFactors = FALSE, check.names = FALSE)
for (name in setdiff(names(info), "sample")) {
  if (all(grepl("^[+-]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?$", info[[name]]))) {
    info[[name]] <- as.numeric(info[[name]])
  } else {
    info[[name]] <- factor(info[[name]])
  }
}
formulas <- c("~condition", "~batch+condition", "~condition+batch", "~batch*condition", "~batch:condition",
              "~batch+batch:condition", "~batch:condition+batch", "~batch:condition+batch+condition",
              "~condition+batch+condition:batch", "~0+condition", "~0+batch+condition", "~0+batch*condition",
              "~condition-1", "~0+batch:condition", "~dose", "~dose+condition", "~dose*condition",
              "~dose:condition", "~0+dose+condition", "~condition+dose", "~dose:batch:condition",
              "~batch:condition:dose", "~dose+batch", "~dose:batch+condition", "~batch+condition-batch",
              "~1", "~0", "~1+condition", "~condition+0", "~batch+condition-batch:condition",
              "~line", "~line+condition", "~condition+line", "~line*condition", "~condition:line",
              "~0+line+condition", "~0+condition:line", "~0+line*condition", "~line+dose", "~dose:line",
              "~dose*line", "~batch*condition*dose", "~batch:condition:dose+batch", "~condition*dose",
              "~batch+condition+line", "~batch*condition*line-batch:condition:line", "~line:condition",
              "~0+batch+line", "~batch+batch:line+line:condition", "~0+dose+line", "~line-1+dose")
results_names <- function(data, design) {
  mm <- model.matrix(design, data)
  names <- colnames(mm)
  names[names == "(Intercept)"] <- "Intercept"
  names <- make.names(names)
  # fitNbinomGLMs: renameCols <- hasIntercept (nbinomWaldTest)
  if (attr(terms(design), "intercept") != 1L) return(names)
  convert <- DESeq2:::renameModelMatrixColumns(data, design)
  convert <- convert[convert$from %in% names, , drop = FALSE]
  names[match(convert$from, names)] <- convert$to
  names
}
cell <- function(v) formatC(v, digits = 17, format = "g")
lines <- character(0)
for (f in formulas) {
  design <- as.formula(f)
  mm <- model.matrix(design, info)
  rows <- apply(mm, 1, function(r) paste(cell(r), collapse = ","))
  lines <- c(lines, paste(f, paste(colnames(mm), collapse = "|"),
                          paste(results_names(info, design), collapse = "|"),
                          paste(rows, collapse = ";"), sep = "\t"))
}
writeLines(lines, args[2], useBytes = TRUE)
cat("MODEL MATRIX ORACLE COMPLETE formulas=", length(formulas), "\n", sep = "")
