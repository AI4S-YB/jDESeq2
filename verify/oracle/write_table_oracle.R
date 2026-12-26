#!/usr/bin/env Rscript
# Frozen write.table oracle. Inputs, R-only NA masks, and complete expected bytes
# are serialized together in a versioned, little-endian, fail-closed container.
# Usage: Rscript --vanilla write_table_oracle.R NEW_OUTPUT_DIRECTORY
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, dir.exists(args[1]))
out <- normalizePath(args[1], mustWork = TRUE)
if (!requireNamespace("apeglm", quietly = TRUE) && dir.exists(path.expand("~/Rlibs")))
    .libPaths(c(path.expand("~/Rlibs"), .libPaths()))
stopifnot(identical(R.version.string, "R version 4.1.2 (2021-11-01)"),
          as.character(packageVersion("DESeq2")) == "1.34.0",
          as.character(packageVersion("apeglm")) == "1.16.0",
          .Machine$longdouble.digits == 64L,
          identical(system("getconf GNU_LIBC_VERSION", intern = TRUE), "glibc 2.35"))
stopifnot(nzchar(Sys.setlocale("LC_CTYPE", "C.UTF-8")))
options(digits = 7, scipen = 0)
cat(R.version.string, "DESeq2", as.character(packageVersion("DESeq2")),
    "apeglm", as.character(packageVersion("apeglm")), "glibc 2.35\n")

from_hex <- function(s) {
    bytes <- substring(s, seq.int(1L, 15L, 2L), seq.int(2L, 16L, 2L))
    readBin(as.raw(strtoi(rev(bytes), 16L)), "double", n = 1L, endian = "little")
}
na_bits <- writeBin(NA_real_, raw(), size = 8L, endian = "little")
stopifnot(identical(na_bits, as.raw(c(0xa2, 7, 0, 0, 0, 0, 0xf0, 0x7f))))
near <- function(x, steps = -3L:3L) {
    if (!is.finite(x) || x <= 0) return(numeric())
    bits <- as.integer(writeBin(x, raw(), size = 8L, endian = "little"))
    vapply(steps, function(step) {
        b <- bits
        carry <- step
        for (i in seq_len(8L)) {
            z <- b[i] + carry
            b[i] <- z %% 256L
            carry <- floor(z / 256L)
        }
        readBin(as.raw(b), "double", n = 1L, endian = "little")
    }, 0.0)
}
capture_table <- function(df) {
    con <- rawConnection(raw(), "wb")
    on.exit(close(con))
    write.table(df, con, quote = FALSE, sep = "\t", eol = "\n", row.names = FALSE,
                col.names = TRUE, na = "NA", dec = ".")
    rawConnectionValue(con)
}
capture_vector <- function(x, digits) {
    con <- rawConnection(raw(), "wb")
    on.exit(close(con))
    writeLines(format(x, digits = digits, nsmall = 0L, trim = FALSE,
                      scientific = NA, na.encode = TRUE), con, sep = "\n", useBytes = TRUE)
    rawConnectionValue(con)
}

records <- list()
add <- function(id, df, scipen = 0L, mode = 0L, digits = 15L) {
    old <- options(scipen = scipen)
    on.exit(options(old))
    if (mode == 0L) {
        expected <- capture_table(df)
        info <- rep(-1L, 3L)
    } else {
        stopifnot(ncol(df) == 1L, typeof(df[[1]]) == "double")
        expected <- capture_vector(df[[1]], digits)
        info <- format.info(df[[1]], digits = digits)
    }
    records[[length(records) + 1L]] <<- list(id = id, df = df, scipen = scipen,
        mode = mode, digits = digits, info = as.integer(info), expected = expected)
}
add_x <- function(id, x, scipen = 0L) add(id, data.frame(x = as.double(x)), scipen)

special <- c(1, 2.5, 1e-7, 0, -0.0, NA_real_, NaN, Inf, -Inf,
             from_hex("fff8000000000000"), from_hex("7ff0000000000001"),
             from_hex("7ff80000000007a2"), from_hex("0000000000000001"),
             -from_hex("0000000000000001"), .Machine$double.xmin, .Machine$double.xmax,
             1e-150, 1e-300, 1e300, 1e-4, 1e-5, 123456789012345678,
             0.000123456789012345, 1.2345678901234567, 9996, 999999999999999.5,
             999999999999999.9, 1/3, pi, 2^53 - 1, 2^53, -(2^53))
add_x("mixed_special", special)
cat("PER_VALUE_EXPERIMENT\n", rawToChar(capture_table(data.frame(x = c(1, 2.5, 1e-7)))), sep = "")
cat("COMMON_VECTOR_EXPERIMENT "); dput(format(c(1, 2.5, 1e-7), digits = 15))
old <- options(digits = 3)
stopifnot(identical(capture_table(data.frame(x = special)), records[[1]]$expected))
options(old)
for (s in -5L:5L) add_x(paste0("special_scipen_", s), special, s)
add("zero_rows", data.frame(gene = character(), value = double(), count = integer(), ok = logical()))
add("zero_columns", data.frame())

for (i in 1L:60L) {
    add(paste0("typed_", i), data.frame(
        gene = c("a", "long_gene", NA, "NA", "quote\"", "tab\there", "line\nbreak", "\u57fa\u56e0_\u03b1"),
        value = special[(seq_len(8L) + i - 1L) %% length(special) + 1L],
        count = as.integer(c(0, -1, 2147483647, -2147483647, NA, 16, 17, i)),
        ok = c(TRUE, FALSE, NA, TRUE, FALSE, TRUE, NA, FALSE),
        stringsAsFactors = FALSE, check.names = FALSE), (i %% 11L) - 5L)
}

# Fixed/scientific transitions, significant-digit lengths, integer-vs-real,
# carries, and adjacent binary64 values on both sides of decimal rounding ties.
edges <- numeric()
for (e in -300L:300L) {
    centers <- c(10^e, 1.23456789012345 * 10^e, 9.99999999999999 * 10^e,
                 9.999999999999995 * 10^e, 9.999999999999999 * 10^e)
    edges <- c(edges, unlist(lapply(centers, near), use.names = FALSE))
}
for (d in 1L:15L) {
    for (e in -22L:22L) {
        centers <- c((10^d - 0.5) * 10^e, (10^d - 1.5) * 10^e,
                     (10^(d - 1L) + 0.5) * 10^e)
        edges <- c(edges, unlist(lapply(centers, near), use.names = FALSE))
    }
}
edges <- edges[is.finite(edges)]
edges <- c(edges, -edges)
for (i in seq.int(1L, length(edges), by = 37L))
    add_x(paste0("edge_", i), edges[i:min(length(edges), i + 36L)])

set.seed(412134015)
# Arbitrary finite binary64 significands/exponents, not decimal-only samples.
raws <- matrix(as.raw(sample.int(256L, 8L * 100000L, replace = TRUE) - 1L), nrow = 8L)
bad <- bitwAnd(as.integer(raws[8L, ]), 127L) == 127L &
       bitwAnd(as.integer(raws[7L, ]), 240L) == 240L
raws[8L, bad] <- as.raw(bitwAnd(as.integer(raws[8L, bad]), 254L))
random_bits <- readBin(as.raw(raws), "double", n = ncol(raws), endian = "little")
stopifnot(all(is.finite(random_bits)))
random <- c(random_bits, runif(15000L, -1e6, 1e6),
            sample(c(-1, 1), 30000L, replace = TRUE) * 10^runif(30000L, -300, 300),
            rlnorm(15000L, meanlog = 0, sdlog = 30),
            as.double(sample.int(2000000000L, 10000L, replace = TRUE)) - 1000000000,
            sample.int(10000000L, 10000L, replace = TRUE) / 2)
for (i in seq.int(1L, length(random), by = 41L))
    add_x(paste0("random_", i), random[i:min(length(random), i + 40L)])
add_x("long_10000", c(special, random[seq_len(10000L - length(special))]))
for (s in -5L:5L) {
    add_x(paste0("scipen_edges_", s), edges[seq.int(1L, length(edges), by = 13L)], s)
    add_x(paste0("scipen_random_", s), random[seq.int(1L, length(random), by = 103L)], s)
}

# Generic formatReal is separate from write.table: common vector width/notation,
# NaN remains NaN, and negative nonzero values can round to textual -0.
for (digits in 1L:22L) {
    for (s in c(-5L, 0L, 5L)) {
        for (j in 1L:10L) {
            x <- if (j == 1L) special else if (j == 2L) c(1, 2.5, 1e-7, -1e-20) else
                 if (j == 3L) c(9996, -9996, 99.96, 0.09996) else
                 if (j == 4L) c(0, -0.0, NA_real_, NaN, Inf, -Inf) else
                 if (j == 5L) numeric() else
                 if (j == 6L) c(NA_real_, NaN, Inf, -Inf) else
                 if (j == 7L) c(1, -1e-100, 1.25) else
                 sample(c(edges, random), 16L)
            add(sprintf("format_d%d_s%d_%d", digits, s, j), data.frame(x = as.double(x)),
                s, 1L, digits)
        }
    }
}

# Every differing floor(log10(x)) found by a +/-2048-ulp sweep around all
# decimal powers in [-323,308] (glibc 2.35 versus StrictMath). The subsequent
# scientific() normalization must still produce identical text/format info.
log10_boundaries <- vapply(c(
    "05629674405d6231", "0b677603725063cf", "0db111f32f2f4b22", "0eba0c03b1df8a06",
    "0ff8d71d360e12fd", "1098421286c9be8b", "159410d9f9b2f73a", "1b6442e4fb6718a5",
    "1d779657025b615b", "32a50ffd44f4a6dc", "42d6bcc41e8ffff3", "43abc16d674ec7e0",
    "476812f9cf7920ab", "4d6e62c4e38ff7e6", "4eacfa698c953886", "5d6a3de04895e37b",
    "668d6affe45f8080", "67cc0e1ef1a723e8", "68d56785fbbdd495", "690ac1677aad49ba",
    "6ae8eb0138858c24", "6d9c5416bb92e2e1", "6ea59ce797fb80b8", "6f451b3a2a6b9bb4",
    "775f03542dfb8135", "7bba44df832b8b62"), from_hex, 0.0)
add_x("log10_floor_values", log10_boundaries)
for (digits in 1L:15L) for (i in seq_along(log10_boundaries))
    add(sprintf("log10_d%d_%d", digits, i), data.frame(x = unname(log10_boundaries[i])),
        0L, 1L, digits)

# Real DESeq2 1.34.0 -> apeglm 1.16.0 results, including sorting/subsetting/cbind.
suppressPackageStartupMessages(library(DESeq2))
set.seed(412134016)
n <- 384L
mu <- exp(runif(n, log(2), log(10000)))
fold <- rep(c(1, 1, 1, 0.05, 20, 1), length.out = n)
means <- outer(mu, rep(1, 8))
means[, 5:8] <- means[, 5:8] * fold
counts <- matrix(rnbinom(n * 8L, mu = means, size = 5), nrow = n)
storage.mode(counts) <- "integer"
counts[1L, ] <- 0L
counts[2L, ] <- c(0L, 1L, 0L, 0L, 0L, 0L, 0L, 0L)
rownames(counts) <- paste0("gene_", seq_len(n))
colnames(counts) <- paste0("sample_", 1:8)
dds <- DESeqDataSetFromMatrix(counts,
    data.frame(condition = factor(rep(c("control", "treated"), each = 4L))), ~ condition)
dds <- DESeq(dds, quiet = TRUE)
res <- lfcShrink(dds, coef = resultsNames(dds)[2L], type = "apeglm", quiet = TRUE)
stopifnot(identical(names(res), c("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")))
outDf <- as.data.frame(res[order(res$padj), ])
outDf <- cbind(rownames(outDf), outDf)
names(outDf)[1L] <- "gene"
stopifnot(identical(vapply(outDf, typeof, ""),
    c(gene = "character", baseMean = "double", log2FoldChange = "double", lfcSE = "double",
      pvalue = "double", padj = "double")), anyNA(outDf$padj))
cat("REAL_RES_TYPES", paste(names(outDf), vapply(outDf, typeof, ""), sep = "=", collapse = " "),
    "NA_padj=", sum(is.na(outDf$padj)), "\n")
add("real_apeglm_all", outDf)
selected <- outDf[!is.na(outDf$padj) & outDf$padj <= 0.01 & abs(outDf$log2FoldChange) >= 1, ]
stopifnot(nrow(selected) > 0L)
add("real_apeglm_filtered", selected)
for (i in seq.int(1L, nrow(outDf), by = 12L))
    add(paste0("real_slice_", i), outDf[i:min(nrow(outDf), i + 11L), ])

con <- file(file.path(out, "write-table.bits"), "wb")
put_int <- function(x) writeBin(as.integer(x), con, size = 4L, endian = "little")
put_text <- function(s) {
    b <- charToRaw(enc2utf8(s))
    put_int(length(b))
    writeBin(b, con)
}
put_int(c(strtoi("52575431", 16L), 1L, length(records)))
cells <- 0L
expected_bytes <- 0
for (record in records) {
    put_text(record$id)
    df <- record$df
    put_int(c(record$mode, record$digits, record$scipen, nrow(df), ncol(df), record$info))
    for (j in seq_len(ncol(df))) {
        x <- df[[j]]
        put_text(names(df)[j])
        kind <- switch(typeof(x), character = 0L, double = 1L, integer = 2L, logical = 4L,
                       stop("Unsupported oracle column type"))
        put_int(kind)
        missing <- if (kind == 1L) is.na(x) & !is.nan(x) else is.na(x)
        writeBin(as.raw(missing), con)
        if (kind == 0L) {
            for (s in replace(x, missing, "")) put_text(s)
        } else if (kind == 1L) {
            writeBin(as.double(x), con, size = 8L, endian = "little")
        } else {
            writeBin(as.integer(replace(x, missing, 0L)), con, size = 4L, endian = "little")
        }
    }
    put_int(length(record$expected))
    writeBin(record$expected, con)
    cells <- cells + nrow(df) * ncol(df)
    expected_bytes <- expected_bytes + length(record$expected)
}
put_int(strtoi("31454e44", 16L))
close(con)
cat(sprintf("ORACLE_PASS cases=%d table_cases=%d format_vectors=%d cells=%d expected_bytes=%.0f file_bytes=%.0f\n",
    length(records), sum(vapply(records, function(r) r$mode == 0L, TRUE)),
    sum(vapply(records, function(r) r$mode == 1L, TRUE)), cells, expected_bytes,
    file.info(file.path(out, "write-table.bits"))$size))
