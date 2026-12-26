#!/usr/bin/env Rscript
# Independent R 4.1.2 pchisq oracle. Never writes to the corpus/reference tree.
# Usage: Rscript --vanilla <this-file> <absolute-repository> <absolute-output-dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
root <- normalizePath(args[1], mustWork = TRUE)
out <- normalizePath(args[2], mustWork = TRUE)
stopifnot(!startsWith(paste0(out, "/"), paste0(root, "/")),
          as.character(getRversion()) == "4.1.2",
          as.character(packageVersion("DESeq2")) == "1.34.0")
cat(R.version.string, "DESeq2", as.character(packageVersion("DESeq2")), "\n")
cat("libc:", system("getconf GNU_LIBC_VERSION", intern = TRUE), "\n")

from_hex <- function(s) {
    bytes <- substring(s, seq.int(1L, 15L, 2L), seq.int(2L, 16L, 2L))
    readBin(as.raw(strtoi(rev(bytes), 16L)), "double", n = 1L, endian = "little")
}
tiny <- from_hex("0000000000000001")
minnormal <- .Machine$double.xmin
set.seed(4121340)
# Broad exponent and raw-mantissa coverage, including subnormal inputs and
# huge positive values. The random bit patterns are kept finite and positive.
raws <- matrix(as.raw(sample.int(256L, 8L * 30000L, replace = TRUE) - 1L), nrow = 8L)
raws[8L, ] <- as.raw(bitwAnd(as.integer(raws[8L, ]), 127L))
raws[8L, as.integer(raws[8L, ]) == 127L] <- as.raw(126L)
random_bits <- readBin(as.raw(raws), "double", n = ncol(raws), endian = "little")
centers <- c(minnormal, 2 * minnormal, 1, 2, 3, 4, 1340, 1350, 1400,
             1410, 1430, 1480, 1490, 1500, 1505, 2^52,
             2 * (log(2) * 1024 / .Machine$double.eps) * 0.5, 2^256)
boundaries <- unlist(lapply(centers, function(z) z + (-1024:1024) * z * .Machine$double.eps))
special <- c(-Inf, -1e300, -3, -tiny, -0.0, 0.0, tiny, 2 * tiny,
             3 * tiny, minnormal, .Machine$double.xmax, Inf, NaN, NA_real_,
             from_hex("fff8000000000000"), from_hex("7ff8000012345678"),
             from_hex("7ff0000000000001"), from_hex("7ff80000000007a2"))
parts <- list(special = special, boundary = boundaries,
              smallx = runif(50000L, 0, 2),
              ordinary = runif(50000L, 2, 120),
              tails = runif(50000L, 120, 1550),
              log_grid = exp(runif(30000L, -745, 709)),
              raw_bits = random_bits,
              subnormals = tiny * sample.int(1000000L, 10000L, replace = TRUE))
x <- unlist(parts, use.names = FALSE)
category <- rep.int(seq_along(parts), lengths(parts))
stopifnot(length(x) >= 100000L)

records <- lapply(c(1, 3), function(df) {
    list(x = x, df = rep(df, length(x)), category = category,
         expected = pchisq(x, df, lower.tail = FALSE))
})
# Exercise every real factorial reference statistic, rather than generating
# artificial near-matches. Expected bits are freshly computed by installed R;
# decimal pvalues in the archived CSV are not treated as binary ground truth.
for (name in c("genotype", "stage", "interaction")) {
    df <- if (name == "genotype") 1 else 3
    path <- file.path(root, "verify/corpus/apple_factorial/ref", paste0("lrt_", name, ".csv"))
    ref <- read.csv(path, stringsAsFactors = FALSE)
    stat_text <- trimws(ref$lrStat)
    stat_text[stat_text %in% c("", "NA")] <- NA_character_
    stat <- withCallingHandlers(as.numeric(stat_text), warning = function(w) stop(w))
    expected <- pchisq(stat, df, lower.tail = FALSE)
    cat(sprintf("FACTORIAL %s df=%d rows=%d finite=%d\n",
                name, df, length(stat), sum(is.finite(stat))))
    records[[length(records) + 1L]] <- list(x = stat, df = rep(df, length(stat)),
        category = rep(8L + match(name, c("genotype", "stage", "interaction")), length(stat)),
        expected = expected)
}
columns <- lapply(c("x", "df", "category", "expected"), function(key)
    unlist(lapply(records, `[[`, key), use.names = FALSE))
n <- length(columns[[1L]])
con <- file(file.path(out, "rchisq.bits"), "wb")
writeBin(as.integer(c(4121340L, n)), con, size = 4L, endian = "little")
for (v in columns) writeBin(as.double(v), con, size = 8L, endian = "little")
close(con)
cat(sprintf("ORACLE_PASS synthetic_per_df=%d total=%d bytes=%d\n", length(x), n, 8 + 32 * n))
cat("CATEGORIES", paste(seq_along(parts), names(parts), sep = "=", collapse = " "),
    "9=factorial_genotype 10=factorial_stage 11=factorial_interaction\n")
