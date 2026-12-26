#!/usr/bin/env Rscript
# AS01: big-endian header (magic, case count), then per case a four-byte ID,
# int32 n, k, SQP rows, SQP columns, and binary64 vectors bh, se, mean, SD, grid, pi.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1]),
          as.character(getRversion()) == "4.1.2",
          as.character(packageVersion("ashr")) == "2.2.63",
          as.character(packageVersion("mixsqp")) == "0.3.54")
cat(R.version.string, "ashr=2.2.63 mixsqp=0.3.54\n",
    sessionInfo()$BLAS, sessionInfo()$LAPACK, "\n")

# Fixed synthetic group totals, not a DESeq2 or a GLM oracle. The pseudocount
# and delta-method SE merely supply heterogeneous inputs to the ash call.
counts <- function(left, right) {
    list(bh = log2((right + .5) / (left + .5)),
         se = sqrt(1 / (left + .5) + 1 / (right + .5)) / log(2))
}
i <- 1:96
paired <- function(scale) {
    left <- scale * (31 + (i * 317) %% 419)
    effect <- ((i * 47) %% 41 - 20) / 40 + (i %% 11 == 0) * 1.2 - (i %% 8 == 0) * .75
    counts(left, round(left * 2^effect))
}
# Change the frequency weights on the same support without passing a weights
# argument: production ash uses unit observation weights and estimates pi.
support <- c(-2.4, -1.5, -.8, -.42, 0, .03, .12, .21, .6, 1.1, 1.6, 2.4)
errors <- c(.31, .2, .35, .14, .16, .19, .12, .35, .47, .24, .68, .4)
freq <- c(1, 2, 1, 5, 7, 5, 4, 3, 1, 1, 2, 1)
cases <- list(
    MISS = list(bh = c(NA, 0, 1, -.3, 9, .07, 8, NaN, .1, 2.6),
                se = c(.01, .3, .6, .4, 0, .6, Inf, .2, NA, .35)),
    WEAK = list(bh = c(.1, -.2, 0, .45, .01, -.005), se = c(.5, .25, .75, 1, 2, 1)),
    DESC = list(bh = c(1.00001, .2, -.3), se = c(1, 1, 2)),
    UNIT = list(bh = support, se = errors),
    FREQ = list(bh = rep(support, freq), se = rep(errors, freq)),
    SPRS = counts((i * 13) %% 9 * (i %% 3 != 0), (i * 11) %% 19 * (i %% 4 != 0)),
    MEDI = paired(1), HIGH = paired(1000),
    # All likelihoods underflow in some columns; fitted_g must still include them.
    UNDF = list(bh = c(1.1, -1.7, 2.5, -2.1, 1.2, -1.3, 3, -4.5),
                se = c(.01, .02, .01, .03, .02, .015, .02, .025))
)

# Observe the actual flag at the Rcpp boundary. Do not disable irlba, adjust
# thresholds, or infer the solver path from the dimensions or the solution.
observe <- function(usesvd, dims) {
    if (!identical(usesvd, FALSE)) stop("Low-rank SQP is outside AS01: ", id)
    stopifnot(is.null(sqp))
    sqp <<- dims
}
invisible(trace("mixsqp_rcpp", where = asNamespace("mixsqp"), print = FALSE,
                tracer = quote(.GlobalEnv$observe(usesvd, dim(L)))))
set.seed(412) # reproducible default rank probes; the samples themselves are fixed
run <- function(bh, se) {
    withCallingHandlers(ashr::ash(bh, se, mixcompdist = "normal", method = "shrink"),
                        warning = function(w) stop(conditionMessage(w)))
}
missing <- tryCatch(run(c(NA_real_, NA_real_), c(NA_real_, NA_real_)), error = conditionMessage)
stopifnot(identical(missing, "Error: all input values are missing"))
cat("all-missing:", missing, "\n")

out <- file(args[1], "wb")
ints <- function(x) writeBin(as.integer(x), out, size = 4L, endian = "big")
doubles <- function(x) writeBin(as.double(x), out, size = 8L, endian = "big")
writeBin(charToRaw("AS01"), out)
ints(length(cases))
for (id in names(cases)) {
    bh <- cases[[id]]$bh
    se <- cases[[id]]$se
    sqp <- NULL
    fit <- run(bh, se)
    g <- fit$fitted_g
    res <- fit$result
    n <- length(bh)
    k <- length(g$sd)
    stopifnot(length(sqp) == 2L, sqp[1] == sum(!is.na(bh) & is.finite(se) & se > 0),
              sqp[2] <= k, inherits(g, "normalmix"), length(g$pi) == k,
              all(is.finite(g$sd) & g$sd > 0), all(is.finite(g$pi) & g$pi >= 0),
              any(g$pi > 0), nrow(res) == n, identical(res$betahat, bh),
              identical(res$sebetahat, se), length(res$PosteriorMean) == n,
              length(res$PosteriorSD) == n, all(is.finite(res$PosteriorMean)),
              all(is.finite(res$PosteriorSD) & res$PosteriorSD >= 0))
    writeBin(charToRaw(id), out)
    ints(c(n, k, sqp))
    doubles(c(bh, se, res$PosteriorMean, res$PosteriorSD, g$sd, g$pi))
    cat(sprintf("%s n=%d k=%d full=%dx%d nonzero_pi=%d\n", id, n, k, sqp[1], sqp[2], sum(g$pi > 0)))
}
close(out)
