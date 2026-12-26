#!/usr/bin/env Rscript
# Grid generator + R reference for the dnbinom_mu chain (stirlerr/bd0/
# dbinom_raw/lgamma1p/log1p). Writes grid.tsv: func, args (hex %a), R result
# (hex %a). Values are hex-exact across the R/Java boundary.
args <- commandArgs(trailingOnly = TRUE)
out_file <- if (length(args) >= 1) args[1] else "verify/work/math_grid.tsv"
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)

rows <- list()
ri <- 0L
add <- function(func, res, ...) {
  vals <- list(...)
  ri <<- ri + 1L
  argstr <- paste(sprintf("%a", unlist(vals)), collapse = " ")
  rows[[ri]] <<- paste0(func, " ", argstr, " ", sprintf("%a", res))
}

set.seed(20261023)

# ---- log1p: dense boundary regions + random ----
xs <- c(
  seq(-1 + 1e-12, -0.9999, length.out = 400),
  seq(-0.2935, -0.2924, length.out = 300),      # 0xbfd2bec3 boundary (-0.29297)
  seq(-0.4143, 0.4143, length.out = 400),       # 0x3FDA827A boundary (0.41422)
  seq(-0.001, 0.001, length.out = 200),
  c(2^-(29:54), -2^-(29:54)),                   # small thresholds
  c(-1 + 2^-52, -1 + 2^-51, 0.5 - 1e-15, 0.5 + 1e-15, 0.41422, 0.2929),
  c(1.5, 2.718281828, 10, 100, 1e6, 1e10, 2^54, 2^54 + 2, 1e100),
  runif(3000, -0.999, 100),
  rexp(1500, rate = 1) - 0.5
)
xs <- xs[is.finite(xs)]
for (x in xs) add("log1p", log1p(x), x)

# ---- dnbinom_mu: the fitBeta deviance domain ----
# (R-level dnbinom(y, size, mu=, log=TRUE) dispatches straight into the C
#  dnbinom_mu(x, size, mu, 1); bd0/stirlerr have no R-level binding and are
#  verified through this composition, with MathProbe probes for bisection.)
sizes <- c(0.1, 0.5, 1, 2, 5, 10, 100, 1e3, 1e4, 1e6, 1/1.3, 1/0.37)
mus <- c(1e-3, 0.01, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 1e3, 1e5)
counts <- c(0, 1, 2, 3, 5, 8, 12, 19, 28, 30, 34, 50, 100, 500, 2000)
for (y in counts) {
  for (sz in sizes) {
    for (m in mus) {
      add("dnb", dnbinom(y, sz, mu = m, log = TRUE), y, sz, m)
    }
  }
}
# random cloud mirroring IRLS mid-iteration states
for (j in 1:6000) {
  y <- as.integer(rgeom(1, prob = runif(1, 0.05, 0.95)))
  sz <- runif(1, 0.05, 50) * ifelse(runif(1) < 0.05, 1e3, 1)
  m <- runif(1, 1e-3, 200)
  add("dnb", dnbinom(y, sz, mu = m, log = TRUE), y, sz, m)
}

writeLines(unlist(rows), out_file)
cat("GRID", length(rows), "rows ->", out_file, "\n")
