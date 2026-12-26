#!/usr/bin/env Rscript
# R 4.1.2 distribution oracle: raw little-endian binary64 bits of freshly
# computed pchisq() and qf() results, plus the Rmath/libm building blocks the
# Java translation (org.deseq2.math RPgamma/RPnorm/RToms708/RBeta/RQgamma/RF)
# calls. Never writes to the corpus/reference tree.
#
# Usage: Rscript --vanilla <this-file> <absolute-repository> <absolute-output-dir> [scale]
#   scale >= 1 multiplies the rotating / random parts (default 1: the frozen grid).
#
# One binary file, <out>/rdist.bits:
#   int32 magic 0x52444953 ("RDIS"), int32 version 1, int32 nChi, int32 nQ, int32 nAux
#   nChi pchisq records [x, df, lower, logP, category, expected]          48 bytes each
#   nQ   qf     records [p, df1, df2, lower, logP, category, expected]    56 bytes each
#   nAux aux    records [fn, a1, a2, a3, code, expected]                  48 bytes each
# Every double is written with writeBin(as.double(v), size = 8, endian = "little"),
# i.e. the stored bits of the R value (NA_real_ keeps its 0x7a2 payload).
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
root <- normalizePath(args[1], mustWork = TRUE)
out <- normalizePath(args[2], mustWork = TRUE)
scale <- if (length(args) == 3L) as.integer(args[[3]]) else 1L
glibc <- system("getconf GNU_LIBC_VERSION", intern = TRUE)
stopifnot(scale >= 1L, scale <= 64L)
stopifnot(!startsWith(paste0(out, "/"), paste0(root, "/")),
          R.version.string == "R version 4.1.2 (2021-11-01)",
          as.character(packageVersion("DESeq2")) == "1.34.0",
          glibc == "glibc 2.35")
cat(R.version.string, "DESeq2", as.character(packageVersion("DESeq2")), "\n")
cat("libc:", glibc, " scale:", scale, "\n")

of_bits <- function(r) readBin(r, "double", n = length(r) / 8L, size = 8L, endian = "little")
to_bits <- function(d) writeBin(as.double(d), raw(), size = 8L, endian = "little")
from_hex <- function(s) {
    bytes <- substring(s, seq.int(1L, nchar(s), 2L), seq.int(2L, nchar(s), 2L))
    of_bits(as.raw(strtoi(rev(bytes), 16L)))
}
step_bits <- function(d, k) { # d > 0, finite: the double k ULPs above d (k may be negative)
    b <- readBin(to_bits(d), "integer", n = 2L * length(d), size = 4L, endian = "little")
    lo <- b[seq.int(1L, length(b), 2L)]
    hi <- b[seq.int(2L, length(b), 2L)]
    m <- ifelse(lo < 0L, as.numeric(lo) + 4294967296, as.numeric(lo)) + k
    carry <- floor(m / 4294967296)
    lo2 <- m - carry * 4294967296
    r <- as.integer(c(rbind(ifelse(lo2 >= 2147483648, lo2 - 4294967296, lo2), hi + carry)))
    of_bits(writeBin(r, raw(), size = 4L, endian = "little"))
}
na <- NA_real_
set.seed(4121341)
tiny <- 2^-1074
code_of <- function(lower, logp) lower + 2L * logp
combos <- expand.grid(lower = 0:1, logp = 0:1)
raw_probs <- function(n) {
    u <- runif(n)
    c(u, u^6, 1 - u^6, 10^runif(n, -300, 0), 1 - 10^runif(n, -12, 0), runif(n, 2^-1074, 2^-1022))
}

## ------------------------------------------------------------------ pchisq
# pgamma_raw branches (x = statistic / 2, alph = df / 2):
#   x < 1 | x <= alph-1 && x < .8(alph+50) | alph-1 < x && alph < .8(x+50) | ppois_asymp
dfs <- c(1:40, 0.1, 2.5, 1000)
kk <- -3:3
rel <- c(1 - 1e-13, 1 - 1e-9, 1 - 1e-6, 1 - 1e-5, 1 + 1e-5, 1 + 1e-6, 1 + 1e-9, 1 + 1e-13)
special_stat <- c(0, -0.0, -1, -Inf, -tiny, tiny, 2 * tiny, 2^-1022, 3 * 2^-1022,
                  .Machine$double.xmax, Inf, na, NaN, from_hex("fff8000000000000"),
                  from_hex("7ff8000012345678"), from_hex("7ff0000000000001"))
chi_rows <- list()
for (df in dfs) {
    alph <- df / 2
    bases <- c(1, 0.8 * (alph + 50), alph, 2 * alph, alph + 1, alph + 49)
    if (alph > 1) bases <- c(bases, alph - 1, 0.5 * (alph - 1))
    if (1.25 * alph - 50 > 0) bases <- c(bases, 1.25 * alph - 50)
    lo <- max(1, 0.4 * 0.8 * (alph + 50))
    hi <- if (1.25 * alph - 50 > lo) 1.25 * alph - 50 + 40 else 2.5 * alph + 60
    parts <- list(
        exp(seq(log(1e-300), log(1e8), length.out = 480L)),              # 1 log-spaced
        c(step_bits(rep(bases, each = length(kk)), kk), as.vector(outer(bases, rel))),   # 2 switch points
        1:80,                                                           # 3 integer x
        seq(lo, hi, length.out = 240L),                                 # 4 local grid
        rep(1, length(special_stat)),                                   # 5 special
        runif(120L * scale, 0, max(4, alph * 2.2 + 30)))                # 6 random
    x <- c(2 * parts[[1]], 2 * parts[[2]], 2 * parts[[3]], 2 * parts[[4]], special_stat, 2 * parts[[6]])
    category <- rep.int(seq_along(parts), lengths(parts))
    for (lower in 0:1) for (logp in 0:1) {
        expected <- suppressWarnings(pchisq(x, df, lower.tail = lower == 1L, log.p = logp == 1L))
        chi_rows[[length(chi_rows) + 1L]] <-
            list(x = x, df = rep(df, length(x)), lower = rep(lower, length(x)), logp = rep(logp, length(x)),
                 category = category, expected = expected)
    }
}
chi <- setNames(lapply(c("x", "df", "lower", "logp", "category", "expected"), function(key)
    unlist(lapply(chi_rows, `[[`, key), use.names = FALSE)),
    c("x", "df", "lower", "logp", "category", "expected"))
rm(chi_rows)
stopifnot(length(chi[[1L]]) >= 150000L)

## ---------------------------------------------------------------------- qf
# qf branches: p + df1 + df2 | df <= 0 -> NaN | R_Q_P01_boundaries |
#   df1 <= df2 && df2 > 4e5 (incl. df1 = df2 = Inf -> 1) | df1 > 4e5 | qbeta(p, df2/2, df1/2)
dfs1 <- c(1:40, 2.5)
dfs2 <- c(1:64, 100, 2.5, 1e6)
pair_d1 <- rep(dfs1, times = length(dfs2))
pair_d2 <- rep(dfs2, each = length(dfs1))
npairs <- length(pair_d1)
q_chunks <- list()
store_q <- function(p, d1, d2, lower, logp, category) {
    n <- length(p)
    stopifnot(length(d1) == n, length(d2) == n, length(lower) == n, length(logp) == n)
    q_chunks[[length(q_chunks) + 1L]] <<- list(p = p, d1 = d1, d2 = d2, lower = lower, logp = logp,
                                               category = rep(category, length.out = n))
}
add_q_grid <- function(p, d1, d2, lower, logp, category) { # every p with every (d1, d2)
    n1 <- length(p)
    n2 <- length(d1)
    stopifnot(length(d2) %in% c(1L, n2), length(lower) == 1L, length(logp) == 1L)
    n <- n1 * n2
    store_q(rep(p, times = n2), rep(d1, each = n1), rep(d2, length.out = n), rep(lower, n), rep(logp, n),
            category)
}
add_q_rows <- function(p, d1, d2, lower, logp, category) { # parallel argument vectors (scalar flags ok)
    n <- length(p)
    stopifnot(length(d1) %in% c(1L, n), length(d2) %in% c(1L, n))
    store_q(p, rep(d1, length.out = n), rep(d2, length.out = n), rep(lower, length.out = n),
            rep(logp, length.out = n), category)
}
# probabilities (all in (0, 1); the log_p variants receive log(p))
p_common <- c(0.99, 0.95, 0.5, 0.001, 0.975, 0.995, 0.025, 0.005, 0.9, 0.1, 0.999, 0.9999,
              1e-4, 1e-6, 0.75, 0.25, 1/3, 2/3)
p_grid <- seq(0.0005, 0.9995, by = 0.001)
p_tail <- c(10^seq(-15, -0.001, length.out = 60L), 1 - 10^seq(-15, -0.001, length.out = 60L),
            1 - 2^-53, 2^-53, 1 - 1e-12, 1e-12, 1e-300)
p_fine <- sort(unique(c(p_grid, p_tail)))
p_all <- sort(unique(c(p_fine, p_common)))
# 1: common probabilities, every (df1, df2) pair; log_p on every third pair
sel <- rep(c(FALSE, FALSE, TRUE), length.out = npairs)
for (lower in 0:1) {
    add_q_grid(p_common, pair_d1, pair_d2, lower, 0L, 1L)
    add_q_grid(p_common, pair_d1[sel], pair_d2[sel], lower, 1L, 1L)
}
# 2: fine probability grid and tail grid, rotating pairs (20 x scale per p and tail/log)
rot <- min(20L * scale, npairs)
for (i in seq_along(p_fine)) {
    pi <- (seq.int(0L, rot - 1L) + (i - 1L) * rot) %% npairs + 1L
    for (lower in 0:1) for (logp in 0:1) add_q_grid(p_fine[i], pair_d1[pi], pair_d2[pi], lower, logp, 2L)
}
# 3: df2 > 4e5 (qchisq(p, df1) / df1) and df2 = Inf; every df1, rotating quarters of p_all
for (d2 in c(1e6, Inf)) for (combo in 0:3) {
    pp <- p_all[seq.int(combo + 1L, length(p_all), by = 4L)]
    add_q_grid(if (combo >= 2L) log(pp) else pp, dfs1, d2, combo %% 2L, combo %/% 2L, 3L)
}
# 4: df1 > 4e5 (df2 / qchisq(p, df2, !lower.tail)) and df1 = Inf; every df2, rotating p
for (d1 in c(5e5, 1e6, Inf)) for (combo in 0:3) {
    pp <- p_all[seq.int(combo + 1L, length(p_all), by = 4L)]
    keep <- rep(seq_along(pp) %% 4L == combo %/% 2L, each = length(dfs2))
    add_q_rows(rep(if (combo >= 2L) log(pp) else pp, each = length(dfs2))[keep], rep(d1, sum(keep)),
          rep(dfs2, times = length(pp))[keep], combo %% 2L, combo %/% 2L, 4L)
}
# 5: special and invalid arguments
p_special <- c(0, -0.0, 1, -1, 2, 0.5, 1 - 2^-53, 2^-53, tiny, 1e-300, .Machine$double.eps,
               Inf, -Inf, na, NaN, from_hex("7ff8000012345678"), from_hex("7ff0000000000001"))
d1_special <- c(1, 2, 3, 5, 10, 40, 2.5, 0, -1, 1e-10, 0.5, 4e5, 400001, 1e6, Inf, na, NaN, 0.1)
d2_special <- c(1, 3, 10, 100, 2.5, 1e6, 0, -1, 0.5, Inf, na, NaN)
sp <- expand.grid(p = p_special, d1 = d1_special, d2 = d2_special, lower = 0:1, logp = 0:1)
add_q_rows(sp$p, sp$d1, sp$d2, sp$lower, sp$logp, 5L)
# 6: random continuous arguments (0.05 <= df <= 2e5, plus the > 4e5 branches)
n_rand <- 15000L * scale
rd1 <- exp(runif(n_rand, log(0.05), log(60)))
rd2 <- exp(runif(n_rand, log(0.05), log(2e5)))
big1 <- runif(n_rand) < 0.05
big2 <- runif(n_rand) < 0.05
rd1[big1] <- exp(runif(sum(big1), log(4e5), log(1e7)))
rd2[big2] <- exp(runif(sum(big2), log(4e5), log(1e7)))
rp <- c(runif(n_rand), runif(n_rand)^8, 1 - runif(n_rand)^8, 10^runif(n_rand, -15, 0),
        1 - 10^runif(n_rand, -15, 0))
rp <- rp[sample.int(length(rp), n_rand)]
for (lower in 0:1) for (logp in 0:1) add_q_rows(if (logp) log(rp) else rp, rd1, rd2, lower, logp, 6L)
q <- setNames(lapply(c("p", "d1", "d2", "lower", "logp", "category"), function(key)
    unlist(lapply(q_chunks, `[[`, key), use.names = FALSE)), c("p", "d1", "d2", "lower", "logp", "category"))
rm(q_chunks, sp)
q$expected <- suppressWarnings(qf(q$p, q$d1, q$d2, lower.tail = q$lower == 1L, log.p = q$logp == 1L))
stopifnot(length(q[[1L]]) >= 400000L)

## ------------------------------------------------- building blocks (aux)
# fn: 1 expm1 2 log1p 3 exp 4 log 5 pow 6 sqrt | 7 lgammafn 8 gammafn 9 dpois_raw(x, lambda)
#     11 pgamma_raw(x, alph) 12 pbeta_raw(x, a, b) 13 qbeta(alpha, p, q) 14 qchisq(p, df)
#     15 lbeta(a, b) 17 pnorm(x) 18 dnorm(x) 19 qnorm(p) 20 dgamma(x, shape) 21 qgamma(p, shape)
# code for 9, 18, 20: bit0 give_log; for 11-14, 17, 19, 21: bit0 lower_tail, bit1 log_p
aux_chunks <- list()
add_aux <- function(fn, expected, a1, a2 = 0, a3 = 0, code = 0) {
    n <- length(expected)
    aux_chunks[[length(aux_chunks) + 1L]] <<- list(fn = rep(fn, n), a1 = rep(a1, length.out = n),
        a2 = rep(a2, length.out = n), a3 = rep(a3, length.out = n), code = rep(code, length.out = n),
        expected = as.double(expected))
}
n_l <- 1500L * scale
x_libm <- sort(c(exp(runif(n_l, -745, 709)) * sample(c(-1, 1), n_l, replace = TRUE), runif(n_l, -40, 40),
                 runif(n_l, -2^-9, 2^-9), runif(n_l, -2^-54, 2^-54), -tiny, tiny, 0, -0.0, 2^-1022,
                 .Machine$double.xmax, -709.7, -709.08, 709.7, 37.5, 38.6, -1.0, 1 - 2^-53, 1 + 2^-52,
                 2^-54, -2^-54, -0.999999985, 0.15, -0.15, 0.375, -0.375))
x_pos <- sort(c(x_libm[x_libm > 0], 1e-300, 1e300, seq(0.5, 2, length.out = 200L)))
add_aux(1, suppressWarnings(expm1(x_libm)), x_libm)
add_aux(2, suppressWarnings(log1p(x_libm)), x_libm)
add_aux(3, suppressWarnings(exp(x_libm)), x_libm)
add_aux(4, log(x_pos), x_pos)
y_pow <- runif(length(x_pos), -3, 3)
add_aux(5, x_pos^y_pow, x_pos, y_pow)
add_aux(6, sqrt(x_pos), x_pos)
# lgammafn / gammafn: nonnegative arguments only (the negative-argument branches
# use sinpi and are unreachable from pchisq/qf, whose arguments are all >= 0)
x_gam <- sort(c(seq(1e-8, 60, length.out = 1500L), 10^runif(1500L, -300, 12), 1:60, (1:60) + 0.5,
                seq(1e-8, 1, length.out = 500L), 4934720, 4934721, 1e17, 2.53e305, 1e10, 1e20, 0, Inf))
add_aux(7, lgamma(x_gam), x_gam)
x_g <- c(seq(1e-10, 30, length.out = 1500L), 0.5, 1.5, 171.5, 172, 0)
add_aux(8, suppressWarnings(gamma(x_g)), x_g)
# dpois_raw (stirlerr + bd0 chain; integer x as dpois() enforces). R 4.1.2 does not expose
# lgamma1p / log1pmx at R level: they are covered through pgamma, dgamma, qgamma and qchisq.
x_dp <- c(0:200, sample(0:100000L, n_l, replace = TRUE))
lam_dp <- c(10^runif(length(x_dp), -10, 10), rep(c(0, 1e-10, 1e10, 1e18, 1e300, 0.5, 1, 2, 15, 50), each = 40L))
x_dp <- rep(x_dp, times = 2L)
lam_dp <- lam_dp[seq_along(x_dp)]
for (g in 0:1) add_aux(9, suppressWarnings(dpois(x_dp, lam_dp, log = g == 1L)), x_dp, lam_dp, code = g)
x_lb <- sort(c(runif(n_l, 0, 20), 10^runif(n_l, -310, 5), 1:20, (1:20) + 0.5, 10, 1e-306, 1e-305))
y_lb <- c(x_lb[-1], x_lb[1])
add_aux(15, lbeta(x_lb, y_lb), x_lb, y_lb)
# pgamma_raw: all four branches (ppois_asymp needs alph = 500)
shapes <- c(0.05, 0.5, 1, 1.25, 1.5, 2.5, 7.5, 20, 500)
x_pg <- c(1:80, step_bits(rep(c(1, 440, 499, 575), each = 9L), -4:4))
xa <- rbind(data.frame(x = x_pg, alph = rep(shapes, each = length(x_pg))),
            data.frame(x = c(exp(runif(n_l, -300, 8)), runif(n_l, 0, 5)),
                       alph = c(10^runif(n_l, -4, 3), sample(shapes, n_l, replace = TRUE))))
xa <- xa[!duplicated(xa), ]
for (i in seq_len(nrow(combos))) add_aux(11, suppressWarnings(pgamma(xa$x, xa$alph, scale = 1,
    lower.tail = combos$lower[i] == 1L, log.p = combos$logp[i] == 1L)), xa$x, xa$alph,
    code = code_of(combos$lower[i], combos$logp[i]))
# pbeta_raw (bratio / TOMS 708) and qbeta: a, b around the 1 / 8 / 40 / 100 switch points
ab <- c(10^runif(n_l, -6, 4), 0.05, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 5, 7.5, 8, 8.5, 12, 15, 20,
        39.5, 40, 40.5, 100, 100.5, 500, 500000)
x_pb <- c(raw_probs(750L * scale), 0.5 - 2^-53, 0.5, 0.29, 0.3, 0.7, 0.1, 0.375, 0.625)
pb <- data.frame(x = x_pb, a = sample(ab, length(x_pb), replace = TRUE), b = sample(ab, length(x_pb), replace = TRUE))
pb <- pb[!duplicated(pb), ]
for (i in seq_len(nrow(combos))) add_aux(12, suppressWarnings(pbeta(pb$x, pb$a, pb$b,
    lower.tail = combos$lower[i] == 1L, log.p = combos$logp[i] == 1L)), pb$x, pb$a, pb$b,
    code = code_of(combos$lower[i], combos$logp[i]))
alpha_qa <- raw_probs(750L * scale)
qa <- data.frame(alpha = alpha_qa, p = sample(ab, length(alpha_qa), replace = TRUE),
                 q = sample(ab, length(alpha_qa), replace = TRUE))
qa <- qa[!duplicated(qa), ]
for (i in seq_len(nrow(combos))) add_aux(13, suppressWarnings(qbeta(qa$alpha, qa$p, qa$q,
    lower.tail = combos$lower[i] == 1L, log.p = combos$logp[i] == 1L)), qa$alpha, qa$p, qa$q,
    code = code_of(combos$lower[i], combos$logp[i]))
# qchisq / qgamma / dgamma: AS 91 start, Phase II, final Newton steps, shape < 1e-10
df_q <- c(1:40, 0.1, 2.5, 1000, 1e6, 1e-10, 2e-10, 0.5)
x_qc <- raw_probs(750L * scale)
d_qc <- sample(df_q, length(x_qc), replace = TRUE)
for (i in seq_len(nrow(combos))) add_aux(14, suppressWarnings(qchisq(x_qc, d_qc,
    lower.tail = combos$lower[i] == 1L, log.p = combos$logp[i] == 1L)), x_qc, d_qc,
    code = code_of(combos$lower[i], combos$logp[i]))
x_norm <- c(rnorm(3000L * scale), seq(-40, 40, length.out = 400L), step_bits(rep(c(0.67448975, 5.65685424949238,
    8.2924, 37.5193, 38.59, 0.67), each = 5L), -2:2), -0.67448975, -5.65685424949238, -8.2924,
    -37.5193, -38.59, 1e300, -1e300, Inf, -Inf, 0, -0.0, 37, 38, 37.6, 37.67, 38.57, 38.58)
for (i in seq_len(nrow(combos))) add_aux(17, suppressWarnings(pnorm(x_norm, lower.tail = combos$lower[i] == 1L,
    log.p = combos$logp[i] == 1L)), x_norm, code = code_of(combos$lower[i], combos$logp[i]))
for (g in 0:1) add_aux(18, suppressWarnings(dnorm(x_norm, log = g == 1L)), x_norm, code = g)
x_qn <- c(raw_probs(750L * scale), -700, -745, -746, -1e-10, -1e5, -36.05, -36.08, 0, Inf, -Inf)
for (i in seq_len(nrow(combos))) add_aux(19, suppressWarnings(qnorm(x_qn, lower.tail = combos$lower[i] == 1L,
    log.p = combos$logp[i] == 1L)), x_qn, code = code_of(combos$lower[i], combos$logp[i]))
x_dg <- c(exp(runif(n_l, -300, 8)), runif(n_l, 0, 5), 0, 1e-300, step_bits(rep(1, 3L), -1:1))
sh_dg <- c(10^runif(n_l, -12, 3), rep(c(0.5, 1, 1.5, 2.5, 5, 20, 500), length(x_dg)))[seq_along(x_dg)]
for (g in 0:1) add_aux(20, suppressWarnings(dgamma(x_dg, sh_dg, log = g == 1L)), x_dg, sh_dg, code = g)
x_qg <- raw_probs(1000L * scale)
sh_qg <- c(10^runif(1000L * scale, -12, 3), rep(c(0.5, 1, 1.5, 2.5, 5, 20, 500, 5e5), length(x_qg)))[seq_along(x_qg)]
for (i in seq_len(nrow(combos))) add_aux(21, suppressWarnings(qgamma(x_qg, sh_qg, scale = 1,
    lower.tail = combos$lower[i] == 1L, log.p = combos$logp[i] == 1L)), x_qg, sh_qg,
    code = code_of(combos$lower[i], combos$logp[i]))
aux <- setNames(lapply(c("fn", "a1", "a2", "a3", "code", "expected"), function(key)
    unlist(lapply(aux_chunks, `[[`, key), use.names = FALSE)),
    c("fn", "a1", "a2", "a3", "code", "expected"))
rm(aux_chunks)

n_chi <- length(chi[[1L]])
n_q <- length(q[[1L]])
n_aux <- length(aux[[1L]])
stopifnot(all(lengths(chi) == n_chi), all(lengths(q) == n_q), all(lengths(aux) == n_aux))
stopifnot(n_chi > 0L, n_q > 0L, n_aux > 0L, all(is.finite(unlist(chi[3:5]))), all(is.finite(unlist(q[4:6]))),
          all(is.finite(unlist(aux[c(1L, 5L)]))), !any(is.nan(unlist(aux[2:4]))))
con <- file(file.path(out, "rdist.bits"), "wb")
writeBin(as.integer(c(0x52444953L, 1L, n_chi, n_q, n_aux)), con, size = 4L, endian = "little")
for (v in chi) writeBin(as.double(v), con, size = 8L, endian = "little")
for (v in q) writeBin(as.double(v), con, size = 8L, endian = "little")
for (v in aux) writeBin(as.double(v), con, size = 8L, endian = "little")
close(con)
bytes <- 20 + 48 * n_chi + 56 * n_q + 48 * n_aux
stopifnot(file.size(file.path(out, "rdist.bits")) == bytes)
cat(sprintf("ORACLE_PASS pchisq=%d qf=%d aux=%d bytes=%d\n", n_chi, n_q, n_aux, bytes))
cat("PCHISQ_CATEGORIES 1=log_spaced 2=switch_points 3=integer_x 4=local_grid 5=special 6=random\n")
cat("QF_CATEGORIES 1=common_p_all_pairs 2=fine_p_rotating_pairs 3=df2_gt_4e5 4=df1_gt_4e5 5=special 6=random\n")
cat("QF_BY_CATEGORY", paste(names(table(q$category, exclude = NULL)), as.integer(table(q$category, exclude = NULL)),
    sep = "=", collapse = " "), "\n")
cat("PCHISQ_BY_CATEGORY", paste(names(table(chi$category, exclude = NULL)), as.integer(table(chi$category, exclude = NULL)),
    sep = "=", collapse = " "), "\n")
cat("AUX_BY_FN", paste(names(table(aux$fn, exclude = NULL)), as.integer(table(aux$fn, exclude = NULL)),
    sep = "=", collapse = " "), "\n")
