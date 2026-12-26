# Seeded stress coverage from verify/oracle/fitdisp_bits_oracle.R. Keep the RNG
# stream, parameter order and repeated setting; provide real G x n weights for grid.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L, normalizePath(args[1])==getwd(),
          as.character(getRversion())=='4.1.2',as.character(packageVersion('DESeq2'))=='1.34.0')
out <- 'fitdisp.bin'
stopifnot(!file.exists(out))
set.seed(20261125L)
con <- file(out, "wb")
wd <- function(v) writeBin(as.double(v), con, endian = "little", size = 8)
wi <- function(v) writeBin(as.integer(v), con, endian = "little", size = 4)

# ---- designs ---------------------------------------------------------------
mkGroup <- function(n, p) {
  x <- matrix(0, nrow = n, ncol = p)
  x[, 1] <- 1
  if (p > 1) {
    grp <- floor(seq_len(n) * (p - 1) / n)
    for (j in 2:p) x[grp == (j - 2), j] <- 1
  }
  x
}
designs <- list()
designs[[length(designs) + 1]] <- mkGroup(12, 1)
designs[[length(designs) + 1]] <- mkGroup(12, 2)
designs[[length(designs) + 1]] <- mkGroup(12, 3)
designs[[length(designs) + 1]] <- mkGroup(12, 4)
designs[[length(designs) + 1]] <- mkGroup(12, 5)
designs[[length(designs) + 1]] <- mkGroup(12, 6)
designs[[length(designs) + 1]] <- mkGroup(12, 7)
designs[[length(designs) + 1]] <- mkGroup(12, 8)
# factorial ~stage*genotype, 4 stages x 2 genotypes x 3 replicates
fac <- data.frame(
  stage = factor(rep(c("s1", "s2", "s3", "s4"), each = 6)),
  geno = factor(rep(rep(c("BLO", "KID"), each = 3), 4))
)
designs[[length(designs) + 1]] <- model.matrix(~ stage * geno, fac)
designs[[length(designs) + 1]] <- mkGroup(6, 2)      # 5:1 dummy split
designs[[length(designs) + 1]] <- mkGroup(3, 2)
designs[[length(designs) + 1]] <- mkGroup(4, 4)      # square: tinysq gemm path
designs[[length(designs) + 1]] <- mkGroup(3, 3)
designs[[length(designs) + 1]] <- mkGroup(2, 2)
designs[[length(designs) + 1]] <- mkGroup(1, 1)
designs[[length(designs) + 1]] <- cbind(1, rnorm(10))                # continuous
designs[[length(designs) + 1]] <- cbind(1, matrix(rep(c(1, 0, 0), c(3, 2, 2)), 7))  # unbalanced
designs[[length(designs) + 1]] <- cbind(1, matrix(rnorm(40 * 4), 40))            # n=40, p=5
designs[[length(designs) + 1]] <- mkGroup(5, 1)
designs[[length(designs) + 1]] <- mkGroup(16, 6)
designs[[length(designs) + 1]] <- cbind(1, matrix(rnorm(100 * 11), 100))         # n=100, p=12
designs[[length(designs) + 1]] <- cbind(1, rep(c(0, 1), c(2, 6)))               # n=8, 2/6 split
designs[[length(designs) + 1]] <- mkGroup(20, 4)
designs[[length(designs) + 1]] <- mkGroup(30, 7)
designs[[length(designs) + 1]] <- cbind(1, matrix(runif(9 * 5, -2, 2), 9))       # n=9, p=6
# rank-deficient-free mixtures of a binary factor and a continuous covariate
mix <- data.frame(g = factor(rep(c("a", "b", "c"), length.out = 15)), z = rnorm(15))
designs[[length(designs) + 1]] <- model.matrix(~ g + z, mix)                     # n=15, p=4

# ---- inputs per design -----------------------------------------------------
G <- 160
mkInputs <- function(n, G) {
  mu <- matrix(0, G, n)
  y <- matrix(0L, G, n)
  for (g in seq_len(G)) {
    fam <- (g - 1) %% 6
    if (fam == 0) {
      m <- runif(n, 0.5, 300)
    } else if (fam == 1) {
      m <- rep(runif(1, 0.5, 1000), n)
    } else if (fam == 2) {
      m <- 10^runif(n, -0.3, 5)
    } else if (fam == 3) {
      m <- rep(0.5, n)
    } else if (fam == 4) {
      m <- pmax(0.5, exp(rnorm(n, log(50), 1.5)))
    } else {
      m <- rep(c(0.5, 5, 200, 1e4), length.out = n)
    }
    mu[g, ] <- m
    a <- exp(runif(1, -6, 5))
    yy <- rnbinom(n, mu = m, size = 1 / a)
    yy[!is.finite(yy)] <- 0L
    if (g %% 7 == 0 && n > 1) yy[sample.int(n, 1)] <- 0L
    if (g %% 11 == 0) yy <- rep(0L, n)
    y[g, ] <- as.integer(round(yy))
  }
  list(mu = mu, y = y,
       la = runif(G, -9, 6),       # initial log(alpha)
       pm = rnorm(G, -1, 1.5))     # prior mean of log(alpha)
}

inputs <- list()
stopifnot(length(designs)==26L)
wi(length(designs))
for (d in seq_along(designs)) {
  x <- designs[[d]]
  n <- nrow(x)
  ip <- mkInputs(n, G)
  inputs[[d]] <- ip
  wi(c(n, ncol(x), G))
  wd(as.vector(x))
  wd(as.vector(ip$mu))
  wd(as.vector(ip$y))
  wd(ip$la)
  wd(ip$pm)
}

# ---- records ---------------------------------------------------------------
minLogAlpha <- log(1e-8 / 10)
kappa0 <- 1
tol <- 1e-6

# (usePrior, useCR, maxit, prior variance)
settings <- rbind(
  c(0, 1, 0,   1),
  c(1, 1, 0,   0.25),
  c(0, 0, 0,   1),
  c(1, 0, 0,   0.25),
  c(0, 1, 100, 1),      # the gene-est (MLE + Cox-Reid) stage
  c(1, 1, 100, 0.25),   # the MAP stage
  c(1, 1, 100, 1.0),
  c(0, 1, 100, 1),      # intentional repeat of setting 5 in the frozen sequence
  c(1, 0, 100, 0.05),
  c(1, 1, 100, 0.25)    # MAP-like: starts near the prior mean
)

wi(nrow(settings) * length(designs))
for (d in seq_along(designs)) {
  x <- designs[[d]]
  n <- nrow(x)
  ip <- inputs[[d]]
  Gd <- nrow(ip$mu)
  w <- matrix(1, Gd, n)
  for (s in seq_len(nrow(settings))) {
    st <- settings[s, ]
    # Final setting uses jittered starts as their own prior means (not a fitted optimum).
    if (s == nrow(settings)) {
      la <- ip$la + rnorm(Gd, 0, 0.5)
      pm <- la
    } else {
      la <- ip$la
      pm <- ip$pm
    }
    sq <- st[4]
    res <- DESeq2:::fitDispWrapper(
      ySEXP = ip$y, xSEXP = x, mu_hatSEXP = ip$mu, log_alphaSEXP = la,
      log_alpha_prior_meanSEXP = pm, log_alpha_prior_sigmasqSEXP = sq,
      min_log_alphaSEXP = minLogAlpha, kappa_0SEXP = kappa0, tolSEXP = tol,
      maxitSEXP = as.integer(st[3]), usePriorSEXP = as.logical(st[1]),
      weightsSEXP = w, useWeightsSEXP = FALSE, weightThresholdSEXP = 1e-2,
      useCRSEXP = as.logical(st[2]))
    wi(c(d - 1L, as.integer(st[1]), as.integer(st[2]), as.integer(st[3])))
    wd(c(kappa0, tol, minLogAlpha, sq))
    wd(la)
    wd(pm)
    for (g in seq_len(Gd)) {
      wd(c(res$initial_lp[g], res$initial_dlp[g], res$last_lp[g], res$last_dlp[g],
           res$log_alpha[g], res$last_change[g], res$last_d2lp[g]))
      wi(c(res$iter[g], res$iter_accept[g]))
    }
  }
}

# ---- adaptive grid (fitDispGridWrapper) -----------------------------------
#   int32 numGridRecords
#     per record: int32 designId, usePrior; double sq; per gene: double exp(log_alpha)
gridSettings <- expand.grid(usePrior = c(0, 1), sq = c(1, 0.25))
wi(nrow(gridSettings) * length(designs))
for (d in seq_along(designs)) {
  x <- designs[[d]]
  ip <- inputs[[d]]
  Gd <- nrow(ip$mu)
  w <- matrix(1, Gd, nrow(x))
  for (s in seq_len(nrow(gridSettings))) {
    st <- gridSettings[s, ]
    dispGridRes <- DESeq2:::fitDispGridWrapper(
      y = ip$y, x = x, mu = ip$mu,
      logAlphaPriorMean = ip$pm, logAlphaPriorSigmaSq = st$sq,
      usePrior = as.logical(st$usePrior),
      weightsSEXP = w, useWeightsSEXP = FALSE, weightThresholdSEXP = 1e-2,
      useCRSEXP = TRUE)
    wi(c(d - 1L, as.integer(st$usePrior)))
    wd(c(st$sq))
    wd(as.double(dispGridRes))
  }
}
close(con)
cat("wrote", out, "designs:", length(designs), "records:", nrow(settings) * length(designs),
    "grid records:", nrow(gridSettings) * length(designs), "\n")
