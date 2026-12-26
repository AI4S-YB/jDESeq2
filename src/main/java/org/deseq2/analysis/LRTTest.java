package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;

/**
 * nbinomLRT (core.R 1771-1880): fits the reduced-design GLM at the same
 * per-gene dispersion and tests the deviance difference against chi-square
 * with (ncol(full) - ncol(reduced)) degrees of freedom.
 *
 * stat    = 2 * (logLike_full - logLike_reduced)
 *           where logLike = -deviance/2 (pure NB log-likelihood, no
 *           ridge/prior terms, mu from the IRLS fits)
 * pvalue  = pchisq(stat, df, lower.tail=FALSE)
 * beta/SE/lfc come from the FULL fit (standard Wald machinery).
 */
public final class LRTTest {

    private LRTTest() {
    }

    public static class LRTResult {
        public double stat;
        public double pvalue;
        public double logLikeFull;
        public double logLikeReduced;
        public boolean converged;
    }

    /**
     * @param glmFull        the full-design GLM fit at the final dispersion
     * @param counts         raw counts for one gene
     * @param sizeFactors    size factors
     * @param alpha          the gene's final dispersion (dispMAP)
     * @param reducedDesign  the reduced model matrix (m x k, k < p)
     * @param ridge          per-coefficient ridge penalty, natural scale
     * @param df             residual df difference (ncol(full) - ncol(reduced))
     */
    public static LRTResult performLRT(NegativeBinomialGLM.GLMResult glmFull,
                                       int[] counts,
                                       double[] sizeFactors,
                                       double alpha,
                                       RealMatrix reducedDesign,
                                       double[] ridge,
                                       int df) {
        return performLRT(glmFull, counts, sizeFactors, alpha, reducedDesign, ridge, df, null);
    }

    /**
     * Weighted nbinomLRT (one gene): {@code weightsRow} is the gene's row of
     * R's max-normalized {@code weights} matrix (or null). R nbinomLogLike
     * multiplies each density term by the weight; the intercept-only bypass of
     * fitNbinomGLMs becomes
     * {@code log2(rowSums(weights*normalized)/rowSums(weights))}.
     */
    public static LRTResult performLRT(NegativeBinomialGLM.GLMResult glmFull,
                                       int[] counts,
                                       double[] sizeFactors,
                                       double alpha,
                                       RealMatrix reducedDesign,
                                       double[] ridge,
                                       int df,
                                       double[] weightsRow) {
        LRTResult r = new LRTResult();
        if (glmFull == null || Double.isNaN(glmFull.deviance)) {
            r.stat = org.deseq2.math.RDpq.NA_REAL;
            r.pvalue = org.deseq2.math.RDpq.NA_REAL;
            return r;
        }
        // R's nbinomLogLike (core.R) uses the FULL dnbinom log density
        // (dnbinom(y, mu, size=1/alpha, log=TRUE)) — NOT fitBeta's
        // optimization objective which omits -lgamma(y+1) + y*log(mu).
        // The y*log(mu) term does NOT cancel in the full/reduced difference
        // and carries the LRT signal, so both log-likes must be computed
        // from the full density at each fit's mu.
        double llFull = logLikelihood(counts, glmFull, alpha, weightsRow);
        r.logLikeFull = llFull;

        // R's fitNbinomGLMs BYPASS (fitNbinomGLMs.R 96-130): for an
        // intercept-only model with lambda <= 1e-6 (the LRT reduced ~ 1
        // case) there is NO IRLS — beta = log2(rowMeans(normalized counts))
        // (weights all 1) and mu = sizeFactors * 2^beta. This is the plain
        // pooled log-mean, NOT the NB-MLE common mean that an IRLS would
        // find — replicating it is what aligns the LRT statistic with R.
        boolean interceptOnly = reducedDesign.getColumnDimension() == 1;
        double logLikeReduced;
        if (interceptOnly) {
            // fitNbinomGLMs bypass: betaMatrix = log2(rowSums(w * normalized)
            // / rowSums(w)) — rowMeans/rowSums are LDOUBLE accumulations and
            // 2^beta calls glibc pow
            double pooledLog2;
            if (weightsRow == null) {
                double[] norm = new double[counts.length];
                for (int s = 0; s < counts.length; s++) {
                    norm[s] = counts[s] / sizeFactors[s];
                }
                pooledLog2 = org.deseq2.math.GlibcLog2.log2(org.deseq2.math.X87Sum.rRowMean(norm));
            } else {
                org.deseq2.math.X87Sum num = new org.deseq2.math.X87Sum();
                org.deseq2.math.X87Sum den = new org.deseq2.math.X87Sum();
                for (int s = 0; s < counts.length; s++) {
                    num.add(weightsRow[s] * (counts[s] / sizeFactors[s]));
                    den.add(weightsRow[s]);
                }
                pooledLog2 = org.deseq2.math.GlibcLog2.log2(num.sum() / den.sum());
            }
            double llr;
            if (weightsRow == null) {
                org.deseq2.math.X87Sum sum = new org.deseq2.math.X87Sum();
                for (int s = 0; s < counts.length; s++) {
                    double mu = sizeFactors[s]
                            * org.deseq2.math.GlibcPow.pow(2.0, pooledLog2);
                    sum.add(dnbinomLog(counts[s], mu, alpha));
                }
                llr = sum.sum();
            } else {
                org.deseq2.math.X87Sum sum = new org.deseq2.math.X87Sum();
                for (int s = 0; s < counts.length; s++) {
                    double mu = sizeFactors[s]
                            * org.deseq2.math.GlibcPow.pow(2.0, pooledLog2);
                    sum.add(weightsRow[s] * dnbinomLog(counts[s], mu, alpha));
                }
                llr = sum.sum();
            }
            logLikeReduced = llr;
        } else {
            // R fitNbinomGLMs: OLS init on log(norm + 0.1) for full-rank designs
            double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(
                    counts, sizeFactors, reducedDesign);
            NegativeBinomialGLM.GLMResult glmReduced = NegativeBinomialGLM.fitGLM(
                    counts, reducedDesign, sizeFactors, alpha, betaInit, ridge, 1e-8, true,
                    weightsRow);
            if (System.getProperty("deseq2.debug.gene") != null) {
                StringBuilder sb = new StringBuilder("RED conv=" + glmReduced.converged
                        + " iter=" + glmReduced.iterations + " beta=");
                for (double b : glmReduced.beta) {
                    sb.append(String.format("%.10g,", b));
                }
                sb.append(" mu0=" + glmReduced.mu[0]
                        + " llr=" + (Double.isNaN(glmReduced.deviance) ? "NaN"
                        : String.format("%.10g", -0.5 * glmReduced.deviance)));
                System.err.println(sb);
            }
            if (Double.isNaN(glmReduced.deviance)) {
                r.stat = org.deseq2.math.RDpq.NA_REAL;
                r.pvalue = org.deseq2.math.RDpq.NA_REAL;
                return r;
            }
            logLikeReduced = logLikelihood(counts, glmReduced, alpha, weightsRow);
        }
        r.logLikeReduced = logLikeReduced;
        r.stat = 2.0 * (r.logLikeFull - r.logLikeReduced);
        if (System.getProperty("deseq2.debug.gene") != null) {
            System.err.printf("LRT-STAT llFull=%.17g llReduced=%.17g stat=%.17g df=%d%n",
                    r.logLikeFull, logLikeReduced, r.stat, df);
        }
        // R preserves a negative numerical deviance difference; pchisq
        // returns the upper-tail probability 1 without changing the statistic.
        r.pvalue = chiSqUpperTail(r.stat, df);
        r.converged = true; // bypass path is closed-form
        return r;
    }

    static double logLikelihood(int[] counts, NegativeBinomialGLM.GLMResult fit, double alpha) {
        return logLikelihood(counts, fit, alpha, null);
    }

    static double logLikelihood(int[] counts, NegativeBinomialGLM.GLMResult fit, double alpha,
                                double[] weightsRow) {
        // fitNbinomGLMs recomputes ordinary IRLS likelihood at the raw mu.
        // Its optim branch instead computes logLike after mu has been clamped.
        double[] mu = fit.betaLog2 == null && fit.muRaw != null ? fit.muRaw : fit.mu;
        // nbinomLogLike = rowSums(...): LDOUBLE accumulation with the DBL_MAX
        // clamp of rsum
        org.deseq2.math.X87Sum sum = new org.deseq2.math.X87Sum();
        for (int s = 0; s < counts.length; s++) {
            double ll = dnbinomLog(counts[s], mu[s], alpha);
            sum.add(weightsRow == null ? ll : weightsRow[s] * ll);
        }
        return sum.sum();
    }

    private static double log2(double v) {
        return StrictMath.log(v) / StrictMath.log(2.0);
    }

    private static double dnbinomLog(int y, double mu, double alpha) {
        double r = 1.0 / alpha;
        // Gate: R's dnbinom_mu verbatim (stirlerr/bd0/dbinom_raw chain) — the
        // StrictMath form differs in the last ulp against the R reference.
        if (org.deseq2.math.RMath.GLIBC_EXP) {
            return org.deseq2.math.RSpecial.dnbinomMu(y, r, mu);
        }
        return org.deseq2.math.RSpecial.lgammafn(y + r) - org.deseq2.math.RSpecial.lgammafn(r)
                - org.deseq2.math.RSpecial.lgammafn(y + 1.0)
                + r * StrictMath.log(r / (r + mu)) + y * StrictMath.log(mu / (r + mu));
    }

    /** R pchisq(stat, df, lower.tail=FALSE) = Q(df/2, stat/2). */
    public static double chiSqUpperTail(double stat, double df) {
        return org.deseq2.math.RChiSquare.pchisq(stat, df, false, false);
    }
}
