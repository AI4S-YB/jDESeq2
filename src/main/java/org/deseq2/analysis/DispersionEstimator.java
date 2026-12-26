package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.math.RMath;
import org.deseq2.data.DESeqDataSet;
import org.deseq2.math.MathUtils;
import org.deseq2.math.MatrixUtils;
import org.deseq2.math.NegativeBinomial;

/**
 * Estimates dispersion parameters for negative binomial GLM.
 * Implements the fitDisp algorithm from DESeq2.
 */
public class DispersionEstimator {

    // Default parameters (match R DESeq2 exactly)
    private static final double DEFAULT_KAPPA_0 = 1.0;
    private static final double DEFAULT_TOL = 1e-6;  // R's dispTol value from core.R:665
    private static final int DEFAULT_MAXIT = 100;
    private static final double MIN_DISP = 1e-8; // minDisp from R
    private static final double MIN_LOG_ALPHA_HARD = -30.0; // Hard lower bound for proposals (DESeq2.cpp:218)
    private static final double MIN_LOG_ALPHA_BREAK = RMath.glog(MIN_DISP / 10.0); // Breaking condition (core.R:783)
    private static final double MAX_LOG_ALPHA = 10.0; // R's hard upper bound (DESeq2.cpp:222)
    private static final double EPSILON = 1e-4;

    /** Bit-exact DESeq2.cpp fitDisp/fitDispGrid paths (the default); legacy otherwise. */
    private static final boolean STRICT = RMath.GLIBC_EXP;

    /**
     * Result of dispersion estimation including iteration count for convergence detection.
     */
    public static class DispersionResult {
        public final double logAlpha;
        public final int iterations;
        /**
         * R's dispRes$last_lp semantics (DESeq2.cpp fitDisp): the log posterior
         * value held when the loop ended. On the min_log_alpha break path R does
         * NOT update lp before breaking, so this is the PRE-STEP lp, not
         * logPosterior(final logAlpha). Used by the gene-est noIncrease check.
         */
        public final double lastLp;

        public DispersionResult(double logAlpha, int iterations, double lastLp) {
            this.logAlpha = logAlpha;
            this.iterations = iterations;
            this.lastLp = lastLp;
        }
    }

    /**
     * Log posterior of dispersion parameter (on log scale).
     *
     * @param logAlpha log of dispersion parameter
     * @param counts observed counts for one gene
     * @param mu expected means
     * @param logAlphaPriorMean prior mean for log(alpha)
     * @param logAlphaPriorVar prior variance for log(alpha)
     * @param usePrior whether to use prior
     * @param designMatrix design matrix (for Cox-Reid adjustment)
     * @param useCoxReid whether to use Cox-Reid adjustment
     * @return log posterior value
     */
    public static double logPosterior(double logAlpha, int[] counts, double[] mu,
                                     double logAlphaPriorMean, double logAlphaPriorVar,
                                     boolean usePrior, RealMatrix designMatrix, boolean useCoxReid) {
        if (STRICT) {
            // bit-exact DESeq2.cpp log_posterior (FitDispCore)
            boolean cr = useCoxReid && designMatrix != null;
            return FitDispCore.logPosterior(logAlpha, counts, mu,
                    cr ? FitDispCore.Design.forFit(designMatrix) : null,
                    logAlphaPriorMean, logAlphaPriorVar, usePrior, cr);
        }

        double alpha = RMath.gexp(logAlpha);

        // Log-likelihood part (legacy path: -Ddeseq2.glibcexp=0 only).
        // R log_posterior (DESeq2.cpp) uses the CONSTANT-OMITTED NB form, which
        // FitDispCore reproduces bit for bit; this branch keeps the historical
        // dnbinom_mu-based likelihood for the forensic comparison mode. The
        // mu-dependent extra terms (-lgamma(y+1) + y*log(mu)) SHIFT the
        // gene-est optimum (G0002 fuzz_08 flipped 1.1%).
        double llPart = NegativeBinomial.logLikelihood(counts, mu, alpha);

        // Prior part (normal prior on log(alpha))
        double priorPart = 0.0;
        if (usePrior) {
            double diff = logAlpha - logAlphaPriorMean;
            priorPart = -0.5 * diff * diff / logAlphaPriorVar;
        }

        // Cox-Reid adjustment term
        double crTerm = 0.0;
        if (useCoxReid && designMatrix != null) {
            crTerm = computeCoxReidAdjustment(mu, alpha, designMatrix);
        }

        return llPart + priorPart + crTerm;
    }

    /**
     * Computes Cox-Reid adjustment term: -0.5 * log(det(X^T * W * X))
     * where W = diag(mu / (1 + alpha * mu))
     *
     * Matches R implementation: DESeq2.cpp lines 35-46
     *
     * @param mu expected means
     * @param alpha dispersion parameter
     * @param designMatrix design matrix X
     * @return Cox-Reid adjustment term
     */
    private static double computeCoxReidAdjustment(double[] mu, double alpha, RealMatrix designMatrix) {
        int n = mu.length;

        // Compute weights: w = 1 / (1/mu + alpha) = mu / (1 + alpha * mu)
        // R code line 36: w_diag = pow(pow(mu, -1) + alpha, -1)
        double[] weights = new double[n];
        for (int i = 0; i < n; i++) {
            double muInv = 1.0 / mu[i];
            weights[i] = 1.0 / (muInv + alpha);
            // Ensure positive weights
            if (weights[i] <= 0 || !Double.isFinite(weights[i])) {
                weights[i] = 1e-10;
            }
        }

        // Create diagonal weight matrix W
        RealMatrix W = MatrixUtils.createDiagonalMatrix(weights);

        // Compute b = X^T * W * X
        // R code line 45: b = x.t() * (x.each_col() % w_diag)
        RealMatrix XtW = designMatrix.transpose().multiply(W);
        RealMatrix b = XtW.multiply(designMatrix);

        // Compute determinant
        double det = MatrixUtils.determinant(b);

        // Return -0.5 * log(det(b))
        // R code line 46: cr_term = -0.5 * log(det(b))
        if (det > 0 && Double.isFinite(det)) {
            return -0.5 * RMath.glog(det);
        } else {
            // If determinant is non-positive or non-finite, return 0 (no adjustment)
            return 0.0;
        }
    }

    /**
     * Computes derivative of Cox-Reid adjustment w.r.t. alpha (analytical).
     *
     * Matches R implementation: DESeq2.cpp lines 72-86
     *
     * @param mu expected means
     * @param alpha dispersion parameter
     * @param designMatrix design matrix X
     * @return derivative of Cox-Reid term w.r.t. alpha
     */
    private static double computeCoxReidDerivative(double[] mu, double alpha, RealMatrix designMatrix) {
        int n = mu.length;

        // Compute w = 1 / (1/mu + alpha)
        // R code line 73: w_diag = pow(pow(mu, -1) + alpha, -1)
        double[] w = new double[n];
        for (int i = 0; i < n; i++) {
            double muInv = 1.0 / mu[i];
            w[i] = 1.0 / (muInv + alpha);
            if (w[i] <= 0 || !Double.isFinite(w[i])) {
                w[i] = 1e-10;
            }
        }

        // Compute dw/dalpha = -1 / (1/mu + alpha)^2
        // R code line 74: dw_diag = -1.0 * pow(pow(mu, -1) + alpha, -2)
        double[] dw = new double[n];
        for (int i = 0; i < n; i++) {
            double muInv = 1.0 / mu[i];
            double denom = muInv + alpha;
            dw[i] = -1.0 / (denom * denom);
            if (!Double.isFinite(dw[i])) {
                dw[i] = 0.0;
            }
        }

        // Create diagonal matrices
        RealMatrix W = MatrixUtils.createDiagonalMatrix(w);
        RealMatrix dW = MatrixUtils.createDiagonalMatrix(dw);

        // Compute b = X^T * W * X
        // R code line 83: b = x.t() * (x.each_col() % w_diag)
        RealMatrix XtW = designMatrix.transpose().multiply(W);
        RealMatrix b = XtW.multiply(designMatrix);

        // Compute db/dalpha = X^T * dW * X
        // R code line 84: db = x.t() * (x.each_col() % dw_diag)
        RealMatrix XtdW = designMatrix.transpose().multiply(dW);
        RealMatrix db = XtdW.multiply(designMatrix);

        try {
            // Compute d(det(b))/dalpha = det(b) * trace(b^-1 * db)
            // R code line 85: ddetb = ( det(b) * trace(b.i() * db) )
            double det_b = MatrixUtils.determinant(b);
            if (det_b > 0 && Double.isFinite(det_b)) {
                RealMatrix b_inv = MatrixUtils.inverse(b);
                RealMatrix b_inv_db = b_inv.multiply(db);
                double trace = 0.0;
                int dim = b_inv_db.getRowDimension();
                for (int i = 0; i < dim; i++) {
                    trace += b_inv_db.getEntry(i, i);
                }
                double ddetb = det_b * trace;

                // Return -0.5 * ddetb / det(b) = -0.5 * trace(b^-1 * db)
                // R code line 86: cr_term = -0.5 * ddetb / det(b)
                return -0.5 * ddetb / det_b;
            } else {
                return 0.0;
            }
        } catch (Exception e) {
            // If matrix is singular or any numerical issue, return 0
            return 0.0;
        }
    }

    /**
     * Derivative of log posterior with respect to log(alpha).
     *
     * Matches R implementation: DESeq2.cpp lines 68-106
     *
     * @param logAlpha log of dispersion parameter
     * @param counts observed counts
     * @param mu expected means
     * @param logAlphaPriorMean prior mean
     * @param logAlphaPriorVar prior variance
     * @param usePrior whether to use prior
     * @param designMatrix design matrix (for Cox-Reid adjustment)
     * @param useCoxReid whether to use Cox-Reid adjustment
     * @return derivative value
     */
    public static double dLogPosterior(double logAlpha, int[] counts, double[] mu,
                                      double logAlphaPriorMean, double logAlphaPriorVar,
                                      boolean usePrior, RealMatrix designMatrix, boolean useCoxReid) {
        if (STRICT) {
            // bit-exact DESeq2.cpp dlog_posterior (FitDispCore)
            boolean cr = useCoxReid && designMatrix != null;
            return FitDispCore.dlogPosterior(logAlpha, counts, mu,
                    cr ? FitDispCore.Design.forFit(designMatrix) : null,
                    logAlphaPriorMean, logAlphaPriorVar, usePrior, cr);
        }

        // Legacy path (reached only with -Ddeseq2.glibcexp=0): derivative of
        // the dnbinom_mu-based log-likelihood w.r.t. alpha.
        double alpha = RMath.gexp(logAlpha);
        double dllDalpha = 0.0;
        for (int i = 0; i < counts.length; i++) {
            dllDalpha += NegativeBinomial.dLogLikelihoodDAlpha(counts[i], mu[i], alpha);
        }

        // Cox-Reid derivative w.r.t. alpha (analytical)
        // R code line 86: cr_term = -0.5 * ddetb / det(b)
        double crDerivDalpha = 0.0;
        if (useCoxReid && designMatrix != null) {
            crDerivDalpha = computeCoxReidDerivative(mu, alpha, designMatrix);
        }

        // Chain rule: d/d(log alpha) = d/dalpha * alpha
        // R code line 105: return (ll_part + cr_term) * alpha + prior_part
        double dllDlogAlpha = (dllDalpha + crDerivDalpha) * alpha;

        // Prior part (already w.r.t. log alpha)
        // R code line 100: prior_part = -1.0 * (log_alpha - log_alpha_prior_mean)/log_alpha_prior_sigmasq
        double priorPart = 0.0;
        if (usePrior) {
            priorPart = -(logAlpha - logAlphaPriorMean) / logAlphaPriorVar;
        }

        return dllDlogAlpha + priorPart;
    }

    /**
     * Fits dispersion for a single gene using line search with Armijo rule.
     * Returns full result including iteration count for convergence detection.
     *
     * @param counts observed counts for the gene
     * @param mu expected means (from GLM fit)
     * @param initialLogAlpha initial guess for log(alpha)
     * @param logAlphaPriorMean prior mean (for MAP estimation)
     * @param logAlphaPriorVar prior variance
     * @param usePrior whether to use prior (false for MLE, true for MAP)
     * @param designMatrix design matrix (for Cox-Reid adjustment)
     * @param useCoxReid whether to use Cox-Reid adjustment
     * @return DispersionResult with fitted log(alpha) and iteration count
     */
    public static DispersionResult fitDispersionWithIter(int[] counts, double[] mu,
                                                         double initialLogAlpha,
                                                         double logAlphaPriorMean,
                                                         double logAlphaPriorVar,
                                                         boolean usePrior,
                                                         RealMatrix designMatrix,
                                                         boolean useCoxReid) {
        if (counts.length != mu.length) {
            throw new IllegalArgumentException("Counts and mu must have same length");
        }

        if (STRICT) {
            // bit-exact DESeq2.cpp fitDisp (FitDispCore): Armijo line search
            // with the same kappa, tolerance, iteration bound and reporting
            // of last_lp on every break path.
            boolean cr = useCoxReid && designMatrix != null;
            FitDispCore.FitResult fr = FitDispCore.fitDisp(counts, mu,
                    cr ? FitDispCore.Design.forFit(designMatrix) : null,
                    initialLogAlpha, logAlphaPriorMean, logAlphaPriorVar,
                    MIN_LOG_ALPHA_BREAK, DEFAULT_KAPPA_0, DEFAULT_TOL, DEFAULT_MAXIT,
                    usePrior, cr);
            return new DispersionResult(fr.logAlpha, fr.iter, fr.lastLp);
        }

        double logAlpha = initialLogAlpha;
        double kappa = DEFAULT_KAPPA_0;
        int iter;
        int iterAccept = 0;  // Count accepted proposals (R: iter_accept)
        double lp = 0.0;
        double dlp = 0.0;

        // Check if debug logging is enabled
        String debugGene = System.getProperty("deseq2.debug.gene");
        boolean isDebug = debugGene != null;

        for (iter = 0; iter < DEFAULT_MAXIT; iter++) {
            // Current log posterior and gradient
            // (pure recomputation at the same point — equals R's incremental update)
            lp = logPosterior(logAlpha, counts, mu, logAlphaPriorMean,
                                    logAlphaPriorVar, usePrior, designMatrix, useCoxReid);
            dlp = dLogPosterior(logAlpha, counts, mu, logAlphaPriorMean,
                                      logAlphaPriorVar, usePrior, designMatrix, useCoxReid);

            if (isDebug) {
                System.err.println(String.format("  Iter %d: logAlpha=%.17g, lp=%.17g, dlp=%.17g, kappa=%.17g",
                                                 iter, logAlpha, lp, dlp, kappa));
            }

            // Propose new value
            // R code line 215: a_propose = a + kappa * dlp
            double logAlphaPropose = logAlpha + kappa * dlp;

            // Clip to valid range (hard bounds for numerical stability)
            // R code lines 218-224: Both checks use the ORIGINAL a_propose value
            // IMPORTANT: Don't recalculate logAlphaPropose between checks - just adjust kappa
            if (logAlphaPropose < MIN_LOG_ALPHA_HARD) {
                kappa = (MIN_LOG_ALPHA_HARD - logAlpha) / dlp;
            }
            if (logAlphaPropose > MAX_LOG_ALPHA) {
                kappa = (MAX_LOG_ALPHA - logAlpha) / dlp;
            }

            // Armijo rule check
            // R code line 225: Evaluate with adjusted kappa: log_posterior(a + kappa*dlp, ...)
            // After kappa adjustment, recalculate the actual position
            double lpPropose = logPosterior(logAlpha + kappa * dlp, counts, mu,
                                           logAlphaPriorMean, logAlphaPriorVar, usePrior,
                                           designMatrix, useCoxReid);

            // theta(kappa) = -lp(proposed)
            // theta_hat(kappa) = -lp - kappa * epsilon * dlp^2
            double thetaKappa = -lpPropose;
            double thetaHatKappa = -lp - kappa * EPSILON * dlp * dlp;

            // R code line 229: if (theta_kappa <= theta_hat_kappa)
            if (thetaKappa <= thetaHatKappa) {
                // Accept step
                // R code line 232: a = a + kappa * dlp
                iterAccept++;  // Count accepted proposals
                logAlpha = logAlpha + kappa * dlp;  // Use adjusted kappa, not original proposal

                // R code line 235: change = lpnew - lp
                double change = lpPropose - lp;

                if (isDebug) {
                    System.err.println(String.format("    ACCEPT: change=%.10f, tol=%.2e, iterAccept=%d", change, DEFAULT_TOL, iterAccept));
                }

                // Check convergence
                // R code line 236: if (change < tol)
                if (change < DEFAULT_TOL) {
                    if (isDebug) {
                        System.err.println(String.format("    CONVERGED at iter %d", iter + 1));
                    }
                    // R last_lp = lpnew (C++ sets lp = lpnew before breaking)
                    return new DispersionResult(logAlpha, iter + 1, lpPropose);
                }

                // Check if going to -infinity
                // R code line 242-243: breaks if log(alpha) < log(minDisp/10)
                // This is different from the hard bound (-30) used for proposals
                if (logAlpha < MIN_LOG_ALPHA_BREAK) {
                    // R last_lp semantics: C++ breaks WITHOUT updating lp —
                    // the pre-step value, not logPosterior(final a) (D3)
                    return new DispersionResult(logAlpha, iter + 1, lp);
                }

                // Update for next iteration
                lp = lpPropose;
                dlp = dLogPosterior(logAlpha, counts, mu, logAlphaPriorMean,
                                   logAlphaPriorVar, usePrior, designMatrix, useCoxReid);

                // Increase step size slightly
                // R code line 249: kappa = fmin(kappa * 1.1, kappa_0)
                kappa = Math.min(kappa * 1.1, DEFAULT_KAPPA_0);

                // Every 5 accepts, halve kappa to prevent overshooting
                // R code lines 250-254
                if (iterAccept % 5 == 0) {
                    kappa = kappa / 2.0;
                    if (isDebug) {
                        System.err.println(String.format("    HALVE kappa at accept %d: kappa=%.6f", iterAccept, kappa));
                    }
                }
            } else {
                // Reject step, decrease step size
                // R code line 257: kappa = kappa / 2.0
                kappa *= 0.5;
            }
            // NOTE: Do NOT add early stopping for small kappa - R doesn't have this!
            // Let the algorithm run until convergence or maxit
        }

        // Hit max iterations: R last_lp = lp at loop end (updated on accepts)
        return new DispersionResult(logAlpha, DEFAULT_MAXIT, lp);
    }

    /**
     * Fits dispersion for a single gene using line search with Armijo rule.
     * Backward compatibility method that returns only log(alpha).
     *
     * @param counts observed counts for the gene
     * @param mu expected means (from GLM fit)
     * @param initialLogAlpha initial guess for log(alpha)
     * @param logAlphaPriorMean prior mean (for MAP estimation)
     * @param logAlphaPriorVar prior variance
     * @param usePrior whether to use prior (false for MLE, true for MAP)
     * @param designMatrix design matrix (for Cox-Reid adjustment)
     * @param useCoxReid whether to use Cox-Reid adjustment
     * @return fitted log(alpha)
     */
    public static double fitDispersion(int[] counts, double[] mu,
                                      double initialLogAlpha,
                                      double logAlphaPriorMean,
                                      double logAlphaPriorVar,
                                      boolean usePrior,
                                      RealMatrix designMatrix,
                                      boolean useCoxReid) {
        DispersionResult result = fitDispersionWithIter(counts, mu, initialLogAlpha,
                                                        logAlphaPriorMean, logAlphaPriorVar,
                                                        usePrior, designMatrix, useCoxReid);
        return result.logAlpha;
    }

    /**
     * Fits dispersion for a single gene (without design matrix - no Cox-Reid).
     *
     * @param counts observed counts for the gene
     * @param mu expected means (from GLM fit)
     * @param initialLogAlpha initial guess for log(alpha)
     * @param logAlphaPriorMean prior mean (for MAP estimation)
     * @param logAlphaPriorVar prior variance
     * @param usePrior whether to use prior (false for MLE, true for MAP)
     * @return fitted log(alpha)
     */
    public static double fitDispersion(int[] counts, double[] mu,
                                      double initialLogAlpha,
                                      double logAlphaPriorMean,
                                      double logAlphaPriorVar,
                                      boolean usePrior) {
        // Call the full version without Cox-Reid
        return fitDispersion(counts, mu, initialLogAlpha, logAlphaPriorMean,
                           logAlphaPriorVar, usePrior, null, false);
    }

    /**
     * Fits dispersion for a single gene (without design matrix - no Cox-Reid).
     * Returns full result including iteration count.
     *
     * @param counts observed counts for the gene
     * @param mu expected means (from GLM fit)
     * @param initialLogAlpha initial guess for log(alpha)
     * @param logAlphaPriorMean prior mean (for MAP estimation)
     * @param logAlphaPriorVar prior variance
     * @param usePrior whether to use prior (false for MLE, true for MAP)
     * @return DispersionResult with fitted log(alpha) and iteration count
     */
    public static DispersionResult fitDispersionWithIter(int[] counts, double[] mu,
                                                         double initialLogAlpha,
                                                         double logAlphaPriorMean,
                                                         double logAlphaPriorVar,
                                                         boolean usePrior) {
        // Call the full version without Cox-Reid
        return fitDispersionWithIter(counts, mu, initialLogAlpha, logAlphaPriorMean,
                                    logAlphaPriorVar, usePrior, null, false);
    }

    /**
     * Fits dispersion using grid search (fallback for non-converged genes).
     * Matches R's fitDispGrid: two-level grid search (coarse then fine).
     *
     * @param counts observed counts for the gene
     * @param mu expected means (from GLM fit)
     * @param logAlphaPriorMean prior mean (for MAP estimation)
     * @param logAlphaPriorVar prior variance
     * @param usePrior whether to use prior
     * @param designMatrix design matrix (for Cox-Reid adjustment)
     * @param useCoxReid whether to use Cox-Reid adjustment
     * @return fitted log(alpha) from grid search
     */
    public static double fitDispersionGrid(int[] counts, double[] mu,
                                          double logAlphaPriorMean,
                                          double logAlphaPriorVar,
                                          boolean usePrior,
                                          RealMatrix designMatrix,
                                          boolean useCoxReid) {
        if (STRICT) {
            // bit-exact DESeq2.cpp fitDispGrid via fitDispGridWrapper: coarse
            // seq(log(1e-8), log(max(10, n)), length = 20), fine armadillo
            // linspace, first-maximum tie-breaking.
            boolean cr = useCoxReid && designMatrix != null;
            return FitDispCore.fitDispGrid(counts, mu,
                    cr ? FitDispCore.Design.forFit(designMatrix) : null,
                    logAlphaPriorMean, logAlphaPriorVar, usePrior, cr);
        }

        // Check if debug mode for grid search
        String debugGrid = System.getProperty("deseq2.debug.grid");
        boolean isDebugGrid = debugGrid != null && debugGrid.equals("true");

        // R code: wrappers.R lines 70-72
        double minLogAlpha = RMath.glog(MIN_DISP); // log(1e-8)
        double maxLogAlpha = RMath.glog(Math.max(10.0, counts.length)); // log(max(10, ncol(y)))
        int gridSize = 20;

        if (isDebugGrid) {
            System.err.println("\n=== Grid Search Debug ===");
            System.err.println("minLogAlpha: " + minLogAlpha + " (alpha=" + RMath.gexp(minLogAlpha) + ")");
            System.err.println("maxLogAlpha: " + maxLogAlpha + " (alpha=" + RMath.gexp(maxLogAlpha) + ")");
        }

        // Create coarse grid
        double[] coarseGrid = new double[gridSize];
        for (int i = 0; i < gridSize; i++) {
            coarseGrid[i] = minLogAlpha + (maxLogAlpha - minLogAlpha) * i / (gridSize - 1);
        }

        // Evaluate log posterior at each coarse grid point
        double[] coarseLogPost = new double[gridSize];
        double maxCoarseLogPost = Double.NEGATIVE_INFINITY;
        int maxCoarseIdx = 0;

        for (int i = 0; i < gridSize; i++) {
            coarseLogPost[i] = logPosterior(coarseGrid[i], counts, mu,
                                           logAlphaPriorMean, logAlphaPriorVar, usePrior,
                                           designMatrix, useCoxReid);
            if (coarseLogPost[i] > maxCoarseLogPost) {
                maxCoarseLogPost = coarseLogPost[i];
                maxCoarseIdx = i;
            }
        }

        // Create fine grid around coarse maximum
        // R code: DESeq2.cpp line 503
        double delta = (maxLogAlpha - minLogAlpha) / (gridSize - 1);
        double fineMin = coarseGrid[maxCoarseIdx] - delta;
        double fineMax = coarseGrid[maxCoarseIdx] + delta;

        double[] fineGrid = new double[gridSize];
        for (int i = 0; i < gridSize; i++) {
            fineGrid[i] = fineMin + (fineMax - fineMin) * i / (gridSize - 1);
        }

        // Evaluate log posterior at each fine grid point
        double[] fineLogPost = new double[gridSize];
        double maxFineLogPost = Double.NEGATIVE_INFINITY;
        int maxFineIdx = 0;

        for (int i = 0; i < gridSize; i++) {
            fineLogPost[i] = logPosterior(fineGrid[i], counts, mu,
                                         logAlphaPriorMean, logAlphaPriorVar, usePrior,
                                         designMatrix, useCoxReid);
            if (fineLogPost[i] > maxFineLogPost) {
                maxFineLogPost = fineLogPost[i];
                maxFineIdx = i;
            }
        }

        // Return fine grid maximum
        // R code: DESeq2.cpp line 509
        return fineGrid[maxFineIdx];
    }

    /**
     * Estimates gene-wise dispersions for all genes.
     * This is the first step in dispersion estimation.
     *
     * @param dds DESeqDataSet
     * @param muMatrix matrix of expected means (genes x samples)
     */
    public static void estimateDispersionsGeneEst(DESeqDataSet dds, double[][] muMatrix) {
        int numGenes = dds.getNumGenes();
        double[] dispGeneEst = new double[numGenes];

        // Compute maxDisp to match R's behavior (R code: max(10, ncol(object)))
        double maxDisp = Math.max(10.0, dds.getNumSamples());

        for (int i = 0; i < numGenes; i++) {
            int[] counts = dds.getCounts().getGeneCounts(i);
            double[] mu = muMatrix[i];

            // Initial guess using rough dispersion estimate (method of moments)
            // R code: roughDispEstimate = rowSums( ((y - mu)^2 - mu) / mu^2 ) / (m - p)
            // where m = numSamples, p = numCoefficients
            double roughDisp = 0.0;
            int m = mu.length;
            int p = 2; // Number of coefficients in design matrix (intercept + condition)

            for (int j = 0; j < m; j++) {
                double y = counts[j];
                double muVal = Math.max(1.0, mu[j]); // Must be positive (R: pmax(1, mu))
                double term = ((y - muVal) * (y - muVal) - muVal) / (muVal * muVal);
                roughDisp += term;
            }
            roughDisp = Math.max(0.0, roughDisp / (m - p)); // Ensure non-negative

            // Clamp initial guess to [minDisp, maxDisp]
            // R code line 735: alpha_init <- pmin(pmax(minDisp, alpha_hat), maxDisp)
            double alphaInit = Math.max(MIN_DISP, Math.min(roughDisp, maxDisp));
            double initialLogAlpha = RMath.glog(alphaInit);

            // Fit MLE (no prior)
            double logAlpha = fitDispersion(counts, mu, initialLogAlpha,
                                           0.0, 1.0, false);

            dispGeneEst[i] = RMath.gexp(logAlpha);

            // Clamp to [minDisp, maxDisp] to match R's behavior
            // R code line 855: dispGeneEst <- pmin(pmax(dispGeneEst, minDisp), maxDisp)
            dispGeneEst[i] = Math.max(MIN_DISP, Math.min(dispGeneEst[i], maxDisp));

            // Ensure positive and finite
            if (!MathUtils.isFinite(dispGeneEst[i]) || dispGeneEst[i] <= 0) {
                dispGeneEst[i] = 0.01; // Default fallback
            }
        }

        dds.setDispersionGeneEst(dispGeneEst);
    }

    /**
     * Estimates gene-wise dispersions using IRLS-fitted mu values.
     * This provides more accurate dispersion estimates.
     *
     * Implements R's convergence validation and grid search fallback (core.R lines 834-854).
     *
     * @param dds DESeqDataSet
     * @param glmResults GLM fitting results for all genes
     */
    /** R modelMatrixGroups: unique design row patterns; linearMu holds when
     *  the number of unique patterns equals the number of coefficients
     *  (one-way layout), and there are no observation weights. */
    private static boolean hasOneRowGroupPerCoefficient(RealMatrix designMatrix) {
        int n = designMatrix.getRowDimension();
        int p = designMatrix.getColumnDimension();
        java.util.Set<String> groups = new java.util.HashSet<>();
        for (int i = 0; i < n; i++) {
            StringBuilder sb = new StringBuilder();
            for (int j = 0; j < p; j++) {
                sb.append(designMatrix.getEntry(i, j)).append(';');
            }
            groups.add(sb.toString());
            if (groups.size() > p) {
                return false;
            }
        }
        return groups.size() == p;
    }

    /**
     * The mu the MAP consumes (core.R:998 ← the assay stored by
     * estimateDispersionsGeneEst at core.R:844): for one-way layouts the
     * linearModelMuNormalized projection (identity-link OLS on the
     * normalized counts, scaled by size factors), otherwise the initial
     * GLM fit's mu (alpha_hat = the rough init) — both clamped at minmu.
     * NOT a dispGeneEst refit: no GLM re-fit happens between the gene-est
     * and MAP stages in DESeq2 1.34.
     */
    public static double[][] mapInputMu(DESeqDataSet dds, RealMatrix designMatrix,
                                        NegativeBinomialGLM.GLMResult[] initialGLMs) {
        return mapInputMu(dds, designMatrix, initialGLMs, false);
    }

    /**
     * With {@code useWeights} the linear model path is disabled (R core.R:755-757:
     * {@code if (useWeights) linearMu <- FALSE}) and the initial GLM mu is
     * used for every gene; the linear path multiplies by the nf row
     * (linearModelMuNormalized) instead of the size factors.
     */
    public static double[][] mapInputMu(DESeqDataSet dds, RealMatrix designMatrix,
                                        NegativeBinomialGLM.GLMResult[] initialGLMs,
                                        boolean useWeights) {
        int numGenes = dds.getNumGenes();
        int numSamples = dds.getNumSamples();
        double[][] mu = new double[numGenes][];
        if (!useWeights && hasOneRowGroupPerCoefficient(designMatrix)) {
            double[][] norm = new double[numGenes][numSamples];
            for (int i = 0; i < numGenes; i++) {
                int[] counts = dds.getCounts().getGeneCounts(i);
                double[] nf = dds.nfRow(i);
                for (int j = 0; j < numSamples; j++) {
                    norm[i][j] = counts[j] / nf[j];
                }
            }
            double[][] muLinear = DispersionInitializer.linearModelMu(norm, designMatrix);
            for (int i = 0; i < numGenes; i++) {
                double[] nf = dds.nfRow(i);
                mu[i] = new double[numSamples];
                for (int j = 0; j < numSamples; j++) {
                    mu[i][j] = Math.max(muLinear[i][j] * nf[j], 0.5);
                }
            }
        } else {
            for (int i = 0; i < numGenes; i++) {
                mu[i] = new double[numSamples];
                for (int j = 0; j < numSamples; j++) {
                    mu[i][j] = Math.max(initialGLMs[i].mu[j], 0.5);
                }
            }
        }
        return mu;
    }

    public static void estimateDispersionsGeneEstWithGLM(DESeqDataSet dds,
                                                         NegativeBinomialGLM.GLMResult[] glmResults) {
        estimateDispersionsGeneEstWithGLM(dds, dds.getDesignMatrix(), glmResults,
                null, DEFAULT_WEIGHT_THRESHOLD, null);
    }

    /** R's gene-est weightThreshold default (core.R:658). */
    public static final double DEFAULT_WEIGHT_THRESHOLD = 1e-2;

    /** dispGeneEst + the dispGeneIter column of estimateDispersionsGeneEst. */
    public static final class GeneEstStage {
        public final double[] dispGeneEst;
        public final double[] dispIter;

        GeneEstStage(double[] dispGeneEst, double[] dispIter) {
            this.dispGeneEst = dispGeneEst;
            this.dispIter = dispIter;
        }
    }

    /**
     * Weighted gene-est: {@code ow == null} is the unweighted fit; with weights
     * the mu feeding the alpha ascent is the (caller-fitted) initial GLM mu —
     * R sets linearMu &lt;- FALSE when useWeights — and the line search and grid
     * refit run with the max-normalized weights clamped at 1e-6
     * (core.R:703 {@code weights <- pmax(weights, 1e-6)}).
     *
     * @param excludedRows mcols$allZero rows (raw zeros plus weightsFail); they
     *                     stay NA like R's buildDataFrameWithNARows, or null
     */
    public static GeneEstStage estimateDispersionsGeneEstWithGLM(DESeqDataSet dds,
                                                         RealMatrix designMatrix,
                                                         NegativeBinomialGLM.GLMResult[] glmResults,
                                                         ObservationWeights ow,
                                                         double weightThreshold,
                                                         boolean[] excludedRows) {
        int numGenes = dds.getNumGenes();
        double[] dispGeneEst = new double[numGenes];
        double[] dispIterOut = new double[numGenes];
        java.util.Arrays.fill(dispIterOut, Double.NaN);
        boolean useWeights = ow != null && ow.useWeights;

        // NOTE: We use DispersionInitializer.getInitialAlpha here (which uses min(roughDisp, momentsDisp))
        // even though DESeqAnalysis uses momentsDisp only. This "inconsistency" is necessary -
        // using the same method in both places causes accuracy to drop to 49.10%.
        double maxDisp = Math.max(10.0, dds.getNumSamples());
        double minDisp = 1e-8;
        double[] alphaInit = DispersionInitializer.getInitialAlpha(dds, designMatrix, minDisp,
                maxDisp, excludedRows);

        // Check if debug logging is enabled for specific gene
        String debugGene = System.getProperty("deseq2.debug.gene");

        // R: linearMu <- nlevels(modelMatrixGroups(modelMatrix)) == ncol(modelMatrix)
        // (and !useWeights). When the design has exactly one unique row pattern
        // per coefficient (one-way layout), the mu feeding the alpha ascent is
        // linearModelMuNormalized: the OLS projection of the normalized counts
        // scaled by size factors — NOT the GLM fit. Different mu shifts the
        // whole fitDisp trajectory (dispIter, convergence, grid fallback).
        boolean linearMu = !useWeights && hasOneRowGroupPerCoefficient(designMatrix);
        double[][] muLinear = null;
        int numSamples = dds.getNumSamples();
        if (linearMu) {
            double[][] norm = new double[numGenes][numSamples];
            for (int i = 0; i < numGenes; i++) {
                int[] counts = dds.getCounts().getGeneCounts(i);
                double[] nf = dds.nfRow(i);
                for (int j = 0; j < numSamples; j++) {
                    norm[i][j] = counts[j] / nf[j];
                }
            }
            muLinear = DispersionInitializer.linearModelMu(norm, designMatrix);
        }

        // Bulk decision dump target (verify tooling)
        java.io.PrintWriter decisionDump = null;
        String dumpPath = System.getProperty("deseq2.dump.decisions");
        if (dumpPath != null) {
            try {
                decisionDump = new java.io.PrintWriter(new java.io.FileWriter(dumpPath));
                decisionDump.println("gene,alphaInit,initialLogAlpha,initial_lp,last_lp,"
                        + "threshold,noIncrease,logAlphaFinal,dispIter,mu1;mu2;mu3;mu4;mu5;mu6,glmConverged");
            } catch (java.io.IOException e) {
                System.err.println("Cannot open decision dump " + dumpPath + ": " + e.getMessage());
            }
        }

        // getGeneNames() returns a defensive copy. Only diagnostics need it.
        java.util.List<String> geneNames = debugGene != null || decisionDump != null
                ? dds.getCounts().getGeneNames() : null;
        for (int i = 0; i < numGenes; i++) {
            int[] counts = dds.getCounts().getGeneCounts(i);

            // R works on objectNZ = object[!allZero]: genes whose counts are
            // all zero never enter the line search and keep NA for dispGeneEst
            // (buildDataFrameWithNARows).
            boolean allZeroGene = true;
            for (int c : counts) {
                if (c != 0) {
                    allZeroGene = false;
                    break;
                }
            }
            if (allZeroGene || (excludedRows != null && excludedRows[i])) {
                dispGeneEst[i] = org.deseq2.math.RDpq.NA_REAL;
                continue;
            }

            double[] mu;
            if (muLinear != null) {
                // linearModelMuNormalized: mu * nf row, clamped at minmu
                mu = new double[numSamples];
                double[] nf = dds.nfRow(i);
                for (int j = 0; j < numSamples; j++) {
                    mu[j] = muLinear[i][j] * nf[j];
                    if (mu[j] < 0.5) {
                        mu[j] = 0.5;
                    }
                }
            } else {
                mu = glmResults[i].mu;
            }

            // Use gene-specific initial alpha value
            double initialLogAlpha = RMath.glog(alphaInit[i]);

            String geneName = geneNames == null ? null : geneNames.get(i);
            boolean isDebugGene = debugGene != null && geneName.equals(debugGene);

            if (isDebugGene) {
                System.err.println("\n=== Debug Gene: " + debugGene + " ===");
                System.err.println("initial_alpha: " + alphaInit[i]);
                System.err.println("initial_logAlpha: " + initialLogAlpha);
                System.err.println("mu values: " + java.util.Arrays.toString(mu));
            }

            // Weighted runs go straight through the bit-exact FitDispCore with
            // the clamped weights row (core.R:703 pmax(weights, 1e-6)); the
            // unweighted path keeps the historical strict/legacy switch.
            FitDispCore.Design coreDesign = useWeights
                    ? FitDispCore.Design.forFit(designMatrix) : null;
            FitDispCore.Weights geneW = null;
            if (useWeights) {
                double[] clamped = new double[numSamples];
                for (int j = 0; j < numSamples; j++) {
                    clamped[j] = Math.max(ow.row[i][j], 1e-6);
                }
                geneW = FitDispCore.Weights.of(coreDesign, clamped, weightThreshold);
            }

            // Compute initial log posterior for convergence validation
            // R code line 835: noIncrease <- last_lp < initial_lp + abs(initial_lp)/1e6
            double initial_lp = useWeights
                    ? FitDispCore.logPosterior(initialLogAlpha, counts, mu, coreDesign,
                            0.0, 1.0, false, true, geneW)
                    : logPosterior(initialLogAlpha, counts, mu,
                                           0.0, 1.0, false, designMatrix, true);

            if (isDebugGene) {
                System.err.println("initial_lp: " + initial_lp);
            }

            // Fit MLE with Cox-Reid adjustment (critical for accurate estimation!)
            // Without Cox-Reid, optimization often fails to converge correctly
            DispersionResult result;
            if (useWeights) {
                FitDispCore.FitResult fr = FitDispCore.fitDisp(counts, mu, coreDesign,
                        initialLogAlpha, 0.0, 1.0, MIN_LOG_ALPHA_BREAK,
                        DEFAULT_KAPPA_0, DEFAULT_TOL, DEFAULT_MAXIT, false, true, geneW);
                result = new DispersionResult(fr.logAlpha, fr.iter, fr.lastLp);
            } else {
                result = fitDispersionWithIter(counts, mu, initialLogAlpha,
                        0.0, 1.0, false, designMatrix, true);
            }

            double logAlpha = result.logAlpha;
            int dispIter = result.iterations;
            dispIterOut[i] = dispIter;

            if (isDebugGene) {
                System.err.println("After optimization:");
                System.err.println("  optimized_logAlpha: " + logAlpha);
                System.err.println("  optimized_alpha: " + RMath.gexp(logAlpha));
                System.err.println("  dispIter: " + dispIter);
            }

            // Compute final log posterior
            // R's dispRes$last_lp: comes from fitDisp (C++), which on the
            // min_log_alpha break path holds the PRE-STEP lp (D3).
            double last_lp = result.lastLp;

            if (isDebugGene) {
                System.err.println("  last_lp: " + last_lp);
            }

            // R code lines 834-837: Convergence validation
            // Don't accept moves if log posterior didn't increase by more than one millionth
            // Note: R's niter=1 (outer loop iteration count), which is always 1 in our implementation
            // So we always apply this validation when noIncrease is true
            double threshold = initial_lp + Math.abs(initial_lp) / 1e6;
            double improvement = last_lp - initial_lp;
            boolean noIncrease = last_lp < threshold;

            // Bulk decision dump (verify tooling): one line per gene with the
            // noIncrease inputs, for Java-vs-R decision parity analysis.
            if (decisionDump != null) {
                StringBuilder mus = new StringBuilder();
                for (int j = 0; j < mu.length; j++) {
                    mus.append(j == 0 ? "" : ";").append(mu[j]);
                }
                decisionDump.printf("%s,%.17g,%.17g,%.17g,%.17g,%.17g,%b,%.17g,%d,%s,%b%n",
                        geneName, alphaInit[i], initialLogAlpha, initial_lp,
                        last_lp, threshold, noIncrease, logAlpha, dispIter, mus,
                        glmResults[i].converged);
            }

            if (isDebugGene) {
                System.err.println("\nConvergence validation:");
                System.err.println("  threshold (initial_lp + |initial_lp|/1e6): " + threshold);
                System.err.println("  improvement (last_lp - initial_lp): " + improvement);
                System.err.println("  required_improvement (|initial_lp|/1e6): " + (Math.abs(initial_lp) / 1e6));
                System.err.println("  noIncrease: " + noIncrease);
            }

            if (noIncrease) {
                // Revert to the initial alpha. R assigns alpha_init itself
                // (dispGeneEst[which(noIncrease)] <- alpha_init[which(noIncrease)]),
                // NOT exp(log(alpha_init)) — the two differ by a rounding.
                if (isDebugGene) {
                    System.err.println("  ⚠️  Reverting to initial_alpha (optimization rejected)");
                }
                logAlpha = initialLogAlpha;
                dispGeneEst[i] = alphaInit[i];
            } else {
                if (isDebugGene) {
                    System.err.println("  ✓ Accepting optimized value");
                }
                // alpha_hat_new <- pmin(exp(dispRes$log_alpha), maxDisp); the
                // bound is applied together with minDisp at the end
                dispGeneEst[i] = RMath.gexp(logAlpha);
            }

            // R code lines 838-854: Grid search fallback for non-converged genes
            // dispGeneEstConv <- dispIter < maxit & !(dispIter == 1)
            boolean dispGeneEstConv = dispIter < DEFAULT_MAXIT && !(dispIter == 1);

            // refitDisp <- !dispGeneEstConv & dispGeneEst > minDisp*10
            boolean refitDisp = !dispGeneEstConv && dispGeneEst[i] > minDisp * 10;

            if (isDebugGene) {
                System.err.println("\nGrid search check:");
                System.err.println("  dispGeneEstConv: " + dispGeneEstConv);
                System.err.println("  refitDisp: " + refitDisp);
            }

            if (refitDisp) {
                // Use grid search fallback
                if (isDebugGene) {
                    System.err.println("  -> Using grid search");
                }
                logAlpha = useWeights
                        ? FitDispCore.fitDispGrid(counts, mu, coreDesign, 0.0, 1.0,
                                false, true, geneW)
                        : fitDispersionGrid(counts, mu, 0.0, 1.0, false,
                                            designMatrix, true);
                dispGeneEst[i] = RMath.gexp(logAlpha);
            }

            // D5: R keeps non-finite gene-est values as NA (excluded from the
            // dispersion fit by useForFit); no 0.01 substitution. Non-positive
            // finite values are impossible from exp(), left unclamped like R.
            if (!MathUtils.isFinite(dispGeneEst[i])) {
                dispGeneEst[i] = org.deseq2.math.RDpq.NA_REAL;
            }

            // Clamp to valid range matching R (line 855)
            dispGeneEst[i] = Math.max(minDisp, Math.min(dispGeneEst[i], maxDisp));

            // R sets dispGeneEst to NA for genes with all zero counts
            // Check if all counts are zero
            boolean allZero = true;
            for (int c : counts) {
                if (c > 0) {
                    allZero = false;
                    break;
                }
            }
            if (allZero) {
                dispGeneEst[i] = org.deseq2.math.RDpq.NA_REAL;
            }

            if (isDebugGene) {
                System.err.println("\nFinal result:");
                System.err.println("  dispGeneEst: " + dispGeneEst[i]);
                System.err.println("=== End Debug ===\n");
            }
        }

        dds.setDispersionGeneEst(dispGeneEst);

        if (decisionDump != null) {
            decisionDump.close();
        }
        return new GeneEstStage(dispGeneEst, dispIterOut);
    }

    /**
     * Simple initial mean estimation using normalized counts.
     * This is a placeholder - proper implementation would use GLM fitting.
     *
     * @param dds DESeqDataSet
     * @return matrix of mean estimates (genes x samples)
     */
    public static double[][] estimateInitialMeans(DESeqDataSet dds) {
        int numGenes = dds.getNumGenes();
        int numSamples = dds.getNumSamples();

        double[][] muMatrix = new double[numGenes][numSamples];

        for (int i = 0; i < numGenes; i++) {
            double[] normalizedCounts = dds.getNormalizedCounts(i);
            for (int j = 0; j < numSamples; j++) {
                // Use normalized counts as initial mu estimate
                // Add small value to avoid zeros
                muMatrix[i][j] = Math.max(normalizedCounts[j], 0.5);
            }
        }

        return muMatrix;
    }
}
