package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.math.ArmaLapack;
import org.deseq2.math.GlibcPow;
import org.deseq2.math.RMath;
import org.deseq2.math.RSpecial;

/**
 * Bit-exact port of DESeq2 1.34.0 src/DESeq2.cpp {@code log_posterior},
 * {@code dlog_posterior} and {@code fitDisp} (the unweighted path), shared by
 * the gene-est stage ({@link DispersionEstimator}) and the MAP stage
 * ({@link DispersionMAP}).
 *
 * Every expression below keeps the operand order and the rounding points of
 * the compiled reference (g++ 11 -O2, glibc 2.35, armadillo 10.8.1, reference
 * LAPACK/BLAS 3.10.0):
 *
 * <pre>
 * log_posterior:
 *   alpha    = exp(log_alpha)
 *   w_diag   = pow(pow(mu, -1) + alpha, -1)        // pow(s, -1) folds to 1/s
 *   b        = x.t() * (x.each_col() % w_diag)     // reference dgemm order
 *   cr_term  = -0.5 * log(det(b))                  // op_det routing
 *   ll_part  = sum(lgamma(y + a^-1) - lgamma(a^-1)
 *                  - y*log(mu + a^-1) - a^-1*log(1 + mu*a))
 *   res      = ll_part + prior_part + cr_term
 *
 * dlog_posterior:
 *   dw_diag  = -1.0 * pow(pow(mu, -1) + alpha, -2) // glibc pow(s, -2.0)
 *   ddetb    = det(b) * trace(b.i() * db)          // op_inv routing, trace fast path
 *   cr_term  = -0.5 * ddetb / det(b)
 *   ll_part  = a^-2 * sum(digamma(a^-1) + log(1 + mu*a) - mu*a*pow(1 + mu*a, -1)
 *                         - digamma(y + a^-1) + y*pow(mu + a^-1, -1))
 *   res      = (ll_part + cr_term) * alpha + prior_part
 * </pre>
 *
 * Notes on the pow() calls (all Rcpp sugar {@code pow(vector, int)}, i.e.
 * {@code ::pow(object[i], op)}), taken from the compiled reference binary
 * (objdump of libs/DESeq2.so, g++ 11 -O2, glibc 2.35) and confirmed bit for
 * bit against DESeq2:::fitDispWrapper:
 * <ul>
 *   <li>{@code pow(s, -1)} of w_diag is folded to {@code 1/s} (there is no
 *       pow call left in log_posterior);</li>
 *   <li>{@code pow(s, -2)} of dw_diag calls glibc's pow (exponent constant
 *       -2.0 at the call site) — it differs from the correctly rounded
 *       {@code 1/(s*s)} for about 14% of all x;</li>
 *   <li>the two {@code pow(x, -1)} calls inside the dlog_posterior likelihood
 *       sum call glibc's pow as well (runtime exponent), which differs from
 *       {@code 1/x} for about 0.08% of all x.</li>
 * </ul>
 *
 * R_pow_di is R 4.1.2's exponentiation-by-squaring with one reciprocal at
 * the end: R_pow_di(x, -2) = 1/(x*x), R_pow_di(x, -1) = 1/x,
 * R_pow_di(x, 2) = x*x.
 *
 * Verified bit for bit against DESeq2:::fitDispWrapper by
 * verify/oracle/fitdisp_bits_oracle.R + verify/oracle/FitDispBitsCheck.java.
 */
public final class FitDispCore {

    private FitDispCore() {
    }

    /** Armijo backtracking parameter (DESeq2.cpp fitDisp: epsilon). */
    private static final double EPSILON = 1.0e-4;

    /**
     * Column-major design matrix: {@code cols[j][i] = x(i, j)}. Build once per
     * data set and reuse it for every gene.
     */
    public static final class Design {
        final double[][] cols;
        final int n;
        final int p;

        public Design(double[][] columns, int nSamples) {
            this.cols = columns;
            this.n = nSamples;
            this.p = columns.length;
        }

        public static Design from(RealMatrix x) {
            int n = x.getRowDimension();
            int p = x.getColumnDimension();
            double[][] cols = new double[p][n];
            for (int j = 0; j < p; j++) {
                for (int i = 0; i < n; i++) {
                    cols[j][i] = x.getEntry(i, j);
                }
            }
            return new Design(cols, n);
        }

        // A RealMatrix is mutable and its hash follows its contents. Keep at
        // most one read-only snapshot per worker, not a global map of matrices
        // or a key and a value published through separate volatile writes.
        private static final ThreadLocal<java.lang.ref.WeakReference<Design>> LAST = new ThreadLocal<>();

        static Design forFit(RealMatrix x) {
            java.lang.ref.WeakReference<Design> ref = LAST.get();
            Design current = ref == null ? null : ref.get();
            if (current == null || !current.matches(x)) {
                current = from(x);
                LAST.set(new java.lang.ref.WeakReference<>(current));
            }
            return current;
        }

        private boolean matches(RealMatrix x) {
            if (n != x.getRowDimension() || p != x.getColumnDimension()) return false;
            for (int j = 0; j < p; j++) {
                for (int i = 0; i < n; i++) {
                    if (Double.doubleToRawLongBits(cols[j][i]) != Double.doubleToRawLongBits(x.getEntry(i, j))) {
                        return false;
                    }
                }
            }
            return true;
        }

        public int getNumSamples() {
            return n;
        }

        public int getNumCoefficients() {
            return p;
        }
    }

    /** The fields fitDisp records for one gene. */
    public static final class FitResult {
        public double logAlpha;
        public int iter;
        public int iterAccept;
        public double lastChange;
        public double initialLp;
        public double initialDlp;
        public double lastLp;
        public double lastDlp;
    }

    /** Thrown where armadillo throws "inv(): matrix is singular". */
    public static final class SingularDesignException extends RuntimeException {
        private static final long serialVersionUID = 1L;

        public SingularDesignException() {
            super("inv(): matrix is singular");
        }
    }

    /**
     * Observation weights of one gene as the three C++ posteriors use them.
     * The likelihood part multiplies every term by {@code row[i]}; the
     * Cox-Reid part uses only the samples with {@code row[i] > threshold}
     * and only the design columns with a nonzero column sum there:
     *
     * <pre>
     *   x      = x.rows(find(wts &gt; weightThreshold))
     *   x      = x.cols(find(sum(abs(x)) &gt; 0.0))
     *   w_diag = w_diag(find(wts &gt; weightThreshold))
     * </pre>
     *
     * {@code row} is whatever R passes for this call: max-normalized weights
     * in estimateDispersionsMAP, the same clamped at 1e-6 in
     * estimateDispersionsGeneEst.
     */
    public static final class Weights {
        public final double[] row;
        public final Design x;
        public final int[] kept;

        private Weights(double[] row, Design x, int[] kept) {
            this.row = row;
            this.x = x;
            this.kept = kept;
        }

        public static Weights of(Design x, double[] row, double threshold) {
            if (row.length != x.n) {
                throw new IllegalArgumentException("weights length must equal the samples");
            }
            boolean[] keepRow = new boolean[x.n];
            int nKept = 0;
            for (int i = 0; i < x.n; i++) {
                keepRow[i] = row[i] > threshold;
                if (keepRow[i]) nKept++;
            }
            boolean[] keepCol = new boolean[x.p];
            int pKept = 0;
            for (int j = 0; j < x.p; j++) {
                double colSum = 0.0;
                for (int i = 0; i < x.n; i++) {
                    // armadillo sum(abs(X)) of a matrix: a plain accumulation
                    // over the rows of the column, reduced over kept rows
                    if (keepRow[i]) colSum += Math.abs(x.cols[j][i]);
                }
                keepCol[j] = colSum > 0.0;
                if (keepCol[j]) pKept++;
            }
            int[] kept = new int[nKept];
            double[][] cols = new double[pKept][nKept];
            int k = 0;
            for (int i = 0; i < x.n; i++) {
                if (keepRow[i]) kept[k++] = i;
            }
            int jc = 0;
            for (int j = 0; j < x.p; j++) {
                if (!keepCol[j]) continue;
                for (int i = 0; i < nKept; i++) {
                    cols[jc][i] = x.cols[j][kept[i]];
                }
                jc++;
            }
            return new Weights(row.clone(), new Design(cols, nKept), kept);
        }
    }

    // ------------------------------------------------------------------
    // log_posterior
    // ------------------------------------------------------------------

    /**
     * DESeq2.cpp log_posterior, unweighted path.
     *
     * @param logAlpha        log of the dispersion
     * @param y               counts of one gene
     * @param mu              fitted means of one gene
     * @param x               design
     * @param priorMean       prior mean of log(alpha)
     * @param priorSigmasq    prior variance of log(alpha)
     * @param usePrior        include the normal prior
     * @param useCR           include the Cox-Reid adjustment
     */
    public static double logPosterior(double logAlpha, int[] y, double[] mu, Design x,
                                      double priorMean, double priorSigmasq,
                                      boolean usePrior, boolean useCR) {
        return logPosterior(logAlpha, y, mu, x, priorMean, priorSigmasq, usePrior, useCR, null);
    }

    /** log_posterior with observation weights ({@code w == null}: the unweighted path). */
    public static double logPosterior(double logAlpha, int[] y, double[] mu, Design x,
                                      double priorMean, double priorSigmasq,
                                      boolean usePrior, boolean useCR, Weights w) {
        double alpha = RMath.gexp(logAlpha);

        double crTerm = 0.0;
        if (useCR) {
            // w_diag = pow(pow(mu, -1) + alpha, -1)
            int n = mu.length;
            double[] wDiagAll = new double[n];
            for (int i = 0; i < n; i++) {
                wDiagAll[i] = 1.0 / (1.0 / mu[i] + alpha);
            }
            double[] wDiag = wDiagAll;
            Design xd = x;
            if (w != null) {
                // w_diag = w_diag(find(wts > weightThreshold)) on the reduced x
                wDiag = new double[w.kept.length];
                for (int k = 0; k < w.kept.length; k++) {
                    wDiag[k] = wDiagAll[w.kept[k]];
                }
                xd = w.x;
            }
            double[][] b = ArmaLapack.xtWx(xd.cols, xd.n, xd.p, wDiag);
            crTerm = -0.5 * RMath.glog(ArmaLapack.armaDet(xd.p, b));
        }

        double alphaNeg1 = 1.0 / alpha;

        // Rcpp sugar sum(): sequential double accumulation; with weights each
        // term is multiplied by weights[i] before it enters the sum
        double llPart = 0.0;
        for (int i = 0; i < y.length; i++) {
            double term = RSpecial.lgammafn(y[i] + alphaNeg1)
                    - RSpecial.lgammafn(alphaNeg1)
                    - y[i] * RMath.glog(mu[i] + alphaNeg1)
                    - alphaNeg1 * RMath.glog(1.0 + mu[i] * alpha);
            llPart += w == null ? term : w.row[i] * term;
        }

        double priorPart = 0.0;
        if (usePrior) {
            double diff = logAlpha - priorMean;
            priorPart = -0.5 * diff * diff / priorSigmasq;
        }

        return llPart + priorPart + crTerm;
    }

    // ------------------------------------------------------------------
    // dlog_posterior
    // ------------------------------------------------------------------

    /**
     * DESeq2.cpp dlog_posterior, unweighted path: the derivative with respect
     * to log(alpha) (the C++ multiplies the alpha-derivative by alpha).
     */
    public static double dlogPosterior(double logAlpha, int[] y, double[] mu, Design x,
                                       double priorMean, double priorSigmasq,
                                       boolean usePrior, boolean useCR) {
        return dlogPosterior(logAlpha, y, mu, x, priorMean, priorSigmasq, usePrior, useCR, null);
    }

    /** dlog_posterior with observation weights ({@code w == null}: the unweighted path). */
    public static double dlogPosterior(double logAlpha, int[] y, double[] mu, Design x,
                                       double priorMean, double priorSigmasq,
                                       boolean usePrior, boolean useCR, Weights w) {
        double alpha = RMath.gexp(logAlpha);

        double crTerm = 0.0;
        if (useCR) {
            int n = mu.length;
            double[] wDiagAll = new double[n];
            double[] dwDiagAll = new double[n];
            for (int i = 0; i < n; i++) {
                double s = 1.0 / mu[i] + alpha;
                wDiagAll[i] = 1.0 / s;
                // -1.0 * pow(s, -2) -- glibc pow, NOT 1/(s*s)
                dwDiagAll[i] = -1.0 * GlibcPow.pow(s, -2.0);
            }
            double[] wDiag = wDiagAll;
            double[] dwDiag = dwDiagAll;
            Design xd = x;
            if (w != null) {
                wDiag = new double[w.kept.length];
                dwDiag = new double[w.kept.length];
                for (int k = 0; k < w.kept.length; k++) {
                    wDiag[k] = wDiagAll[w.kept[k]];
                    dwDiag[k] = dwDiagAll[w.kept[k]];
                }
                xd = w.x;
            }
            double[][] b = ArmaLapack.xtWx(xd.cols, xd.n, xd.p, wDiag);
            double[][] db = ArmaLapack.xtWx(xd.cols, xd.n, xd.p, dwDiag);
            double detb = ArmaLapack.armaDet(xd.p, b);
            double[][] inv = ArmaLapack.armaInv(xd.p, b);
            if (inv == null) {
                throw new SingularDesignException();
            }
            double ddetb = detb * ArmaLapack.armaTraceProd(inv, db);
            crTerm = -0.5 * ddetb / detb;
        }

        // R_pow_di (R 4.1.2 arithmetic.c): exponentiation by squaring with a
        // single reciprocal at the end, so
        //   R_pow_di(alpha, -1) = 1.0/alpha
        //   R_pow_di(alpha, -2) = 1.0/(alpha*alpha)   -- NOT (1/alpha)^2
        double alphaNeg1 = 1.0 / alpha;
        double alphaNeg2 = 1.0 / (alpha * alpha);

        // Rcpp sugar sum(), then the single alpha_neg2 multiply
        double llPart = 0.0;
        for (int i = 0; i < y.length; i++) {
            double muAlpha = mu[i] * alpha;
            // both pow(x, -1) here are real libm calls in the reference
            // binary, i.e. NOT y/(mu + a^-1) and NOT mu*a/(1 + mu*a)
            double term = RSpecial.digamma(alphaNeg1)
                    + RMath.glog(1.0 + muAlpha)
                    - muAlpha * GlibcPow.pow(1.0 + muAlpha, -1.0)
                    - RSpecial.digamma(y[i] + alphaNeg1)
                    + y[i] * GlibcPow.pow(mu[i] + alphaNeg1, -1.0);
            llPart += w == null ? term : w.row[i] * term;
        }
        llPart *= alphaNeg2;

        // only the prior part is w.r.t log alpha
        double priorPart = 0.0;
        if (usePrior) {
            priorPart = -1.0 * (logAlpha - priorMean) / priorSigmasq;
        }

        return (llPart + crTerm) * alpha + priorPart;
    }

    // ------------------------------------------------------------------
    // fitDisp
    // ------------------------------------------------------------------

    /**
     * DESeq2.cpp fitDisp for one gene: Armijo line search on log(alpha) along
     * the first derivative. The iteration mirrors the C++ loop exactly,
     * including which lp is reported on each break path.
     *
     * @param initialLogAlpha starting log(alpha)
     * @param minLogAlpha     stop bound, log(minDisp/10)
     * @param kappa0          initial step factor
     * @param tol             convergence tolerance on the lp change
     * @param maxit           maximum number of iterations
     */
    public static FitResult fitDisp(int[] y, double[] mu, Design x, double initialLogAlpha,
                                    double priorMean, double priorSigmasq,
                                    double minLogAlpha, double kappa0, double tol,
                                    int maxit, boolean usePrior, boolean useCR) {
        return fitDisp(y, mu, x, initialLogAlpha, priorMean, priorSigmasq, minLogAlpha,
                kappa0, tol, maxit, usePrior, useCR, null);
    }

    /** fitDisp with observation weights ({@code w == null}: the unweighted path). */
    public static FitResult fitDisp(int[] y, double[] mu, Design x, double initialLogAlpha,
                                    double priorMean, double priorSigmasq,
                                    double minLogAlpha, double kappa0, double tol,
                                    int maxit, boolean usePrior, boolean useCR, Weights w) {
        FitResult r = new FitResult();
        double a = initialLogAlpha;
        double kappa = kappa0;

        double lp = logPosterior(a, y, mu, x, priorMean, priorSigmasq, usePrior, useCR, w);
        double dlp = dlogPosterior(a, y, mu, x, priorMean, priorSigmasq, usePrior, useCR, w);
        r.initialLp = lp;
        r.initialDlp = dlp;
        double change = -1.0;

        for (int t = 0; t < maxit; t++) {
            r.iter++;
            double aPropose = a + kappa * dlp;

            // limit log alpha to [-30, 10]
            if (aPropose < -30.0) {
                kappa = (-30.0 - a) / dlp;
            }
            if (aPropose > 10.0) {
                kappa = (10.0 - a) / dlp;
            }

            double thetaKappa = -1.0 * logPosterior(a + kappa * dlp, y, mu, x,
                    priorMean, priorSigmasq, usePrior, useCR, w);
            double thetaHatKappa = -1.0 * lp - kappa * EPSILON * dlp * dlp;

            if (thetaKappa <= thetaHatKappa) {
                // Armijo rule satisfied: accept the step size
                r.iterAccept++;
                a = a + kappa * dlp;
                double lpnew = logPosterior(a, y, mu, x, priorMean, priorSigmasq,
                        usePrior, useCR, w);
                change = lpnew - lp;
                if (change < tol) {
                    lp = lpnew;
                    break;
                }
                // log(alpha) is going to -infinity
                if (a < minLogAlpha) {
                    break;
                }
                lp = lpnew;
                dlp = dlogPosterior(a, y, mu, x, priorMean, priorSigmasq, usePrior, useCR, w);
                kappa = fmin(kappa * 1.1, kappa0);
                // every 5 accepts, halve kappa to prevent slow convergence
                if (r.iterAccept % 5 == 0) {
                    kappa = kappa / 2.0;
                }
            } else {
                kappa = kappa / 2.0;
            }
        }

        r.logAlpha = a;
        r.lastLp = lp;
        r.lastDlp = dlp;
        r.lastChange = change;
        return r;
    }

    // ------------------------------------------------------------------
    // fitDispGrid
    // ------------------------------------------------------------------

    /** Number of grid points (fitDispGridWrapper: seq(from, to, length = 20)). */
    private static final int GRID_SIZE = 20;
    private static final double GRID_MIN_LOG_ALPHA = 1e-8;

    /**
     * DESeq2.cpp fitDispGrid as called through fitDispGridWrapper (the
     * adaptive-grid fallback for genes that did not converge): a coarse scan
     * over seq(log(1e-8), log(max(10, n)), length = 20), then a fine scan
     * over linspace(a_hat - delta, a_hat + delta, 20), both maximising
     * log_posterior.
     *
     * @return the final log(alpha) grid point
     */
    public static double fitDispGrid(int[] y, double[] mu, Design x,
                                     double priorMean, double priorSigmasq,
                                     boolean usePrior, boolean useCR) {
        return fitDispGrid(y, mu, x, priorMean, priorSigmasq, usePrior, useCR, null);
    }

    /** fitDispGrid with observation weights ({@code w == null}: the unweighted path). */
    public static double fitDispGrid(int[] y, double[] mu, Design x,
                                     double priorMean, double priorSigmasq,
                                     boolean usePrior, boolean useCR, Weights w) {
        double minLogAlpha = RMath.glog(GRID_MIN_LOG_ALPHA);
        double maxLogAlpha = RMath.glog(Math.max(10.0, y.length));

        double[] grid = rSeqLengthOut(minLogAlpha, maxLogAlpha, GRID_SIZE);
        double delta = grid[1] - grid[0];

        double[] logPost = new double[GRID_SIZE];
        for (int t = 0; t < GRID_SIZE; t++) {
            logPost[t] = logPosterior(grid[t], y, mu, x, priorMean, priorSigmasq, usePrior, useCR, w);
        }
        double aHat = grid[armaIndexMax(logPost)];

        double[] fine = armaLinspace(aHat - delta, aHat + delta, GRID_SIZE);
        for (int t = 0; t < GRID_SIZE; t++) {
            logPost[t] = logPosterior(fine[t], y, mu, x, priorMean, priorSigmasq, usePrior, useCR, w);
        }
        return fine[armaIndexMax(logPost)];
    }

    /**
     * R's seq(from, to, length.out = n) for non-integer bounds (R 4.1.2
     * seq.c do_seq, "by missing, length.out specified"): the first and last
     * points are the bounds themselves, the interior ones are
     * {@code from + i * ((to - from) / (n - 1))}.
     */
    public static double[] rSeqLengthOut(double from, double to, int n) {
        double[] out = new double[n];
        out[0] = from;
        out[n - 1] = to;
        if (n > 2) {
            double by = (to - from) / (double) (n - 1);
            for (int i = 1; i < n - 1; i++) {
                out[i] = from + (double) i * by;
            }
        }
        return out;
    }

    /**
     * armadillo linspace(start, end, num) for real types (fn_misc.hpp):
     * delta = (end - start)/(num - 1); x[i] = start + i*delta for
     * i &lt; num - 1; x[num - 1] = end.
     */
    static double[] armaLinspace(double start, double end, int num) {
        double[] x = new double[num];
        if (num == 1) {
            x[0] = end;
            return x;
        }
        double delta = (end - start) / (double) (num - 1);
        for (int i = 0; i < num - 1; i++) {
            x[i] = start + (double) i * delta;
        }
        x[num - 1] = end;
        return x;
    }

    /**
     * armadillo op_max::direct_max(X, n, index): the index of the first
     * maximum, starting from -DBL_MAX with strict "&gt;" — NaN and -Inf
     * entries are never selected (index stays 0 if nothing beats the start).
     */
    static int armaIndexMax(double[] x) {
        double maxVal = -Double.MAX_VALUE;
        int best = 0;
        for (int i = 0; i < x.length; i++) {
            if (x[i] > maxVal) {
                maxVal = x[i];
                best = i;
            }
        }
        return best;
    }

    /** C fmin: ignores a NaN operand, unlike Math.min which propagates it. */
    private static double fmin(double a, double b) {
        if (Double.isNaN(a)) {
            return b;
        }
        if (Double.isNaN(b)) {
            return a;
        }
        return Math.min(a, b);
    }
}
