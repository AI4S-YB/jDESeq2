package org.deseq2.analysis;

import org.deseq2.math.ArmaLapack;
import org.deseq2.math.LinpackRef;
import org.deseq2.math.RMath;
import org.deseq2.math.RSpecial;

/**
 * Bit-exact port of DESeq2 1.34.0's {@code fitBeta} (DESeq2.cpp, the
 * {@code useQR = TRUE} path that {@code nbinomWaldTest} always takes), i.e.
 * the IRLS behind the Wald test, evaluated exactly as armadillo 10.8.1 +
 * reference LAPACK/BLAS 3.10.0 evaluate it:
 *
 * <pre>
 *  mu      = nf % exp(x * beta)                reference dgemv, then clamped to minmu
 *  loop t = 0..maxit-1
 *    w      = mu / (1 + alpha*mu), w_sqrt = sqrt(w)
 *    [x.each_col() % w_sqrt ; sqrt(ridge)]   qr_econ  = dgeqr2 (dgeqrf, unblocked) + dorg2r
 *    z      = log(mu / nf) + (y - mu) / mu
 *    gamma  = q' * [z % sqrt(w) ; 0]          reference dgemv('T')
 *    beta   = solve(r, gamma)                 glue_solve_gen, default flags:
 *                                             is_triu -> dtrtrs (+ dtrcon check)
 *    dev    = sum(-2 * dnbinom_mu(y, 1/alpha, mu, log))   sequential
 *    stop when |dev - dev_old| / (|dev| + 0.1) < tol  (from the 2nd iteration)
 *  A       = x' * (x.each_col() % w) + ridge   dgemm
 *  Ainv    = A.i()                             op_inv (tiny / sympd / LU routes)
 *  hat     = sum_{i1,i2} xw(i1) * (xw(i2) * Ainv(i2,i1))   literal accumulation
 *  sigma   = A.i() * x' * (x.each_col() % w) * A.i()
 *            four-operand glue_times: (Ainv * x'wx) * Ainv for n > p;
 *            ((Ainv * x') * (x.each_col() % w)) * Ainv for n <= p
 * </pre>
 *
 * (glue_solve with the default flags is the "rcond" mode: for the triangular
 * R that is solve_trimat_rcond = dtrtrs followed by a dtrcon quality check;
 * the check only matters for a numerically singular R, which then makes
 * armadillo fall back to an SVD solution -- never seen on the corpus and not
 * modelled here.)
 *
 * Validated gene by gene against {@code DESeq2:::fitBetaWrapper} on corpus
 * data by verify/oracle/fitbeta_bits_oracle.R + FitBetaBitsCheck.java.
 */
public final class FitBetaCore {

    private FitBetaCore() {
    }

    /** One gene's fit. All vectors are natural-log scale, as in the C++. */
    public static final class Result {
        public double[] beta;
        /** diag(sigma) = beta_var_mat row */
        public double[] betaVar;
        public double[] hatDiagonals;
        /** the C++ {@code dev} variable at loop exit */
        public double deviance;
        /** iteration counter at exit (maxit when the loop was abandoned) */
        public int iter;
        /** contrast_num with the wrapper's default contrast c(1, 0, ...) */
        public double contrastNum;
        /** contrast_denom with the default contrast */
        public double contrastDenom;
        /** sigma, the sandwich covariance of the betas (natural log scale) */
        public double[][] sigma;
        /** fitBeta's mu_hat = nf % exp(x beta) clamped at minmu (the working mu) */
        public double[] mu;
        /** R's mu assay after fitNbinomGLMs: nf % exp(x beta), NOT clamped */
        public double[] muRaw;
    }

    /** Optional per-iteration record for bit-level debugging of one gene. */
    public static final class Trace {
        public final java.util.List<double[]> betas = new java.util.ArrayList<>();
        public final java.util.List<double[]> mus = new java.util.ArrayList<>();
        public final java.util.List<Double> devs = new java.util.ArrayList<>();
        public final java.util.List<String> notes = new java.util.ArrayList<>();
        /** the tail: weights, x'wx, x'wx + ridge, its inverse and sigma */
        public double[] tailW;
        public double[][] xtwx;
        public double[][] xtwxr;
        public double[][] xtwxrInv;
        public double[][] sigma;
        public String invRoute;
    }

    /**
     * @param y         counts of the gene
     * @param nf        normalization factors of the gene (one per sample)
     * @param x         design (cols[j][i] = x(i,j)), n rows, p columns
     * @param alpha     dispersion
     * @param betaStart starting beta (natural log), length p
     * @param lambda    ridge, length p (lambdaNatLogScale in R)
     * @param tol       betaTol
     * @param maxit     maximum number of IRLS iterations
     * @param minmu     lower bound on mu
     */
    public static Result fitBeta(int[] y, double[] nf, FitDispCore.Design x, double alpha,
                                 double[] betaStart, double[] lambda, double tol, int maxit,
                                 double minmu) {
        return fitBeta(y, nf, x, alpha, betaStart, lambda, tol, maxit, minmu, (Trace) null, null);
    }

    /**
     * The same fit with observation weights of this gene (the row of R's
     * {@code weights} argument of fitBeta: already divided by its maximum,
     * NOT clamped at 1e-6), or null for the unweighted fit.
     */
    public static Result fitBeta(int[] y, double[] nf, FitDispCore.Design x, double alpha,
                                 double[] betaStart, double[] lambda, double tol, int maxit,
                                 double minmu, double[] weights) {
        return fitBeta(y, nf, x, alpha, betaStart, lambda, tol, maxit, minmu, null, weights);
    }

    public static Result fitBeta(int[] y, double[] nf, FitDispCore.Design x, double alpha,
                          double[] betaStart, double[] lambda, double tol, int maxit,
                          double minmu, Trace trace) {
        return fitBeta(y, nf, x, alpha, betaStart, lambda, tol, maxit, minmu, trace, null);
    }

    public static Result fitBeta(int[] y, double[] nf, FitDispCore.Design x, double alpha,
                          double[] betaStart, double[] lambda, double tol, int maxit,
                          double minmu, Trace trace, double[] weights) {
        final int n = x.n;
        final int p = x.p;
        final double large = 30.0;
        final double size = 1.0 / alpha;
        double[] beta = betaStart.clone();
        double[] mu = new double[n];
        double[] w = new double[n];
        double[] wSqrt = new double[n];
        final double[] wts = weights;   // null: the unweighted fit
        Result res = new Result();

        mu = muFrom(beta, nf, x, minmu, mu);
        int iter = 0;
        double dev = 0.0;
        double devOld = 0.0;
        boolean abandoned = false;
        for (int t = 0; t < maxit && !abandoned; t++) {
            iter++;
            weights(mu, alpha, w, wSqrt, wts);

            // weighted_x_ridge = join_cols(x.each_col() % w_sqrt_vec, sqrt(ridge))  ((n+p) x p)
            double[][] a = new double[n + p][p];
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < p; j++) {
                    a[i][j] = x.cols[j][i] * wSqrt[i];
                }
            }
            for (int j = 0; j < p; j++) {
                a[n + j][j] = Math.sqrt(lambda[j]);
            }
            // qr_econ: dgeqrf (unblocked dgeqr2), R = upper triangle, dorgqr (dorg2r)
            double[] tau = LinpackRef.dgeqr2(a, n + p, p);
            double[][] r = new double[p][p];
            for (int j = 0; j < p; j++) {
                for (int i = 0; i <= j; i++) {
                    r[i][j] = a[i][j];
                }
            }
            LinpackRef.dorg2r(a, n + p, p, tau);

            // z = log(mu/nf) + (y - mu)/mu;  big_z_sqrt_w = [z % sqrt(w) ; 0]
            double[] bigZ = new double[n + p];
            for (int i = 0; i < n; i++) {
                double z = RMath.glog(mu[i] / nf[i]) + (y[i] - mu[i]) / mu[i];
                bigZ[i] = z * Math.sqrt(w[i]);
            }
            // gamma_hat = q.t() * big_z_sqrt_w     reference dgemv('T'): per column a
            // sequential dot product over the rows
            double[] gamma = new double[p];
            for (int j = 0; j < p; j++) {
                double temp = 0.0;
                for (int i = 0; i < n + p; i++) {
                    temp += a[i][j] * bigZ[i];
                }
                gamma[j] = temp;
            }
            // solve(beta_hat, r, gamma_hat): r is upper triangular -> dtrtrs.
            // (A zero diagonal makes dtrtrs report info != 0 and armadillo fall
            // back to its SVD solution; not seen in practice and not modelled.)
            double[] betaNew = LinpackRef.dtrtrsUpper(r, gamma.clone(), p);
            if (trace != null) {
                trace.notes.add("t=" + t + " gamma=" + hx(gamma) + " betaNew=" + hx(betaNew));
            }
            System.arraycopy(betaNew, 0, beta, 0, p);

            boolean tooLarge = false;
            for (int j = 0; j < p; j++) {
                if (Math.abs(beta[j]) > large) {
                    tooLarge = true;
                }
            }
            if (tooLarge) {
                iter = maxit;
                break;
            }

            mu = muFrom(beta, nf, x, minmu, mu);
            dev = 0.0;
            for (int i = 0; i < n; i++) {
                // useWeights: dev + -2.0 * weights(i,j) * dnbinom_mu(...)
                dev = dev + (wts == null ? -2.0 * RSpecial.dnbinomMu(y[i], size, mu[i])
                        : -2.0 * wts[i] * RSpecial.dnbinomMu(y[i], size, mu[i]));
            }
            if (trace != null) {
                trace.betas.add(beta.clone());
                trace.mus.add(mu.clone());
                trace.devs.add(dev);
            }
            double convTest = Math.abs(dev - devOld) / (Math.abs(dev) + 0.1);
            if (Double.isNaN(convTest)) {
                iter = maxit;
                break;
            }
            if (t > 0 && convTest < tol) {
                break;
            }
            devOld = dev;
        }
        res.iter = iter;
        res.deviance = dev;
        res.beta = beta;

        // ---- tail: hat diagonals, sigma, contrast ----
        weights(mu, alpha, w, wSqrt, wts);
        double[][] xw = new double[n][p];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < p; j++) {
                xw[i][j] = x.cols[j][i] * wSqrt[i];
            }
        }
        double[][] xtwx = ArmaLapack.xtWx(x.cols, n, p, w);
        double[][] aMat = new double[p][p];
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                aMat[i][j] = xtwx[i][j] + (i == j ? lambda[i] : 0.0);
            }
        }
        double[][] xtwxrInv = ArmaLapack.armaInv(p, aMat);
        if (xtwxrInv == null) {
            // armadillo's .i() throws on a singular matrix -> fitBetaWrapper
            // fails in R; surface it instead of inventing a value
            throw new IllegalStateException("fitBeta: singular (x'wx + ridge)");
        }
        double[] hat = new double[n];
        for (int jp = 0; jp < n; jp++) {
            for (int idx1 = 0; idx1 < p; idx1++) {
                for (int idx2 = 0; idx2 < p; idx2++) {
                    hat[jp] += xw[jp][idx1] * (xw[jp][idx2] * xtwxrInv[idx2][idx1]);
                }
            }
        }
        // DESeq2.cpp:452 is a FOUR-operand expression. Armadillo 10.8.1
        // glue_times_meat.hpp:857-866 takes the equal-cost (A*B*C)*D branch.
        // Its 3-operand step (:806-821) uses A*(B*C) only when n > p;
        // at n == p the tie instead preserves (A*B)*C (also used for n < p).
        double[][] abc;
        if (n > p) {
            abc = ArmaLapack.armaMatProd(xtwxrInv, xtwx);
        } else {
            double[][] weightedX = new double[n][p];
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < p; j++) {
                    weightedX[i][j] = x.cols[j][i] * w[i];
                }
            }
            abc = ArmaLapack.armaMatProd(
                    ArmaLapack.armaMatProd(xtwxrInv, x.cols), weightedX);
        }
        double[][] sigma = ArmaLapack.armaMatProd(abc, xtwxrInv);
        res.hatDiagonals = hat;
        res.betaVar = new double[p];
        for (int i = 0; i < p; i++) {
            res.betaVar[i] = sigma[i][i];
        }
        res.sigma = sigma;
        res.mu = mu;
        // mu <- normalizationFactors * t(exp(modelMatrix %*% t(betaRes$beta_mat)))
        res.muRaw = new double[n];
        for (int i = 0; i < n; i++) {
            double eta = 0.0;
            for (int j = 0; j < p; j++) {
                eta += beta[j] * x.cols[j][i];
            }
            res.muRaw[i] = nf[i] * RMath.gexp(eta);
        }
        res.contrastNum = beta[0];
        res.contrastDenom = Math.sqrt(sigma[0][0]);
        if (trace != null) {
            trace.tailW = w.clone();
            trace.xtwx = xtwx;
            trace.xtwxr = aMat;
            trace.xtwxrInv = xtwxrInv;
            trace.sigma = sigma;
            trace.invRoute = ArmaLapack.armaInvRoute(p, aMat);
        }
        return res;
    }

    /** mu_hat = nfrow % exp(x * beta_hat), then fmax(mu, minmu); x * beta is reference dgemv('N'). */
    private static double[] muFrom(double[] beta, double[] nf, FitDispCore.Design x, double minmu, double[] mu) {
        int n = x.n;
        int p = x.p;
        double[] eta = new double[n];
        for (int j = 0; j < p; j++) {
            double temp = beta[j];
            for (int i = 0; i < n; i++) {
                eta[i] += temp * x.cols[j][i];
            }
        }
        for (int i = 0; i < n; i++) {
            mu[i] = nf[i] * RMath.gexp(eta[i]);
            mu[i] = Math.max(mu[i], minmu);
        }
        return mu;
    }

    /**
     * w_vec = mu_hat / (1 + alpha * mu_hat); w_sqrt_vec = sqrt(w_vec).
     * With weights: {@code weights.row(i).t() % mu_hat / (1.0 + alpha*mu_hat)},
     * i.e. (w % mu) / (1 + alpha*mu) — {@code %} and {@code /} bind equally,
     * left to right.
     */
    private static void weights(double[] mu, double alpha, double[] w, double[] wSqrt,
                                double[] wts) {
        for (int i = 0; i < mu.length; i++) {
            w[i] = wts == null ? mu[i] / (1.0 + alpha * mu[i])
                    : wts[i] * mu[i] / (1.0 + alpha * mu[i]);
            wSqrt[i] = Math.sqrt(w[i]);
        }
    }

    public static String hx(double[] v) {
        StringBuilder sb = new StringBuilder();
        for (double d : v) {
            sb.append(String.format("%016x ", Double.doubleToRawLongBits(d)));
        }
        return sb.toString().trim();
    }
}
