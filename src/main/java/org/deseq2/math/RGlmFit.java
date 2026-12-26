package org.deseq2.math;

import java.util.Arrays;

/**
 * Bit-exact port of R 4.1.2 {@code stats::glm.fit} for the one model shape
 * DESeq2's parametric dispersion fit needs (core.R:2157):
 *
 * <pre>
 * glm(disps[good] ~ I(1/means[good]), family = Gamma(link = "identity"), start = coefs)
 * </pre>
 *
 * i.e. x = [1, x2], unit weights, zero offset, the Gamma family with the
 * identity link, and starting coefficients. The IRLS loop follows
 * src/library/stats/R/glm.R line by line:
 * <ul>
 *   <li>{@code z = eta + (y - mu)/mu.eta(eta)} with {@code mu.eta = 1} and
 *       {@code w = sqrt(weights * mu.eta^2 / variance(mu))} with
 *       {@code variance(mu) = mu^2};</li>
 *   <li>{@code .Call(C_Cdqrls, x * w, z * w, min(1e-7, epsilon/1000))}:
 *       LINPACK dqrdc2 + dqrsl ({@link LinpackRef#dqrls});</li>
 *   <li>{@code eta = drop(x %*% start)} in reference BLAS dgemv order;</li>
 *   <li>{@code dev = sum(dev.resids(y, mu, weights))} with R's long double
 *       {@code sum()} ({@link X87Sum}) over
 *       {@code -2 * wt * (log(ifelse(y == 0, 1, y/mu)) - (y - mu)/mu)};</li>
 *   <li>the two step-halving loops (non-finite deviance, invalid mu) and the
 *       convergence test {@code abs(dev - devold)/(0.1 + abs(dev)) < epsilon}.</li>
 * </ul>
 * {@code log} is R's {@code log()} (glibc), via {@link RMath#glog}.
 */
public final class RGlmFit {

    private RGlmFit() {
    }

    /** glm.control() defaults. */
    public static final double EPSILON = 1e-8;
    public static final int MAXIT = 25;

    /** The fields of glm.fit's return value that callers read. */
    public static final class Fit {
        /** final coefficients (null when the loop broke on non-finite values) */
        public double[] coefficients;
        public int rank;
        /** 0-based column permutation of the last weighted least squares fit */
        public int[] pivot;
        public boolean converged;
        public boolean boundary;
        public int iter;
        public double deviance;
        public double[] fittedValues;
        public double[] linearPredictors;
        /** working weights sqrt(weights * mu.eta^2 / variance(mu)) of the last iteration */
        public double[] weights;
    }

    /**
     * Family functions of Gamma(link = "identity") that the loop needs.
     * variance(mu) = mu^2, mu.eta(eta) = 1, validmu(mu) = all finite and > 0.
     */
    private static boolean validMu(double[] mu) {
        for (double m : mu) {
            if (!Double.isFinite(m) || !(m > 0.0)) {
                return false;
            }
        }
        return true;
    }

    /** sum(dev.resids(y, mu, weights)) with R's sum() (long double, DBL_MAX clamp). */
    private static double deviance(double[] y, double[] mu) {
        double[] r = new double[y.length];
        for (int i = 0; i < y.length; i++) {
            double t = RMath.glog(y[i] == 0.0 ? 1.0 : y[i] / mu[i]);
            double ratio = (y[i] - mu[i]) / mu[i];
            r[i] = (-2.0 * 1.0) * (t - ratio);
        }
        return X87Sum.sum(r);
    }

    /** eta = drop(x %*% start) for x = [1, x2] (BLAS dgemv 'N': columns in order). */
    private static void linearPredictor(double[] x2, double[] start, double[] eta) {
        for (int i = 0; i < x2.length; i++) {
            eta[i] = start[0] + start[1] * x2[i];
        }
    }

    /**
     * glm.fit(x = cbind(1, x2), y, family = Gamma(link = "identity"), start = start).
     *
     * @throws IllegalStateException with R's message where glm.fit errors out
     */
    public static Fit gammaIdentity(double[] x2, double[] y, double[] start) {
        return gammaIdentity(x2, y, start, EPSILON, MAXIT);
    }

    public static Fit gammaIdentity(double[] x2, double[] y, double[] start,
                                    double epsilon, int maxit) {
        int nobs = y.length;
        int nvars = 2;
        if (start.length != nvars) {
            throw new IllegalStateException("length of 'start' should equal " + nvars);
        }

        Fit fit = new Fit();
        double[] st = start.clone();
        double[] coefold = st.clone();
        double[] coef = null;

        double[] eta = new double[nobs];
        double[] mu = new double[nobs];
        linearPredictor(x2, st, eta);
        System.arraycopy(eta, 0, mu, 0, nobs);
        if (!validMu(mu)) {
            throw new IllegalStateException(
                    "cannot find valid starting values: please specify some");
        }
        double devold = deviance(y, mu);
        boolean boundary = false;
        boolean conv = false;
        double dev = devold;
        int iter = 0;
        boolean brokeOnNonFinite = false;
        LinpackRef.Dqrls qr = null;

        for (iter = 1; iter <= maxit && !brokeOnNonFinite; iter++) {
            // good <- weights > 0 & mu.eta(eta) != 0: every observation
            for (int i = 0; i < nobs; i++) {
                double varmu = mu[i] * mu[i];
                if (Double.isNaN(varmu)) {
                    throw new IllegalStateException("NAs in V(mu)");
                }
                if (varmu == 0.0) {
                    throw new IllegalStateException("0s in V(mu)");
                }
            }
            // z = (eta - offset) + (y - mu)/mu.eta ; w = sqrt(weights * mu.eta^2 / variance(mu))
            double[] w = new double[nobs];
            double[] zw = new double[nobs];
            double[][] xw = new double[nobs][nvars];
            for (int i = 0; i < nobs; i++) {
                double z = (eta[i] - 0.0) + (y[i] - mu[i]) / 1.0;
                w[i] = StrictMath.sqrt((1.0 * (1.0 * 1.0)) / (mu[i] * mu[i]));
                xw[i][0] = 1.0 * w[i];
                xw[i][1] = x2[i] * w[i];
                zw[i] = z * w[i];
            }
            fit.weights = w;

            // fit <- .Call(C_Cdqrls, x * w, z * w, min(1e-7, epsilon/1000), check = FALSE)
            qr = LinpackRef.dqrls(xw, nobs, nvars, zw, StrictMath.min(1e-7, epsilon / 1000.0));
            fit.rank = qr.rank;
            fit.pivot = qr.pivot;
            for (double c : qr.coefficients) {
                if (!Double.isFinite(c)) {
                    // conv <- FALSE; warning("non-finite coefficients at iteration"); break
                    brokeOnNonFinite = true;
                    break;
                }
            }
            if (brokeOnNonFinite) {
                break;
            }
            if (nobs < qr.rank) {
                throw new IllegalStateException("X matrix has rank " + qr.rank + ", but only "
                        + nobs + (nobs == 1 ? " observation" : " observations"));
            }
            // start[fit$pivot] <- fit$coefficients
            for (int j = 0; j < nvars; j++) {
                st[qr.pivot[j]] = qr.coefficients[j];
            }
            // eta <- drop(x %*% start); mu <- linkinv(eta <- eta + offset)
            linearPredictor(x2, st, eta);
            System.arraycopy(eta, 0, mu, 0, nobs);
            dev = deviance(y, mu);
            boundary = false;
            if (!Double.isFinite(dev)) {
                // warning("step size truncated due to divergence")
                boundary = true;
                int ii = 1;
                while (!Double.isFinite(dev)) {
                    if (ii > maxit) {
                        throw new IllegalStateException("inner loop 1; cannot correct step size");
                    }
                    ii++;
                    for (int j = 0; j < nvars; j++) {
                        st[j] = (st[j] + coefold[j]) / 2.0;
                    }
                    linearPredictor(x2, st, eta);
                    System.arraycopy(eta, 0, mu, 0, nobs);
                    dev = deviance(y, mu);
                }
            }
            if (!validMu(mu)) {
                // warning("step size truncated: out of bounds")
                boundary = true;
                int ii = 1;
                while (!validMu(mu)) {
                    if (ii > maxit) {
                        throw new IllegalStateException("inner loop 2; cannot correct step size");
                    }
                    ii++;
                    for (int j = 0; j < nvars; j++) {
                        st[j] = (st[j] + coefold[j]) / 2.0;
                    }
                    linearPredictor(x2, st, eta);
                    System.arraycopy(eta, 0, mu, 0, nobs);
                }
                dev = deviance(y, mu);
            }
            if (StrictMath.abs(dev - devold) / (0.1 + StrictMath.abs(dev)) < epsilon) {
                conv = true;
                coef = st.clone();
                break;
            } else {
                devold = dev;
                coef = st.clone();
                coefold = st.clone();
            }
        }

        // R's `for (iter in 1L:control$maxit)` leaves iter at the value it
        // had when the loop ended (maxit when it ran to completion).
        fit.converged = conv;
        fit.boundary = boundary;
        fit.iter = brokeOnNonFinite ? iter : (iter > maxit ? maxit : iter);
        fit.deviance = dev;
        fit.coefficients = coef;
        fit.fittedValues = mu.clone();
        fit.linearPredictors = eta.clone();
        // if (fit$rank < nvars) coef[fit$pivot][seq.int(fit$rank+1, nvars)] <- NA
        if (qr != null && coef != null && qr.rank < nvars) {
            for (int j = qr.rank; j < nvars; j++) {
                coef[qr.pivot[j]] = Double.NaN;
            }
        }
        return fit;
    }
}
