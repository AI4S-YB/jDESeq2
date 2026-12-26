package org.deseq2.math;

import org.netlib.lapack.Dgecon;
import org.netlib.lapack.Dpocon;
import org.netlib.util.doubleW;
import org.netlib.util.intW;

import java.util.Arrays;
import java.util.concurrent.CancellationException;

/**
 * Uniform-prior, equal-observation-weight, full-matrix path of mixsqp 0.3-54
 * as called by ashr 2.2.63. The likelihood rows are scaled to maximum one.
 * Adapted from mixem.cpp, mixsqp.cpp, objective.cpp and misc.cpp (MIT, see NOTICE).
 * Copyright (c) 2017-2020 Youngseok Kim, Peter Carbonetto, Matthew Stephens,
 * Mihai Anitescu.
 */
public strictfp final class MixSqp {
    private static final double EPS = 1e-6;
    private static final double MIN_STEP = 1e-8;
    private static final double ZERO = 1e-8;
    private static final int MAX_ITERATIONS = 1000;
    /** Marker inside the IllegalStateException raised instead of an unverified solve. */
    public static final String UNVERIFIED_DOMAIN = "outside the bit-verified domain of the minimum-norm solve";

    private MixSqp() { }

    /** Returns the normalized mixture weights, not the post-EM responsibilities. */
    public static double[] fit(double[][] likelihood) {
        if (likelihood.length == 0 || likelihood[0].length == 0) {
            throw new IllegalArgumentException("Empty likelihood matrix");
        }
        int m = likelihood[0].length;
        for (double[] row : likelihood) {
            if (row.length != m) throw new IllegalArgumentException("Ragged likelihood matrix");
            double max = 0;
            for (double value : row) {
                if (!(value >= 0)) throw new IllegalArgumentException("Invalid mixture likelihood");
                max = Math.max(max, value);
            }
            if (max != 1) throw new IllegalArgumentException("Expected maximum-one likelihood rows");
        }
        if (m == 1) return new double[]{1};
        double[] x = new double[m];
        Arrays.fill(x, 1.0 / m);
        for (int i = 0; i < 20; i++) x = em(likelihood, x);
        for (int iter = 0; iter < MAX_ITERATIONS; iter++) {
            if (Thread.currentThread().isInterrupted()) throw new CancellationException();
            x = em(likelihood, x);
            for (int j = 0; j < m; j++) if (x[j] <= ZERO) x[j] = 0;
            double[] g = new double[m];
            double[][] h = new double[m][m];
            derivatives(likelihood, x, g, h);
            double min = Double.POSITIVE_INFINITY;
            for (int j = 0; j < m; j++) if (x[j] > 0) min = Math.min(min, g[j]);
            if (1 + min >= -1e-8) {
                double sum = X87Sum.sum(x);
                for (int j = 0; j < m; j++) x[j] /= sum;
                return x;
            }
            double[] linear = new double[m];
            for (int j = 0; j < m; j++) linear[j] = g[j] - product(h[j], x) + 1;
            double[] y = activeSet(h, linear, x);
            x = lineSearch(likelihood, x, y, g);
        }
        throw new ArithmeticException("mixSQP did not converge in " + MAX_ITERATIONS + " iterations");
    }

    // Armadillo sum(P,1) adds columns in order; trans(P)*w uses DGEMV.
    static double[] em(double[][] l, double[] x) {
        double[] next = new double[x.length];
        double[] p = new double[x.length];
        double weight = 1.0 / l.length;
        for (double[] row : l) {
            double max = 0;
            for (int j = 0; j < x.length; j++) {
                p[j] = row[j] * (x[j] + 1e-15);
                max = Math.max(max, p[j]);
            }
            double sum = 0;
            for (int j = 0; j < x.length; j++) {
                p[j] = p[j] / max + 1e-15;
                sum += p[j];
            }
            for (int j = 0; j < x.length; j++) next[j] += (p[j] / sum) * weight;
        }
        return next;
    }

    private static double product(double[] a, double[] b) {
        double s = 0;
        for (int k = 0; k < a.length; k++) s += a[k] * b[k];
        return s;
    }

    private static void derivatives(double[][] l, double[] x, double[] g, double[][] h) {
        double weight = 1.0 / l.length;
        double sqrtWeight = Math.sqrt(weight);
        int m = x.length;
        double[] z = new double[m];
        // Armadillo 10.8.1 mul_syrk.hpp: for <=48 real entries syrk_emul
        // computes Z'Z with alternating dot-product lanes, not BLAS DSYRK.
        double[][] odd = (long) l.length * m <= 48 ? new double[m][m] : null;
        for (int i = 0; i < l.length; i++) {
            double[] row = l[i];
            double u = product(row, x) + EPS;
            double wu = weight / u, scale = sqrtWeight / u;
            double[][] lane = odd != null && (i & 1) != 0 ? odd : h;
            for (int j = 0; j < m; j++) {
                g[j] -= row[j] * wu;
                z[j] = row[j] * scale;
                for (int k = 0; k <= j; k++) lane[j][k] += z[j] * z[k];
            }
        }
        for (int j = 0; j < m; j++) {
            for (int k = 0; k <= j; k++) {
                if (odd != null) h[j][k] += odd[j][k];
                h[k][j] = h[j][k];
            }
        }
    }

    private static double[] activeSet(double[][] h, double[] linear, double[] x) {
        int m = x.length;
        double[] y = x.clone();
        boolean[] free = new boolean[m];
        for (int j = 0; j < m; j++) free[j] = y[j] > 0;
        int[] index = new int[m];
        for (int iteration = 0; iteration < Math.min(20, m + 1); iteration++) {
            int n = 0;
            for (int j = 0; j < m; j++) {
                if (free[j]) index[n++] = j;
                else y[j] = 0;
            }
            double[][] sub = new double[n][n];
            double[] b = new double[n];
            for (int j = 0; j < n; j++) {
                int row = index[j];
                double sum = 0;
                for (int k = 0; k < n; k++) {
                    sub[j][k] = h[row][index[k]];
                    sum += sub[j][k] * y[index[k]];
                }
                b[j] = -(linear[row] + sum);
            }
            double[] p = direction(sub, b);
            double norm = 0;
            for (double v : p) norm = Math.max(norm, Math.abs(v));
            if (norm <= 1e-14) {
                double min = Double.POSITIVE_INFINITY;
                int enter = -1;
                for (int j = 0; j < m; j++) {
                    if (free[j]) continue;
                    double multiplier = linear[j] + product(h[j], y);
                    if (multiplier < min) {
                        min = multiplier;
                        enter = j;
                    }
                }
                if (min >= -1e-10) break;
                free[enter] = true;
            } else {
                double step = 1;
                int block = -1;
                for (int j = 0; j < n; j++) {
                    if (p[j] < 0) {
                        double limit = -y[index[j]] / p[j];
                        if (limit < step) {
                            step = limit;
                            block = index[j];
                        }
                    }
                }
                for (int j = 0; j < n; j++) {
                    int k = index[j];
                    y[k] += step * p[j];
                    if (y[k] < 0) y[k] = 0;
                }
                if (block >= 0 && n > 1) {
                    free[block] = false;
                    y[block] = 0;
                }
            }
        }
        return y;
    }

    // chol(R,B) tests the upper triangle. solve(B,-b) then chooses a separate
    // solve, not a back-substitution through R. In particular, n<16 uses LU.
    private static double[] direction(double[][] h, double[] b) {
        int n = h.length;
        double d = Double.POSITIVE_INFINITY;
        for (int i = 0; i < n; i++) d = Math.min(d, h[i][i]);
        double shift = Math.max(0, 1e-15 - d);
        double[] a;
        while (true) {
            a = ArmaLapack.toColMajor(h, n);
            for (int i = 0; i < n; i++) a[i * (n + 1)] += shift;
            if (shift * 10 > 1e15 || positiveUpper(a.clone(), 0, n, n)) break;
            shift = shift > 0 ? shift * 10 : 1e-15;
        }
        for (int i = 0; i < n; i++) h[i][i] = a[i * (n + 1)];
        double norm = 0;
        for (double[] row : h) {
            double sum = 0;
            for (double v : row) sum += Math.abs(v);
            norm = Math.max(norm, sum);
        }
        int[] info = new int[1];
        intW status = new intW(0);
        doubleW rcond = new doubleW(0);
        if (n >= 16 && ArmaLapack.guessSympd(n, h)) {
            double[] lower = a.clone();
            ArmaLapack.dpotrf2L(n, lower, n, 0, info);
            if (info[0] == 0) {
                Dpocon.dpocon("L", n, lower, 0, n, norm, rcond, new double[3*n], 0, new int[n], 0, status);
                if (status.val == 0 && rcond.val >= 0x1p-53) {
                    double[] p = b.clone();
                    for (int j = 0; j < n; j++) {
                        p[j] /= lower[j*n+j];
                        for (int i = j + 1; i < n; i++) p[i] -= p[j] * lower[j*n+i];
                    }
                    for (int j = n - 1; j >= 0; j--) {
                        for (int i = j + 1; i < n; i++) p[j] -= p[i] * lower[j*n+i];
                        p[j] /= lower[j*n+j];
                    }
                    return p;
                }
            }
        }
        int[] pivot = new int[n];
        ArmaLapack.dgetrf2(n, n, a, n, 0, pivot, 0, info);
        if (info[0] == 0) {
            Dgecon.dgecon("1", n, a, 0, n, norm, rcond, new double[4*n], 0, new int[n], 0, status);
            if (status.val == 0 && rcond.val >= 0x1p-53) {
                double[] p = b.clone();
                ArmaLapack.dlaswp(1, p, 1, 0, 1, n, pivot, 0);
                ArmaLapack.dtrsmLLLNU(n, 1, a, n, 0, p, 1, 0);
                ArmaLapack.dtrsmLUUNN(n, a, n, 0, p, 1, 0);
                return p;
            }
        }
        // Armadillo retries nearly singular systems using the minimum-norm solve
        // (auxlib::solve_approx_svd = LAPACK DGELSD). Up to 25 unknowns take the
        // DBDSQR path, reproduced bit for bit by SmallLeastSquares.
        if (n <= 25) return SmallLeastSquares.solve(h, b);
        // Beyond 25 unknowns DGELSD switches to divide and conquer. Neither the
        // f2j jar (a pre-3.8 LAPACK) nor a routine-by-routine transliteration of
        // LAPACK 3.10.0 reproduces the reference bits there: of the 272 cases
        // of the oracle corpus behind verify/oracle/run_dgelsd_check.sh, 84 take
        // this fallback, and the transliteration returns a different solution
        // on 72 of them and reports a nonzero INFO on the other 12, because the
        // reference solution hinges on the last bit of a secular-equation root
        // (DLASD4/DLAED6). Fail closed instead of returning an approximation.
        throw new IllegalStateException("ashr: the minimum-norm subproblem (grid length " + n
                + ") needs the LAPACK DGELSD divide-and-conquer path, which is " + UNVERIFIED_DOMAIN
                + "; use fewer mixture components or method=normal/apeglm");
    }

    /** Test hook: the SQP direction step (solve dispatch + Cholesky loop).
     *  Mutates h's diagonal to H + shift*I exactly like the production path.
     *  Public for the oracle checkers and the golden test. */
    public static double[] directionForCheck(double[][] h, double[] b) {
        return direction(h, b);
    }

    // DPOTRF2('U') uses DTRSM('L','U','T') and DSYRK('U','T'). The dot
    // product must be rounded before subtraction from the trailing block.
    private static boolean positiveUpper(double[] a, int offset, int n, int ld) {
        if (n == 1) {
            if (!(a[offset] > 0)) return false;
            a[offset] = Math.sqrt(a[offset]);
            return true;
        }
        int half = n / 2;
        if (!positiveUpper(a, offset, half, ld)) return false;
        for (int j = half; j < n; j++) {
            int col = offset + j * ld;
            for (int i = 0; i < half; i++) {
                double v = a[col + i];
                for (int k = 0; k < i; k++) v -= a[offset + i*ld + k] * a[col + k];
                a[col + i] = v / a[offset + i*ld + i];
            }
            for (int i = half; i <= j; i++) {
                double dot = 0;
                for (int k = 0; k < half; k++) dot += a[offset + i*ld + k] * a[col + k];
                a[col + i] -= dot;
            }
        }
        return positiveUpper(a, offset + half * (ld + 1), n - half, ld);
    }

    private static double objective(double[][] l, double[] x) {
        double a = 0, b = 0, weight = 1.0 / l.length;
        for (int i = 0; i < l.length; i++) {
            double term = weight * RMath.glog(product(l[i], x) + EPS);
            if ((i & 1) == 0) a += term;
            else b += term;
        }
        return -(a + b);
    }

    private static double sumArma(double[] x) {
        double a = 0, b = 0;
        for (int j = 0; j < x.length; j++) {
            if ((j & 1) == 0) a += x[j];
            else b += x[j];
        }
        return a + b;
    }

    private static double[] lineSearch(double[][] l, double[] x, double[] y, double[] g) {
        double f = objective(l, x) + sumArma(x);
        double[] p = new double[x.length];
        double[] grad = new double[x.length];
        double step = 1;
        for (int j = 0; j < x.length; j++) {
            p[j] = y[j] - x[j];
            grad[j] = g[j] + 1;
            if (p[j] < 0) step = Math.min(step, -x[j] / p[j]);
        }
        double slope = p.length <= 32 ? ArmaLapack.directDotArma(p, grad) : product(p, grad);
        double[] next = new double[x.length];
        while (true) {
            for (int j = 0; j < x.length; j++) next[j] = step * y[j] + (1 - step) * x[j];
            if (step <= MIN_STEP || objective(l, next) + sumArma(next) <= f + 0.01 * step * slope) return next;
            step = Math.max(MIN_STEP, step * 0.75);
        }
    }
}
