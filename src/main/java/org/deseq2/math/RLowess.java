package org.deseq2.math;

/**
 * Bit-exact port of R's {@code lowess()} (R 4.1.2, src/library/stats/src/
 * lowess.c: {@code clowess} and {@code lowest}, the Cleveland robust
 * locally-weighted regression). Used by DESeq2's independent filtering
 * ({@code lowess(numRej ~ theta, f = 1/5)}). Plain double arithmetic, as R
 * compiles it for generic x86-64.
 *
 * The caller passes x sorted ascending (that is what lowess() does with
 * {@code order(x)}) and gets the fitted values back in the same order.
 */
public final class RLowess {
    private RLowess() {
    }

    private static double fsquare(double x) {
        return x * x;
    }

    private static double fcube(double x) {
        return x * x * x;
    }

    /**
     * @param x      sorted ascending, length n
     * @param y      responses
     * @param f      smoother span
     * @param nsteps robustness iterations (R's {@code iter})
     * @param delta   skip distance
     * @return the fitted values ys
     */
    public static double[] lowess(double[] x, double[] y, double f, int nsteps, double delta) {
        final int n = x.length;
        double[] ysOut = new double[n];
        if (n < 2) {
            ysOut[0] = y[0];
            return ysOut;
        }
        // 1-based working copies (the C shifts the pointers by one)
        double[] xs = new double[n + 1];
        double[] yy = new double[n + 1];
        for (int i = 0; i < n; i++) {
            xs[i + 1] = x[i];
            yy[i + 1] = y[i];
        }
        double[] ys = new double[n + 1];
        double[] rw = new double[n + 1];
        double[] res = new double[n + 1];
        boolean[] ok = new boolean[1];
        // at least two, at most n points
        int ns = Math.max(2, Math.min(n, (int) (f * n + 1e-7)));
        int iter = 1;
        while (iter <= nsteps + 1) {
            int nleft = 1;
            int nright = ns;
            int last = 0;      // index of prev estimated point
            int i = 1;         // index of current point
            for (; ; ) {
                if (nright < n) {
                    // move nleft, nright to right if radius decreases
                    double d1 = xs[i] - xs[nleft];
                    double d2 = xs[nright + 1] - xs[i];
                    if (d1 > d2) {
                        nleft++;
                        nright++;
                        continue;
                    }
                }
                // fitted value at x[i]
                ys[i] = lowest(xs, yy, n, xs[i], nleft, nright, res, iter > 1, rw, ok);
                if (!ok[0]) {
                    ys[i] = yy[i];   // all weights zero: copy over value
                }
                if (last < i - 1) {
                    // skipped points -- interpolate
                    double denom = xs[i] - xs[last];
                    for (int j = last + 1; j < i; j++) {
                        double alpha = (xs[j] - xs[last]) / denom;
                        ys[j] = alpha * ys[i] + (1.0 - alpha) * ys[last];
                    }
                }
                last = i;        // last point actually estimated
                double cut = xs[last] + delta;   // x coord of close points
                for (i = last + 1; i <= n; i++) {
                    if (xs[i] > cut) {
                        break;
                    }
                    if (xs[i] == xs[last]) {
                        ys[i] = ys[last];
                        last = i;
                    }
                }
                i = Math.max(last + 1, i - 1);
                if (last >= n) {
                    break;
                }
            }
            // residuals
            for (int k = 1; k <= n; k++) {
                res[k] = yy[k] - ys[k];
            }
            // overall scale estimate
            double sc = 0.0;
            for (int k = 1; k <= n; k++) {
                sc += Math.abs(res[k]);
            }
            sc /= n;
            // compute robustness weights except last time
            if (iter > nsteps) {
                break;
            }
            double[] sorted = new double[n];
            for (int k = 1; k <= n; k++) {
                sorted[k - 1] = Math.abs(res[k]);
            }
            java.util.Arrays.sort(sorted);     // rPsort only fixes positions m1 / m2
            int m1 = n / 2;
            double cmad;
            if (n % 2 == 0) {
                int m2 = n - m1 - 1;
                cmad = 3.0 * (sorted[m1] + sorted[m2]);
            } else {
                cmad = 6.0 * sorted[m1];
            }
            if (cmad < 1e-7 * sc) {   // effectively zero
                break;
            }
            double c9 = 0.999 * cmad;
            double c1 = 0.001 * cmad;
            for (int k = 1; k <= n; k++) {
                double r = Math.abs(res[k]);
                if (r <= c1) {
                    rw[k] = 1.0;
                } else if (r <= c9) {
                    rw[k] = fsquare(1.0 - fsquare(r / cmad));
                } else {
                    rw[k] = 0.0;
                }
            }
            iter++;
        }
        System.arraycopy(ys, 1, ysOut, 0, n);
        return ysOut;
    }

    /** the {@code lowest()} helper: locally weighted regression at xs. */
    private static double lowest(double[] x, double[] y, int n, double xs,
                                 int nleft, int nright, double[] w,
                                 boolean userw, double[] rw, boolean[] ok) {
        double range = x[n] - x[1];
        double h = fmax2(xs - x[nleft], x[nright] - xs);
        double h9 = 0.999 * h;
        double h1 = 0.001 * h;
        // sum of weights
        double a = 0.0;
        int j = nleft;
        while (j <= n) {
            // compute weights (pick up all ties on right)
            w[j] = 0.0;
            double r = Math.abs(x[j] - xs);
            if (r <= h9) {
                if (r <= h1) {
                    w[j] = 1.0;
                } else {
                    w[j] = fcube(1.0 - fcube(r / h));
                }
                if (userw) {
                    w[j] *= rw[j];
                }
                a += w[j];
            } else if (x[j] > xs) {
                break;
            }
            j = j + 1;
        }
        // rightmost pt (may be greater than nright because of ties)
        int nrt = j - 1;
        if (a <= 0.0) {
            ok[0] = false;
            return Double.NaN;
        }
        ok[0] = true;
        // weighted least squares
        for (j = nleft; j <= nrt; j++) {
            w[j] /= a;         // make sum of w[j] == 1
        }
        if (h > 0.0) {
            a = 0.0;
            // weighted center of x values
            for (j = nleft; j <= nrt; j++) {
                a += w[j] * x[j];
            }
            double b = xs - a;
            double c = 0.0;
            for (j = nleft; j <= nrt; j++) {
                c += w[j] * fsquare(x[j] - a);
            }
            if (Math.sqrt(c) > 0.001 * range) {
                b /= c;
                // points are spread out enough to compute slope
                for (j = nleft; j <= nrt; j++) {
                    w[j] *= (b * (x[j] - a) + 1.0);
                }
            }
        }
        double ys = 0.0;
        for (j = nleft; j <= nrt; j++) {
            ys += w[j] * y[j];
        }
        return ys;
    }

    /** R's fmax2. */
    private static double fmax2(double x, double y) {
        if (Double.isNaN(x)) {
            return y;
        }
        if (Double.isNaN(y)) {
            return x;
        }
        return x > y ? x : y;
    }
}
