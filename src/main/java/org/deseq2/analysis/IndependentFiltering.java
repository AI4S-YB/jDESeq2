package org.deseq2.analysis;

import org.deseq2.math.RLowess;
import org.deseq2.math.X87Sum;

/**
 * Independent filtering of DESeq2's {@code results()} (results.R:
 * {@code pvalueAdjustment} with independentFiltering = TRUE, the default):
 *
 * <pre>
 * lowerQuantile <- mean(filter == 0)            # filter = res$baseMean
 * upperQuantile <- if (lowerQuantile &lt; 0.95) 0.95 else 1
 * theta <- seq(lowerQuantile, upperQuantile, length = 50)
 * filtPadj &lt;- filtered_p(filter, test = res$pvalue, theta, method = "BH")
 * numRej   &lt;- colSums(filtPadj &lt; alpha, na.rm = TRUE)
 * lo.fit   &lt;- lowess(numRej ~ theta, f = 1/5)
 * j        &lt;- the first theta whose numRej exceeds max(lo.fit$y) - sqrt(mean(residual^2))
 * padj     &lt;- filtPadj[, j]
 * </pre>
 *
 * filtered_p is genefilter's: cutoffs <- quantile(U1, theta) (type 7),
 * use <- U1 >= cutoffs[i], result[use, i] <- p.adjust(test[use], "BH").
 * Every step is ported the way R evaluates it (x87 reductions for mean(), the
 * stable descending order of p.adjust, R's own lowess). The previous
 * implementation used commons-math's LoessInterpolator and an approximate
 * cutoff rule, which agreed with R only in the number of significant genes,
 * not in the padj values.
 */
public final class IndependentFiltering {
    private IndependentFiltering() {
    }

    /** Selected theta index (1-based) of this thread's last call, for diagnostics. */
    private static final ThreadLocal<Integer> LAST_J = ThreadLocal.withInitial(() -> -1);

    public static int lastJ() {
        return LAST_J.get();
    }

    /**
     * @param filter  res$baseMean (length G)
     * @param pvalue  res$pvalue (NaN for NA)
     * @param alpha   0.1 (results()'s default)
     * @return padj (NaN where R gives NA)
     */
    public static double[] applyIndependentFiltering(double[] filter, double[] pvalue, double alpha) {
        final int g = filter.length;
        // mean(filter == 0): do_mean's logical_mean -- long double sum, long
        // double division, one rounding to double
        int zeros = 0;
        for (double v : filter) {
            if (v == 0.0) {
                zeros++;
            }
        }
        double lowerQuantile = X87Sum.of((double) zeros).divLong(g).toDouble();
        double upperQuantile = lowerQuantile < 0.95 ? 0.95 : 1.0;
        double[] theta = FitDispCore.rSeqLengthOut(lowerQuantile, upperQuantile, 50);
        double[][] filtPadj = filteredP(filter, pvalue, theta);

        int nt = theta.length;
        double[] numRej = new double[nt];
        for (int i = 0; i < nt; i++) {
            int c = 0;
            for (int k = 0; k < g; k++) {
                double v = filtPadj[k][i];
                if (!Double.isNaN(v) && v < alpha) {
                    c++;
                }
            }
            numRej[i] = c;
        }
        // lowess(numRej ~ theta, f = 1/5): iter = 3, delta = 0.01 * diff(range(x))
        double[] loFit = RLowess.lowess(theta, numRej, 1.0 / 5.0, 3,
                0.01 * (theta[nt - 1] - theta[0]));

        double maxNumRej = Double.NEGATIVE_INFINITY;
        for (double v : numRej) {
            maxNumRej = Math.max(maxNumRej, v);
        }
        int j;
        if (maxNumRej <= 10) {
            j = 1;
        } else {
            // residual <- numRej[numRej > 0] - lo.fit$y[numRej > 0]  (0 if all zero)
            double thresh;
            if (maxNumRej == 0.0) {
                thresh = maxOf(loFit) - Math.sqrt(X87Sum.rMean(new double[]{0.0}));
            } else {
                int cnt = 0;
                for (double v : numRej) {
                    if (v > 0.0) {
                        cnt++;
                    }
                }
                double[] sq = new double[cnt];
                int r = 0;
                for (int i = 0; i < nt; i++) {
                    if (numRej[i] > 0.0) {
                        double d = numRej[i] - loFit[i];
                        sq[r++] = d * d;
                    }
                }
                thresh = maxOf(loFit) - Math.sqrt(X87Sum.rMean(sq));
            }
            j = 1;
            for (int i = 0; i < nt; i++) {
                if (numRej[i] > thresh) {
                    j = i + 1;
                    break;
                }
            }
        }
        LAST_J.set(j);
        double[] out = new double[g];
        for (int k = 0; k < g; k++) {
            out[k] = filtPadj[k][j - 1];
        }
        return out;
    }

    private static double maxOf(double[] v) {
        double m = Double.NEGATIVE_INFINITY;
        for (double x : v) {
            m = Math.max(m, x);
        }
        return m;
    }

    /** genefilter::filtered_p(filter, test, theta, method = "BH"). */
    static double[][] filteredP(double[] u1, double[] test, double[] theta) {
        double[] cutoffs = quantileType7(u1, theta);
        int n = u1.length;
        double[][] result = new double[n][cutoffs.length];
        for (double[] row : result) {
            java.util.Arrays.fill(row, org.deseq2.math.RDpq.NA_REAL);
        }
        for (int i = 0; i < cutoffs.length; i++) {
            int cnt = 0;
            for (int k = 0; k < n; k++) {
                if (u1[k] >= cutoffs[i]) {
                    cnt++;
                }
            }
            if (cnt == 0) {
                continue;
            }
            double[] u2 = new double[cnt];
            int[] idx = new int[cnt];
            int c = 0;
            for (int k = 0; k < n; k++) {
                if (u1[k] >= cutoffs[i]) {
                    idx[c] = k;
                    u2[c] = test[k];
                    c++;
                }
            }
            double[] adj = pAdjustBH(u2);
            for (int k = 0; k < cnt; k++) {
                result[idx[k]][i] = adj[k];
            }
        }
        return result;
    }

    /**
     * stats::quantile(x, probs) type 7 (the default):
     * index <- 1 + (n-1) * probs; lo <- floor(index); hi <- ceiling(index);
     * qs <- x[lo]; for index &gt; lo &amp; x[hi] != qs: qs <- (1 - h) * qs + h * x[hi].
     */
    static double[] quantileType7(double[] x, double[] probs) {
        double[] s = x.clone();
        java.util.Arrays.sort(s);
        int n = s.length;
        double[] qs = new double[probs.length];
        for (int i = 0; i < probs.length; i++) {
            double index = 1.0 + Math.max(n - 1, 0) * probs[i];
            int lo = (int) Math.floor(index);
            int hi = (int) Math.ceil(index);
            double q = s[lo - 1];
            if (index > lo && s[hi - 1] != q) {
                double h = index - lo;
                q = (1.0 - h) * q + h * s[hi - 1];
            }
            qs[i] = q;
        }
        return qs;
    }

    /**
     * stats::p.adjust(p, "BH") (NAs get NA back):
     * i <- lp:1; o <- order(p, decreasing = TRUE); ro <- order(o);
     * pmin(1, cummin(n / i * p[o]))[ro].
     *
     * n is length(p) by default, but that default is evaluated lazily the
     * first time n is used -- after {@code p <- p[!is.na(p)]} -- so n is the
     * number of NON-NA p-values, not the length of the input. (Taking the full
     * length inflated every padj of a Cook's-filtered table by ~0.6% on
     * litchi_real.)
     */
    static double[] pAdjustBH(double[] p) {
        // p.adjust starts with p0 <- p and writes back to non-missing
        // positions only. Keep the original NA_real_ / NaN bit patterns.
        double[] out = p.clone();
        int n = 0;
        for (double v : p) {
            if (!Double.isNaN(v)) {
                n++;
            }
        }
        if (n <= 1) {
            for (int k = 0; k < p.length; k++) {
                if (!Double.isNaN(p[k])) {
                    out[k] = p[k];
                }
            }
            return out;
        }
        double[] vals = new double[n];
        int[] pos = new int[n];
        int c = 0;
        for (int k = 0; k < p.length; k++) {
            if (!Double.isNaN(p[k])) {
                vals[c] = p[k];
                pos[c] = k;
                c++;
            }
        }
        Integer[] o = new Integer[n];       // order(p, decreasing = TRUE), stable
        for (int k = 0; k < n; k++) {
            o[k] = k;
        }
        java.util.Arrays.sort(o, (a, b) -> Double.compare(vals[b], vals[a]));
        double cummin = Double.POSITIVE_INFINITY;
        for (int k = 0; k < n; k++) {
            int i = n - k;                  // i runs n, n-1, ..., 1
            double v = (double) n / (double) i * vals[o[k]];
            cummin = Math.min(cummin, v);
            out[pos[o[k]]] = cummin > 1.0 ? 1.0 : cummin;   // pmin(1, .)
        }
        return out;
    }

    /**
     * @deprecated the theta argument is ignored: R always builds its own
     *             50-point sequence from mean(filter == 0).
     */
    @Deprecated
    public static double[] applyIndependentFiltering(double[] filter, double[] pValues,
                                                     double alpha, double[] theta) {
        return applyIndependentFiltering(filter, pValues, alpha);
    }
}
