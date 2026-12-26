package org.deseq2.analysis;

import java.util.Arrays;

/**
 * stats::p.adjust — all methods (stats/p.adjust.R). "fdr" is an alias
 * for "BH". NA p-values stay NA. n = length(p) as in R (the caller
 * passes the vector; n equals its length).
 */
public final class PAdjust {

    private PAdjust() {
    }

    public static double[] adjust(double[] pIn, String method) {
        String m;
        switch (method) {
            case "fdr": m = "BH"; break;
            default: m = method;
        }
        if (!Arrays.asList("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "none").contains(m)) {
            throw new IllegalArgumentException("unknown p.adjust method: " + method);
        }
        int nTotal = pIn.length;
        double[] p0 = pIn.clone();
        if (nTotal <= 1) {
            return p0;
        }
        // drop NAs (R), remember positions
        int lp = 0;
        for (double v : pIn) {
            if (!Double.isNaN(v)) {
                lp++;
            }
        }
        double[] p = new double[lp];
        int[] nnaIdx = new int[lp];
        int k = 0;
        for (int i = 0; i < nTotal; i++) {
            if (!Double.isNaN(pIn[i])) {
                p[k] = pIn[i];
                nnaIdx[k] = i;
                k++;
            }
        }
        if (m.equals("none")) {
            return p0;
        }
        double[] out = new double[lp];
        switch (m) {
            case "bonferroni":
                for (int i = 0; i < lp; i++) {
                    out[i] = Math.min(1.0, lp * p[i]);
                }
                break;
            case "holm": {
                Integer[] o = orderAsc(p);
                double prev = 0.0;
                for (int ii = 0; ii < lp; ii++) {
                    int i1 = ii + 1; // R's i = seq_len(lp)
                    int idx = o[ii];
                    double v = Math.min(1.0, (lp / (double) i1) * p[idx]);
                    v = Math.max(v, prev); // cummax
                    out[idx] = v;
                    prev = v;
                }
                break;
            }
            case "hochberg": {
                // R verbatim: i <- lp:1; o = order(p, decreasing=TRUE);
                // pmin(1, cummin((n + 1 - i) * p[o]))[ro] — i.e. iterate
                // DESCENDING p with factor (n + 1 - i) = 1, 2, ..., lp.
                Integer[] o = orderDesc(p);
                double running = 1.0;
                for (int ii = 0; ii < lp; ii++) {
                    int idx = o[ii];
                    double v = Math.min(1.0, (double) (ii + 1) * p[idx]);
                    running = Math.min(running, v); // cummin
                    out[idx] = running;
                }
                break;
            }
            case "hommel": {
                // Verbatim translation of the hommel branch in p.adjust.R.
                // R: if (n > lp) p <- c(p, rep.int(1, n - lp)) — pads with 1s.
                int nH = nTotal;
                double[] pW = new double[nH];
                for (int i = 0; i < lp; i++) {
                    pW[i] = p[i];
                }
                for (int i = lp; i < nH; i++) {
                    pW[i] = 1.0;
                }
                // o <- order(p); p <- p[o]; ro <- order(o)
                Integer[] o = orderAsc(pW);
                double[] ps = new double[nH];
                Integer[] ro = new Integer[nH];
                for (int i = 0; i < nH; i++) {
                    ps[i] = pW[o[i]];
                    ro[o[i]] = i;
                }
                // q <- pa <- rep.int(min(n * p / i), n), i = seq_len(n)
                double minNpOverI = Double.POSITIVE_INFINITY;
                for (int i = 1; i <= nH; i++) {
                    minNpOverI = Math.min(minNpOverI, (double) nH * ps[i - 1] / i);
                }
                // R arrays are 1-based; use offset copies for clean translation
                double[] q = new double[nH + 1];
                double[] pa = new double[nH + 1];
                double[] p1 = new double[nH + 1];
                for (int i = 1; i <= nH; i++) {
                    q[i] = minNpOverI;
                    pa[i] = minNpOverI;
                    p1[i] = ps[i - 1];
                }
                for (int j = nH - 1; j >= 2; j--) {
                    // ij <- seq_len(n-j+1): R 1-based 1..n-j+1
                    // i2 <- (n-j+2):n: R 1-based n-j+2..n
                    // q1 <- min(j * p[i2] / (2:j)): divisors 2..j
                    double q1 = Double.POSITIVE_INFINITY;
                    for (int t = 1; t <= j - 1; t++) {
                        int row = nH - j + 2 + t - 1; // R i2[t]
                        q1 = Math.min(q1, (double) j * p1[row] / (t + 1));
                    }
                    for (int t = 1; t <= nH - j + 1; t++) {
                        int row = t;                  // R ij[t]
                        q[row] = Math.min((double) j * p1[row], q1);
                    }
                    for (int t = 1; t <= j - 1; t++) {
                        int row = nH - j + 2 + t - 1; // R i2[t]
                        q[row] = q[nH - j + 1];
                    }
                    for (int i = 1; i <= nH; i++) {
                        pa[i] = Math.max(pa[i], q[i]);
                    }
                }
                // pmax(pa, p)[ro] — p here is sorted p1; ro unsorts.
                // Only the first lp entries correspond to non-NA genes.
                for (int i = 1; i <= lp; i++) {
                    out[o[i - 1]] = Math.max(pa[i], p1[i]);
                }
                break;
            }
            case "BH": {
                Integer[] o = orderDesc(p);
                double[] po = new double[lp];
                for (int ii = 0; ii < lp; ii++) {
                    po[ii] = p[o[ii]];
                }
                Integer[] ro = new Integer[lp];
                for (int i = 0; i < lp; i++) ro[o[i]] = i; // inverse permutation of o
                double running = 1.0;
                for (int ii = 0; ii < lp; ii++) {
                    double v = Math.min(1.0, lp / (double) (lp - ii) * po[ii]);
                    running = Math.min(running, v); // cummin
                    out[o[ii]] = running;
                }
                break;
            }
            case "BY": {
                Integer[] o = orderDesc(p);
                double[] po = new double[lp];
                for (int ii = 0; ii < lp; ii++) {
                    po[ii] = p[o[ii]];
                }
                double q = 0.0;
                for (int i = 1; i <= lp; i++) {
                    q += 1.0 / i;
                }
                double running = 1.0;
                for (int ii = 0; ii < lp; ii++) {
                    double v = Math.min(1.0, q * lp / (double) (lp - ii) * po[ii]);
                    running = Math.min(running, v);
                    out[o[ii]] = running;
                }
                break;
            }
            default:
                out = p.clone();
        }
        // write back to p0 positions
        double[] result = p0.clone();
        for (int i = 0; i < lp; i++) {
            result[nnaIdx[i]] = Math.min(1.0, out[i]);
        }
        return result;
    }

    private static Integer[] orderAsc(double[] v) {
        Integer[] o = new Integer[v.length];
        for (int i = 0; i < v.length; i++) {
            o[i] = i;
        }
        Arrays.sort(o, (a, b) -> Double.compare(v[a], v[b]));
        return o;
    }

    private static Integer[] orderDesc(double[] v) {
        Integer[] o = new Integer[v.length];
        for (int i = 0; i < v.length; i++) {
            o[i] = i;
        }
        Arrays.sort(o, (a, b) -> Double.compare(v[b], v[a]));
        return o;
    }
}
