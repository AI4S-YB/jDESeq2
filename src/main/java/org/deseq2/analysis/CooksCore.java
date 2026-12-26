package org.deseq2.analysis;

import org.deseq2.math.X87Sum;

/**
 * The Cook's distance chain of DESeq2 1.34, ported the way R evaluates it:
 *
 * <pre>
 * robustMethodOfMomentsDisp(object, modelMatrix):
 *   cnts <- counts(normalized = TRUE)
 *   v <- if any cell has >= 3 samples: trimmedCellVariance(cnts[, big], cells[big])
 *        else trimmedVariance(cnts)
 *   m <- rowMeans(cnts);  alpha <- (v - m) / m^2;  alpha <- pmax(alpha, 0.04)
 * calculateCooksDistance(object, H, modelMatrix):
 *   V <- mu + dispersions * mu^2            (mu = the unclamped "mu" assay)
 *   PearsonResSq <- (counts - mu)^2 / V
 *   cooks <- PearsonResSq / p * H / (1 - H)^2
 * recordMaxCooks: max over the samples of cells with >= 3 replicates
 * </pre>
 *
 * mean(x, trim = t) is mean.default: lo = floor(n t) + 1, hi = n + 1 - lo,
 * sort, then the x87 two-pass mean of the middle part (X87Sum.rMean).
 */
public final class CooksCore {
    private CooksCore() {
    }

    /** The same qf(.99, p, m-p) must govern filtering and outlier replacement. */
    static double cutoff(int p, int samples) {
        if (p == 2) return org.deseq2.math.RCooksCutoff.twoGroup(samples - p);
        return org.deseq2.math.RF.qf(0.99, p, samples - p, true, false);
    }

    /** trimratio = c(1/3, 1/4, 1/8) */
    private static final double[] TRIM_RATIO = {1.0 / 3.0, 1.0 / 4.0, 1.0 / 8.0};
    /** scale.c = c(2.04, 1.86, 1.51) */
    private static final double[] SCALE_C = {2.04, 1.86, 1.51};

    /** trimfn: as.integer(cut(n, breaks = c(0, 3.5, 23.5, Inf))) -> 1, 2 or 3. */
    private static int trimFn(int n) {
        if (n <= 0) {
            throw new IllegalArgumentException("cut: n must be positive");
        }
        return n <= 3 ? 1 : (n <= 23 ? 2 : 3);
    }

    /** mean.default(x, trim) for a trim < 0.5. */
    static double trimmedMean(double[] x, double trim) {
        double[] s = x.clone();
        java.util.Arrays.sort(s);
        int lo = (int) Math.floor(s.length * trim) + 1;
        int hi = s.length + 1 - lo;
        double[] mid = java.util.Arrays.copyOfRange(s, lo - 1, hi);
        return X87Sum.rMean(mid);
    }

    /** trimmedVariance(x): row-wise trimmed mean of the squared deviations. */
    static double[] trimmedVariance(double[][] x) {
        int g = x.length;
        int n = x[0].length;
        double[] out = new double[g];
        for (int i = 0; i < g; i++) {
            double rm = trimmedMean(x[i], 1.0 / 8.0);
            double[] sq = new double[n];
            for (int s = 0; s < n; s++) {
                sq[s] = (x[i][s] - rm) * (x[i][s] - rm);
            }
            out[i] = 1.51 * trimmedMean(sq, 1.0 / 8.0);
        }
        return out;
    }

    /** trimmedCellVariance(cnts, cells): rowMax over cells of
     *  scale.c[trimfn(n)] * trimmed mean of (cnts - cellTrimmedMean)^2. */
    static double[] trimmedCellVariance(double[][] cnts, int[] cellOf, int nCells) {
        int g = cnts.length;
        int n = cnts[0].length;
        int[] cellN = new int[nCells];
        for (int s = 0; s < n; s++) {
            cellN[cellOf[s]]++;
        }
        // cellMeans[, lvl]: trimmed mean of the cell's samples, per gene
        double[][] cellMeans = new double[g][nCells];
        for (int lvl = 0; lvl < nCells; lvl++) {
            if (cellN[lvl] == 0) {
                continue;
            }
            double trim = TRIM_RATIO[trimFn(cellN[lvl]) - 1];
            for (int i = 0; i < g; i++) {
                double[] col = new double[cellN[lvl]];
                int c = 0;
                for (int s = 0; s < n; s++) {
                    if (cellOf[s] == lvl) {
                        col[c++] = cnts[i][s];
                    }
                }
                cellMeans[i][lvl] = trimmedMean(col, trim);
            }
        }
        // sqerror <- (cnts - qmat)^2
        double[][] sqerror = new double[g][n];
        for (int i = 0; i < g; i++) {
            for (int s = 0; s < n; s++) {
                double d = cnts[i][s] - cellMeans[i][cellOf[s]];
                sqerror[i][s] = d * d;
            }
        }
        double[] out = new double[g];
        java.util.Arrays.fill(out, Double.NEGATIVE_INFINITY);
        for (int lvl = 0; lvl < nCells; lvl++) {
            if (cellN[lvl] == 0) {
                continue;
            }
            int k = trimFn(cellN[lvl]) - 1;
            double scale = SCALE_C[k];
            double trim = TRIM_RATIO[k];
            for (int i = 0; i < g; i++) {
                double[] col = new double[cellN[lvl]];
                int c = 0;
                for (int s = 0; s < n; s++) {
                    if (cellOf[s] == lvl) {
                        col[c++] = sqerror[i][s];
                    }
                }
                out[i] = Math.max(out[i], scale * trimmedMean(col, trim));
            }
        }
        return out;
    }

    /**
     * @param cnts   counts / sizeFactors, [G][n]
     * @param cellOf cell id per sample (order of first appearance), with the
     *               samples of any cell with &lt; 3 replicates marked -1
     * @param nCells number of distinct big cells
     */
    public static double[] robustMethodOfMomentsDisp(double[][] cnts, int[] cellOf, int nCells) {
        int g = cnts.length;
        int n = cnts[0].length;
        boolean anyBig = nCells > 0;
        double[] v;
        if (anyBig) {
            int nb = 0;
            for (int s = 0; s < n; s++) {
                if (cellOf[s] >= 0) {
                    nb++;
                }
            }
            double[][] sub = new double[g][nb];
            int[] subCell = new int[nb];
            int c = 0;
            for (int s = 0; s < n; s++) {
                if (cellOf[s] >= 0) {
                    for (int i = 0; i < g; i++) {
                        sub[i][c] = cnts[i][s];
                    }
                    subCell[c] = cellOf[s];
                    c++;
                }
            }
            v = trimmedCellVariance(sub, subCell, nCells);
        } else {
            v = trimmedVariance(cnts);
        }
        double[] m = new double[g];
        for (int i = 0; i < g; i++) {
            m[i] = X87Sum.rRowMean(cnts[i]);
        }
        double[] alpha = new double[g];
        for (int i = 0; i < g; i++) {
            alpha[i] = Math.max((v[i] - m[i]) / (m[i] * m[i]), 0.04);
        }
        return alpha;
    }

    /**
     * calculateCooksDistance.
     *
     * @param counts [G][n]
     * @param mu     the "mu" assay (nf * exp(x beta), not clamped), [G][n]
     * @param disp   robust method-of-moments dispersions, [G]
     * @param hat    hat diagonals H, [G][n]
     * @param p      number of model coefficients
     */
    public static double[][] cooksDistance(int[][] counts, double[][] mu, double[] disp,
                                           double[][] hat, int p) {
        int g = counts.length;
        int n = counts[0].length;
        double[][] cooks = new double[g][n];
        for (int i = 0; i < g; i++) {
            for (int s = 0; s < n; s++) {
                double v = mu[i][s] + disp[i] * (mu[i][s] * mu[i][s]);
                double d = counts[i][s] - mu[i][s];
                double prs = d * d / v;
                double h = hat[i][s];
                cooks[i][s] = prs / p * h / ((1.0 - h) * (1.0 - h));
            }
        }
        return cooks;
    }

    /** recordMaxCooks: per gene the max of cooks over samplesForCooks (NaN when none). */
    public static double[] maxCooks(double[][] cooks, boolean[] samplesForCooks) {
        int g = cooks.length;
        int n = cooks[0].length;
        double[] out = new double[g];
        java.util.Arrays.fill(out, Double.NaN);
        boolean any = false;
        for (boolean b : samplesForCooks) {
            any |= b;
        }
        if (!any) {
            return out;
        }
        for (int i = 0; i < g; i++) {
            double mx = Double.NEGATIVE_INFINITY;
            boolean na = false;
            for (int s = 0; s < n; s++) {
                if (samplesForCooks[s]) {
                    if (Double.isNaN(cooks[i][s])) {
                        na = true;
                    } else {
                        mx = Math.max(mx, cooks[i][s]);
                    }
                }
            }
            out[i] = na ? Double.NaN : mx;
        }
        return out;
    }
}
