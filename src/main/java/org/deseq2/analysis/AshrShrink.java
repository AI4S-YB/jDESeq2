package org.deseq2.analysis;

import org.deseq2.math.GlibcLog2;
import org.deseq2.math.GlibcPow;
import org.deseq2.math.MixSqp;
import org.deseq2.math.RMath;
import org.deseq2.math.RPnorm;
import org.deseq2.math.X87Sum;

/**
 * DESeq2 1.34.0 lfcShrink(type="ashr"): ashr 2.2.63 normal mixture,
 * method="shrink", zero mode, uniform prior, no point mass. The SQP fit
 * uses only informative observations; the posterior includes every input row.
 */
public final class AshrShrink {
    private AshrShrink() { }

    public static class AshResult {
        public double[] posteriorMean;
        public double[] posteriorSD;
    }

    private static boolean excluded(double beta, double se) {
        return se == 0 || se == Double.POSITIVE_INFINITY || Double.isNaN(beta) || Double.isNaN(se);
    }

    /** autoselect.mixsd with gridmult = sqrt(2), including descending R ':' ranges. */
    static double[] autoselectGrid(double[] bh, double[] se) {
        if (bh.length != se.length) throw new IllegalArgumentException("Mismatched effect and SE lengths");
        double min = Double.POSITIVE_INFINITY;
        double maxExcess = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < bh.length; i++) {
            if (excluded(bh[i], se[i])) continue;
            if (!Double.isFinite(bh[i]) || se[i] < 0) throw new IllegalArgumentException("Invalid effect or standard error");
            min = Math.min(min, se[i]);
            maxExcess = Math.max(maxExcess, bh[i] * bh[i] - se[i] * se[i]);
        }
        double low = min / 10;
        double high = maxExcess <= 0 ? 8 * low : 2 * Math.sqrt(maxExcess);
        double mult = Math.sqrt(2);
        double steps = Math.ceil(GlibcLog2.log2(high / low) / GlibcLog2.log2(mult));
        if (!Double.isFinite(steps)) throw new IllegalArgumentException("No usable ashr scale grid");
        int start = -(int) steps;
        double[] grid = new double[Math.abs(start) + 1];
        for (int k = 0; k < grid.length; k++) {
            grid[k] = GlibcPow.pow(mult, start + (start > 0 ? -k : k)) * high;
        }
        return grid;
    }

    private static double logDensity(double beta, double se, double scale) {
        double sd = Math.sqrt(se * se + scale * scale);
        return RPnorm.dnorm4(beta / sd, 0, 1, true) - RMath.glog(sd);
    }

    // estimate_mixprop uses max-scaled likelihoods. Columns that underflow
    // everywhere have zero mass and do not enter the active-set problem.
    static double[][] likelihood(double[] bh, double[] se, double[] grid) {
        int n = 0;
        for (int i = 0; i < bh.length; i++) if (!excluded(bh[i], se[i])) n++;
        double[][] matrix = new double[n][grid.length];
        int row = 0;
        for (int i = 0; i < bh.length; i++) {
            if (excluded(bh[i], se[i])) continue;
            double[] l = matrix[row++];
            double max = Double.NEGATIVE_INFINITY;
            for (int k = 0; k < grid.length; k++) {
                l[k] = logDensity(bh[i], se[i], grid[k]);
                max = Math.max(max, l[k]);
            }
            for (int k = 0; k < grid.length; k++) l[k] = RMath.gexp(l[k] - max);
        }
        return matrix;
    }

    static double[] fitWeights(double[][] matrix) {
        int m = matrix[0].length;
        boolean[] keep = new boolean[m];
        for (double[] row : matrix) {
            for (int k = 0; k < m; k++) keep[k] |= row[k] > 0;
        }
        int count = 0;
        for (boolean active : keep) if (active) count++;
        double[][] input = matrix;
        if (count != m) {
            input = new double[matrix.length][count];
            for (int i = 0; i < matrix.length; i++) {
                int j = 0;
                for (int k = 0; k < m; k++) if (keep[k]) input[i][j++] = matrix[i][k];
            }
        }
        double[] x = MixSqp.fit(input);
        double[] pi = new double[m];
        // Both mixsqp() and the ashr mixSQP wrapper normalize the solution.
        double total = X87Sum.sum(x);
        int j = 0;
        for (int k = 0; k < m; k++) if (keep[k]) pi[k] = Math.max(0, x[j++] / total);
        return pi;
    }

    public static AshResult shrink(double[] betahat, double[] sebetahat) {
        double[] grid = autoselectGrid(betahat, sebetahat);
        double[] weights = fitWeights(likelihood(betahat, sebetahat, grid));
        return posterior(betahat, sebetahat, grid, weights);
    }

    static AshResult posterior(double[] bh, double[] se, double[] grid, double[] weights) {
        // prune.default uses a strict cutoff, then renormalizes *again*.
        X87Sum kept = new X87Sum();
        int m = 0;
        for (double weight : weights) {
            if (weight > 1e-10) {
                kept.add(weight);
                m++;
            }
        }
        double total = kept.sum();
        double[] scale = new double[m], logPi = new double[m];
        X87Sum priorVariance = new X87Sum();
        for (int k = 0, j = 0; k < grid.length; k++) {
            if (weights[k] <= 1e-10) continue;
            double pi = weights[k] / total;
            scale[j] = grid[k];
            logPi[j++] = RMath.glog(pi);
            priorVariance.add(pi * (grid[k] * grid[k]));
        }
        double priorSd = Math.sqrt(priorVariance.sum());
        AshResult result = new AshResult();
        result.posteriorMean = new double[bh.length];
        result.posteriorSD = new double[bh.length];
        double[] p = new double[m];
        for (int i = 0; i < bh.length; i++) {
            if (excluded(bh[i], se[i])) {
                result.posteriorSD[i] = priorSd;
                continue;
            }
            double max = Double.NEGATIVE_INFINITY;
            for (int j = 0; j < m; j++) {
                p[j] = logDensity(bh[i], se[i], scale[j]) + logPi[j];
                max = Math.max(max, p[j]);
            }
            for (int j = 0; j < m; j++) p[j] = RMath.gexp(p[j] - max);
            double sum = X87Sum.sum(p);
            double s = se[i] * se[i];
            X87Sum mean = new X87Sum(), second = new X87Sum();
            for (int j = 0; j < m; j++) {
                double t = scale[j] * scale[j];
                double mu = (s * 0.0 + bh[i] * t) / (s + t);
                // comp_postmean2 squares the rounded component SD, not its variance.
                double sd = Math.sqrt(s * t / (s + t));
                double probability = p[j] / sum;
                mean.add(probability * mu);
                second.add(probability * (sd * sd + mu * mu));
            }
            double pm = mean.sum();
            result.posteriorMean[i] = pm;
            result.posteriorSD[i] = Math.sqrt(Math.max(0, Math.max(0, second.sum()) - pm * pm));
        }
        return result;
    }
}
