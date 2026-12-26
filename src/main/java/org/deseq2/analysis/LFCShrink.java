package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;

import org.deseq2.math.RDpq;
import org.deseq2.math.RPnorm;
import org.deseq2.math.X87Sum;

import java.util.Arrays;

/**
 * lfcShrink(type="normal") — the Love et al (2014) Normal-prior shrinkage
 * (DESeq2 core.R estimateBetaPriorVar + nbinomWaldTest(betaPrior=TRUE)).
 *
 * Flow:
 *  1. betaPriorVar per coefficient: weighted upper quantile of the MLE LFCs
 *     (weights = 1/varlogk, varlogk = 1/baseMean + dispFit), via
 *     matchWeightedUpperQuantileForVariance -> Hmisc::wtd.quantile(|x|, .95);
 *     the Intercept prior is widened to 1e6.
 *  2. The coef path refits the standard two-column design with the normal
 *     prior. Return the treatment coefficient and its sandwich SE.
 *  3. The optional statShrink and pvalueShrink columns are diagnostics only;
 *     the original Wald statistic and p-values in results() are unchanged.
 */
public final class LFCShrink {

    private LFCShrink() {
    }

    /** Hmisc::wtd.quantile(x, w, prob, normwt=TRUE), type="quantile". */
    public static double wtdQuantile(double[] xUnsorted, double[] weights, double prob) {
        if (!(prob >= 0 && prob <= 1)) throw new IllegalArgumentException("Probability must be between 0 and 1");
        if (xUnsorted.length != weights.length) throw new IllegalArgumentException("Weights must match the observations");
        Integer[] order = new Integer[weights.length];
        int n = 0;
        X87Sum sum = new X87Sum();
        for (int i = 0; i < weights.length; i++) {
            if (weights[i] != 0 && !Double.isNaN(weights[i] + xUnsorted[i])) {
                order[n++] = i;
                sum.add(weights[i]);
            }
        }
        if (n == 0) throw new IllegalArgumentException("No non-missing observations with nonzero weight");
        double weightTotal = sum.sum();
        Arrays.sort(order, 0, n, (a, b) -> Double.compare(xUnsorted[a], xUnsorted[b]));
        double[] xs = new double[n];
        double[] cum = new double[n];
        int m = 0;
        X87Sum running = new X87Sum();
        for (int i = 0; i < n;) {
            double xv = xUnsorted[order[i]];
            X87Sum group = new X87Sum();
            do {
                group.add(weights[order[i]] * n / weightTotal);
                i++;
            } while (i < n && xUnsorted[order[i]] == xv);
            xs[m] = xv;
            running.add(group.sum());
            cum[m++] = running.toDouble();
        }
        if (m != n) {
            // Hmisc.wtd.table uses tapply on duplicates, then as.numeric(names()).
            xs = Arrays.copyOf(xs, m);
            cum = Arrays.copyOf(cum, m);
            for (int i = 0; i < m; i++) xs[i] = Double.parseDouble(RWriteTable.formatValue(xs[i]));
        }
        double total = running.sum();
        double pos = 1.0 + (total - 1.0) * prob;
        int low = (int) StrictMath.floor(pos);
        if (low < 1) {
            low = 1;
        }
        double high = Math.min(low + 1, total);
        double frac = pos - StrictMath.floor(pos);
        double qLow = stepInterp(cum, xs, low);
        double qHigh = stepInterp(cum, xs, high);
        return (1 - frac) * qLow + frac * qHigh;
    }

    /** approx(cum, x, xout=pos, method="constant", f=1, rule=2). */
    private static double stepInterp(double[] cum, double[] x, double pos) {
        if (pos <= cum[0]) {
            return x[0];
        }
        if (pos >= cum[cum.length - 1]) {
            return x[x.length - 1];
        }
        int idx = 0;
        while (idx < cum.length && cum[idx] < pos) {
            idx++;
        }
        // pos in (cum[idx-1], cum[idx]] -> f=1 returns the value to the right
        return x[idx];
    }

    /** matchWeightedUpperQuantileForVariance(x, w, 0.05) = (q/1.96)^2. */
    public static double weightedPriorVariance(double[] x, double[] weights) {
        double q = wtdQuantile(abs(x), weights, 0.95);
        double sdEst = q / RPnorm.qnorm5(1 - 0.05 / 2.0, 0, 1, true, false);
        return sdEst * sdEst;
    }

    private static double[] abs(double[] v) {
        double[] out = new double[v.length];
        for (int i = 0; i < v.length; i++) {
            out[i] = Math.abs(v[i]);
        }
        return out;
    }

    public static class ShrinkResult {
        public double lfc;
        public double lfcSE;
        public double stat;
        public double pvalue;
    }

    /**
     * Normal-prior shrinkage (lfcShrink type="normal" with coef):
     * modelMatrixType="standard" — the SAME design matrix as the Wald fit,
     * refit with the Normal-prior ridge lambda_nat = 1/(priorVar * ln2^2)
     * (intercept widened to 1e6). SE = sqrt(c' Sigma c) from fitBeta's
     * sandwich covariance (c = e_treatment).
     *
     * @param glmMle       the MLE (unshrunken) fit, final dispersion
     * @param counts       raw counts (resultsCounts)
     * @param sizeFactors  size factors
     * @param alpha        final dispersion for this gene
     * @param designMatrix the standard (full-rank) model matrix
     * @param betaPriorVar prior variance on the log2-scale LFC
     */
    public static ShrinkResult shrinkNormal(NegativeBinomialGLM.GLMResult glmMle,
                                            int[] counts,
                                            double[] sizeFactors,
                                            double alpha,
                                            RealMatrix designMatrix,
                                            double betaPriorVar) {
        ShrinkResult r = new ShrinkResult();
        boolean nonzero = false;
        for (int count : counts) nonzero |= count != 0;
        if (!nonzero) {
            // buildDataFrameWithNARows restores all-zero rows after the refit.
            r.lfc = r.lfcSE = r.stat = r.pvalue = RDpq.NA_REAL;
            return r;
        }
        // betaPriorVar is LOG2-scale; pass lambda = 1/priorVar on the log2
        // scale — fitGLM performs the D6 conversion internally (a manual
        // conversion here would double the ridge).
        int p = designMatrix.getColumnDimension();
        double[] ridge = new double[p];
        ridge[0] = 1.0 / 1e6;
        for (int j = 1; j < p; j++) {
            ridge[j] = 1.0 / betaPriorVar;
        }
        double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(
                counts, sizeFactors, designMatrix);
        NegativeBinomialGLM.GLMResult fit = NegativeBinomialGLM.fitGLM(
                counts, designMatrix, sizeFactors, alpha, betaInit, ridge);

        final double LOG2_E = 1.0 / StrictMath.log(2.0);
        r.lfc = fit.betaLog2 == null ? fit.beta[1] * LOG2_E : fit.betaLog2[1];
        double seLn = Double.NaN;
        if (fit.betaCovariance != null) {
            seLn = StrictMath.sqrt(Math.max(0.0, fit.betaCovariance[1][1]));
        }
        r.lfcSE = fit.betaSELog2 == null ? seLn * LOG2_E : fit.betaSELog2[1];
        r.stat = r.lfc / r.lfcSE;
        r.pvalue = WaldTest.twoSidedNormalP(r.stat);
        return r;
    }

}
