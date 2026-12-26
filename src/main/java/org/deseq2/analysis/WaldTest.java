package org.deseq2.analysis;


/**
 * Wald test for differential expression analysis.
 *
 * The Wald test assesses whether a coefficient is significantly different from zero:
 * - H0: beta = 0
 * - H1: beta != 0
 *
 * Test statistic: W = beta / SE(beta)
 * Under H0, W ~ N(0,1) asymptotically
 */
public class WaldTest {


    /**
     * Computes Wald statistics for all coefficients.
     *
     * @param beta coefficient estimates
     * @param betaSE standard errors
     * @return Wald statistics (beta / betaSE)
     */
    public static double[] computeWaldStatistics(double[] beta, double[] betaSE) {
        int n = beta.length;
        double[] waldStats = new double[n];

        for (int i = 0; i < n; i++) {
            if (betaSE[i] > 0 && Double.isFinite(betaSE[i])) {
                waldStats[i] = beta[i] / betaSE[i];
            } else {
                waldStats[i] = Double.NaN;
            }
        }

        return waldStats;
    }

    /**
     * Computes two-sided p-values from Wald statistics using standard normal distribution.
     *
     * P-value = 2 * P(|Z| > |waldStat|) where Z ~ N(0,1)
     *
     * @param waldStatistics Wald test statistics
     * @return two-sided p-values
     */
    public static double[] computePValues(double[] waldStatistics) {
        int n = waldStatistics.length;
        double[] pValues = new double[n];

            for (int i = 0; i < n; i++) {
                // Two-sided p-value: 2 * P(Z > |waldStat|) exactly as R:
                // 2 * pnorm(abs(stat), lower.tail = FALSE)
                pValues[i] = twoSidedNormalP(waldStatistics[i]);
            }

        return pValues;
    }

    /**
     * Two-sided normal p-value for a single statistic (R:
     * 2*pnorm(abs(stat), lower.tail=FALSE)). Exposed for the contrast path
     * in results(), which builds its statistic outside performWaldTest.
     */
    public static double twoSidedNormalP(double stat) {
        // R nbinomWaldTest: 2 * pnorm(abs(WaldStatistic), lower.tail = FALSE);
        // RSpecial.pnormUpper is the bit-exact port of R's pnorm (6.25M-value
        // oracle), commons-math's normal CDF is not.
        return 2.0 * org.deseq2.math.RSpecial.pnormUpper(Math.abs(stat));
    }

    /**
     * Performs Wald test and returns both statistics and p-values.
     *
     * @param beta coefficient estimates
     * @param betaSE standard errors
     * @return array of [waldStatistics, pValues]
     */
    public static double[][] performWaldTest(double[] beta, double[] betaSE) {
        double[] waldStats = computeWaldStatistics(beta, betaSE);
        double[] pValues = computePValues(waldStats);
        return new double[][]{waldStats, pValues};
    }

    /**
     * Applies Benjamini-Hochberg FDR correction to p-values.
     *
     * @param pValues original p-values
     * @return FDR-adjusted p-values (padj)
     */
    public static double[] adjustPValuesBH(double[] pValues) {
        int n = pValues.length;
        double[] padj = new double[n];

        // Create index array for sorting
        Integer[] indices = new Integer[n];
        for (int i = 0; i < n; i++) {
            indices[i] = i;
        }

        // Sort indices by p-values (ascending, NaN last)
        java.util.Arrays.sort(indices, (i1, i2) -> {
            double p1 = pValues[i1];
            double p2 = pValues[i2];
            if (Double.isNaN(p1) && Double.isNaN(p2)) return 0;
            if (Double.isNaN(p1)) return 1;
            if (Double.isNaN(p2)) return -1;
            return Double.compare(p1, p2);
        });

        // Count non-NaN p-values
        int m = 0;
        for (double p : pValues) {
            if (!Double.isNaN(p)) m++;
        }

        // Benjamini-Hochberg procedure
        // padj[i] = min(p[i] * m / rank[i], 1)
        // Apply cumulative minimum from highest to lowest p-value
        double[] sortedPadj = new double[n];
        double cumMin = Double.MAX_VALUE;

        for (int i = m - 1; i >= 0; i--) {
            int idx = indices[i];
            double p = pValues[idx];

            // BH adjustment: p * m / (i+1)
            double adjusted = p * m / (i + 1);
            adjusted = Math.min(adjusted, 1.0);

            // Cumulative minimum (enforce monotonicity)
            cumMin = Math.min(cumMin, adjusted);
            sortedPadj[i] = cumMin;
        }

        // Map back to original order
        for (int i = 0; i < m; i++) {
            padj[indices[i]] = sortedPadj[i];
        }

        // Set NaN for originally NaN p-values
        for (int i = m; i < n; i++) {
            padj[indices[i]] = Double.NaN;
        }

        return padj;
    }
}
