package org.deseq2.analysis;

import java.util.Arrays;
import java.util.Collections;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.analysis.NegativeBinomialGLM.GLMResult;
import org.deseq2.analysis.WaldHypothesis.Alternative;
import org.junit.Test;

import static org.deseq2.analysis.WaldHypothesis.Alternative.*;
import static org.deseq2.analysis.WaldHypothesis.DEFAULT;
import static org.junit.Assert.*;

/** Fixed fits, not another end-to-end corpus. Reference: WSL R 4.1.2, DESeq2 1.34.0. */
public class WaldHypothesisTest {
    private static final double NA = Double.longBitsToDouble(0x7ff00000000007a2L);
    private static final double QUIET_NA = Double.longBitsToDouble(0x7ff80000000007a2L);
    private static final RealMatrix X = new Array2DRowRealMatrix(new double[][]{
            {1,0,0}, {1,0,0}, {1,0,0}, {1,1,0}, {1,1,0}, {1,1,0}, {1,0,1}, {1,0,1}, {1,0,1}});
    private static final double[] SF = {1,1,1,1,1,1,1,1,1};
    private static final int[] FULL = {1,2,3,4,5,6,7,8,9};
    private static final int[] ONLY_A = {2,4,3,0,0,0,0,0,0};
    private static final int[] ZERO = new int[9];
    private static final double[] WEIGHTED = {.25, -1, .75};
    private static final double[] B_VS_C = {0, 1, -1};

    private static void bits(String label, double expected, double actual) {
        assertEquals(label, Double.doubleToRawLongBits(expected), Double.doubleToRawLongBits(actual));
    }

    // R results() on ~group (AAA BBB CCC), dispersions=.125, betaPriorVar=c(1e6,4,8),
    // with the three stored log2 coefficients fixed as below. getContrast re-evaluates
    // the covariance with maxit=0 and minmu=.5; there is no cached covariance here.
    private static GLMResult storedFit() {
        GLMResult fit = new GLMResult(3, 9);
        fit.betaLog2 = new double[]{1.25, -3.5, .75};
        fit.priorPrecision = new double[]{1e-6, .25, .125};
        fit.dispersion = .125;
        return fit;
    }

    private static DESeqResults results(GLMResult fit, double[] contrast, WaldHypothesis h, int[]... rows) {
        GLMResult[] fits = new GLMResult[rows.length];
        Arrays.fill(fits, fit);
        return DESeqResults.fromGLMResults(Collections.nCopies(rows.length, "gene"), fits, rows, SF, 1, X,
                contrast, new double[rows.length][9], h);
    }

    @Test public void rejectsInvalidThresholdsAlternativesAndDfShapes() {
        for (double t : new double[]{-1, Double.NaN, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY}) {
            assertThrows(IllegalArgumentException.class, () -> new WaldHypothesis(t, greater, false));
        }
        assertThrows(IllegalArgumentException.class, () -> new WaldHypothesis(0, null, false));
        assertThrows(IllegalArgumentException.class, () -> new WaldHypothesis(0, lessAbs, true));
        assertThrows(IllegalArgumentException.class, () -> new WaldHypothesis(0, greaterAbs, false, 3));
        assertThrows(IllegalArgumentException.class, () -> new WaldHypothesis(0, greaterAbs, true, (double[]) null));
        // Length must match the input, not just the two fitted rows.
        WaldHypothesis wrong = new WaldHypothesis(0, greaterAbs, true, 3, 5);
        assertThrows(IllegalArgumentException.class, () -> results(storedFit(), WEIGHTED, wrong, FULL, ZERO, FULL));
    }

    @Test public void rejectsInvalidNumericContrastsAndMissingCovariance() {
        for (double[] c : new double[][]{{}, {1,0}, {0,1,0,0}, {-0.0,0,0}, {0,1,Double.NaN},
                {NA,1,-1}, {0,Double.POSITIVE_INFINITY,-1}, {1,0,Double.NEGATIVE_INFINITY}}) {
            assertThrows(Arrays.toString(c), IllegalArgumentException.class, () -> results(storedFit(), c, DEFAULT, FULL));
        }
        assertThrows(IllegalArgumentException.class, () -> results(new GLMResult(3, 9), WEIGHTED, DEFAULT, FULL));
    }

    private static void wald(WaldHypothesis h, double lfc, double se, double expectedStat, double expectedP) {
        double[] stat = {Double.NaN}, p = {Double.NaN};
        h.test(0, 6, lfc, se, false, stat, p);
        bits("stat at LFC=" + lfc, expectedStat, stat[0]);
        bits("p at LFC=" + lfc, expectedP, p[0]);
    }

    @Test public void signedZeroAndUnclippedTailsAtTheThreshold() {
        // R pmax/pmin retain the first argument on ties. A clipped stat need not imply p=.5.
        wald(DEFAULT, -0.0, .5, -0.0, 1);
        wald(new WaldHypothesis(0, greater, false), -0.0, .5, -0.0, .5);
        wald(new WaldHypothesis(0, less, false), -0.0, .5, 0, .5);
        WaldHypothesis abs = new WaldHypothesis(1, greaterAbs, false);
        wald(abs, -0.0, .5, 0, 1);
        wald(abs, -.25, .5, -0.0, 1);
        wald(abs, -1, .5, -0.0, 1);
        wald(abs, -2, .5, -2, 0x1.74bcf82c9d861p-5);
        wald(new WaldHypothesis(1, greater, false), .25, .5, 0, 0x1.ddcb724ed3702p-1);
        wald(new WaldHypothesis(1, less, true, 3.5), -2, .5, -2, 0x1.0254e9e9d59e7p-4);
        wald(new WaldHypothesis(1, less, true, 3.5), -.25, .5, 0, 0x1.c83d113a4b8a7p-1);
        wald(new WaldHypothesis(1, lessAbs, false), -2, .5, 0, 0x1.f45a183e9b13dp-1);
        wald(new WaldHypothesis(1, lessAbs, true, 3.5), -.25, .5, 1.5, 0x1.be17762da3acap-4);
    }

    @Test public void missingEstimateAndSeRetainDistinctRPayloads() {
        wald(new WaldHypothesis(1, greater, true), 1.5, QUIET_NA, QUIET_NA, NA);
        wald(new WaldHypothesis(1, greaterAbs, false), 1.5, QUIET_NA, QUIET_NA, QUIET_NA);
        for (Alternative alt : Alternative.values()) {
            WaldHypothesis h = new WaldHypothesis(1, alt, false);
            double expectedP = alt == greaterAbs ? QUIET_NA : NA;
            wald(h, 1.5, NA, QUIET_NA, expectedP);
            DESeqResults r = results(storedFit(), B_VS_C, h, FULL, ONLY_A, ZERO);
            bits(alt + " zero-row stat", QUIET_NA, r.getWaldStatistic()[2]);
            bits(alt + " zero-row p", expectedP, r.getPvalue()[2]);
            bits(alt + " filtered padj", NA, r.getPadj()[2]);
        }
    }

    @Test public void scalarAndPerGeneDfUseTheOriginalRowNumbers() {
        GLMResult fit = new GLMResult(3, 9);
        fit.betaLog2 = new double[]{0, 1, 0};
        fit.betaSELog2 = new double[]{0, .5, 0};
        DESeqResults scalar = results(fit, null, new WaldHypothesis(0, greaterAbs, true, 3.5), FULL, FULL);
        bits("scalar df recycled", 0x1.0254e9e9d59e7p-3, scalar.getPvalue()[1]);

        // nbinomWaldTest uses ifelse(df > 0, df, NA), then 2 * pt(abs(stat), df, lower.tail=FALSE).
        double[] df = {6, 17, 3.5, 0, -1, Double.POSITIVE_INFINITY, Double.NaN, NA};
        WaldHypothesis h = new WaldHypothesis(0, greaterAbs, true, df);
        df[2] = 99; // the hypothesis owns its copy
        DESeqResults r = results(fit, null, h, FULL, ZERO, FULL, FULL, FULL, FULL, FULL, FULL);
        double[] p = {0x1.7a9403151860fp-4, NA, 0x1.0254e9e9d59e7p-3, QUIET_NA, QUIET_NA,
                0x1.74bcf82c9d861p-5, QUIET_NA, QUIET_NA};
        for (int i = 0; i < p.length; i++) {
            bits("stat row " + i, i == 1 ? NA : 2, r.getWaldStatistic()[i]);
            bits("p row " + i, p[i], r.getPvalue()[i]);
            bits("BH row " + i, Double.isNaN(p[i]) ? p[i] : 0x1.0254e9e9d59e7p-3, r.getPadj()[i]);
        }
        wald(new WaldHypothesis(1, greater, true, 0), 2, .5, 2, NA);
    }

    @Test public void arbitraryContrastUsesTheFullNaturalLogCovariance() {
        GLMResult fit = new GLMResult(3, 9);
        fit.beta = new double[]{1.25, 2, -.5};
        fit.betaCovariance = new double[][]{{.25,-.0625,.03125}, {-.0625,.5,.125}, {.03125,.125,.25}};
        // R: log2(exp(1)) * c(t(v) %*% beta, sqrt(t(v) %*% Sigma %*% v)); df = 9 - 3.
        DESeqResults r = results(fit, WEIGHTED, new WaldHypothesis(0, greaterAbs, true), FULL);
        bits("lfc", -0x1.7cdf1a054df16p+1, r.getLog2FoldChange()[0]);
        bits("se", 0x1.0832c9cb7490ep+0, r.getLfcSE()[0]);
        bits("stat", -0x1.710d76c512e3bp+1, r.getWaldStatistic()[0]);
        bits("residual df", 0x1.c9c3f5f001601p-6, r.getPvalue()[0]);
    }

    @Test public void storedContrastIsReestimatedBeforeThresholdAndCooksFiltering() {
        double cutoff = 0x1.38f1fa2e57e6p+3; // R qf(.99, 3, 6)
        double[][] cooks = new double[2][9];
        cooks[0][0] = cutoff;
        cooks[1][0] = Math.nextUp(cutoff); // no two-level exemption, even with eight larger counts
        DESeqResults r = DESeqResults.fromGLMResults(Arrays.asList("at", "above"),
                new GLMResult[]{storedFit(), storedFit()}, new int[][]{FULL, FULL}, SF, 1, X, WEIGHTED,
                cooks, new WaldHypothesis(1, greater, true));
        for (int i = 0; i < 2; i++) {
            bits("weighted lfc", 4.375, r.getLog2FoldChange()[i]);
            bits("getContrast se", 0x1.e99d564aec1d5p-1, r.getLfcSE()[i]);
            bits("thresholded stat", 0x1.c3c0510795a93p+1, r.getWaldStatistic()[i]);
            bits("Cook p", i == 0 ? 0x1.959b2c43857e2p-8 : NA, r.getPvalue()[i]);
            bits("Cook padj", i == 0 ? 0x1.959b2c43857e2p-8 : NA, r.getPadj()[i]);
        }
    }

    @Test public void contrastZeroKeepsSeAndPrecedesThresholdButNotGlobalZero() {
        GLMResult fit = storedFit();
        DESeqResults r = results(fit, B_VS_C, DEFAULT, FULL, ONLY_A, ZERO);
        bits("ordinary lfc", -4.25, r.getLog2FoldChange()[0]);
        bits("ordinary BH", 0x1.5da5a5087fcbcp-14, r.getPadj()[0]);
        bits("contrast-zero lfc", 0, r.getLog2FoldChange()[1]);
        bits("contrast-zero se", 0x1.097f848c8b99bp+0, r.getLfcSE()[1]);
        bits("contrast-zero stat", 0, r.getWaldStatistic()[1]);
        bits("contrast-zero p", 1, r.getPvalue()[1]);
        bits("contrast-zero with missing df", 1,
                results(fit, B_VS_C, new WaldHypothesis(0, greaterAbs, true, 0), ONLY_A).getPvalue()[0]);
        for (double[] column : new double[][]{r.getLog2FoldChange(), r.getLfcSE(), r.getWaldStatistic(),
                r.getPvalue(), r.getPadj()}) bits("global zero", NA, column[2]);

        r = results(fit, B_VS_C, new WaldHypothesis(1, lessAbs, false), FULL, ONLY_A, ZERO);
        bits("retested stat", 0x1.edaef0283575ep-1, r.getWaldStatistic()[1]);
        bits("retested p", 0x1.56f8ac16cd88ep-3, r.getPvalue()[1]);
        bits("retested BH", 0x1.56f8ac16cd88ep-2, r.getPadj()[1]);
    }

    @Test public void contrastAllZeroNumericUsesBinarySupportOnlyForMixedSigns() {
        // DESeq2 uses X %*% (contrast != 0), not X %*% contrast or any(nonzero column).
        RealMatrix x = new Array2DRowRealMatrix(new double[][]{{1,1,-1}, {1,1,1}, {1,0,0}});
        NumericContrast mixed = new NumericContrast(x, B_VS_C);
        assertTrue(mixed.allZero(new int[]{1,0,0}));
        assertFalse(mixed.allZero(new int[]{0,1,0}));
        assertTrue(new NumericContrast(x, new double[]{0,1,-2}).allZero(new int[]{1,0,0}));
        bits("nonnegative", -2, results(storedFit(), new double[]{0,1,2}, DEFAULT, ONLY_A).getLog2FoldChange()[0]);
        bits("nonpositive", 2, results(storedFit(), new double[]{0,-1,-2}, DEFAULT, ONLY_A).getLog2FoldChange()[0]);
    }
}
