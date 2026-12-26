package org.deseq2.analysis;

import org.deseq2.data.*;
import org.apache.commons.math3.linear.RealMatrix;
import org.junit.Test;
import static org.junit.Assert.*;

import java.util.*;

/**
 * Edge case tests for DispersionMAP to validate numerical stability and robustness.
 */
public class DispersionMAPEdgeCasesTest {

    /**
     * Test dispersion estimation with very low counts (boundary case).
     * When all genes have zeros, size factor estimation should throw an exception.
     */
    @Test(expected = IllegalStateException.class)
    public void testVeryLowCounts() {
        // Gene with mostly zeros - this will cause size factor estimation to fail
        int[][] counts = {{0, 0, 1, 0, 0, 1, 0, 1}};
        List<String> geneNames = Arrays.asList("lowGene");
        List<String> sampleNames = Arrays.asList("s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8");

        ColData colData = new ColData(sampleNames);
        colData.addFactor("condition", Arrays.asList("A", "A", "A", "A", "B", "B", "B", "B"));

        CountMatrix countMatrix = new CountMatrix(counts, geneNames, sampleNames);
        DESeqDataSet dds = new DESeqDataSet(countMatrix, colData, "~condition");

        // Should throw IllegalArgumentException when every gene contains zeros
        SizeFactorEstimator.estimateSizeFactors(dds);
    }

    /**
     * Test dispersion prior variance estimation with edge case data.
     */
    @Test
    public void testDispersionPriorVarianceEdgeCases() {
        // Test with minimal valid dispersions
        double[] dispGeneEst = {0.01, 0.02, 0.015, 1e-8, 1e-8};  // Some very small
        double[] dispFit = {0.01, 0.01, 0.01, 0.01, 0.01};
        double minDisp = 1e-8;
        int numSamples = 8;
        int numCoef = 2;

        double dispPriorVar = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples, numCoef);

        // Should return a reasonable value
        assertFalse("Prior variance should not be NaN", Double.isNaN(dispPriorVar));
        assertFalse("Prior variance should not be Inf", Double.isInfinite(dispPriorVar));
        assertTrue("Prior variance should be positive", dispPriorVar > 0);
        assertTrue("Prior variance should have reasonable magnitude", dispPriorVar < 10.0);
    }

    /**
     * Test with equal degrees of freedom (m = p).
     */
    @Test
    public void testEqualDegreesOfFreedom() {
        // m = p case (no residual degrees of freedom)
        double[] dispGeneEst = {0.01, 0.02, 0.015};
        double[] dispFit = {0.01, 0.01, 0.01};
        double minDisp = 1e-8;
        int numSamples = 2;  // m = 2
        int numCoef = 2;     // p = 2

        double dispPriorVar = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples, numCoef);

        // Should handle m = p case (no trigamma correction)
        assertFalse("Prior variance should not be NaN", Double.isNaN(dispPriorVar));
        assertFalse("Prior variance should not be Inf", Double.isInfinite(dispPriorVar));
        assertTrue("Prior variance should be positive", dispPriorVar > 0);
    }

    /**
     * Test with low degrees of freedom (m - p <= 3).
     */
    @Test
    public void testLowDegreesOfFreedom() {
        double[] dispGeneEst = {0.01, 0.02, 0.015, 0.012, 0.018};
        double[] dispFit = {0.01, 0.01, 0.01, 0.01, 0.01};
        double minDisp = 1e-8;
        int numSamples = 4;  // m = 4
        int numCoef = 2;     // p = 2, df = 2 (low)

        double dispPriorVar = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples, numCoef);

        // Should handle low df case
        assertFalse("Prior variance should not be NaN", Double.isNaN(dispPriorVar));
        assertFalse("Prior variance should not be Inf", Double.isInfinite(dispPriorVar));
        assertTrue("Prior variance should be at least 0.25 (minimum)", dispPriorVar >= 0.25);
    }

    /**
     * Test MAD computation with very small variance.
     */
    @Test
    public void testMADWithSmallVariance() {
        // All dispersions very close together
        double[] dispGeneEst = new double[100];
        double[] dispFit = new double[100];
        for (int i = 0; i < 100; i++) {
            dispGeneEst[i] = 0.01 + Math.random() * 1e-6;  // Very small variance
            dispFit[i] = 0.01;
        }

        double minDisp = 1e-8;
        int numSamples = 10;
        int numCoef = 2;

        double dispPriorVar = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples, numCoef);

        // Should handle small variance without numerical issues
        assertFalse("Prior variance should not be NaN", Double.isNaN(dispPriorVar));
        assertFalse("Prior variance should not be Inf", Double.isInfinite(dispPriorVar));
        // With very small variance, should hit the minimum threshold
        assertTrue("Prior variance should be at least 0.25", dispPriorVar >= 0.25);
    }

    /**
     * Test dispersion estimation with high dispersion values.
     */
    @Test
    public void testHighDispersion() {
        double[] dispGeneEst = {10.0, 8.5, 12.3, 9.1};  // High dispersion
        double[] dispFit = {10.0, 10.0, 10.0, 10.0};
        double minDisp = 1e-8;
        int numSamples = 8;
        int numCoef = 2;

        double dispPriorVar = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples, numCoef);

        // Should handle high dispersions
        assertFalse("Prior variance should not be NaN", Double.isNaN(dispPriorVar));
        assertFalse("Prior variance should not be Inf", Double.isInfinite(dispPriorVar));
        assertTrue("Prior variance should be positive", dispPriorVar > 0);
    }

    /**
     * Test trigamma function edge cases.
     */
    @Test
    public void testTrigammaFunctionEdgeCases() {
        // Test that trigamma is being used correctly for different df values
        double[] dispGeneEst = {0.01, 0.02, 0.015, 0.012};
        double[] dispFit = {0.01, 0.01, 0.01, 0.01};
        double minDisp = 1e-8;

        // Test with df = 1 (m=4, p=2)
        int numSamples1 = 4;
        int numCoef1 = 2;
        double var1 = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples1, numCoef1);

        // Test with df = 3 (m=8, p=2)
        int numSamples2 = 8;
        int numCoef2 = 2;
        double var2 = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples2, numCoef2);

        // Test with df = 10 (m=22, p=2)
        int numSamples3 = 22;
        int numCoef3 = 2;
        double var3 = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples3, numCoef3);

        // All should be valid
        assertFalse("var1 should not be NaN", Double.isNaN(var1));
        assertFalse("var2 should not be NaN", Double.isNaN(var2));
        assertFalse("var3 should not be NaN", Double.isNaN(var3));

        // trigamma decreases with df, so higher df should generally give higher prior variance
        // (assuming raw variance is constant)
        // But all should be at least 0.25
        assertTrue("var1 >= 0.25", var1 >= 0.25);
        assertTrue("var2 >= 0.25", var2 >= 0.25);
        assertTrue("var3 >= 0.25", var3 >= 0.25);
    }

    /**
     * Test that all NaN dispersions are filtered correctly.
     */
    @Test
    public void testAllNaNDispersions() {
        double[] dispGeneEst = {Double.NaN, Double.NaN, Double.NaN};
        double[] dispFit = {0.01, 0.01, 0.01};
        double minDisp = 1e-8;
        int numSamples = 8;
        int numCoef = 2;

        double dispPriorVar = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples, numCoef);

        // Should return default value when no valid dispersions
        assertFalse("Prior variance should not be NaN", Double.isNaN(dispPriorVar));
        assertEquals("Should return minimum value", 0.25, dispPriorVar, 1e-10);
    }

    /**
     * Test numerical stability with very large and very small values mixed.
     */
    @Test
    public void testMixedScaleDispersions() {
        double[] dispGeneEst = {1e-6, 1e-3, 1e-1, 1e1, 1e-5, 1e-2};
        double[] dispFit = {1e-2, 1e-2, 1e-2, 1e-2, 1e-2, 1e-2};
        double minDisp = 1e-8;
        int numSamples = 10;
        int numCoef = 2;

        double dispPriorVar = DispersionMAP.estimateDispersionPriorVariance(
            dispGeneEst, dispFit, minDisp, numSamples, numCoef);

        // Should handle mixed scales without numerical overflow
        assertFalse("Prior variance should not be NaN", Double.isNaN(dispPriorVar));
        assertFalse("Prior variance should not be Inf", Double.isInfinite(dispPriorVar));
        assertTrue("Prior variance should be positive", dispPriorVar > 0);
        assertTrue("Prior variance should be reasonable", dispPriorVar < 100.0);
    }
}
