package org.deseq2.math;

import org.junit.Test;
import static org.junit.Assert.*;

/**
 * Unit tests for MathUtils.
 */
public class MathUtilsTest {

    private static final double EPSILON = 1e-10;

    @Test
    public void testLgamma() {
        // lgamma(1) = log(gamma(1)) = log(1) = 0
        assertEquals(0.0, MathUtils.lgamma(1.0), EPSILON);

        // lgamma(2) = log(gamma(2)) = log(1!) = 0
        assertEquals(0.0, MathUtils.lgamma(2.0), EPSILON);

        // lgamma(5) = log(gamma(5)) = log(4!) = log(24)
        assertEquals(Math.log(24), MathUtils.lgamma(5.0), EPSILON);
    }

    @Test
    public void testDigamma() {
        // Test that digamma is monotonically increasing
        assertTrue(MathUtils.digamma(2.0) > MathUtils.digamma(1.0));
        assertTrue(MathUtils.digamma(5.0) > MathUtils.digamma(2.0));
    }

    @Test
    public void testMedian() {
        // Odd number of elements
        double[] odd = {3, 1, 4, 1, 5};
        assertEquals(3.0, MathUtils.median(odd), EPSILON);

        // Even number of elements
        double[] even = {1, 2, 3, 4};
        assertEquals(2.5, MathUtils.median(even), EPSILON);

        // Single element
        double[] single = {42.0};
        assertEquals(42.0, MathUtils.median(single), EPSILON);
    }

    @Test
    public void testGeometricMean() {
        double[] values = {1.0, 2.0, 8.0};
        // Geometric mean = (1 * 2 * 8)^(1/3) = 16^(1/3) = 2^(4/3)
        assertEquals(Math.pow(2, 4.0/3.0), MathUtils.geometricMean(values), EPSILON);

        // With zeros
        double[] withZero = {0.0, 1.0, 4.0};
        assertEquals(2.0, MathUtils.geometricMean(withZero), EPSILON);
    }

    @Test
    public void testMad() {
        double[] values = {1, 2, 3, 4, 5};
        // Median = 3, deviations = {2, 1, 0, 1, 2}, MAD = 1
        assertEquals(1.0, MathUtils.mad(values), EPSILON);
    }

    @Test
    public void testTrimmedMean() {
        double[] values = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
        // Trim 10% from each end: remove 1 and 10, mean of 2-9 = 5.5
        assertEquals(5.5, MathUtils.trimmedMean(values, 0.1), EPSILON);

        // No trimming
        assertEquals(5.5, MathUtils.trimmedMean(values, 0.0), EPSILON);
    }

    @Test
    public void testIsFinite() {
        assertTrue(MathUtils.isFinite(1.0));
        assertTrue(MathUtils.isFinite(0.0));
        assertTrue(MathUtils.isFinite(-1.0));
        assertFalse(MathUtils.isFinite(Double.NaN));
        assertFalse(MathUtils.isFinite(Double.POSITIVE_INFINITY));
        assertFalse(MathUtils.isFinite(Double.NEGATIVE_INFINITY));
    }

    @Test
    public void testSafeDivide() {
        assertEquals(2.0, MathUtils.safeDivide(4.0, 2.0), EPSILON);
        assertEquals(0.0, MathUtils.safeDivide(4.0, 0.0), EPSILON);
        assertEquals(0.0, MathUtils.safeDivide(0.0, 0.0), EPSILON);
    }

    @Test(expected = IllegalArgumentException.class)
    public void testMedianEmptyArray() {
        MathUtils.median(new double[0]);
    }

    @Test(expected = IllegalArgumentException.class)
    public void testGeometricMeanEmptyArray() {
        MathUtils.geometricMean(new double[0]);
    }
}
