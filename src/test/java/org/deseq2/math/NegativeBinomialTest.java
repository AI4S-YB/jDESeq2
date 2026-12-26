package org.deseq2.math;

import org.junit.Test;
import static org.junit.Assert.*;

/**
 * Unit tests for NegativeBinomial.
 */
public class NegativeBinomialTest {

    private static final double EPSILON = 1e-6;

    @Test
    public void testLogLikelihood() {
        // Test case: y=10, mu=10, alpha=0.1
        int y = 10;
        double mu = 10.0;
        double alpha = 0.1;

        double ll = NegativeBinomial.logLikelihood(y, mu, alpha);

        // Log-likelihood should be finite
        assertTrue(MathUtils.isFinite(ll));

        // Should be negative (log of probability < 1)
        assertTrue(ll < 0);
    }

    @Test
    public void testLogLikelihoodVector() {
        int[] counts = {5, 10, 15, 20};
        double[] mu = {6.0, 11.0, 14.0, 19.0};
        double alpha = 0.1;

        double ll = NegativeBinomial.logLikelihood(counts, mu, alpha);

        // Should equal sum of individual log-likelihoods
        double expected = 0.0;
        for (int i = 0; i < counts.length; i++) {
            expected += NegativeBinomial.logLikelihood(counts[i], mu[i], alpha);
        }

        assertEquals(expected, ll, EPSILON);
    }

    @Test
    public void testVariance() {
        double mu = 10.0;
        double alpha = 0.1;

        double var = NegativeBinomial.variance(mu, alpha);

        // Variance = mu + alpha * mu^2 = 10 + 0.1 * 100 = 20
        assertEquals(20.0, var, EPSILON);
    }

    @Test
    public void testAlphaSizeConversion() {
        double alpha = 0.1;
        double size = NegativeBinomial.alphaToSize(alpha);

        assertEquals(10.0, size, EPSILON);

        double alphaBack = NegativeBinomial.sizeToAlpha(size);
        assertEquals(alpha, alphaBack, EPSILON);
    }

    @Test
    public void testDerivativesFinite() {
        int y = 10;
        double mu = 10.0;
        double alpha = 0.1;

        double dMu = NegativeBinomial.dLogLikelihoodDMu(y, mu, alpha);
        double dAlpha = NegativeBinomial.dLogLikelihoodDAlpha(y, mu, alpha);

        assertTrue(MathUtils.isFinite(dMu));
        assertTrue(MathUtils.isFinite(dAlpha));
    }

    @Test(expected = IllegalArgumentException.class)
    public void testNegativeAlpha() {
        NegativeBinomial.logLikelihood(10, 10.0, -0.1);
    }

    @Test(expected = IllegalArgumentException.class)
    public void testNegativeMu() {
        NegativeBinomial.logLikelihood(10, -10.0, 0.1);
    }
}
