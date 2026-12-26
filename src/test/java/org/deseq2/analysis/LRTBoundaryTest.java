package org.deseq2.analysis;

import java.util.Arrays;
import java.util.TreeSet;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.deseq2.math.RSpecial;
import org.deseq2.math.X87Sum;
import org.junit.Test;
import static org.junit.Assert.*;

public class LRTBoundaryTest {
    @Test
    public void annotationStagesAreCharacterFactorLevels() {
        assertArrayEquals(new String[]{"107", "128", "145", "85"},
                FactorialLRT.sortedLevels(new TreeSet<>(Arrays.asList("85","107","128","145"))));
    }

    @Test
    public void likelihoodUsesRawIrlsButClampedOptimMu() {
        int[] y = {0, 3, 2};
        NegativeBinomialGLM.GLMResult fit = new NegativeBinomialGLM.GLMResult(2, 3);
        fit.muRaw = new double[]{.01, 3, 2};
        fit.mu = new double[]{.5, 3, 2};
        X87Sum raw = new X87Sum(), clipped = new X87Sum();
        for (int i = 0; i < y.length; i++) {
            raw.add(RSpecial.dnbinomMu(y[i], 10, fit.muRaw[i]));
            clipped.add(RSpecial.dnbinomMu(y[i], 10, fit.mu[i]));
        }
        assertEquals(Double.doubleToRawLongBits(raw.toDouble()),
                Double.doubleToRawLongBits(LRTTest.logLikelihood(y, fit, .1)));
        fit.betaLog2 = new double[2];
        assertEquals(Double.doubleToRawLongBits(clipped.sum()),
                Double.doubleToRawLongBits(LRTTest.logLikelihood(y, fit, .1)));
    }

    @Test
    public void negativeLikelihoodDifferenceIsNotClamped() {
        NegativeBinomialGLM.GLMResult full = new NegativeBinomialGLM.GLMResult(2, 3);
        full.deviance = 1;
        full.mu = new double[]{.5,.5,.5};
        full.muRaw = full.mu.clone();
        LRTTest.LRTResult r = LRTTest.performLRT(full, new int[]{10,10,10},
                new double[]{1,1,1}, .1, new Array2DRowRealMatrix(new double[][]{{1},{1},{1}}),
                new double[]{1e-6}, 1);
        assertTrue(r.stat < 0);
        assertEquals(2.0 * (r.logLikeFull - r.logLikeReduced), r.stat, 0.0);
        assertEquals(1.0, r.pvalue, 0.0);
    }
}
