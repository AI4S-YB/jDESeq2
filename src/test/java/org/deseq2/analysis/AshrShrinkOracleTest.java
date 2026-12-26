package org.deseq2.analysis;

import org.junit.Test;
import static org.junit.Assert.assertEquals;

/** Raw R 4.1.2 / ashr 2.2.63 / mixsqp 0.3.54 goldens from verify/oracle/ashr_bits_oracle.R. */
public class AshrShrinkOracleTest {
    private static void assertBits(double[] actual, long... expected) {
        assertEquals(expected.length, actual.length);
        for (int i = 0; i < actual.length; i++) {
            assertEquals("R index " + (i + 1), expected[i], Double.doubleToRawLongBits(actual[i]));
        }
    }

    @Test
    public void excludedRowsReceiveTheFittedPriorInOriginalOrder() {
        // MISS: NA beta, zero SE, +Inf SE, NaN beta and NA SE are omitted only from fitting.
        AshrShrink.AshResult result = AshrShrink.shrink(
                new double[]{Double.NaN, 0, 1, -.3, 9, .07, 8, Double.NaN, .1, 2.6},
                new double[]{.01, .3, .6, .4, 0, .6, Double.POSITIVE_INFINITY, .2, Double.NaN, .35});
        long priorSD = 0x3ff1093e12020c26L;
        assertBits(result.posteriorMean, 0, 0, 0x3fd4f9a821cdbee8L, 0xbfa34bf4acf70974L,
                0, 0x3f82704cc4d57840L, 0, 0, 0, 0x40040f4011d7b73fL);
        assertBits(result.posteriorSD, priorSD, 0x3fb648a3cc8ee307L, 0x3fe1abcdbcb1db07L,
                0x3fc5d4f6a34b6687L, priorSD, 0x3fcbaf65b7e656a6L, priorSD, priorSD, priorSD,
                0x3fd5ff68f01899a3L);
    }

    @Test(expected = IllegalArgumentException.class)
    public void allMissingCannotProduceAPrior() {
        AshrShrink.shrink(new double[]{Double.NaN, Double.NaN}, new double[]{Double.NaN, Double.NaN});
    }

    @Test
    public void weakEffectsUseEightTimesTheLowerScaleAndFitTheFirstComponent() {
        double[] bh = {.1, -.2, 0, .45, .01, -.005};
        double[] se = {.5, .25, .75, 1, 2, 1};
        double[] grid = AshrShrink.autoselectGrid(bh, se);
        assertBits(grid, 0x3f99999999999997L, 0x3fa21a1851ff6308L, 0x3fa9999999999998L,
                0x3fb21a1851ff6309L, 0x3fb9999999999999L, 0x3fc21a1851ff630aL, 0x3fc999999999999aL);
        // WEAK: even with the right grid, a different 6-by-7 solve put all mass on column 3.
        assertBits(AshrShrink.fitWeights(AshrShrink.likelihood(bh, se, grid)),
                0x3ff0000000000000L, 0, 0, 0, 0, 0, 0);
    }

    @Test
    public void nearThresholdPreservesDescendingRRange() {
        assertBits(AshrShrink.autoselectGrid(new double[]{1.00001, .2, -.3}, new double[]{1, 1, 2}),
                0x3fb25162db06ec10L, 0x3fa9e7cb22c07d5eL, 0x3fa25162db06ec0fL, 0x3f99e7cb22c07d5dL,
                0x3f925162db06ec0fL, 0x3f89e7cb22c07d5cL, 0x3f825162db06ec0eL);
    }
}
