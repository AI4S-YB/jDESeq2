package org.deseq2.strict;

import org.deseq2.math.LinpackRef;
import org.junit.Test;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;

/** R 4.1.2 qr() ranks and reference LAPACK 3.10.0 DLARFG boundary vectors. */
public class LinpackBoundaryTest {
    private static void rank(double[][] x, int expected) {
        int n = x.length, p = x[0].length;
        int[] pivot = new int[p];
        for (int j = 0; j < p; j++) pivot[j] = j;
        int got = LinpackRef.dqrdc2(x, n, p, 1e-7, new double[p], pivot, new double[p][2]);
        assertEquals(expected, got);
        int[] identity = new int[p];
        for (int j = 0; j < p; j++) identity[j] = j;
        assertArrayEquals(identity, pivot);
    }

    @Test
    public void allZeroColumnHasRankZero() {
        rank(new double[][]{{0}, {0}}, 0);
    }

    @Test
    public void trailingZeroColumnRetainsNonzeroRank() {
        rank(new double[][]{{1, 0}, {0, 0}}, 1);
    }

    @Test
    public void dependentAndZeroColumnsHaveRankOne() {
        rank(new double[][]{{1, 1, 0}, {2, 2, 0}, {3, 3, 0}}, 1);
    }

    private static void reflector(double[] input, long... expected) {
        double[] tauBeta = LinpackRef.dlarfgInPlace(input);
        StrictHex.assertBits("tau", expected[0], tauBeta[0]);
        StrictHex.assertBits("beta", expected[1], tauBeta[1]);
        for (int i = 1; i < input.length; i++) {
            StrictHex.assertBits("tail " + i, expected[i + 1], input[i]);
        }
    }

    @Test
    public void subnormalHouseholderKeepsScaledTail() {
        reflector(new double[]{1e-310, 1e-310},
                0x3ffb504f333f9de7L, 0x80001a088b6bf34fL, 0x3fda827999fcef31L);
    }

    @Test
    public void tinyNormalHouseholderUsesLapackSafeMinimum() {
        reflector(new double[]{1e-300, -2e-300, 3e-300},
                0x3ff446b3b958090aL, 0x81c40bcc95dc4b00L,
                0xbfdafea9ee0a2681L, 0x3fe43eff72879ce1L);
        reflector(new double[]{1e-290, 1e-290},
                0x3ffb504f333f9de6L, 0x83c1a41233401dc1L, 0x3fda827999fcef32L);
    }

    @Test
    public void ordinaryHouseholderControl() {
        reflector(new double[]{1, 2, 3},
                0x3ff446b3b958090aL, 0xc00deeea11683f49L,
                0x3fdafea9ee0a2682L, 0x3fe43eff72879ce2L);
    }
}
