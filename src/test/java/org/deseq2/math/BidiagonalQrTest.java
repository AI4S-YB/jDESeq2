package org.deseq2.math;

import org.junit.Test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/** Small, pre-scaled blocks; the bit checks use reference LAPACK 3.10.0 DLASDQ conventions. */
public class BidiagonalQrTest {
    private static double[][] solve(double[] d, double[] e, double[] b) {
        double[][] vt = new double[d.length][d.length];
        for (int i = 0; i < d.length; i++) vt[i][i] = 1.0;
        BidiagonalQr.decompose(d, e, vt, b);
        return vt;
    }

    private static void assertBits(double[] actual, double... expected) {
        assertEquals(expected.length, actual.length);
        for (int i = 0; i < actual.length; i++) {
            assertEquals("element " + i, Double.doubleToRawLongBits(expected[i]),
                    Double.doubleToRawLongBits(actual[i]));
        }
    }

    @Test
    public void negativeSingletonFlipsOnlyTheRightVector() {
        double[] d = {-1.0}, b = {-2.0};
        double[][] vt = solve(d, new double[0], b);
        assertBits(d, 1.0);
        assertBits(vt[0], -1.0);
        assertBits(b, -2.0);
    }

    @Test
    public void twoByTwoKeepsTheDeterminantSignOnZero() {
        double[] d = {-0.0, 1.0}, b = {2.0, -1.0};
        double[][] vt = solve(d, new double[] {1.0}, b);
        assertBits(d, -0.0, 0x1.6a09e667f3bcdp0);
        assertBits(b, -0x1.0f876ccdf6cd9p1, 0x1.6a09e667f3bccp-1);
        assertBits(vt[0], -0x1.fffffffffffffp-1, -0.0);
        assertBits(vt[1], 0.0, 0x1.fffffffffffffp-1);
    }

    @Test
    public void repeatedValuesFollowBothLapackPermutations() {
        double[] d = {-.5, -1, .5, 1, -0.0}, b = {2, -1, .5, 4, 8};
        double[][] vt = solve(d, new double[4], b);
        assertBits(d, -0.0, .5, .5, 1, 1);
        assertBits(b, 8, 2, .5, -1, 4);
        assertBits(vt[0], 0, 0, 0, 0, 1);
        assertBits(vt[1], -1, -0.0, -0.0, -0.0, -0.0);
        assertBits(vt[2], 0, 0, 1, 0, 0);
        assertBits(vt[3], -0.0, -1, -0.0, -0.0, -0.0);
        assertBits(vt[4], 0, 0, 0, 1, 0);
    }

    @Test
    public void shiftedSweepsInBothDirectionsMatchSignsAndRounding() {
        double[] d = {-1, .25, -.375}, b = {2, -1, .5};
        double[][] vt = solve(d, new double[] {.875, -.625}, b);
        assertBits(d, 0x1.8240616210180p-4, 0x1.7b30227254d3cp-1, 0x1.57a667b11f5f4p0);
        assertBits(b, 0x1.0bc1380617bacp0, -0x1.d645736321dd0p-1, 0x1.d1ebd75ee9e2bp0);
        assertBits(vt[0], -0x1.4aa588eba31a2p-1, -0x1.7685853c4bd5fp-1, -0x1.c01d4ce0c3bcbp-3);
        assertBits(vt[1], 0x1.a9c7a324fb858p-3, 0x1.b769ee3d12acdp-4, -0x1.f1caa982ef2d7p-1);
        assertBits(vt[2], -0x1.78258930f2310p-1, 0x1.58c300f7cd599p-1, -0x1.532262f5c8400p-4);

        double[] reversed = {-.375, .25, -1}, otherB = {2, -1, .5};
        vt = solve(reversed, new double[] {-.625, .875}, otherB);
        assertBits(reversed, d);
        assertBits(otherB, 0x1.db7cb53cf2ad8p-6, 0x1.f2a4ce34709ffp0, 0x1.34cf2f26dc410p0);
        assertBits(vt[0], -0x1.bd809afd5bb93p-1, 0x1.f4cc1533c939cp-2, -0x1.f2e0bf9ce7df5p-5);
        assertBits(vt[1], -0x1.f81bd597a732bp-2, -0x1.b6a1c178caec7p-1, 0x1.3b554ea0817acp-3);
        assertBits(vt[2], -0x1.7af43f1e108c7p-6, -0x1.4fc6e511b5d29p-3, -0x1.f8eecb82e47bfp-1);
    }

    @Test
    public void zeroShiftKeepsTinyNonzeroSingularValueAndHandlesExactZero() {
        double[] d = {1, -0x1p-600, .5}, b = {2, -1, .5};
        double[][] vt = solve(d, new double[] {-.25, .125}, b);
        assertBits(d, 0x1.e1e1e1e1e1e1ep-601, 0x1.07e0f66afed07p-1, 0x1.07e0f66afed07p0);
        assertBits(b, 0x1.1766aa8f68280p0, 0x1.f0b6848d2af1cp-3, 2.0);
        assertBits(vt[0], 0x1.f0b6848d2af1cp-3, 0x1.f0b6848d2af1cp-1, 0x1.d37e9adf377a0p-602);

        d = new double[] {.25, 0, -1};
        b = new double[] {2, -1, .5};
        vt = solve(d, new double[] {.375, -.5}, b);
        assertBits(d, 0.0, 0x1.cd82b446159f3p-2, 0x1.1e3779b97f4a8p0);
        assertBits(b, 0x1.1e3779b97f4a8p0, 2, 0.0);
        assertBits(vt[2], -0.0, -0.0, -1);
    }

    @Test
    public void fullBlockHasOrthonormalRowsAndReconstructsTransposeTimesRhs() {
        int n = 25;
        double[] d = new double[n], e = new double[n - 1], b = new double[n];
        for (int i = 0; i < n; i++) {
            d[i] = (i % 2 == 0 ? 1.0 : -1.0) / (i + 1);
            if (i > 0) e[i - 1] = (i % 3 == 0 ? -0.75 : 0.5);
            b[i] = (i - 10) / 16.0;
        }
        double[] expected = new double[n];
        for (int j = 0; j < n; j++) {
            expected[j] = d[j] * b[j] + (j == 0 ? 0 : e[j - 1] * b[j - 1]);
        }
        double[][] vt = solve(d, e, b);
        for (int i = 0; i < n; i++) {
            assertTrue(d[i] >= (i == 0 ? 0 : d[i - 1]));
            double actual = 0.0;
            for (int k = 0; k < n; k++) actual += vt[k][i] * d[k] * b[k];
            assertEquals(expected[i], actual, 1e-14);
            for (int j = 0; j <= i; j++) {
                double dot = 0.0;
                for (int k = 0; k < n; k++) dot += vt[i][k] * vt[j][k];
                assertEquals(i == j ? 1 : 0, dot, 1e-14);
            }
        }
    }
}
