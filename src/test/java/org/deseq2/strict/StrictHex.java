package org.deseq2.strict;

/**
 * Golden-vector support: doubles are stored as raw IEEE bit patterns so
 * that every expected value in the strict tests is the exact number the
 * reference implementation produced.
 */
final class StrictHex {

    private StrictHex() {
    }

    static double D(long bits) {
        return Double.longBitsToDouble(bits);
    }

    static double[] D(long[] bits) {
        double[] out = new double[bits.length];
        for (int i = 0; i < bits.length; i++) {
            out[i] = Double.longBitsToDouble(bits[i]);
        }
        return out;
    }

    /** column-major (Fortran / armadillo) bits -> row-major Java [row][col] */
    static double[][] M(long[] bits, int rows, int cols) {
        double[][] out = new double[rows][cols];
        for (int j = 0; j < cols; j++) {
            for (int i = 0; i < rows; i++) {
                out[i][j] = Double.longBitsToDouble(bits[j * rows + i]);
            }
        }
        return out;
    }

    /** column-major design bits -> FitDispCore.Design columns[j][i] = x(i, j) */
    static org.deseq2.analysis.FitDispCore.Design design(long[] bits, int n, int p) {
        double[][] cols = new double[p][n];
        for (int j = 0; j < p; j++) {
            for (int i = 0; i < n; i++) {
                cols[j][i] = Double.longBitsToDouble(bits[j * n + i]);
            }
        }
        return new org.deseq2.analysis.FitDispCore.Design(cols, n);
    }

    static long bits(double v) {
        return Double.doubleToRawLongBits(v);
    }

    static void assertBits(String what, double expected, double actual) {
        // R's NA and a Java NaN differ only in the NaN payload
        if (Double.isNaN(expected) && Double.isNaN(actual)) {
            return;
        }
        if (bits(expected) != bits(actual)) {
            throw new AssertionError(what + ": expected 0x" + Long.toHexString(bits(expected))
                    + " (" + expected + ") but was 0x" + Long.toHexString(bits(actual))
                    + " (" + actual + ")");
        }
    }

    static void assertBits(String what, long expected, double actual) {
        double exp = Double.longBitsToDouble(expected);
        // R's NA and a Java NaN differ only in the NaN payload
        if (Double.isNaN(exp) && Double.isNaN(actual)) {
            return;
        }
        if (expected != bits(actual)) {
            throw new AssertionError(what + ": expected 0x" + Long.toHexString(expected)
                    + " (" + Double.longBitsToDouble(expected) + ") but was 0x"
                    + Long.toHexString(bits(actual)) + " (" + actual + ")");
        }
    }
}
