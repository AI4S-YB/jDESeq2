package org.deseq2.math;

import java.util.Arrays;

/**
 * LAPACK 3.10.0 DGELSD, square system, one RHS, n <= ILAENV(9) = 25.
 * The ashr active-set Hessians can be numerically singular even after a
 * successful Cholesky test. RcppArmadillo retries these with rcond = -1.
 * See DGEBD2, DORMBR and DLALSD; reference LAPACK license in NOTICE.
 */
final strictfp class SmallLeastSquares {
    private SmallLeastSquares() { }

    static double[] solve(double[][] matrix, double[] rhs) {
        int n = rhs.length;
        if (n < 1 || n > 25 || matrix.length != n) throw new IllegalArgumentException("Expected small square system");
        double[][] a = new double[n][];
        for (int i = 0; i < n; i++) a[i] = matrix[i].clone();
        double[] b = rhs.clone();
        double[] d = new double[n], e = new double[n - 1];
        double[] tau = new double[n - 1];
        reduce(a, b, d, e, tau);
        double norm = 0;
        for (double v : d) norm = Math.max(norm, Math.abs(v));
        for (double v : e) norm = Math.max(norm, Math.abs(v));
        if (norm == 0) return new double[n];
        if (n == 1) return new double[]{b[0] * (1 / d[0])};
        double scale = 1 / norm;
        double[][] vt = new double[n][n];
        for (int i = 0; i < n; i++) {
            d[i] *= scale;
            if (i < n - 1) e[i] *= scale;
            vt[i][i] = 1;
        }
        BidiagonalQr.decompose(d, e, vt, b);
        double tolerance = 0x1p-53 * d[n - 1];
        for (int i = 0; i < n; i++) b[i] = d[i] <= tolerance ? 0 : b[i] * (1 / d[i]);
        double[] x = new double[n];
        for (int i = 0; i < n; i++) {
            double sum = 0;
            for (int j = 0; j < n; j++) sum += vt[j][i] * b[j];
            x[i] = sum * scale;
        }
        // DORMBR('P','L','N') applies the stored row reflectors in reverse.
        for (int i = n - 2; i >= 0; i--) apply(a[i], i + 1, x, i + 1, tau[i]);
        return x;
    }

    // DGEBD2 forms Q' A P. Apply each column reflector to b in the same
    // order as the subsequent DORMBR('Q','L','T') would, without storing Q.
    private static void reduce(double[][] a, double[] b, double[] d, double[] e, double[] tau) {
        int n = a.length;
        for (int i = 0; i < n; i++) {
            double[] v = new double[n - i];
            for (int k = i; k < n; k++) v[k - i] = a[k][i];
            double[] left = LinpackRef.dlarfgInPlace(v);
            d[i] = left[1];
            v[0] = 1;
            if (left[0] != 0) {
                apply(v, 0, b, i, left[0]);
                for (int j = i + 1; j < n; j++) {
                    double dot = 0;
                    for (int k = i; k < n; k++) dot += a[k][j] * v[k - i];
                    double factor = -left[0] * dot;
                    for (int k = i; k < n; k++) a[k][j] += v[k - i] * factor;
                }
            }
            if (i == n - 1) break;
            double[] w = Arrays.copyOfRange(a[i], i + 1, n);
            double[] right = LinpackRef.dlarfgInPlace(w);
            tau[i] = right[0];
            e[i] = right[1];
            if (tau[i] == 0) continue;
            w[0] = 1;
            System.arraycopy(w, 0, a[i], i + 1, w.length);
            for (int k = i + 1; k < n; k++) {
                double dot = 0;
                for (int j = i + 1; j < n; j++) dot += a[k][j] * a[i][j];
                // DLARF('R') calls DGER with y=v, not y=work.
                for (int j = i + 1; j < n; j++) a[k][j] += dot * (-tau[i] * a[i][j]);
            }
        }
    }

    private static void apply(double[] v, int offset, double[] x, int start, double tau) {
        if (tau == 0) return;
        double dot = 0;
        for (int k = start; k < x.length; k++) dot += x[k] * v[offset + k - start];
        double factor = -tau * dot;
        for (int k = start; k < x.length; k++) x[k] += v[offset + k - start] * factor;
    }
}
