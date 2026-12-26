package org.deseq2.math;

import org.netlib.lapack.Dlas2;
import org.netlib.lapack.Dlasv2;
import org.netlib.util.doubleW;

/**
 * Square upper-bidiagonal path of reference LAPACK 3.10.0 DLASDQ, DBDSQR,
 * DLASR and DLARTG (Edward Anderson, with contributions by Weslley Pereira).
 * Copyright (c) 1992-2021 The University of Tennessee and The University of
 * Tennessee Research Foundation; (c) 2000-2021 The University of California
 * Berkeley; (c) 2006-2021 The University of Colorado Denver. All rights reserved.
 * See NOTICE, item 9, for the LAPACK license, conditions and disclaimer.
 */
final class BidiagonalQr {
    private static final double EPS = 0x1p-53; // DLAMCH('E')
    private static final double TOL = 0x1.8ace5422aa0dbp-47; // EPS * min(100, max(10, EPS**(-1/8)))
    private static final int MAX_ITR = 6;

    private final double[] d, e, b;
    private final double[][] vt;
    private final Rotation first = new Rotation();
    private final Rotation second = new Rotation();

    private BidiagonalQr(double[] d, double[] e, double[][] vt, double[] b) {
        this.d = d;
        this.e = e;
        this.vt = vt;
        this.b = b;
    }

    /**
     * DLASDQ('U', 0, n, n, 0, 1, ...), for already scaled small blocks.
     * On entry e is the superdiagonal and vt the identity. On return d is
     * ascending, vt holds V^T by rows, b holds U^T b, and e is destroyed.
     */
    static void decompose(double[] d, double[] e, double[][] vt, double[] b) {
        BidiagonalQr qr = new BidiagonalQr(d, e, vt, b);
        if (d.length > 1) qr.diagonalize();
        qr.finish();
    }

    private double threshold() {
        int n = d.length;
        double mu = Math.abs(d[0]);
        double min = mu;
        for (int i = 1; i < n && min != 0.0; i++) {
            mu = Math.abs(d[i]) * (mu / (mu + Math.abs(e[i - 1])));
            min = Math.min(min, mu);
        }
        return Math.max(TOL * (min / Math.sqrt(n)), MAX_ITR * (n * (n * Double.MIN_NORMAL)));
    }

    private void diagonalize() {
        int n = d.length;
        double threshold = threshold();
        int oldLo = -1, oldHi = -1, step = 1;
        int iterations = -1;
        doubleW small = new doubleW(0), large = new doubleW(0);
        doubleW sr = new doubleW(0), cr = new doubleW(0), sl = new doubleW(0), cl = new doubleW(0);

        blocks:
        for (int hi = n - 1; hi > 0; ) {
            if (iterations >= MAX_ITR * n * n) {
                throw new ArithmeticException("Bidiagonal QR did not converge");
            }
            // Locate the last unreduced block [lo, hi].
            int lo = hi;
            double max = Math.abs(d[hi]);
            while (lo > 0) {
                double off = Math.abs(e[lo - 1]);
                if (off <= threshold) {
                    e[lo - 1] = 0.0;
                    break;
                }
                lo--;
                max = Math.max(max, Math.max(Math.abs(d[lo]), off));
            }
            if (lo == hi) {
                hi--;
                continue;
            }
            if (lo == hi - 1) {
                Dlasv2.dlasv2(d[lo], e[lo], d[hi], small, large, sr, cr, sl, cl);
                // f2j's SIGN treats -0 as positive. Restore DLASV2's determinant sign.
                if (small.val == 0.0) {
                    small.val = Math.copySign(0.0, Math.copySign(1.0, large.val)
                            * Math.copySign(1.0, d[lo]) * Math.copySign(1.0, d[hi]));
                }
                d[lo] = large.val;
                d[hi] = small.val;
                e[lo] = 0.0;
                rotateRows(lo, cr.val, sr.val);
                rotateRhs(lo, cl.val, sl.val);
                hi -= 2;
                continue;
            }

            // Keep the direction until the next disjoint block. Start at the larger end.
            if (lo > oldHi || hi < oldLo) step = Math.abs(d[lo]) >= Math.abs(d[hi]) ? 1 : -1;
            int start = step == 1 ? lo : hi;
            int end = step == 1 ? hi : lo;
            int tail = step == 1 ? hi - 1 : lo;
            if (Math.abs(e[tail]) <= TOL * Math.abs(d[end])) {
                e[tail] = 0.0;
                continue;
            }
            double mu = Math.abs(d[start]);
            double min = mu;
            for (int i = start; i != end; i += step) {
                int j = step == 1 ? i : i - 1;
                double off = Math.abs(e[j]);
                if (off <= TOL * mu) {
                    e[j] = 0.0;
                    continue blocks;
                }
                mu = Math.abs(d[i + step]) * (mu / (mu + off));
                min = Math.min(min, mu);
            }
            oldLo = lo;
            oldHi = hi;

            // Suppress shifts that would spoil relative accuracy.
            double shift = 0.0;
            if (n * TOL * (min / max) > Math.max(EPS, 0.01 * TOL)) {
                Dlas2.dlas2(d[tail], e[tail], d[tail + 1], small, large);
                shift = small.val;
                double ratio = shift / Math.abs(d[start]);
                if (ratio * ratio < EPS) shift = 0.0;
            }
            iterations += hi - lo;
            if (shift == 0.0) zeroShift(start, end, step);
            else shifted(start, end, step, shift);
            if (Math.abs(e[tail]) <= threshold) e[tail] = 0.0;
        }
    }

    private void zeroShift(int start, int end, int step) {
        first.c = second.c = 1.0;
        for (int i = start; i != end; i += step) {
            int j = step == 1 ? i : i - 1;
            first.generate(d[i] * first.c, e[j]);
            if (i != start) e[j - step] = second.s * first.r;
            second.generate(second.c * first.r, d[i + step] * first.s);
            d[i] = second.r;
            applyRotations(j, step);
        }
        double h = d[end] * first.c;
        d[end] = h * second.c;
        e[step == 1 ? end - 1 : end] = h * second.s;
    }

    private void shifted(int start, int end, int step, double shift) {
        double f = (Math.abs(d[start]) - shift) * (Math.copySign(1.0, d[start]) + shift / d[start]);
        double g = e[step == 1 ? start : start - 1];
        for (int i = start; i != end; i += step) {
            int j = step == 1 ? i : i - 1;
            int next = i + step;
            first.generate(f, g);
            if (i != start) e[j - step] = first.r;
            f = first.c * d[i] + first.s * e[j];
            e[j] = first.c * e[j] - first.s * d[i];
            g = first.s * d[next];
            d[next] = first.c * d[next];
            second.generate(f, g);
            d[i] = second.r;
            f = second.c * e[j] + second.s * d[next];
            d[next] = second.c * d[next] - second.s * e[j];
            if (next != end) {
                g = second.s * e[j + step];
                e[j + step] = second.c * e[j + step];
            }
            applyRotations(j, step);
        }
        e[step == 1 ? end - 1 : end] = f;
    }

    // Apply DLASR in sweep order. Backward sweeps exchange left and right and
    // negate both sines. Unlike DROT for a 2-by-2 block, DLASR skips identities.
    private void applyRotations(int j, int step) {
        Rotation right = step == 1 ? first : second;
        Rotation left = step == 1 ? second : first;
        if (right.c != 1.0 || right.s != 0.0) rotateRows(j, right.c, step * right.s);
        if (left.c != 1.0 || left.s != 0.0) rotateRhs(j, left.c, step * left.s);
    }

    private void rotateRows(int i, double c, double s) {
        double[] x = vt[i], y = vt[i + 1];
        for (int j = 0; j < d.length; j++) {
            double tmp = c * x[j] + s * y[j];
            y[j] = c * y[j] - s * x[j];
            x[j] = tmp;
        }
    }

    private void rotateRhs(int i, double c, double s) {
        double tmp = c * b[i] + s * b[i + 1];
        b[i + 1] = c * b[i + 1] - s * b[i];
        b[i] = tmp;
    }

    private void finish() {
        int n = d.length;
        for (int i = 0; i < n; i++) {
            if (d[i] < 0.0) {
                d[i] = -d[i];
                for (int j = 0; j < n; j++) vt[i][j] = -vt[i][j];
            }
        }
        // Both sorts matter for ties: DBDSQR takes the last minimum, DLASDQ the first.
        for (int i = n - 1; i > 0; i--) {
            int min = 0;
            for (int j = 1; j <= i; j++) if (d[j] <= d[min]) min = j;
            if (min != i) swap(i, min);
        }
        for (int i = 0; i < n - 1; i++) {
            int min = i;
            for (int j = i + 1; j < n; j++) if (d[j] < d[min]) min = j;
            if (min != i) swap(i, min);
        }
    }

    private void swap(int i, int j) {
        double sigma = d[i];
        d[i] = d[j];
        d[j] = sigma;
        double[] row = vt[i];
        vt[i] = vt[j];
        vt[j] = row;
        double rhs = b[i];
        b[i] = b[j];
        b[j] = rhs;
    }

    /** DLARTG 3.10: nonnegative cosine and multiplication by a rounded reciprocal. */
    private static final class Rotation {
        private double c, s, r;

        private void generate(double f, double g) {
            if (g == 0.0) {
                c = 1.0;
                s = 0.0;
                r = f;
            } else if (f == 0.0) {
                c = 0.0;
                s = Math.copySign(1.0, g);
                r = Math.abs(g);
            } else {
                // LA_CONSTANTS: drtmin = sqrt(dsafmin / dulp), drtmax = 1 / drtmin.
                double af = Math.abs(f), ag = Math.abs(g);
                double scale = 1.0;
                if (af <= 0x1p-485 || af >= 0x1p485 || ag <= 0x1p-485 || ag >= 0x1p485) {
                    scale = Math.min(0x1p1022, Math.max(Double.MIN_NORMAL, Math.max(af, ag)));
                    double inv = 1.0 / scale;
                    f *= inv;
                    g *= inv;
                }
                double norm = Math.sqrt(f * f + g * g);
                double p = 1.0 / norm;
                c = Math.abs(f) * p;
                s = g * Math.copySign(p, f);
                r = Math.copySign(norm, f) * scale;
            }
        }
    }
}
