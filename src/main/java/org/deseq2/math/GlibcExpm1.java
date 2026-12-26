package org.deseq2.math;

/**
 * glibc 2.35 expm1, sysdeps/ieee754/dbl-64/s_expm1.c — the expm1 the reference
 * R resolves to (Rmath.h0.in never remaps expm1, and glibc 2.35 has no FMA
 * multiarch variant of it on x86-64). Shimizu's pipelined polynomial grouping
 * is kept statement for statement; it differs from StrictMath.expm1 by one ulp
 * on about 1.6e-4 of the inputs (441 of 2.8M in the oracle sweep), so the
 * StrictMath function is not a substitute.
 *
 * <p>Dependency boundary: plain IEEE double arithmetic, no libm calls. Until
 * this class existed the same translation was private to RChiSquare.</p>
 *
 * <p>Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
 * Developed at SunPro, a Sun Microsystems, Inc. business.
 * Permission to use, copy, modify, and distribute this software is freely
 * granted, provided that this notice is preserved.
 * Modified by Naohiko Shimizu/Tokai University, Japan 1997/08/25.</p>
 */
public strictfp final class GlibcExpm1 {
    private GlibcExpm1() {
    }

    private static final double LN2_HI = 6.93147180369123816490e-01;
    private static final double LN2_LO = 1.90821492927058770002e-10;
    private static final double INV_LN2 = 1.44269504088896338700e+00;

    public static double expm1(double x) {
        long bits = Double.doubleToRawLongBits(x);
        int hx = (int) ((bits >>> 32) & 0x7fffffff);
        boolean negative = bits < 0;
        if (hx >= 0x4043687a) {
            if (hx >= 0x40862e42) {
                if (hx >= 0x7ff00000) {
                    if ((bits & 0x000fffffffffffffL) != 0) {
                        return x + x;
                    }
                    return negative ? -1.0 : x;
                }
                if (x > 7.09782712893383973096e+02) {
                    return Double.POSITIVE_INFINITY;
                }
            }
            if (negative) {
                return -1.0;
            }
        }
        int k = 0;
        double c = 0;
        if (hx > 0x3fd62e42) {
            double hi;
            double lo;
            if (hx < 0x3ff0a2b2) {
                if (!negative) {
                    hi = x - LN2_HI;
                    lo = LN2_LO;
                    k = 1;
                } else {
                    hi = x + LN2_HI;
                    lo = -LN2_LO;
                    k = -1;
                }
            } else {
                k = (int) (INV_LN2 * x + (negative ? -0.5 : 0.5));
                double t = k;
                hi = x - t * LN2_HI;
                lo = t * LN2_LO;
            }
            x = hi - lo;
            c = (hi - x) - lo;
        } else if (hx < 0x3c900000) {
            return x;
        }
        double hfx = 0.5 * x;
        double hxs = x * hfx;
        double r1 = 1.0 + hxs * -3.33333333333331316428e-02;
        double h2 = hxs * hxs;
        double r2 = 1.58730158725481460165e-03 + hxs * -7.93650757867487942473e-05;
        double h4 = h2 * h2;
        double r3 = 4.00821782732936239552e-06 + hxs * -2.01099218183624371326e-07;
        double r = r1 + h2 * r2 + h4 * r3;
        double t = 3.0 - r * hfx;
        double e = hxs * ((r - t) / (6.0 - x * t));
        if (k == 0) {
            return x - (x * e - hxs);
        }
        e = x * (e - c) - c;
        e -= hxs;
        if (k == -1) {
            return 0.5 * (x - e) - 0.5;
        }
        if (k == 1) {
            return x < -0.25 ? -2.0 * (e - (x + 0.5)) : 1.0 + 2.0 * (x - e);
        }
        if (k <= -2 || k > 56) {
            double y = 1.0 - (e - x);
            return Double.longBitsToDouble(Double.doubleToRawLongBits(y) + ((long) k << 52)) - 1.0;
        }
        double y;
        if (k < 20) {
            t = Double.longBitsToDouble((long) (0x3ff00000 - (0x200000 >> k)) << 32);
            y = t - (e - x);
        } else {
            t = Double.longBitsToDouble((long) (0x3ff - k) << 52);
            y = x - (e + t);
            y += 1.0;
        }
        return Double.longBitsToDouble(Double.doubleToRawLongBits(y) + ((long) k << 52));
    }
}
