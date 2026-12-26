package org.deseq2.math;

/**
 * Bit-exact port of glibc 2.35 sysdeps/ieee754/dbl-64/s_log1p.c — the
 * Shimizu (1997 IPPC) optimized branch structure of SunPRO's fdlibm log1p,
 * the function R's log1p() resolves to. Every statement keeps the original
 * association; SET_HIGH_WORD preserves the low word (Java has no half-word
 * writes, so the stored bits are rebuilt explicitly).
 */
public final class GlibcLog1p {

    private GlibcLog1p() {
    }

    private static final double LN2_HI = 6.93147180369123816490e-01; /* 3fe62e42 fee00000 */
    private static final double LN2_LO = 1.90821492927058770002e-10; /* 3dea39ef 35793c76 */
    private static final double TWO54 = 1.80143985094819840000e+16; /* 43500000 00000000 */
    private static final double ZERO = 0.0;
    // Lp[0] is the unused fdlibm slot (kept for index parity with the C array)
    private static final double[] LP = {
            0.0,
            6.666666666666735130e-01, /* 3FE55555 55555593 */
            3.999999999940941908e-01, /* 3FD99999 9997FA04 */
            2.857142874366239149e-01, /* 3FD24924 94229359 */
            2.222219843214978396e-01, /* 3FCC71C5 1D8E78AF */
            1.818357216161805012e-01, /* 3FC74664 96CB03DE */
            1.531383769920937332e-01, /* 3FC39A09 D078C69F */
            1.479819860511658591e-01  /* 3FC2F112 DF3E5244 */
    };

    public static double log1p(double x) {
        long bits = Double.doubleToRawLongBits(x);
        int hx = (int) (bits >> 32);
        int ax = hx & 0x7fffffff;

        int k = 1;
        int hu = 0;
        double f = 0.0;
        double c = 0.0;

        if (hx < 0x3FDA827A) {                      /* x < 0.41422 */
            if (ax >= 0x3ff00000) {                 /* x <= -1.0 */
                if (x == -1.0) {
                    return -TWO54 / ZERO;           /* log1p(-1) = -inf */
                } else {
                    return (x - x) / (x - x);       /* log1p(x<-1) = NaN */
                }
            }
            if (ax < 0x3e200000) {                  /* |x| < 2**-29 */
                // math_force_eval(two54 + x): inexact signaling only
                if (ax < 0x3c900000) {              /* |x| < 2**-54 */
                    return x;
                } else {
                    return x - x * x * 0.5;
                }
            }
            if (hx > 0 || hx <= (int) 0xbfd2bec3) { /* -0.2929<x<0.41422 */
                k = 0;
                f = x;
                hu = 1;
            }
        } else if (hx >= 0x7ff00000) {
            return x + x;                           /* log1p(NaN/inf) */
        }
        if (k != 0) {
            double u;
            if (hx < 0x43400000) {
                u = 1.0 + x;
                hu = (int) (Double.doubleToRawLongBits(u) >> 32);
                k = (hu >> 20) - 1023;
                c = (k > 0) ? 1.0 - (u - x) : x - (u - 1.0); /* correction term */
                c /= u;
            } else {
                u = x;
                hu = (int) (Double.doubleToRawLongBits(u) >> 32);
                k = (hu >> 20) - 1023;
                c = 0;
            }
            hu &= 0x000fffff;
            if (hu < 0x6a09e) {
                // SET_HIGH_WORD(u, hu | 0x3ff00000): normalize u, keep low word
                u = Double.longBitsToDouble(
                        (Double.doubleToRawLongBits(u) & 0xFFFFFFFFL)
                                | ((long) (hu | 0x3ff00000) << 32));
            } else {
                k += 1;
                // SET_HIGH_WORD(u, hu | 0x3fe00000): normalize u/2, keep low word
                u = Double.longBitsToDouble(
                        (Double.doubleToRawLongBits(u) & 0xFFFFFFFFL)
                                | ((long) (hu | 0x3fe00000) << 32));
                hu = (0x00100000 - hu) >> 2;
            }
            f = u - 1.0;
        }
        double hfsq = 0.5 * f * f;
        if (hu == 0) {                              /* |f| < 2**-20 */
            if (f == ZERO) {
                if (k == 0) {
                    return ZERO;
                } else {
                    c += k * LN2_LO;
                    return k * LN2_HI + c;
                }
            }
            double R = hfsq * (1.0 - 0.66666666666666666 * f);
            if (k == 0) {
                return f - R;
            } else {
                return k * LN2_HI - ((R - (k * LN2_LO + c)) - f);
            }
        }
        double s = f / (2.0 + f);
        double z = s * s;
        double R1 = z * LP[1];
        double z2 = z * z;
        double R2 = LP[2] + z * LP[3];
        double z4 = z2 * z2;
        double R3 = LP[4] + z * LP[5];
        double z6 = z4 * z2;
        double R4 = LP[6] + z * LP[7];
        double R = R1 + z2 * R2 + z4 * R3 + z6 * R4;
        if (k == 0) {
            return f - (hfsq - s * (hfsq + R));
        } else {
            return k * LN2_HI - ((hfsq - (s * (hfsq + R) + (k * LN2_LO + c))) - f);
        }
    }
}
