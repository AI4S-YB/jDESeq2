package org.deseq2.math;

/**
 * Bit-exact port of R 4.1.2's default random number stack
 * (RNGkind: "Mersenne-Twister" + "Inversion"), used by the
 * estimateDispersionsPriorVar Monte-Carlo branch (set.seed(2)).
 *
 * Sources (verify/r-4.1.2-src/R-4.1.2/src/):
 * - main/RNG.c:      RNG_Init (50x 69069*seed+1 scramble), MT_sgenrand,
 *                    MT_genrand, fixup, unif_rand
 * - nmath/snorm.c:   norm_rand INVERSION method (2^27 trick + qnorm5)
 * - nmath/sexp.c:    exp_rand (Ahrens-Dieter 1972)
 * - nmath/rgamma.c:  rgamma (GS for a<1, GD for a>=1, with the static
 *                    recalculation caches aa/aaa/s/s2/d/q0/b/si/c)
 * - nmath/rchisq.c:  rchisq(df) = rgamma(df/2, 2)
 * - nmath/qnorm.c:   qnorm5 (AS 241 ppnd16)
 *
 * R's Int32 is UNSIGNED (R_ext/Random.h: "typedef unsigned int Int32"),
 * so all arithmetic is mod 2^32 (Java int ops match) but conversions to
 * double use the unsigned value and right shifts are logical (>>>).
 */
public final class RRng {

    private static final double I2_32M1 = 2.328306437080797e-10; /* 1/(2^32-1) */
    private static final double MT_SCALE = 2.3283064365386963e-10; /* 2^-32 */

    private static final int N = 624;
    private static final int M = 397;
    private static final int MATRIX_A = 0x9908b0df;
    private static final int UPPER_MASK = 0x80000000;
    private static final int LOWER_MASK = 0x7fffffff;

    private final int[] mt = new int[N];
    private int mti = N + 1;

    // rgamma static caches (recalculated when 'a' changes)
    private double rga = 0.0;
    private double rgaaa = 0.0;
    private double rgs = 0.0, rgs2 = 0.0, rgd = 0.0;
    private double rgq0 = 0.0, rgb = 0.0, rgsi = 0.0, rgc = 0.0;

    /**
     * RNG_Init(MERSENNE_TWISTER, seed) (RNG.c:269): the MT branch does NOT
     * call MT_sgenrand — it fills the whole 625-word seed table (i_seed[0]
     * = mti position, i_seed[1..624] = mt[0..623]) by continuing the
     * 69069*seed+1 LCG from the 50x-scrambled seed; FixupSeeds(initial=TRUE)
     * then sets mti = 624 (regenerate on first use). Slot 0 is discarded —
     * skipping it is what aligns the stream with R's.
     */
    public void setSeed(int seed) {
        for (int j = 0; j < 50; j++) {
            seed = 69069 * seed + 1;
        }
        for (int j = 0; j <= N; j++) {
            seed = 69069 * seed + 1;
            if (j > 0) {
                mt[j - 1] = seed;
            }
        }
        mti = N;
    }

    /** unif_rand (MT case) = fixup(MT_genrand()). */
    public double unif() {
        double x = genrand();
        if (x <= 0.0) {
            return 0.5 * I2_32M1;
        }
        if ((1.0 - x) <= 0.0) {
            return 1.0 - 0.5 * I2_32M1;
        }
        return x;
    }

    /** MT_genrand (RNG.c:670). */
    private double genrand() {
        int y;
        if (mti >= N) {
            if (mti == N + 1) {
                /* MT_sgenrand(4357): uninitialized-stream default (RNG.c:648) */
                int seed = 4357;
                for (int i = 0; i < N; i++) {
                    mt[i] = seed & 0xffff0000;
                    seed = 69069 * seed + 1;
                    mt[i] |= (seed & 0xffff0000) >>> 16;
                    seed = 69069 * seed + 1;
                }
                mti = N;
            }
            int kk;
            for (kk = 0; kk < N - M; kk++) {
                y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + M] ^ (y >>> 1) ^ ((y & 0x1) != 0 ? MATRIX_A : 0);
            }
            for (; kk < N - 1; kk++) {
                y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + (M - N)] ^ (y >>> 1) ^ ((y & 0x1) != 0 ? MATRIX_A : 0);
            }
            y = (mt[N - 1] & UPPER_MASK) | (mt[0] & LOWER_MASK);
            mt[N - 1] = mt[M - 1] ^ (y >>> 1) ^ ((y & 0x1) != 0 ? MATRIX_A : 0);
            mti = 0;
        }
        y = mt[mti++];
        y ^= y >>> 11;
        y ^= (y << 7) & 0x9d2c5680;
        y ^= (y << 15) & 0xefc60000;
        y ^= y >>> 18;
        return (double) (y & 0xffffffffL) * MT_SCALE;
    }

    /** norm_rand INVERSION (snorm.c:265): 53-bit uniform then qnorm5. */
    public double norm() {
        final double BIG = 134217728.0; /* 2^27 */
        double u1 = unif();
        u1 = (int) (BIG * u1) + unif();
        return qnorm5(u1 / BIG);
    }

    /** exp_rand (sexp.c): Ahrens-Dieter 1972. */
    public double exp() {
        final double[] q = {
            0.6931471805599453, 0.9333736875190459, 0.9888777961838675,
            0.9984959252914960, 0.9998292811061389, 0.9999833164100727,
            0.9999985691438767, 0.9999998906925558, 0.9999999924734159,
            0.9999999995283275, 0.9999999999728814, 0.9999999999985598,
            0.9999999999999289, 0.9999999999999968, 0.9999999999999999,
            1.0000000000000000
        };
        double a = 0.0;
        double u = unif();
        while (u <= 0.0 || u >= 1.0) {
            u = unif();
        }
        for (;;) {
            u += u;
            if (u > 1.0) {
                break;
            }
            a += q[0];
        }
        u -= 1.0;
        if (u <= q[0]) {
            return a + u;
        }
        int i = 0;
        double ustar = unif(), umin = ustar;
        do {
            ustar = unif();
            if (umin > ustar) {
                umin = ustar;
            }
            i++;
        } while (u > q[i]);
        return a + umin * q[0];
    }

    /** rgamma(a, scale) (rgamma.c): GS (a<1) / GD (a>=1). */
    public double gamma(double a, double scale) {
        final double sqrt32 = 5.656854;
        final double expM1 = 0.36787944117144232159;
        final double q1 = 0.04166669, q2 = 0.02083148, q3 = 0.00801191,
                q4 = 0.00144121, q5 = -7.388e-5, q6 = 2.4511e-4, q7 = 2.424e-4;
        final double a1 = 0.3333333, a2 = -0.250003, a3 = 0.2000062,
                a4 = -0.1662921, a5 = 0.1423657, a6 = -0.1367177, a7 = 0.1233795;

        if (Double.isNaN(a) || Double.isNaN(scale)) {
            return Double.NaN;
        }
        if (a <= 0.0 || scale <= 0.0) {
            if (scale == 0.0 || a == 0.0) {
                return 0.0;
            }
            return Double.NaN;
        }
        if (!Double.isFinite(a) || !Double.isFinite(scale)) {
            return Double.POSITIVE_INFINITY;
        }

        if (a < 1.0) { /* GS algorithm */
            double e = 1.0 + expM1 * a;
            double x = 0.0;
            for (;;) {
                double p = e * unif();
                if (p >= 1.0) {
                    x = -StrictMath.log((e - p) / a);
                    if (exp() >= (1.0 - a) * StrictMath.log(x)) {
                        break;
                    }
                } else {
                    x = StrictMath.exp(StrictMath.log(p) / a);
                    if (exp() >= x) {
                        break;
                    }
                }
            }
            return scale * x;
        }

        /* --- a >= 1: GD algorithm --- */
        if (a != rga) {
            rga = a;
            rgs2 = a - 0.5;
            rgs = StrictMath.sqrt(rgs2);
            rgd = sqrt32 - rgs * 12.0;
        }
        double t = norm();
        double x = rgs + 0.5 * t;
        double ret = x * x;
        if (t >= 0.0) {
            return scale * ret;
        }
        double u = unif();
        if (rgd * u <= t * t * t) {
            return scale * ret;
        }
        if (a != rgaaa) {
            rgaaa = a;
            double r = 1.0 / a;
            rgq0 = ((((((q7 * r + q6) * r + q5) * r + q4) * r + q3) * r
                    + q2) * r + q1) * r;
            if (a <= 3.686) {
                rgb = 0.463 + rgs + 0.178 * rgs2;
                rgsi = 1.235;
                rgc = 0.195 / rgs - 0.079 + 0.16 * rgs;
            } else if (a <= 13.022) {
                rgb = 1.654 + 0.0076 * rgs2;
                rgsi = 1.68 / rgs + 0.275;
                rgc = 0.062 / rgs + 0.024;
            } else {
                rgb = 1.77;
                rgsi = 0.75;
                rgc = 0.1515 / rgs;
            }
        }
        double q;
        if (x > 0.0) {
            double v = t / (rgs + rgs);
            if (Math.abs(v) <= 0.25) {
                q = rgq0 + 0.5 * t * t * ((((((a7 * v + a6) * v + a5) * v + a4) * v
                        + a3) * v + a2) * v + a1) * v;
            } else {
                q = rgq0 - rgs * t + 0.25 * t * t + (rgs2 + rgs2) * StrictMath.log(1.0 + v);
            }
            if (StrictMath.log(1.0 - u) <= q) {
                return scale * ret;
            }
        }
        for (;;) {
            double e = exp();
            u = unif();
            u = u + u - 1.0;
            if (u < 0.0) {
                t = rgb - rgsi * e;
            } else {
                t = rgb + rgsi * e;
            }
            if (t >= -0.71874483771719) {
                double v = t / (rgs + rgs);
                if (Math.abs(v) <= 0.25) {
                    q = rgq0 + 0.5 * t * t
                            * ((((((a7 * v + a6) * v + a5) * v + a4) * v
                            + a3) * v + a2) * v + a1) * v;
                } else {
                    q = rgq0 - rgs * t + 0.25 * t * t + (rgs2 + rgs2) * StrictMath.log(1.0 + v);
                }
                if (q > 0.0) {
                    double w = StrictMath.expm1(q);
                    if (rgc * Math.abs(u) <= w * StrictMath.exp(e - 0.5 * t * t)) {
                        break;
                    }
                }
            }
        }
        x = rgs + 0.5 * t;
        return scale * x * x;
    }

    /** rchisq(df) = rgamma(df/2, 2) (rchisq.c). */
    public double chisq(double df) {
        if (!Double.isFinite(df) || df < 0.0) {
            return Double.NaN;
        }
        return gamma(df / 2.0, 2.0);
    }

    /** qnorm5(p, 0, 1, 1, 0) — AS 241 ppnd16 (qnorm.c). */
    public static double qnorm5(double p) {
        if (Double.isNaN(p)) {
            return p;
        }
        if (p <= 0.0) {
            return Double.NEGATIVE_INFINITY;
        }
        if (p >= 1.0) {
            return Double.POSITIVE_INFINITY;
        }
        double q = p - 0.5;
        double val;
        if (Math.abs(q) <= 0.425) {
            double r = 0.180625 - q * q;
            val = q * (((((((r * 2509.0809287301226727
                    + 33430.575583588128105) * r + 67265.770927008700853) * r
                    + 45921.953931549871457) * r + 13731.693765509461125) * r
                    + 1971.5909503065514427) * r + 133.14166789178437745) * r
                    + 3.387132872796366608)
                    / (((((((r * 5226.495278852854561
                            + 28729.085735721942674) * r + 39307.89580009271061) * r
                            + 21213.794301586595867) * r + 5394.1960214247511077) * r
                            + 687.1870074920579083) * r + 42.313330701600911252) * r + 1.);
        } else {
            double r = StrictMath.log((q > 0) ? 1.0 - p : p);
            r = StrictMath.sqrt(-r);
            if (r <= 5.0) {
                r += -1.6;
                val = (((((((r * 7.7454501427834140764e-4
                        + .0227238449892691845833) * r + .24178072517745061177)
                        * r + 1.27045825245236838258) * r
                        + 3.64784832476320460504) * r + 5.7694972214606914055)
                        * r + 4.6303378461565452959) * r
                        + 1.42343711074968357734)
                        / (((((((r
                                * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r
                                + .0151986665636164571966) * r
                                + .14810397642748007459) * r + .68976733498510000455)
                                * r + 1.6763848301838038494) * r
                                + 2.05319162663775882187) * r + 1.);
            } else if (r >= 816) {
                val = r * StrictMath.sqrt(2.0);
            } else {
                r += -5.0;
                val = (((((((r * 2.01033439929228813265e-7
                        + 2.71155556874348757815e-5) * r
                        + .0012426609473880784386) * r + .026532189526576123093)
                        * r + .29656057182850489123) * r
                        + 1.7848265399172913358) * r + 5.4637849111641143699)
                        * r + 6.6579046435011037772)
                        / (((((((r
                                * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r
                                + 1.8463183175100546818e-5) * r
                                + 7.868691311456132591e-4) * r + .0148753612908506148525)
                                * r + .13692988092273580531) * r
                                + .59983220655588793769) * r + 1.);
            }
            if (q < 0.0) {
                val = -val;
            }
        }
        return val;
    }
}
