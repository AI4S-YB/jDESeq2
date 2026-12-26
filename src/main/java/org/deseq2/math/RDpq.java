package org.deseq2.math;

/**
 * R 4.1.2 src/nmath/dpq.h macros and the small helpers its distribution code
 * shares, as static functions: fmax2/fmin2 (nmath/fmax2.c, fmin2.c),
 * R_pow_di (main/arithmetic.c), R_forceint (nmath.h) and the float.h /
 * Rmath.h0.in constants. They are the vocabulary of {@link RPgamma},
 * {@link RPnorm}, {@link RToms708}, {@link RBeta}, {@link RQgamma},
 * {@link RChiSquare} and {@link RF}; nothing here is an approximation.
 *
 * <p>Dependency boundary: same as the translations that call it — exp, log and
 * log1p go through the {@link RMath#GLIBC_EXP} gate, expm1 and pow are the
 * glibc 2.35 entry points R resolves to. R's nmath is compiled for generic
 * x86-64 (Ubuntu r-base-core 4.1.2-1ubuntu2: -O2, no -mfma), so every macro is
 * plain double arithmetic with the association of the C source.</p>
 *
 * <p>R sources: Copyright (C) 2000-2015 The R Core Team; distributed under GPL
 * version 2 or later.</p>
 */
public strictfp final class RDpq {
    private RDpq() {
    }

    /* Rmath.h0.in */
    static final double M_LN2 = 0.693147180559945309417232121458;
    static final double M_PI = 3.141592653589793238462643383280;
    static final double M_SQRT_PI = 1.772453850905516027298167483341;
    static final double M_1_SQRT_2PI = 0.398942280401432677939946059934;
    static final double M_LN_SQRT_2PI = 0.918938533204672741780329736406;
    /* <float.h> on x86-64: note DBL_MIN_EXP is -1021, not -1022 */
    static final double DBL_EPSILON = 0x1.0p-52;
    static final double DBL_MIN = Double.MIN_NORMAL;
    static final double DBL_MAX = Double.MAX_VALUE;
    static final int DBL_MAX_EXP = 1024;
    static final int DBL_MIN_EXP = -1021;
    static final int DBL_MANT_DIG = 53;
    /** R's R_NaN (ML_NAN), the canonical quiet NaN ML_WARN_return_NAN yields. */
    static final double ML_NAN = Double.NaN;
    /** R's NA_real_: a NaN whose low word is 1954. */
    public static final double NA_REAL = Double.longBitsToDouble(0x7ff00000000007a2L);

    /** R NA after a floating-point operation, e.g. an apeglm log-scale conversion. */
    public static final double QUIET_NA_REAL = Double.longBitsToDouble(0x7ff80000000007a2L);

    /** R_IsNA: a NaN whose low word is 1954. */
    public static boolean isNA(double x) {
        return Double.isNaN(x) && (int) Double.doubleToRawLongBits(x) == 1954;
    }

    /* give_log in "d"; log_p in "p" & "q" */
    /** R_D__0 */
    static double d0(boolean logP) {
        return logP ? Double.NEGATIVE_INFINITY : 0.0;
    }

    /** R_D__1 */
    static double d1(boolean logP) {
        return logP ? 0.0 : 1.0;
    }

    /** R_DT_0 */
    static double dt0(boolean lowerTail, boolean logP) {
        return lowerTail ? d0(logP) : d1(logP);
    }

    /** R_DT_1 */
    static double dt1(boolean lowerTail, boolean logP) {
        return lowerTail ? d1(logP) : d0(logP);
    }

    /** R_D_half: 1/2 on the current scale. */
    static double dHalf(boolean logP) {
        return logP ? -M_LN2 : 0.5;
    }

    /** R_D_Lval: use 0.5 - p + 0.5 to perhaps gain 1 bit of accuracy. */
    static double dLval(double p, boolean lowerTail) {
        return lowerTail ? p : (0.5 - p + 0.5);
    }

    /** R_D_Cval */
    static double dCval(double p, boolean lowerTail) {
        return lowerTail ? (0.5 - p + 0.5) : p;
    }

    /** R_D_qIv */
    static double dqIv(double p, boolean logP) {
        return logP ? RMath.gexp(p) : p;
    }

    /** R_D_exp */
    static double dExp(double x, boolean logP) {
        return logP ? x : RMath.gexp(x);
    }

    /** R_D_log */
    static double dLog(double p, boolean logP) {
        return logP ? p : RMath.glog(p);
    }

    /** R_D_Clog */
    static double dClog(double p, boolean logP) {
        return logP ? RMath.glog1p(-p) : (0.5 - p + 0.5);
    }

    /** R_Log1_Exp(x): log(1 - exp(x)), dpq.h form (libm expm1). */
    static double log1Exp(double x) {
        return x > -M_LN2 ? RMath.glog(-RMath.gexpm1(x)) : RMath.glog1p(-RMath.gexp(x));
    }

    /** R_D_LExp */
    static double dLExp(double x, boolean logP) {
        return logP ? log1Exp(x) : RMath.glog1p(-x);
    }

    /** R_DT_qIv */
    static double dtqIv(double p, boolean lowerTail, boolean logP) {
        return logP ? (lowerTail ? RMath.gexp(p) : -RMath.gexpm1(p)) : dLval(p, lowerTail);
    }

    /** R_DT_CIv */
    static double dtCIv(double p, boolean lowerTail, boolean logP) {
        return logP ? (lowerTail ? -RMath.gexpm1(p) : RMath.gexp(p)) : dCval(p, lowerTail);
    }

    /** R_DT_log */
    static double dtLog(double p, boolean lowerTail, boolean logP) {
        return lowerTail ? dLog(p, logP) : dLExp(p, logP);
    }

    /** R_DT_Clog */
    static double dtClog(double p, boolean lowerTail, boolean logP) {
        return lowerTail ? dLExp(p, logP) : dLog(p, logP);
    }

    /** R_Q_P01_check: true when p is outside the admissible range (-> NaN). */
    static boolean qP01Invalid(double p, boolean logP) {
        return (logP && p > 0) || (!logP && (p < 0 || p > 1));
    }

    /**
     * R_Q_P01_boundaries(p, left, right): the boundary result, or NaN when p
     * is not a boundary. Callers test {@link #qP01Invalid} first; C evaluates
     * NaN p the same way (no comparison holds, no boundary).
     */
    static double qP01Boundary(double p, boolean lowerTail, boolean logP, double left, double right) {
        if (logP) {
            if (p == 0) {
                return lowerTail ? right : left;
            }
            if (p == Double.NEGATIVE_INFINITY) {
                return lowerTail ? left : right;
            }
        } else {
            if (p == 0) {
                return lowerTail ? left : right;
            }
            if (p == 1) {
                return lowerTail ? right : left;
            }
        }
        return Double.NaN;
    }

    /** R_P_bounds_01(x, x_min, x_max): the boundary result, or NaN when inside. */
    static double pBounds01(double x, double xMin, double xMax, boolean lowerTail, boolean logP) {
        if (x <= xMin) {
            return dt0(lowerTail, logP);
        }
        if (x >= xMax) {
            return dt1(lowerTail, logP);
        }
        return Double.NaN;
    }

    /* nmath/fmax2.c, fmin2.c */
    static double fmax2(double x, double y) {
        if (Double.isNaN(x) || Double.isNaN(y)) {
            return x + y;
        }
        return (x < y) ? y : x;
    }

    static double fmin2(double x, double y) {
        if (Double.isNaN(x) || Double.isNaN(y)) {
            return x + y;
        }
        return (x < y) ? x : y;
    }

    /* main/arithmetic.c: R_pow_di(x, n), integer power by binary squaring */
    static double powDi(double x, int n) {
        double xn = 1.0;
        if (Double.isNaN(x)) {
            return x;
        }
        if (n != 0) {
            if (!Double.isFinite(x)) {
                // R_POW(x, (double) n) for a non-finite base and integer exponent
                if (x > 0) {
                    return n < 0 ? 0.0 : Double.POSITIVE_INFINITY;
                }
                return n < 0 ? 0.0 : ((n % 2 != 0) ? x : -x);
            }
            boolean isNeg = n < 0;
            if (isNeg) {
                n = -n;
            }
            for (; ; ) {
                if ((n & 1) != 0) {
                    xn *= x;
                }
                n >>= 1;
                if (n != 0) {
                    x *= x;
                } else {
                    break;
                }
            }
            if (isNeg) {
                xn = 1.0 / xn;
            }
        }
        return xn;
    }

    /** ldexp(): exact, as in C. */
    static double ldexp(double x, int k) {
        return Math.scalb(x, k);
    }

    /** R_forceint(x): nearbyint(x), i.e. round half to even. */
    static double forceInt(double x) {
        return Math.rint(x);
    }

    /** trunc(x): C truncation toward zero (keeps the sign of zero). */
    static double trunc(double x) {
        return x < 0 ? Math.ceil(x) : Math.floor(x);
    }

    /** Branch-hit counter for the oracle coverage report (-Ddeseq2.rdist.coverage=true only). */
    static boolean coverageOn() {
        return Boolean.getBoolean("deseq2.rdist.coverage");
    }

    static String coverageLine(String owner, int[] hits, String[] names) {
        StringBuilder sb = new StringBuilder("COVERAGE ").append(owner);
        for (int i = 0; i < names.length; i++) {
            sb.append(' ').append(names[i]).append('=').append(hits == null ? -1 : hits[i]);
        }
        return sb.append('\n').toString();
    }

    static void addZeroHits(String owner, int[] hits, String[] names, java.util.List<String> out) {
        if (hits == null) {
            return;
        }
        for (int i = 0; i < names.length; i++) {
            if (hits[i] == 0) {
                out.add(owner + "." + names[i]);
            }
        }
    }

    /** Coverage lines of every distribution translation; requires -Ddeseq2.rdist.coverage=true. */
    public static String coverageReport() {
        if (!coverageOn()) {
            return "COVERAGE off: run with -Ddeseq2.rdist.coverage=true\n";
        }
        return RPgamma.coverageLine() + RPnorm.coverageLine() + RF.coverageLine()
                + RQbeta.coverageLine() + RQgamma.coverageLine();
    }

    /**
     * Qualified names ("Class.branch") of the branches that were never entered;
     * empty when coverage is off, so callers must check {@link #coverageOn()}.
     */
    public static java.util.List<String> coverageZeroHits() {
        java.util.List<String> out = new java.util.ArrayList<String>();
        if (coverageOn()) {
            RPgamma.addZeroHits(out);
            RPnorm.addZeroHits(out);
            RF.addZeroHits(out);
            RQbeta.addZeroHits(out);
            RQgamma.addZeroHits(out);
        }
        return out;
    }
}
