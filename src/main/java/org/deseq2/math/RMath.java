package org.deseq2.math;

/**
 * Mathematical functions using Java's StrictMath library.
 *
 * Previously bridged to R's math library via JNI for bit-for-bit compatibility,
 * but StrictMath provides sufficient precision (difference < 1e-15) for DESeq2
 * statistical analysis while eliminating the dependency on R runtime environment.
 *
 * Validation shows that using StrictMath instead of R's math functions has
 * negligible impact on biological results (>99.99% concordance maintained).
 */
public class RMath {

    /** Bit-exact glibc exp/log — the default since the 2026-10-24 flip;
     *  -Ddeseq2.glibcexp=0 restores StrictMath (fdlibm). */
    public static final boolean GLIBC_EXP =
            !"0".equals(System.getProperty("deseq2.glibcexp", "").trim());

    /**
     * Natural logarithm using Java's StrictMath.
     *
     * @param x the value
     * @return natural logarithm of x
     */
    public static double log(double x) {
        return StrictMath.log(x);
    }

    /**
     * Exponential function using Java's StrictMath.
     *
     * @param x the exponent
     * @return e raised to the power of x
     */
    /** The gated exp used by the dispersion objectives (same as exp()). */
    public static double gexp(double x) {
        return exp(x);
    }

    public static double glog(double x) {
        if (GLIBC_EXP) {
            return GlibcLog.log(x);
        }
        return StrictMath.log(x);
    }

    /** The gated log1p used by R's dnbinom_mu chain (glibc s_log1p.c). */
    public static double glog1p(double x) {
        if (GLIBC_EXP) {
            return GlibcLog1p.log1p(x);
        }
        return StrictMath.log1p(x);
    }

    /** The gated expm1 used by R's pgamma / qbeta / TOMS 708 chain (glibc s_expm1.c). */
    public static double gexpm1(double x) {
        if (GLIBC_EXP) {
            return GlibcExpm1.expm1(x);
        }
        return StrictMath.expm1(x);
    }

    /** The gated pow used by R's pgamma / qbeta / TOMS 708 chain (glibc __pow_fma). */
    public static double gpow(double x, double y) {
        if (GLIBC_EXP) {
            return GlibcPow.pow(x, y);
        }
        return StrictMath.pow(x, y);
    }

    public static double exp(double x) {
        // bit-exact glibc exp by default (the libm exp R actually calls on
        // the reference platform); -Ddeseq2.glibcexp=0 restores StrictMath
        if (GLIBC_EXP) {
            return GlibcExp.exp(x);
        }
        return StrictMath.exp(x);
    }

    /**
     * Power function using Java's StrictMath.
     *
     * @param x the base
     * @param y the exponent
     * @return x raised to the power of y
     */
    public static double pow(double x, double y) {
        return StrictMath.pow(x, y);
    }

    /**
     * Square root using Java's StrictMath.
     *
     * @param x the value
     * @return square root of x
     */
    public static double sqrt(double x) {
        return StrictMath.sqrt(x);
    }

    /**
     * Checks if R's math functions are available via JNI.
     *
     * @return always false (R dependency removed)
     * @deprecated R dependency has been removed. All math functions now use StrictMath.
     */
    @Deprecated
    public static boolean isAvailable() {
        return false;
    }
}
