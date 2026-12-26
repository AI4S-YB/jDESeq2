package org.deseq2.math;

/**
 * R 4.1.2 central {@code pchisq(x, df, lower.tail, log.p)} for every df.
 *
 * <p>pchisq.c is a one-line wrapper, {@code pchisq(x, df, lower_tail, log_p) =
 * pgamma(x, df/2., 2., lower_tail, log_p)}; the numerical work is the full
 * {@link RPgamma} translation (pgamma_raw for any shape, dpois_raw, the exact
 * lgamma1p/log1pmx, dpnorm and the {@link RPnorm} pnorm/dnorm). The target is
 * the reference x86-64 R build with glibc 2.35 and the default
 * {@link RMath#GLIBC_EXP} setting; see the RPgamma header for the dependency
 * boundary (exp/log/log1p/expm1/pow are the glibc entry points R resolves
 * to).</p>
 *
 * <p>{@link #pchisq} follows R's math2_2 wrapper in main/arithmetic.c: an
 * NA argument gives NA_real_, a NaN gives R's NaN, otherwise the C pchisq.
 * The legacy {@link #upperTail} entry point used by LRT remains restricted
 * to df=1 and df=3; it does not change the dispatch for other LRT cases.</p>
 *
 * <p>R sources: Copyright (C) 1998 Ross Ihaka, 2000 The R Core Team (pchisq.c);
 * pgamma.c: 2000-2019 The R Core Team, 2005-2006 Morten Welinder, 2005-2010
 * The R Foundation. Translated portions are distributed under GPL version 2 or
 * later.</p>
 */
public strictfp final class RChiSquare {
    private RChiSquare() {
    }

    /** Whether the legacy non-log upper-tail entry point supports this df. */
    public static boolean supportsDegreesOfFreedom(double df) {
        return df == 1.0 || df == 3.0;
    }

    /**
     * Legacy pchisq(statistic, df, lower.tail = FALSE), including R's x/2
     * rounding and underflow retry.
     * @throws UnsupportedOperationException for df other than 1 or 3
     */
    public static double upperTail(double statistic, double df) {
        if (!supportsDegreesOfFreedom(df)) {
            throw new UnsupportedOperationException("RChiSquare supports only df=1 or df=3: " + df);
        }
        return pchisq(statistic, df, false, false);
    }

    /**
     * pchisq(statistic, df, lower.tail, log.p) as R's math2_2 wrapper returns
     * it: NA in an argument gives NA_real_, NaN gives R's NaN, otherwise
     * pgamma(x, df/2, 2, lower_tail, log_p).
     */
    public static double pchisq(double statistic, double df, boolean lowerTail, boolean logP) {
        // if_NA_Math2_set(y, a, b): ISNA -> NA_REAL; ISNAN -> R_NaN
        if (RDpq.isNA(statistic) || RDpq.isNA(df)) {
            return RDpq.NA_REAL;
        }
        if (Double.isNaN(statistic) || Double.isNaN(df)) {
            return RDpq.ML_NAN;
        }
        return RPgamma.pgamma(statistic, df / 2., 2., lowerTail, logP);
    }
}
