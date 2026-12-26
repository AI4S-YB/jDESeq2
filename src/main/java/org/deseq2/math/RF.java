package org.deseq2.math;

/**
 * Central F quantile from R 4.1.2 src/nmath/{qf,qchisq}.c.
 * Copyright (C) 1998 Ross Ihaka, 2000-2015 The R Core Team, 2005 The R
 * Foundation. GPL-2.0-or-later.
 */
public strictfp final class RF {
    private RF() {}

    private static final String[] HIT_NAMES = {
            "NA", "NaN", "invalidDf", "invalidP", "boundary", "bothInfinite", "chiSquare", "inverseChiSquare", "beta"};
    private static final int[] HITS = RDpq.coverageOn() ? new int[HIT_NAMES.length] : null;
    private static void hit(int i) { if (HITS != null) HITS[i]++; }
    static String coverageLine() { return RDpq.coverageLine("RF", HITS, HIT_NAMES); }
    static void addZeroHits(java.util.List<String> out) { RDpq.addZeroHits("RF", HITS, HIT_NAMES, out); }

    public static double qf(double p, double df1, double df2, boolean lowerTail, boolean logP) {
        if (RDpq.isNA(p) || RDpq.isNA(df1) || RDpq.isNA(df2)) {
            hit(0);
            return RDpq.NA_REAL;
        }
        if (Double.isNaN(p) || Double.isNaN(df1) || Double.isNaN(df2)) {
            hit(1);
            return RDpq.ML_NAN;
        }
        if (df1 <= 0 || df2 <= 0) {
            hit(2);
            return RDpq.ML_NAN;
        }
        if (RDpq.qP01Invalid(p, logP)) {
            hit(3);
            return RDpq.ML_NAN;
        }
        double boundary = RDpq.qP01Boundary(p, lowerTail, logP, 0, Double.POSITIVE_INFINITY);
        if (!Double.isNaN(boundary)) {
            hit(4);
            return boundary;
        }
        if (df1 <= df2 && df2 > 4e5) {
            if (!Double.isFinite(df1)) {
                hit(5);
                return 1;
            }
            hit(6);
            return RQgamma.qgamma(p, 0.5 * df1, 2, lowerTail, logP) / df1;
        }
        if (df1 > 4e5) {
            hit(7);
            return df2 / RQgamma.qgamma(p, 0.5 * df2, 2, !lowerTail, logP);
        }
        hit(8);
        // The order of the reciprocal, subtraction and multiplication matters.
        double qb = RQbeta.qbeta(p, df2 / 2, df1 / 2, !lowerTail, logP);
        double result = (1.0 / qb - 1.0) * (df2 / df1);
        return Double.isNaN(result) ? RDpq.ML_NAN : result;
    }
}
