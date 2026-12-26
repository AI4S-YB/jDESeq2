package org.deseq2.math;

import static java.lang.Math.abs;
import static org.deseq2.math.RDpq.M_LN2;
import static org.deseq2.math.RMath.gexp;
import static org.deseq2.math.RMath.glog;

/**
 * Central gamma quantile and density, R 4.1.2 src/nmath/{qgamma,dgamma}.c. The third
 * argument is scale, not rate. The final Newton steps always use log tails.
 *
 * <p>AS 91, Best & Roberts (1975). Copyright (C) 1979 Royal Statistical
 * Society, 1998 Ross Ihaka, 2000-2019 The R Core Team, 2004-2019 The R
 * Foundation; dgamma by Catherine Loader. GPL-2.0-or-later.</p>
 */
public strictfp final class RQgamma {
    private RQgamma() {}

    private static final double EPS2 = 5e-7;
    private static final double I420 = 1.0 / 420;
    private static final double I2520 = 1.0 / 2520;
    private static final double I5040 = 1.0 / 5040;

    private static final String[] HIT_NAMES = {
            "NA", "NaN", "invalidP", "boundary", "invalidShapeScale", "shape0", "tinyShape",
            "smallChi.lgamma1p", "smallChi.lgamma", "wilsonHilferty", "wilsonHilferty.large", "smallNu",
            "nonfiniteStart", "smallStart", "extremeP", "AS91", "AS91.restore", "AS91.damp", "AS91.converged",
            "underflow.zero", "underflow.retry", "logTailMinusInf", "newton.converged", "newton.zeroDensity",
            "newton.reject", "newton.accept", "dgamma.small.log", "dgamma.overflow", "dgamma.large.log",
            "dgamma.NA", "dgamma.NaN", "dgamma.invalid", "dgamma.negative", "dgamma.mass",
            "dgamma.origin.small", "dgamma.origin.large", "dgamma.origin.exponential",
            "dgamma.small.prob", "dgamma.large.prob"};
    private static final int[] HITS = RDpq.coverageOn() ? new int[HIT_NAMES.length] : null;
    private static void hit(int i) { if (HITS != null) HITS[i]++; }
    static String coverageLine() { return RDpq.coverageLine("RQgamma", HITS, HIT_NAMES); }
    static void addZeroHits(java.util.List<String> out) { RDpq.addZeroHits("RQgamma", HITS, HIT_NAMES, out); }

    public static double qgamma(double p, double shape, double scale, boolean lowerTail, boolean logP) {
        // R's three-argument math wrapper gives NA precedence over NaN.
        if (RDpq.isNA(p) || RDpq.isNA(shape) || RDpq.isNA(scale)) {
            hit(0);
            return RDpq.NA_REAL;
        }
        if (Double.isNaN(p) || Double.isNaN(shape) || Double.isNaN(scale)) {
            hit(1);
            return RDpq.ML_NAN;
        }
        if (RDpq.qP01Invalid(p, logP)) {
            hit(2);
            return RDpq.ML_NAN;
        }
        double boundary = RDpq.qP01Boundary(p, lowerTail, logP, 0, Double.POSITIVE_INFINITY);
        if (!Double.isNaN(boundary)) {
            hit(3);
            return boundary;
        }
        // qgamma (unlike qf) tests parameter validity *after* probability boundaries.
        if (shape < 0 || scale <= 0) {
            hit(4);
            return RDpq.ML_NAN;
        }
        if (shape == 0) {
            hit(5);
            return 0;
        }
        int maxNewton = 1;
        if (shape < 1e-10) {
            hit(6);
            maxNewton = 7;
        }
        double lower = RDpq.dtqIv(p, lowerTail, logP);
        double g = RSpecial.lgammafn(shape);
        double ch = qchisqApprox(p, 2 * shape, g, lowerTail, logP);
        if (!Double.isFinite(ch)) {
            hit(12);
            return 0.5 * scale * ch;
        }
        if (ch < EPS2 || lower > 1 - 1e-14 || lower < 1e-100) {
            hit(ch < EPS2 ? 13 : 14);
            maxNewton = 20;
        } else {
            // AS 91 phase II: keep the reciprocal multipliers and expression order.
            hit(15);
            double c = shape - 1;
            double s6 = (120 + c * (346 + 127 * c)) * I5040;
            double initial = ch;
            for (int i = 0; i < 1000; i++) {
                double old = ch;
                double half = 0.5 * ch;
                double error = lower - RPgamma.pgammaRaw(half, shape, true, false);
                if (!Double.isFinite(error) || ch <= 0) {
                    hit(16);
                    ch = initial;
                    maxNewton = 27;
                    break;
                }
                double t = error * gexp(shape * M_LN2 + g + half - c * glog(ch));
                double b = t / ch;
                double a = 0.5 * t - b * c;
                double s1 = (210 + a * (140 + a * (105 + a * (84 + a * (70 + 60 * a))))) * I420;
                double s2 = (420 + a * (735 + a * (966 + a * (1141 + 1278 * a)))) * I2520;
                double s3 = (210 + a * (462 + a * (707 + 932 * a))) * I2520;
                double s4 = (252 + a * (672 + 1182 * a) + c * (294 + a * (889 + 1740 * a))) * I5040;
                double s5 = (84 + 2264 * a + c * (1175 + 606 * a)) * I2520;
                ch += t * (1 + 0.5 * t * s1 - b * c * (s1 - b * (s2 - b * (s3 - b * (s4 - b * (s5 - b * s6))))));
                if (abs(old - ch) < EPS2 * ch) {
                    hit(18);
                    break;
                }
                if (abs(old - ch) > 0.1 * ch) {
                    hit(17);
                    ch = ch < old ? 0.9 * old : 1.1 * old;
                }
            }
        }

        double x = 0.5 * scale * ch;
        double target = RDpq.dLog(p, logP);
        double actual;
        if (x == 0) {
            x = RDpq.DBL_MIN;
            actual = RPgamma.pgamma(x, shape, scale, lowerTail, true);
            if (lowerTail ? actual > target * (1 + 1e-7) : actual < target * (1 - 1e-7)) {
                hit(19);
                return 0;
            }
            hit(20);
        } else {
            actual = RPgamma.pgamma(x, shape, scale, lowerTail, true);
        }
        if (actual == Double.NEGATIVE_INFINITY) {
            hit(21);
            return 0;
        }
        for (int i = 1; i <= maxNewton; i++) {
            double error = actual - target;
            if (abs(error) < abs(1e-15 * target)) {
                hit(22);
                break;
            }
            double density = dgamma(x, shape, scale, true);
            if (density == Double.NEGATIVE_INFINITY) {
                hit(23);
                break;
            }
            double delta = error * gexp(actual - density);
            double next = lowerTail ? x - delta : x + delta;
            actual = RPgamma.pgamma(next, shape, scale, lowerTail, true);
            if (abs(actual - target) > abs(error) || (i > 1 && abs(actual - target) == abs(error))) {
                hit(24);
                break;
            }
            hit(25);
            x = next;
        }
        return x;
    }

    // qgamma.c:49-114, qchisq_appr with tol = EPS1 and validated arguments.
    private static double qchisqApprox(double p, double nu, double g, boolean lowerTail, boolean logP) {
        double shape = 0.5 * nu;
        double c = shape - 1;
        double logLower = RDpq.dtLog(p, lowerTail, logP);
        if (nu < -1.24 * logLower) {
            hit(shape < 0.5 ? 7 : 8);
            double lgam1pa = shape < 0.5 ? RPgamma.lgamma1p(shape) : glog(shape) + g;
            return gexp((lgam1pa + logLower) / shape + M_LN2);
        }
        if (nu > 0.32) {
            hit(9);
            double z = RPnorm.qnorm5(p, 0, 1, lowerTail, logP);
            double f = 2.0 / (9 * nu);
            double ch = nu * RMath.gpow(z * Math.sqrt(f) + 1 - f, 3);
            if (ch > 2.2 * nu + 6) {
                hit(10);
                ch = -2 * (RDpq.dtClog(p, lowerTail, logP) - c * glog(0.5 * ch) + g);
            }
            return ch;
        }
        hit(11);
        double ch = 0.4;
        double a = RDpq.dtClog(p, lowerTail, logP) + g + c * M_LN2;
        double old;
        do {
            old = ch;
            double p1 = 1.0 / (1 + ch * (4.67 + ch));
            double p2 = ch * (6.73 + ch * (6.66 + ch));
            double t = -0.5 + (4.67 + 2 * ch) * p1 - (6.73 + ch * (13.32 + 3 * ch)) / p2;
            ch -= (1 - gexp(a + 0.5 * ch) * p2 * p1) / t;
        } while (abs(old - ch) > 1e-2 * abs(ch));
        return ch;
    }

    /** R 4.1.2 dgamma.c:42-74, including stats' NA/NaN handling and scale argument. */
    public static double dgamma(double x, double shape, double scale, boolean giveLog) {
        if (RDpq.isNA(x) || RDpq.isNA(shape) || RDpq.isNA(scale)) {
            hit(29);
            return RDpq.NA_REAL;
        }
        if (Double.isNaN(x) || Double.isNaN(shape) || Double.isNaN(scale)) {
            hit(30);
            return RDpq.ML_NAN;
        }
        if (shape < 0 || scale <= 0) {
            hit(31);
            return RDpq.ML_NAN;
        }
        if (x < 0) {
            hit(32);
            return RDpq.d0(giveLog);
        }
        if (shape == 0) {
            hit(33);
            return x == 0 ? Double.POSITIVE_INFINITY : RDpq.d0(giveLog);
        }
        if (x == 0) {
            if (shape < 1) {
                hit(34);
                return Double.POSITIVE_INFINITY;
            }
            if (shape > 1) {
                hit(35);
                return RDpq.d0(giveLog);
            }
            hit(36);
            return giveLog ? -glog(scale) : 1.0 / scale;
        }
        if (shape < 1) {
            double pr = RPgamma.dpoisRaw(shape, x / scale, giveLog);
            if (!giveLog) {
                hit(37);
                return pr * shape / x;
            }
            double ratio = shape / x;
            hit(Double.isFinite(ratio) ? 26 : 27);
            return pr + (Double.isFinite(ratio) ? glog(ratio) : glog(shape) - glog(x));
        }
        double pr = RPgamma.dpoisRaw(shape - 1, x / scale, giveLog);
        hit(giveLog ? 28 : 38);
        return giveLog ? pr - glog(scale) : pr / scale;
    }
}
