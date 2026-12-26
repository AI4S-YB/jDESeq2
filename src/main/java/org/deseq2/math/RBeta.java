package org.deseq2.math;

import static org.deseq2.math.RMath.glog;
import static org.deseq2.math.RMath.glog1p;
import static org.deseq2.math.RSpecial.gammafn;
import static org.deseq2.math.RSpecial.lgammacor;
import static org.deseq2.math.RSpecial.lgammafn;

/**
 * R 4.1.2 src/nmath/{pbeta,lbeta}.c. Copyright (C) 1998 Ross Ihaka,
 * 2000-2012 The R Core Team, 2003 The R Foundation; GPL-2.0-or-later.
 * TOMS 708 has its own betaln, numerically distinct from R's lbeta.
 */
public strictfp final class RBeta {
    private RBeta() {}

    public static double pbeta(double x, double a, double b, boolean lowerTail, boolean logP) {
        // arithmetic.c: if_NA_Math3_set runs before nmath's x + a + b.
        if (Double.isNaN(x) || Double.isNaN(a) || Double.isNaN(b)) {
            return RDpq.isNA(x) || RDpq.isNA(a) || RDpq.isNA(b) ? RDpq.NA_REAL : RDpq.ML_NAN;
        }
        if (a < 0 || b < 0) return RDpq.ML_NAN;
        if (x <= 0) return RDpq.dt0(lowerTail, logP);
        if (x >= 1) return RDpq.dt1(lowerTail, logP);
        return pbetaRaw(x, a, b, lowerTail, logP);
    }

    // nmath/pbeta.c:41. qbeta's Newton calls skip the R vector wrapper
    // and pbeta's domain checks. Degenerate shapes precede bratio here.
    static double pbetaRaw(double x, double a, double b, boolean lowerTail, boolean logP) {
        if (a == 0 || b == 0 || !Double.isFinite(a) || !Double.isFinite(b)) {
            if (a == 0 && b == 0) return RDpq.dHalf(logP);
            if (a == 0 || a / b == 0) return RDpq.dt1(lowerTail, logP);
            if (b == 0 || b / a == 0) return RDpq.dt0(lowerTail, logP);
            return x < 0.5 ? RDpq.dt0(lowerTail, logP) : RDpq.dt1(lowerTail, logP);
        }
        return RToms708.bratio(a, b, x, 0.5 - x + 0.5, lowerTail, logP);
    }

    public static double lbeta(double a, double b) {
        // arithmetic.c: if_NA_Math2_set gives NA precedence over NaN.
        if (Double.isNaN(a) || Double.isNaN(b)) {
            return RDpq.isNA(a) || RDpq.isNA(b) ? RDpq.NA_REAL : RDpq.ML_NAN;
        }
        double p = b < a ? b : a;
        double q = b > a ? b : a;
        if (p < 0) return RDpq.ML_NAN;
        if (p == 0) return Double.POSITIVE_INFINITY;
        if (!Double.isFinite(q)) return Double.NEGATIVE_INFINITY;
        if (p >= 10) {
            double corr = lgammacor(p) + lgammacor(q) - lgammacor(p + q);
            return glog(q) * -0.5 + RDpq.M_LN_SQRT_2PI + corr
                    + (p - 0.5) * glog(p / (p + q)) + q * glog1p(-p / (p + q));
        }
        if (q >= 10) {
            double corr = lgammacor(q) - lgammacor(p + q);
            return lgammafn(p) + corr + p - p * glog(p + q)
                    + (q - 0.5) * glog1p(-p / (p + q));
        }
        if (p < 1e-306) {
            // R calls libm lgamma here. glibc 2.35 e_lgamma_r.c returns
            // -log(x) for 0 < x < 2^-70. Unless p+q rounds to q (so the
            // two lgamma terms cancel), q and p+q must both be that small.
            if (p + q == q) return -glog(p);
            return -glog(p) + (-glog(q) - (-glog(p + q)));
        }
        return glog(gammafn(p) * (gammafn(q) / gammafn(p + q)));
    }
}
