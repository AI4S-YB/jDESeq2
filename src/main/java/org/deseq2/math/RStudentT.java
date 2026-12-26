package org.deseq2.math;

/** R 4.1.2 src/nmath/pt.c (R Core Team, GPL-2.0-or-later), central t tails. */
public strictfp final class RStudentT {
    private RStudentT() { }

    public static double pt(double x, double df, boolean lowerTail, boolean logP) {
        // The R math wrapper handles NA before calling the distribution kernel.
        if (RDpq.isNA(x) || RDpq.isNA(df)) return RDpq.NA_REAL;
        if (Double.isNaN(x) || !(df > 0)) return Double.NaN;
        if (!Double.isFinite(x)) return x < 0 ? RDpq.dt0(lowerTail, logP) : RDpq.dt1(lowerTail, logP);
        if (Double.isInfinite(df)) return RPnorm.pnorm5(x, 0, 1, lowerTail, logP);
        double nx = 1 + (x / df) * x;
        double val;
        if (nx > 1e100) {
            double logValue = -0.5 * df * (2 * RMath.glog(Math.abs(x)) - RMath.glog(df))
                    - RBeta.lbeta(0.5 * df, 0.5) - RMath.glog(0.5 * df);
            val = logP ? logValue : RMath.gexp(logValue);
        } else {
            val = df > x * x ? RBeta.pbeta(x * x / (df + x * x), 0.5, df / 2, false, logP)
                    : RBeta.pbeta(1 / nx, df / 2, 0.5, true, logP);
        }
        if (x <= 0) lowerTail = !lowerTail;
        if (logP) return lowerTail ? RMath.glog1p(-0.5 * RMath.gexp(val)) : val - RDpq.M_LN2;
        return RDpq.dCval(val / 2, lowerTail);
    }
}
