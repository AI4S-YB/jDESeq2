package org.deseq2.math;

/**
 * R 4.1.2 standard-normal dnorm4, pnorm_both/pnorm5 and qnorm5 with the
 * lower_tail and log_p options, for any mu and sigma.
 *
 * <p>Line-for-line translation of src/nmath/dnorm.c (dnorm4, lines 34-93),
 * src/nmath/pnorm.c (pnorm5 and pnorm_both, lines 62-281; Cody's Algorithm
 * 715) and src/nmath/qnorm.c (qnorm5, lines 52-149; AS 111 with Wichura's AS
 * 241 tails). {@link RSpecial#pnormUpper} is the mu = 0, sigma = 1,
 * lower.tail = FALSE, log.p = FALSE special case of the same code and stays
 * the production Wald-test entry point. R's nmath is compiled for generic
 * x86-64, i.e. plain double arithmetic without FMA contraction.</p>
 *
 * <p>Dependency boundary: exp, log and log1p through the {@link RMath#GLIBC_EXP}
 * gate; no other libm entry point. MATHLIB_FAST_dnorm and NO_DENORMS are not
 * defined in the reference build.</p>
 *
 * <p>R sources: Copyright (C) 1998-2018 The R Core Team, 1998 Ross Ihaka;
 * pnorm extensions 2000-2004 Martin Maechler. Translated portions are
 * distributed under GPL version 2 or later.</p>
 */
public strictfp final class RPnorm {
    private RPnorm() {
    }

    private static final double M_LN_SQRT_2PI = RDpq.M_LN_SQRT_2PI;
    private static final double M_1_SQRT_2PI = RDpq.M_1_SQRT_2PI;
    private static final double M_SQRT2 = 1.414213562373095048801688724210;
    /** Rmath.h0.in M_SQRT_32 */
    private static final double M_SQRT_32 = 5.656854249492380195206754896838;

    /* dnorm.c:78-82: Morten Welinder's split exp(-x^2/2) for 5 <= |x| < 38.6 */
    private static final double[] A = {
            2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582,
            18154.981253343561249, 0.065682337918207449113};
    private static final double[] B = {
            47.20258190468824187, 976.09855173777669322, 10260.932208618978205,
            45507.789335026729956};
    private static final double[] C = {
            0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979,
            597.27027639480026226, 2494.5375852903726711, 6848.1904505362823326,
            11602.651437647350124, 9842.7148383839780218, 1.0765576773720192317e-8};
    private static final double[] D = {
            22.266688044328115691, 235.38790178262499861, 1519.377599407554805,
            6485.558298266760755, 18615.571640885098091, 34900.952721145977266,
            38912.003286093271411, 19685.429676859990727};
    private static final double[] P = {
            0.21589853405795699, 0.1274011611602473639, 0.022235277870649807,
            0.001421619193227893466, 2.9112874951168792e-5, 0.02307344176494017303};
    private static final double[] Q = {
            1.28426009614491121, 0.468238212480865118, 0.0659881378689285515,
            0.00378239633202758244, 7.29751555083966205e-5};

    /* Branch-hit counters for the oracle coverage report: only allocated with
     * -Ddeseq2.rdist.coverage=true; HITS[i] is named by HIT_NAMES[i]. */
    static final int[] HITS = RDpq.coverageOn() ? new int[32] : null;
    static final String[] HIT_NAMES = {
            "dnorm.NaN", "dnorm.sigma<0", "dnorm.sigma=Inf", "dnorm.Inf_minus_Inf", "dnorm.point_mass",
            "dnorm.x_nonfinite", "dnorm.x_huge", "dnorm.log", "dnorm.direct", "dnorm.underflow",
            "dnorm.split",
            "pnorm_both.NaN", "pnorm_both.central", "pnorm_both.sqrt32", "pnorm_both.far_tail",
            "pnorm_both.large_x",
            "pnorm5.NaN", "pnorm5.Inf_minus_Inf", "pnorm5.sigma<0", "pnorm5.point_mass",
            "pnorm5.x_nonfinite",
            "qnorm5.NaN", "qnorm5.p_invalid", "qnorm5.p_boundary", "qnorm5.sigma<0", "qnorm5.point_mass",
            "qnorm5.central", "qnorm5.log_p_tail", "qnorm5.log_tail", "qnorm5.near_tail",
            "qnorm5.r>=816", "qnorm5.far_tail"};

    static String coverageLine() {
        return RDpq.coverageLine("RPnorm", HITS, HIT_NAMES);
    }

    static void addZeroHits(java.util.List<String> out) {
        RDpq.addZeroHits("RPnorm", HITS, HIT_NAMES, out);
    }

    private static void hit(int index) {
        if (HITS != null) {
            HITS[index]++;
        }
    }

    /* dnorm.c:34-93 */
    public static double dnorm4(double x, double mu, double sigma, boolean giveLog) {
        if (Double.isNaN(x) || Double.isNaN(mu) || Double.isNaN(sigma)) {
            hit(0);                                                 // 0: NaN propagation
            return x + mu + sigma;
        }
        if (sigma < 0) {                                            // 1: ML_WARN_return_NAN
            hit(1);
            return RDpq.ML_NAN;
        }
        if (!Double.isFinite(sigma)) {                              // 2: R_D__0
            hit(2);
            return RDpq.d0(giveLog);
        }
        if (!Double.isFinite(x) && mu == x) {                       // 3: Inf - Inf
            hit(3);
            return RDpq.ML_NAN;
        }
        if (sigma == 0) {                                           // 4: point mass
            hit(4);
            return (x == mu) ? Double.POSITIVE_INFINITY : RDpq.d0(giveLog);
        }
        x = (x - mu) / sigma;

        if (!Double.isFinite(x)) {                                  // 5: R_D__0
            hit(5);
            return RDpq.d0(giveLog);
        }

        x = StrictMath.abs(x);
        if (x >= 2 * StrictMath.sqrt(RDpq.DBL_MAX)) {               // 6: R_D__0
            hit(6);
            return RDpq.d0(giveLog);
        }
        if (giveLog) {                                              // 7: log density
            hit(7);
            return -(M_LN_SQRT_2PI + 0.5 * x * x + RMath.glog(sigma));
        }
        //  M_1_SQRT_2PI = 1 / sqrt(2 * pi)
        if (x < 5) {                                                // 8: direct form
            hit(8);
            return M_1_SQRT_2PI * RMath.gexp(-0.5 * x * x) / sigma;
        }

        /* ELSE:
         *  x*x  may lose upto about two digits accuracy for "large" x
         *  Morten Welinder's proposal for PR#15620
         *  https://bugs.r-project.org/show_bug.cgi?id=15620
         *
         *  -- 1 --  No hoop jumping when we underflow to zero anyway:  */
        if (x > StrictMath.sqrt(-2 * RDpq.M_LN2 * (RDpq.DBL_MIN_EXP + 1 - RDpq.DBL_MANT_DIG))) {
            hit(9);                                                 // 9: underflow to 0
            return 0.;
        }

        /* Now, to get full accurary, split x into two parts,
         *  x = x1+x2, such that |x2| <= 2^-16. */
        hit(10);                                                    // 10: split x1 + x2
        double x1 = RDpq.ldexp(RDpq.forceInt(RDpq.ldexp(x, 16)), -16);
        double x2 = x - x1;
        return M_1_SQRT_2PI / sigma * (RMath.gexp(-0.5 * x1 * x1) * RMath.gexp((-0.5 * x2 - x1) * x2));
    }

    /**
     * pnorm_both (pnorm.c:90-281): returns {cum, ccum}; i_tail = 0 lower,
     * 1 upper, 2 both. A tail that is not requested may hold NaN (it is
     * uninitialized in C).
     */
    public static double[] pnormBoth(double x, int iTail, boolean logP) {
        /* i_tail in {0,1,2} =^= {lower, upper, both} */
        boolean lower = iTail != 1;
        boolean upper = iTail != 0;

        double cum = Double.NaN;
        double ccum = Double.NaN;
        double xden;
        double xnum;
        double temp = Double.NaN;
        double del;
        double xsq;
        if (Double.isNaN(x)) {                                      // 11: NaN
            hit(11);
            return new double[]{x, x};
        }

        /* Consider changing these : */
        double eps = RDpq.DBL_EPSILON * 0.5;

        double y = StrictMath.abs(x);
        if (y <= 0.67448975) { /* qnorm(3/4) = .6744.... -- earlier had 0.66291 */
            hit(12);                                                // 12: |x| <= 0.67448975
            if (y > eps) {
                xsq = x * x;
                xnum = A[4] * xsq;
                xden = xsq;
                for (int i = 0; i < 3; ++i) {
                    xnum = (xnum + A[i]) * xsq;
                    xden = (xden + B[i]) * xsq;
                }
            } else {
                xnum = 0.0;
                xden = 0.0;
            }

            temp = x * (xnum + A[3]) / (xden + B[3]);
            if (lower) {
                cum = 0.5 + temp;
            }
            if (upper) {
                ccum = 0.5 - temp;
            }
            if (logP) {
                if (lower) {
                    cum = RMath.glog(cum);
                }
                if (upper) {
                    ccum = RMath.glog(ccum);
                }
            }
        } else if (y <= M_SQRT_32) {

            /* Evaluate pnorm for 0.674.. = qnorm(3/4) < |x| <= sqrt(32) ~= 5.657 */
            hit(13);                                                // 13: 0.674.. < |x| <= sqrt(32)
            xnum = C[8] * y;
            xden = y;
            for (int i = 0; i < 7; ++i) {
                xnum = (xnum + C[i]) * y;
                xden = (xden + D[i]) * y;
            }
            temp = (xnum + C[7]) / (xden + D[7]);

            /* do_del(y); swap_tail;  -- d_2(_x_) = ldexp(_x_, -1) */
            xsq = RDpq.ldexp(RDpq.trunc(RDpq.ldexp(y, 4)), -4);
            del = (y - xsq) * (y + xsq);
            if (logP) {
                cum = (-xsq * RDpq.ldexp(xsq, -1)) - RDpq.ldexp(del, -1) + RMath.glog(temp);
                if ((lower && x > 0.) || (upper && x <= 0.)) {
                    ccum = RMath.glog1p(-RMath.gexp(-xsq * RDpq.ldexp(xsq, -1))
                            * RMath.gexp(-RDpq.ldexp(del, -1)) * temp);
                }
            } else {
                cum = RMath.gexp(-xsq * RDpq.ldexp(xsq, -1)) * RMath.gexp(-RDpq.ldexp(del, -1)) * temp;
                ccum = 1.0 - cum;
            }
            /* swap_tail */
            if (x > 0.) {/* swap  ccum <--> cum */
                temp = cum;
                if (lower) {
                    cum = ccum;
                }
                ccum = temp;
            }
        } else if ((logP && y < 1e170) /* avoid underflow below */
                || (lower && -37.5193 < x && x < 8.2924)
                || (upper && -8.2924 < x && x < 37.5193)) {

            /* Evaluate pnorm for x in (-37.5, -5.657) union (5.657, 37.5) */
            hit(14);                                                // 14: far tails, continued fraction
            xsq = 1.0 / (x * x); /* (1./x)*(1./x) might be better */
            xnum = P[5] * xsq;
            xden = xsq;
            for (int i = 0; i < 4; ++i) {
                xnum = (xnum + P[i]) * xsq;
                xden = (xden + Q[i]) * xsq;
            }
            temp = xsq * (xnum + P[4]) / (xden + Q[4]);
            temp = (M_1_SQRT_2PI - temp) / y;

            /* do_del(x); swap_tail; */
            xsq = RDpq.ldexp(RDpq.trunc(RDpq.ldexp(x, 4)), -4);
            del = (x - xsq) * (x + xsq);
            if (logP) {
                cum = (-xsq * RDpq.ldexp(xsq, -1)) - RDpq.ldexp(del, -1) + RMath.glog(temp);
                if ((lower && x > 0.) || (upper && x <= 0.)) {
                    ccum = RMath.glog1p(-RMath.gexp(-xsq * RDpq.ldexp(xsq, -1))
                            * RMath.gexp(-RDpq.ldexp(del, -1)) * temp);
                }
            } else {
                cum = RMath.gexp(-xsq * RDpq.ldexp(xsq, -1)) * RMath.gexp(-RDpq.ldexp(del, -1)) * temp;
                ccum = 1.0 - cum;
            }
            /* swap_tail */
            if (x > 0.) {/* swap  ccum <--> cum */
                temp = cum;
                if (lower) {
                    cum = ccum;
                }
                ccum = temp;
            }
        } else { /* large x such that probs are 0 or 1 */
            hit(15);                                                // 15: large x: 0 or 1
            if (x > 0) {
                cum = RDpq.d1(logP);
                ccum = RDpq.d0(logP);
            } else {
                cum = RDpq.d0(logP);
                ccum = RDpq.d1(logP);
            }
        }
        return new double[]{cum, ccum};
    }

    /* pnorm.c:62-87 */
    public static double pnorm5(double x, double mu, double sigma, boolean lowerTail, boolean logP) {
        /* Note: The structure of these checks has been carefully thought through.
         * For example, if x == mu and sigma == 0, we get the correct answer 1. */
        if (Double.isNaN(x) || Double.isNaN(mu) || Double.isNaN(sigma)) {
            hit(16);                                                // 16: NaN propagation
            return x + mu + sigma;
        }
        if (!Double.isFinite(x) && mu == x) {                       // 17: x - mu is NaN
            hit(17);
            return RDpq.ML_NAN;
        }
        if (sigma <= 0) {
            if (sigma < 0) {                                        // 18: ML_WARN_return_NAN
                hit(18);
                return RDpq.ML_NAN;
            }
            /* sigma = 0 : */
            hit(19);                                                // 19: point mass
            return (x < mu) ? RDpq.dt0(lowerTail, logP) : RDpq.dt1(lowerTail, logP);
        }
        double p = (x - mu) / sigma;
        if (!Double.isFinite(p)) {                                  // 20: infinite standardized x
            hit(20);
            return (x < mu) ? RDpq.dt0(lowerTail, logP) : RDpq.dt1(lowerTail, logP);
        }
        x = p;

        double[] both = pnormBoth(x, (lowerTail ? 0 : 1), logP);

        return lowerTail ? both[0] : both[1];
    }

    /* qnorm.c:52-149 */
    public static double qnorm5(double p, double mu, double sigma, boolean lowerTail, boolean logP) {
        if (Double.isNaN(p) || Double.isNaN(mu) || Double.isNaN(sigma)) {
            hit(21);                                                // 21: NaN propagation
            return p + mu + sigma;
        }
        if (RDpq.qP01Invalid(p, logP)) {                            // 22: ML_WARN_return_NAN
            hit(22);
            return RDpq.ML_NAN;
        }
        double boundary = RDpq.qP01Boundary(p, lowerTail, logP, Double.NEGATIVE_INFINITY,
                Double.POSITIVE_INFINITY);                          // 23: R_Q_P01 boundary
        if (!Double.isNaN(boundary)) {
            hit(23);
            return boundary;
        }

        if (sigma < 0) {                                            // 24: ML_WARN_return_NAN
            hit(24);
            return RDpq.ML_NAN;
        }
        if (sigma == 0) {                                           // 25: point mass
            hit(25);
            return mu;
        }

        double p_ = RDpq.dtqIv(p, lowerTail, logP);/* real lower_tail prob. p */
        double q = p_ - 0.5;
        double r;
        double val;

        /*-- use AS 241 --- */
        if (StrictMath.abs(q) <= .425) {/* |p~ - 0.5| <= .425  <==> 0.075 <= p~ <= 0.925 */
            hit(26);                                                // 26: central rational approximation
            r = .180625 - q * q; // = .425^2 - q^2  >= 0
            val = q * (((((((r * 2509.0809287301226727
                    + 33430.575583588128105) * r + 67265.770927008700853) * r
                    + 45921.953931549871457) * r + 13731.693765509461125) * r
                    + 1971.5909503065514427) * r + 133.14166789178437745) * r
                    + 3.387132872796366608)
                    / (((((((r * 5226.495278852854561
                    + 28729.085735721942674) * r + 39307.89580009271061) * r
                    + 21213.794301586595867) * r + 5394.1960214247511077) * r
                    + 687.1870074920579083) * r + 42.313330701600911252) * r + 1.);
        } else { /* closer than 0.075 from {0,1} boundary :
                    *  r := log(p~);  p~ = min(p, 1-p) < 0.075 : */
            if (logP && ((lowerTail && q <= 0) || (!lowerTail && q > 0))) {
                hit(27);                                            // 27: log_p already at hand
                r = p;
            } else {
                hit(28);                                            // 28: log of the small tail
                r = RMath.glog((q > 0) ? RDpq.dtCIv(p, lowerTail, logP) /* 1-p */ : p_ /* = R_DT_Iv(p) ^=  p */);
            }
            //  r = sqrt( - log(min(p,1-p)) )  <==>  min(p, 1-p) = exp( - r^2 ) :
            r = StrictMath.sqrt(-r);
            if (r <= 5.) { /* <==> min(p,1-p) >= exp(-25) ~= 1.3888e-11 */
                hit(29);                                            // 29: AS 241 near tail
                r += -1.6;
                val = (((((((r * 7.7454501427834140764e-4
                        + .0227238449892691845833) * r + .24178072517745061177) * r
                        + 1.27045825245236838258) * r
                        + 3.64784832476320460504) * r + 5.7694972214606914055) * r
                        + 4.6303378461565452959) * r
                        + 1.42343711074968357734)
                        / (((((((r
                        * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r
                        + .0151986665636164571966) * r
                        + .14810397642748007459) * r + .68976733498510000455) * r
                        + 1.6763848301838038494) * r
                        + 2.05319162663775882187) * r + 1.);
            } else if (r >= 816) { // p is *extremly* close to 0 or 1 - only possibly when log_p =TRUE
                // Using the asymptotical formula -- is *not* optimal but uniformly better than branch below
                hit(30);                                            // 30: r >= 816 asymptotic
                val = r * M_SQRT2;
            } else { // p is very close to  0 or 1:  r > 5 <==> min(p,1-p) < exp(-25) = 1.3888..e-11
                hit(31);                                            // 31: AS 241 far tail
                r += -5.;
                val = (((((((r * 2.01033439929228813265e-7
                        + 2.71155556874348757815e-5) * r
                        + .0012426609473880784386) * r + .026532189526576123093) * r
                        + .29656057182850489123) * r
                        + 1.7848265399172913358) * r + 5.4637849111641143699) * r
                        + 6.6579046435011037772)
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
            /* return (q >= 0.)? r : -r ;*/
        }
        return mu + sigma * val;
    }
}
