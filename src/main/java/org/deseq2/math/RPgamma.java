package org.deseq2.math;

/**
 * R 4.1.2 {@code pgamma_raw(x, alph, lower_tail, log_p)} for every valid
 * shape, with the {@code pgamma} wrapper and the {@code dpois_raw} it calls.
 *
 * <p>Line-for-line translation of src/nmath/pgamma.c (logcf, log1pmx,
 * lgamma1p, logspace_add, logspace_sub, dpois_wrap, pgamma_smallx,
 * pd_upper_series, pd_lower_cf, pd_lower_series, dpnorm, ppois_asymp,
 * pgamma_raw, pgamma; lines 52-737) and src/nmath/dpois.c (dpois_raw). The
 * target is the reference x86-64 R build with glibc 2.35 and the default
 * {@link RMath#GLIBC_EXP} setting: on that platform Rmath.h0.in does not remap
 * log1p (HAVE_WORKING_LOG1P) and never remaps expm1, so both are the glibc
 * entry points ({@link RMath#glog1p}, {@link RMath#gexpm1}). lgamma1p here is
 * the complete R algorithm with its logcf acceleration; the |a| &lt; 0.5 branch
 * of {@link RSpecial#lgamma1p} is an out-of-domain approximation that is not
 * used here. dnorm and pnorm come from {@link RPnorm}.</p>
 *
 * <p>Dependency boundary: x and alph are assumed not NaN and alph &gt; 0 by
 * pgamma_raw, exactly as in R; the {@link #pgamma} wrapper handles the rest.
 * logspace_sum of this R version is not translated: it has no caller on the
 * pchisq/qf path (only pnchisq.c calls it) and it accumulates in LDOUBLE.
 * logspace_sub is translated for completeness and likewise has no caller.</p>
 *
 * <p>R sources: Copyright (C) 2000-2019 The R Core Team, 2005-2006 Morten
 * Welinder, 2005-2010 The R Foundation, 2005-2010 Martin Maechler; dpois by
 * Catherine Loader. Translated portions are distributed under GPL version 2 or
 * later.</p>
 */
public strictfp final class RPgamma {
    private RPgamma() {
    }

    /* pgamma.c:61: Scalefactor:= (2^32)^8 = 2^256 = 1.157921e+77 */
    private static final double SCALEFACTOR = 0x1.0p256;
    /* pgamma.c:65: If |x| > |k| * M_cutoff, then log[ exp(-x) * k^x ] =~= -x */
    private static final double M_CUTOFF = RDpq.M_LN2 * RDpq.DBL_MAX_EXP / RDpq.DBL_EPSILON;
    /* Rmath.h0.in M_2PI */
    private static final double M_2PI = 6.283185307179586476925286766559;
    private static final double DBL_EPSILON = RDpq.DBL_EPSILON;
    private static final double DBL_MIN = RDpq.DBL_MIN;

    /* pgamma.c:155-196: coeffs[i] holds (zeta(i+2)-1)/(i+2), i = 0:(N-1), N = 40 */
    private static final int LGAMMA1P_N = 40;
    private static final double[] LGAMMA1P_COEFFS = {
            0.3224670334241132182362075833230126e-0, /* = (zeta(2)-1)/2 */
            0.6735230105319809513324605383715000e-1, /* = (zeta(3)-1)/3 */
            0.2058080842778454787900092413529198e-1,
            0.7385551028673985266273097291406834e-2,
            0.2890510330741523285752988298486755e-2,
            0.1192753911703260977113935692828109e-2,
            0.5096695247430424223356548135815582e-3,
            0.2231547584535793797614188036013401e-3,
            0.9945751278180853371459589003190170e-4,
            0.4492623673813314170020750240635786e-4,
            0.2050721277567069155316650397830591e-4,
            0.9439488275268395903987425104415055e-5,
            0.4374866789907487804181793223952411e-5,
            0.2039215753801366236781900709670839e-5,
            0.9551412130407419832857179772951265e-6,
            0.4492469198764566043294290331193655e-6,
            0.2120718480555466586923135901077628e-6,
            0.1004322482396809960872083050053344e-6,
            0.4769810169363980565760193417246730e-7,
            0.2271109460894316491031998116062129e-7,
            0.1083865921489695409107491757968159e-7,
            0.5183475041970046655121248647057669e-8,
            0.2483674543802478317185008663991718e-8,
            0.1192140140586091207442548202774640e-8,
            0.5731367241678862013330194857961011e-9,
            0.2759522885124233145188149692816341e-9,
            0.1330476437424448948149715720858009e-9,
            0.6422964563838100022082448087644648e-10,
            0.3104424774732227276239215783404066e-10,
            0.1502138408075414217093301048780668e-10,
            0.7275974480239079662504549924814047e-11,
            0.3527742476575915083615072228655483e-11,
            0.1711991790559617908601084114443031e-11,
            0.8315385841420284819798357793954418e-12,
            0.4042200525289440065536008957032895e-12,
            0.1966475631096616490411045679010286e-12,
            0.9573630387838555763782200936508615e-13,
            0.4664076026428374224576492565974577e-13,
            0.2273736960065972320633279596737272e-13,
            0.1109139947083452201658320007192334e-13 /* = (zeta(40+1)-1)/(40+1) */
    };

    /* Branch-hit counters for the oracle coverage report: only allocated with
     * -Ddeseq2.rdist.coverage=true; HITS[i] is named by HIT_NAMES[i]. */
    static final int[] HITS = RDpq.coverageOn() ? new int[52] : null;
    static final String[] HIT_NAMES = {
            "pgamma_raw.x<=0", "pgamma_raw.x=Inf", "pgamma_raw.smallx", "pgamma_raw.upper_series",
            "pgamma_raw.lower_cf.R_D__1", "pgamma_raw.lower_cf", "pgamma_raw.lower_series",
            "pgamma_raw.ppois_asymp", "pgamma_raw.recompute_log",
            "smallx.lower.alph>1", "smallx.lower.log", "smallx.lower.prob", "smallx.upper.log",
            "smallx.upper.prob",
            "pd_lower_cf.y=0", "pd_lower_cf.small_y", "pd_lower_cf.f0>1", "pd_lower_cf.scale_initial",
            "pd_lower_cf.scale_loop", "pd_lower_cf.converged", "pd_lower_cf.nonconvergence",
            "pd_lower_series.cf_term", "pd_lower_series.integer_y",
            "pd_upper_series.log", "pd_upper_series.prob",
            "dpois_wrap.nonfinite_lambda", "dpois_wrap.x>1", "dpois_wrap.M_cutoff", "dpois_wrap.rescaled",
            "dpois_raw.lambda=0,x=0", "dpois_raw.lambda=0,x>0", "dpois_raw.nonfinite_lambda",
            "dpois_raw.x<0", "dpois_raw.x<=lambda*DBL_MIN", "dpois_raw.lambda<x=Inf",
            "dpois_raw.lgammafn", "dpois_raw.stirlerr.log", "dpois_raw.stirlerr.prob",
            "ppois_asymp.log", "ppois_asymp.prob",
            "dpnorm.flip", "dpnorm.asymptotic", "dpnorm.dnorm",
            "log1pmx.direct", "log1pmx.short_series", "log1pmx.logcf",
            "lgamma1p.lgammafn", "lgamma1p.series",
            "pgamma.NaN", "pgamma.invalid", "pgamma.NaN_after_scale", "pgamma.alph=0"};

    static String coverageLine() {
        return RDpq.coverageLine("RPgamma", HITS, HIT_NAMES);
    }

    static void addZeroHits(java.util.List<String> out) {
        RDpq.addZeroHits("RPgamma", HITS, HIT_NAMES, out);
    }

    private static void hit(int index) {
        if (HITS != null) {
            HITS[index]++;
        }
    }

    /* ------------------------------------------------------------------
     * pgamma.c:72-118 logcf: continued fraction
     *   1/i + x/(i+d) + x^2/(i+2*d) + ... ; auxiliary in log1pmx / lgamma1p
     * ------------------------------------------------------------------ */
    static double logcf(double x, double i, double d, double eps) {
        double c1 = 2 * d;
        double c2 = i + d;
        double c4 = c2 + d;
        double a1 = c2;
        double b1 = i * (c2 - i * x);
        double b2 = d * d * x;
        double a2 = c4 * c2 - b2;

        b2 = c4 * b1 - i * b2;

        while (StrictMath.abs(a2 * b1 - a1 * b2) > StrictMath.abs(eps * b1 * b2)) {
            double c3 = c2 * c2 * x;
            c2 += d;
            c4 += d;
            a1 = c4 * a2 - c3 * a1;
            b1 = c4 * b2 - c3 * b1;

            c3 = c1 * c1 * x;
            c1 += d;
            c4 += d;
            a2 = c4 * a1 - c3 * a2;
            b2 = c4 * b1 - c3 * b2;

            if (StrictMath.abs(b2) > SCALEFACTOR) {                 // 56: logcf downscale
                a1 /= SCALEFACTOR;
                b1 /= SCALEFACTOR;
                a2 /= SCALEFACTOR;
                b2 /= SCALEFACTOR;
            } else if (StrictMath.abs(b2) < 1 / SCALEFACTOR) {      // 57: logcf upscale
                a1 *= SCALEFACTOR;
                b1 *= SCALEFACTOR;
                a2 *= SCALEFACTOR;
                b2 *= SCALEFACTOR;
            }
        }

        return a2 / b2;
    }

    /* pgamma.c:120-142: accurate calculation of log(1+x)-x, particularly for small x */
    static double log1pmx(double x) {
        final double minLog1Value = -0.79149064;

        if (x > 1 || x < minLog1Value) {                            // 43: direct
            hit(43);
            return RMath.glog1p(x) - x;
        }
        /* -.791 <= x <= 1 -- expand in [x/(2+x)]^2 =: y */
        double r = x / (2 + x);
        double y = r * r;
        if (StrictMath.abs(x) < 1e-2) {                             // 44: short series
            hit(44);
            final double two = 2;
            return r * ((((two / 9 * y + two / 7) * y + two / 5) * y + two / 3) * y - x);
        }
        hit(45);                                                   // 45: logcf series
        final double tolLogcf = 1e-14;
        return r * (2 * y * logcf(y, 3, 2, tolLogcf) - x);
    }

    /* pgamma.c:145-213: log(gamma(a+1)) accurately also for small a (0 < a < 0.5) */
    public static double lgamma1p(double a) {
        if (StrictMath.abs(a) >= 0.5) {                             // 46: lgammafn branch
            hit(46);
            return RSpecial.lgammafn(a + 1);
        }
        hit(47);                                                   // 47: A&S series branch
        final double eulersConst = 0.5772156649015328606065120900824024;
        /* zeta(N+2)-1 */
        final double c = 0.2273736845824652515226821577978691e-12;
        final double tolLogcf = 1e-14;

        double lgam = c * logcf(-a / 2, LGAMMA1P_N + 2, 1, tolLogcf);
        for (int i = LGAMMA1P_N - 1; i >= 0; i--) {
            lgam = LGAMMA1P_COEFFS[i] - a * lgam;
        }

        return (a * lgam - eulersConst) * a - log1pmx(a);
    }

    /* pgamma.c:224-228: log(exp(logx) + exp(logy)) */
    public static double logspaceAdd(double logx, double logy) {
        return RDpq.fmax2(logx, logy) + RMath.glog1p(RMath.gexp(-StrictMath.abs(logx - logy)));
    }

    /* pgamma.c:238-242: log(exp(logx) - exp(logy)) */
    public static double logspaceSub(double logx, double logy) {
        return logx + RDpq.log1Exp(logy - logx);
    }

    /* dpois.c:38-55: dpois_raw(x, lambda, give_log); x >= 0, lambda >= 0 assumed */
    public static double dpoisRaw(double x, double lambda, boolean giveLog) {
        if (lambda == 0) {
            hit(x == 0 ? 29 : 30);                                  // 29: lambda==0,x==0; 30: lambda==0,x>0
            return (x == 0) ? RDpq.d1(giveLog) : RDpq.d0(giveLog);
        }
        if (!Double.isFinite(lambda)) {                             // 31: infinite lambda
            hit(31);
            return RDpq.d0(giveLog);
        }
        if (x < 0) {                                                // 32: negative x
            hit(32);
            return RDpq.d0(giveLog);
        }
        if (x <= lambda * DBL_MIN) {                                // 33: x <= lambda*DBL_MIN
            hit(33);
            return RDpq.dExp(-lambda, giveLog);
        }
        if (lambda < x * DBL_MIN) {
            if (!Double.isFinite(x)) {                              // 34: lambda < x = +Inf
                hit(34);
                return RDpq.d0(giveLog);
            }
            hit(35);                                                // 35: lgammafn form
            return RDpq.dExp(-lambda + x * RMath.glog(lambda) - RSpecial.lgammafn(x + 1), giveLog);
        }
        hit(giveLog ? 36 : 37);                                     // 36/37: stirlerr + bd0 form
        double f = M_2PI * x;
        double p = -RSpecial.stirlerr(x) - RSpecial.bd0(x, lambda);
        /* dpq.h R_D_fexp: preserve both the association and the sqrt divisor */
        return giveLog ? -0.5 * RMath.glog(f) + p : RMath.gexp(p) / StrictMath.sqrt(f);
    }

    /* pgamma.c:281-304: dpois_wrap(x__1, lambda) := dpois(x__1 - 1, lambda) */
    static double dpoisWrap(double xPlusOne, double lambda, boolean giveLog) {
        if (!Double.isFinite(lambda)) {                             // 25: R_D__0
            hit(25);
            return RDpq.d0(giveLog);
        }
        if (xPlusOne > 1) {                                         // 26: dpois_raw(x_plus_1 - 1, .)
            hit(26);
            return dpoisRaw(xPlusOne - 1, lambda, giveLog);
        }
        if (lambda > StrictMath.abs(xPlusOne - 1) * M_CUTOFF) {     // 27: R_D_exp(-lambda - lgammafn)
            hit(27);
            return RDpq.dExp(-lambda - RSpecial.lgammafn(xPlusOne), giveLog);
        }
        hit(28);                                                    // 28: dpois_raw(x_plus_1, .) rescaled
        double d = dpoisRaw(xPlusOne, lambda, giveLog);
        return giveLog ? d + RMath.glog(xPlusOne / lambda) : d * (xPlusOne / lambda);
    }

    /* pgamma.c:308-362: Abramowitz and Stegun 6.5.29 [right] */
    private static double pgammaSmallX(double x, double alph, boolean lowerTail, boolean logP) {
        double sum = 0;
        double c = alph;
        double n = 0;
        double term;

        /*
         * Relative to 6.5.29 all terms have been multiplied by alph
         * and the first, thus being 1, is omitted.
         */
        do {
            n++;
            c *= -x / n;
            term = c / (alph + n);
            sum += term;
        } while (StrictMath.abs(term) > DBL_EPSILON * StrictMath.abs(sum));

        if (lowerTail) {
            double f1 = logP ? RMath.glog1p(sum) : 1 + sum;
            double f2;
            if (alph > 1) {                                         // 9: lower, alph > 1
                hit(9);
                f2 = dpoisRaw(alph, x, logP);
                f2 = logP ? f2 + x : f2 * RMath.gexp(x);
            } else if (logP) {                                      // 10: lower, alph <= 1, log
                hit(10);
                f2 = alph * RMath.glog(x) - lgamma1p(alph);
            } else {                                                // 11: lower, alph <= 1, probability
                hit(11);
                f2 = RMath.gpow(x, alph) / RMath.gexp(lgamma1p(alph));
            }
            return logP ? f1 + f2 : f1 * f2;
        }
        double lf2 = alph * RMath.glog(x) - lgamma1p(alph);
        if (logP) {                                                 // 12: upper, log
            hit(12);
            return RDpq.log1Exp(RMath.glog1p(sum) + lf2);
        }
        hit(13);                                                    // 13: upper, probability (expm1)
        double f1m1 = sum;
        double f2m1 = RMath.gexpm1(lf2);
        return -(f1m1 + f2m1 + f1m1 * f2m1);
    }

    /* pgamma.c:363-382 */
    private static double pdUpperSeries(double x, double y, boolean logP) {
        double term = x / y;
        double sum = term;

        do {
            y++;
            term *= x / y;
            sum += term;
        } while (term > sum * DBL_EPSILON);

        hit(logP ? 23 : 24);                                        // 23/24: pd_upper_series log / probability
        return logP ? RMath.glog(sum) : sum;
    }

    /* pgamma.c:387-459: scaled upper-tail F_gamma continued fraction */
    static double pdLowerCf(double y, double d) {
        double f = 0;
        double of;
        double f0;

        if (y == 0) {                                               // 14: y == 0
            hit(14);
            return 0;
        }

        f0 = y / d;
        /* Needed, e.g. for pgamma(10^c(100,295), shape= 1.1, log=TRUE): */
        if (StrictMath.abs(y - 1) < StrictMath.abs(d) * DBL_EPSILON) {   // 15: very small 'y'
            hit(15);
            return f0;
        }

        if (f0 > 1.) {                                              // 16: f0 clamped to 1
            hit(16);
            f0 = 1.;
        }
        double c2 = y;
        double c4 = d; /* original (y,d), *not* potentially scaled ones! */

        double a1 = 0;
        double b1 = 1;
        double a2 = y;
        double b2 = d;

        while (b2 > SCALEFACTOR) {                                  // 17: NEEDED_SCALE before iterating
            hit(17);
            a1 /= SCALEFACTOR;
            b1 /= SCALEFACTOR;
            a2 /= SCALEFACTOR;
            b2 /= SCALEFACTOR;
        }

        double i = 0;
        of = -1.; /* far away */
        while (i < 200000) {                                        /* max_it */

            i++;
            c2--;
            double c3 = i * c2;
            c4 += 2;
            /* c2 = y - i, c3 = i(y - i), c4 = d + 2i, for i odd */
            a1 = c4 * a2 + c3 * a1;
            b1 = c4 * b2 + c3 * b1;

            i++;
            c2--;
            c3 = i * c2;
            c4 += 2;
            /* c2 = y - i, c3 = i(y - i), c4 = d + 2i, for i even */
            a2 = c4 * a1 + c3 * a2;
            b2 = c4 * b1 + c3 * b2;

            if (b2 > SCALEFACTOR) {                                 // 18: NEEDED_SCALE in the loop
                hit(18);
                a1 /= SCALEFACTOR;
                b1 /= SCALEFACTOR;
                a2 /= SCALEFACTOR;
                b2 /= SCALEFACTOR;
            }

            if (b2 != 0) {
                f = a2 / b2;
                /* convergence check: relative; "absolute" for very small f : */
                if (StrictMath.abs(f - of) <= DBL_EPSILON * RDpq.fmax2(f0, StrictMath.abs(f))) {
                    hit(19);                                        // 19: converged
                    return f;
                }
                of = f;
            }
        }

        // R warns "NON-convergence in pgamma()'s pd_lower_cf()" and returns the last iterate.
        hit(20);                                                    // 20: NON-convergence
        return f;
    }

    /* pgamma.c:462-502 */
    static double pdLowerSeries(double lambda, double y) {
        double term = 1;
        double sum = 0;

        while (y >= 1 && term > sum * DBL_EPSILON) {
            term *= y / lambda;
            sum += term;
            y--;
        }

        if (y != StrictMath.floor(y)) {                             // 21: y not int: pd_lower_cf term
            hit(21);
            /*
             * The series does not converge as the terms start getting
             * bigger (besides flipping sign) for y < -lambda.
             */
            /* FIXME: in quite few cases, adding term*f has no effect (f too small)
             *	  and is unnecessary e.g. for pgamma(4e12, 121.1) */
            double f = pdLowerCf(y, lambda + 1 - y);
            sum += term * f;
        } else {
            hit(22);                                                // 22: integer y: no continued fraction
        }

        return sum;
    }

    /* pgamma.c:513-548: dnorm(x, 0, 1, FALSE) / pnorm(x, 0, 1, lower_tail, FALSE) */
    private static double dpnorm(double x, boolean lowerTail, double lp) {
        /*
         * So as not to repeat a pnorm call, we expect
         *	 lp == pnorm (x, 0, 1, lower_tail, TRUE)
         * but use it only in the non-critical case where either x is small
         * or p==exp(lp) is close to 1.
         */
        if (x < 0) {                                                // 40: x < 0: flip the tail
            hit(40);
            x = -x;
            lowerTail = !lowerTail;
        }

        if (x > 10 && !lowerTail) {                                 // 41: asymptotic series
            hit(41);
            double term = 1 / x;
            double sum = term;
            double x2 = x * x;
            double i = 1;

            do {
                term *= -i / x2;
                sum += term;
                i += 2;
            } while (StrictMath.abs(term) > DBL_EPSILON * sum);

            return 1 / sum;
        }
        hit(42);                                                    // 42: dnorm / exp(lp)
        double d = RPnorm.dnorm4(x, 0., 1., false);
        return d / RMath.gexp(lp);
    }

    /* pgamma.c:555-639: asymptotic expansion for P(Poisson <= x) */
    private static double ppoisAsymp(double x, double lambda, boolean lowerTail, boolean logP) {
        /* 1-indexed as in R: slot 0 is the placeholder */
        double[] coefsA = {0, 2 / 3., -4 / 135., 8 / 2835., 16 / 8505., -8992 / 12629925.,
                -334144 / 492567075., 698752 / 1477701225.};
        double[] coefsB = {0, 1 / 12., 1 / 288., -139 / 51840., -571 / 2488320.,
                163879 / 209018880., 5246819 / 75246796800., -534703531 / 902961561600.};

        double dfm = lambda - x;
        /* If lambda is large, the distribution is highly concentrated
           about lambda.  So representation error in x or lambda can lead
           to arbitrarily large values of pt_ and hence divergence of the
           coefficients of this approximation.
        */
        double pt = -log1pmx(dfm / x);
        double s2pt = StrictMath.sqrt(2 * x * pt);
        if (dfm < 0) {
            s2pt = -s2pt;
        }

        double res12 = 0;
        double res1Iq = StrictMath.sqrt(x);
        double res1Term = res1Iq;
        double res2Iq = s2pt;
        double res2Term = s2pt;
        for (int i = 1; i < 8; i++) {
            res12 += res1Iq * coefsA[i];
            res12 += res2Iq * coefsB[i];
            res1Term *= pt / i;
            res2Term *= 2 * pt / (2 * i + 1);
            res1Iq = res1Iq / x + res1Term;
            res2Iq = res2Iq / x + res2Term;
        }

        double elfb = x;
        double elfbTerm = 1;
        for (int i = 1; i < 8; i++) {
            elfb += elfbTerm * coefsB[i];
            elfbTerm /= x;
        }
        if (!lowerTail) {
            elfb = -elfb;
        }

        double f = res12 / elfb;

        double np = RPnorm.pnorm5(s2pt, 0.0, 1.0, !lowerTail, logP);

        if (logP) {                                                 // 38: log_p: dpnorm
            hit(38);
            double nDOverP = dpnorm(s2pt, !lowerTail, np);
            return np + RMath.glog1p(f * nDOverP);
        }
        hit(39);                                                    // 39: probability: dnorm
        double nd = RPnorm.dnorm4(s2pt, 0., 1., false);

        return np + f * nd;
    }

    /* pgamma.c:641-718: here (x, alph) are not NA and alph > 0 */
    public static double pgammaRaw(double x, double alph, boolean lowerTail, boolean logP) {
        /* R_P_bounds_01(x, 0., ML_POSINF) */
        if (x <= 0) {                                               // 0: R_DT_0
            hit(0);
            return RDpq.dt0(lowerTail, logP);
        }
        if (x >= Double.POSITIVE_INFINITY) {                        // 1: R_DT_1
            hit(1);
            return RDpq.dt1(lowerTail, logP);
        }

        double res;
        if (x < 1) {                                                // 2: pgamma_smallx
            hit(2);
            res = pgammaSmallX(x, alph, lowerTail, logP);
        } else if (x <= alph - 1 && x < 0.8 * (alph + 50)) {        // 3: alph 'large': pd_upper_series
            hit(3);
            double sum = pdUpperSeries(x, alph, logP);/* = x/alph + o(x/alph) */
            double d = dpoisWrap(alph, x, logP);
            if (!lowerTail) {
                res = logP ? RDpq.log1Exp(d + sum) : 1 - d * sum;
            } else {
                res = logP ? sum + d : sum * d;
            }
        } else if (alph - 1 < x && alph < 0.8 * (x + 50)) {         /* incl. large x compared to alph */
            double sum;
            double d = dpoisWrap(alph, x, logP);
            if (alph < 1) {
                if (x * DBL_EPSILON > 1 - alph) {                   // 4: R_D__1
                    hit(4);
                    sum = RDpq.d1(logP);
                } else {                                            // 5: pd_lower_cf
                    hit(5);
                    double f = pdLowerCf(alph, x - (alph - 1)) * x / alph;
                    /* = [alph/(x - alph+1) + o(alph/(x-alph+1))] * x/alph = 1 + o(1) */
                    sum = logP ? RMath.glog(f) : f;
                }
            } else {                                                // 6: pd_lower_series
                hit(6);
                sum = pdLowerSeries(x, alph - 1);/* = (alph-1)/x + o((alph-1)/x) */
                sum = logP ? RMath.glog1p(sum) : 1 + sum;
            }
            if (!lowerTail) {
                res = logP ? sum + d : sum * d;
            } else {
                res = logP ? RDpq.log1Exp(d + sum) : 1 - d * sum;
            }
        } else { /* x >= 1 and x fairly near alph. */               // 7: ppois_asymp
            hit(7);
            res = ppoisAsymp(alph - 1, x, !lowerTail, logP);
        }

        /*
         * We lose a fair amount of accuracy to underflow in the cases
         * where the final result is very close to DBL_MIN.	 In those
         * cases, simply redo via log space.
         */
        if (!logP && res < DBL_MIN / DBL_EPSILON) {                  // 8: recompute via log
            hit(8);
            /* with(.Machine, double.xmin / double.eps) #|-> 1.002084e-292 */
            return RMath.gexp(pgammaRaw(x, alph, lowerTail, true));
        }
        return res;
    }

    /* pgamma.c:720-737 */
    public static double pgamma(double x, double alph, double scale, boolean lowerTail, boolean logP) {
        if (Double.isNaN(x) || Double.isNaN(alph) || Double.isNaN(scale)) {   // 48: NaN propagation
            hit(48);
            return x + alph + scale;
        }
        if (alph < 0. || scale <= 0.) {                             // 49: ML_WARN_return_NAN
            hit(49);
            return RDpq.ML_NAN;
        }
        x /= scale;
        if (Double.isNaN(x)) { /* eg. original x = scale = +Inf */  // 50: NaN after scaling
            hit(50);
            return x;
        }
        if (alph == 0.) { /* limit case; useful e.g. in pnchisq() */   // 51: point mass
            hit(51);
            return (x <= 0) ? RDpq.dt0(lowerTail, logP) : RDpq.dt1(lowerTail, logP);
        }
        return pgammaRaw(x, alph, lowerTail, logP);
    }
}
