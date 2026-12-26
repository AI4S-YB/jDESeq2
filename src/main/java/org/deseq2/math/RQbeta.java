package org.deseq2.math;

import static java.lang.Math.abs;
import static org.deseq2.math.RDpq.M_LN2;
import static org.deseq2.math.RMath.gexp;
import static org.deseq2.math.RMath.gexpm1;
import static org.deseq2.math.RMath.glog;
import static org.deseq2.math.RMath.glog1p;

/**
 * R 4.1.2 src/nmath/qbeta.c, public qbeta path: automatic tail selection,
 * cutoff -5, four free Newton steps, and the quantile on the original scale.
 * logP refers to the input, not the result. The internal two-output and
 * log-quantile modes of qbeta_raw are not part of this interface.
 *
 * <p>AS 109 (Cran, Martin and Thomas), Remarks AS R19 and R83. Copyright
 * (C) 1979 and later Royal Statistical Society, 1995-1996 Robert Gentleman
 * and Ross Ihaka, 1998-2018 The R Core Team. GPL-2.0-or-later.</p>
 */
public strictfp final class RQbeta {
    private RQbeta() {}

    private static final double LOG_CUT = -5;
    private static final int FREE_STEPS = 4;
    private static final double VERY_MIN = RDpq.DBL_MIN / 4;
    // Keep both literals from qbeta.c:79-80, not log(VERY_MIN).
    private static final double LOG_VERY_MIN = M_LN2 * (RDpq.DBL_MIN_EXP - 2);
    private static final double LOG_EPS = M_LN2 * (1 - RDpq.DBL_MANT_DIG);
    private static final double FPU = 3e-308;
    private static final double P_HI = 1 - 2.22e-16;

    private static final String[] HIT_NAMES = {
            "NA", "NaN", "invalidShape", "boundary0", "boundary1", "invalidP", "twoPointMass", "mass0", "mass1", "massHalf",
            "initial.lower", "initial.swap", "left.corrected", "left.uncorrected", "Carter", "Carter.largeW", "AS64",
            "AS65", "AS65.invalid", "AS64.power", "AS64.rational", "swapBack", "swapNow", "left.probe", "left.minimum",
            "left.zero", "left.clamp", "badInit.minusInf", "badInit.other", "Newton.logX", "Newton.x", "Newton.logX.nonfinite",
            "Newton.x.invalid", "Newton.constrain", "Newton.backtrack", "Newton.accuracy", "Newton.delta", "Newton.lostX",
            "Newton.limit", "stuck.floor", "stuck.keep", "logX.finalCorrection", "pbetaRaw.badX"};
    private static final int[] HITS = RDpq.coverageOn() ? new int[HIT_NAMES.length] : null;
    private static void hit(int i) { if (HITS != null) HITS[i]++; }
    static String coverageLine() { return RDpq.coverageLine("RQbeta", HITS, HIT_NAMES); }
    static void addZeroHits(java.util.List<String> out) { RDpq.addZeroHits("RQbeta", HITS, HIT_NAMES, out); }

    public static double qbeta(double p, double a, double b, boolean lowerTail, boolean logP) {
        if (RDpq.isNA(p) || RDpq.isNA(a) || RDpq.isNA(b)) {
            hit(0);
            return RDpq.NA_REAL;
        }
        if (Double.isNaN(p) || Double.isNaN(a) || Double.isNaN(b)) {
            hit(1);
            return RDpq.ML_NAN;
        }
        if (a < 0 || b < 0) {
            hit(2);
            return RDpq.ML_NAN;
        }
        if (p == RDpq.dt0(lowerTail, logP)) {
            hit(3);
            return 0;
        }
        if (p == RDpq.dt1(lowerTail, logP)) {
            hit(4);
            return 1;
        }
        if (RDpq.qP01Invalid(p, logP)) {
            hit(5);
            return RDpq.ML_NAN;
        }
        if (a == 0 || b == 0 || !Double.isFinite(a) || !Double.isFinite(b)) {
            if (a == 0 && b == 0) {
                hit(6);
                // R compares the supplied p, not its lower-tail conversion.
                double half = RDpq.dHalf(logP);
                return p < half ? 0 : p > half ? 1 : 0.5;
            }
            if (a == 0 || a / b == 0) {
                hit(7);
                return 0;
            }
            if (b == 0 || b / a == 0) {
                hit(8);
                return 1;
            }
            hit(9);
            return 0.5;
        }

        double lower = RDpq.dtqIv(p, lowerTail, logP);
        double lb = RBeta.lbeta(a, b);
        boolean swap = lower > 0.5;
        hit(swap ? 11 : 10);
        double tail = swap ? RDpq.dtCIv(p, lowerTail, logP) : lower;
        double logTail = swap ? RDpq.dtClog(p, lowerTail, logP) : RDpq.dtLog(p, lowerTail, logP);
        double pp = swap ? b : a;
        double qq = swap ? a : b;
        // acu is computed once, before any later tail reversal.
        double acu = RDpq.fmax2(1e-300, RMath.gpow(10, -13 - 2.5 / (pp * pp) - 0.5 / (tail * tail)));
        double u0 = (logTail + glog(pp) + lb) / pp;
        double u, x;
        if (M_LN2 * RDpq.DBL_MIN_EXP < u0 && u0 < -0.01
                && u0 < (0.2 * LOG_EPS - glog(abs(pp * (1 - qq) * (2 - qq) / (2 * (pp + 2))))) / 2) {
            double r = pp * (1 - qq) / (pp + 1) * gexp(u0);
            hit(r > -1 ? 12 : 13);
            u = r > -1 ? u0 - glog1p(r) / pp : u0;
            x = gexp(u);
            // This branch jumps directly to L_Newton, even when u >= LOG_CUT.
            return refine(x, u, x, true, swap, logP, tail, logTail, pp, qq, lb, acu);
        }

        double r = Math.sqrt(-2 * logTail);
        double y = r - (2.30753 + 0.27061 * r) / (1 + (0.99229 + 0.04481 * r) * r);
        if (pp > 1 && qq > 1) {
            hit(14);
            r = (y * y - 3) / 6;
            double s = 1.0 / (pp + pp - 1);
            double t = 1.0 / (qq + qq - 1);
            double h = 2.0 / (s + t);
            double w = y * Math.sqrt(h + r) / h - (t - s) * (r + 5.0 / 6 - 2 / (3 * h));
            if (w > 300) {
                hit(15);
                t = w + w + glog(qq) - glog(pp);
                u = t <= 18 ? -glog1p(gexp(t)) : -t - gexp(-t);
                x = gexp(u);
            } else {
                double ew = gexp(w + w);
                x = pp / (pp + qq * ew);
                u = -glog1p(qq / pp * ew);
            }
        } else {
            hit(16);
            r = qq + qq;
            double t = 1.0 / (3 * Math.sqrt(qq));
            t = r * RDpq.powDi(1 + t * (-t + y), 3);
            double s = 4 * pp + r - 2;
            if (t == 0 || (t < 0 && s >= t)) {
                double logOther = swap ? RDpq.dtLog(p, lowerTail, logP) : RDpq.dtClog(p, lowerTail, logP);
                double xx = (logOther + glog(qq) + lb) / qq;
                if (xx <= 0) {
                    hit(17);
                    x = -gexpm1(xx);
                    u = RDpq.log1Exp(xx);
                } else {
                    hit(18);
                    x = 0;
                    u = Double.NEGATIVE_INFINITY;
                }
            } else {
                t = s / t;
                if (t <= 1) {
                    hit(19);
                    u = u0;
                    x = gexp(u);
                } else {
                    hit(20);
                    x = 1 - 2 / (t + 1);
                    u = glog1p(-2 / (t + 1));
                }
            }
        }
        if ((swap && u >= -gexp(LOG_CUT)) || (!swap && u >= -gexp(4 * LOG_CUT) && pp / qq < 1000)) {
            hit(swap ? 21 : 22);
            swap = !swap;
            tail = swap ? RDpq.dtCIv(p, lowerTail, logP) : lower;
            logTail = swap ? RDpq.dtClog(p, lowerTail, logP) : RDpq.dtLog(p, lowerTail, logP);
            pp = swap ? b : a;
            qq = swap ? a : b;
            u = RDpq.log1Exp(u);
            x = gexp(u);
        }
        boolean logX = u < LOG_CUT;
        boolean badU = !Double.isFinite(u);
        boolean badInit = badU || x > P_HI;
        double tx = x;
        if (badU || u < LOG_CUT) {
            hit(23);
            double w = cdf(VERY_MIN, pp, qq, logP);
            if (w > (logP ? logTail : tail)) {
                if (logP || abs(w - tail) < abs(0 - tail)) {
                    hit(24);
                    if (logP) return swap ? -gexpm1(LOG_VERY_MIN) : gexp(LOG_VERY_MIN);
                    return swap ? 1 - VERY_MIN : VERY_MIN;
                }
                hit(25);
                return swap ? 1 : 0;
            }
            if (u < LOG_VERY_MIN) {
                hit(26);
                u = LOG_VERY_MIN;
                x = VERY_MIN;
            }
        }
        if (badInit && !(logX && tx > 0)) {
            if (u == Double.NEGATIVE_INFINITY) {
                hit(27);
                u = M_LN2 * RDpq.DBL_MIN_EXP;
                x = RDpq.DBL_MIN;
            } else {
                hit(28);
                x = x > 1.1 ? 0.5 : (x < FPU ? gexp(u) : P_HI);
                if (badU) u = glog(x);
            }
        }
        return refine(x, u, tx, logX, swap, logP, tail, logTail, pp, qq, lb, acu);
    }

    // With positive finite shapes the public pbeta agrees with pbeta_raw on [0,1].
    // Outside it, bratio returns R_D__0 on invalid x (including NaN), not R_DT_1.
    private static double cdf(double x, double pp, double qq, boolean logP) {
        if (!(x >= 0 && x <= 1)) {
            hit(42);
            return RDpq.d0(logP);
        }
        return RBeta.pbeta(x, pp, qq, true, logP);
    }

    private static double stepX(double x, double y, boolean logP, double tail, double logTail,
                                double lb, double r, double t) {
        return logP ? (y - logTail) * gexp(y + lb + r * glog(x) + t * glog1p(-x))
                : (y - tail) * gexp(lb + r * glog(x) + t * glog1p(-x));
    }

    // qbeta.c:410-603. In logX mode next is u_n; in x mode it is tx.
    private static double refine(double x, double u, double tx, boolean logX, boolean swap, boolean logP,
                                 double tail, double logTail, double pp, double qq, double lb, double acu) {
        hit(logX ? 29 : 30);
        double r = 1 - pp, t = 1 - qq;
        double last = 0, prev = 1, adj = 1, y = -1;
        double next = logX ? 1 : tx;
        boolean logCdf = logP || logX;
        int i;
        outer:
        for (i = 0; i < 1000; i++) {
            y = cdf(x, pp, qq, logCdf);
            double w;
            if (logX) {
                w = y == Double.NEGATIVE_INFINITY ? 0
                        : (y - logTail) * gexp(y - u + lb + r * u + t * RDpq.log1Exp(u));
                if (!Double.isFinite(w)) {
                    hit(31);
                    break;
                }
            } else {
                if (!Double.isFinite(y) && !(logP && y == Double.NEGATIVE_INFINITY)) {
                    hit(32);
                    return RDpq.ML_NAN;
                }
                w = stepX(x, y, logP, tail, logTail, lb, r, t);
            }
            if (i >= FREE_STEPS && w * last <= 0) {
                hit(33);
                prev = RDpq.fmax2(abs(adj), FPU);
            }
            double g = 1;
            for (int j = 0; j < 1000; j++) {
                adj = g * w;
                if ((!logX && i < FREE_STEPS) || abs(adj) < prev) {
                    next = (logX ? u : x) - adj;
                    if (logX ? next <= 0 : 0 <= next && next <= 1) {
                        if (prev <= acu || abs(w) <= acu) {
                            hit(35);
                            break outer;
                        }
                        if (logX || (next != 0 && next != 1)) break;
                    }
                }
                if (j == 0) hit(34);
                g /= 3;
            }
            if (logX) {
                if (RDpq.fmin2(abs(adj), abs(next - u)) <= 4e-16 * abs(next + u)) {
                    hit(36);
                    break;
                }
                u = next;
                x = gexp(u);
            } else {
                if (abs(next - x) <= 4e-16 * (next + x)) {
                    hit(36);
                    break;
                }
                x = next;
                if (next == 0) {
                    hit(37);
                    break;
                }
            }
            last = w;
        }
        if (i == 1000) hit(38);
        if (!logX) tx = next;
        // R returns the last iterate on nonconvergence. If stuck on the left,
        // it compares the smallest trial point instead of taking another step.
        if (logCdf ? y == Double.NEGATIVE_INFINITY : y == 0) {
            double w = cdf(VERY_MIN, pp, qq, logCdf);
            if (logCdf || abs(w - tail) <= abs(y - tail)) {
                hit(39);
                tx = VERY_MIN;
                if (logX) return swap ? -gexpm1(LOG_VERY_MIN) : gexp(LOG_VERY_MIN);
            } else {
                hit(40);
            }
        } else if (logX) {
            hit(41);
            x = gexp(next);
            y = cdf(x, pp, qq, logP);
            tx = x - stepX(x, y, logP, tail, logTail, lb, r, t);
        }
        return swap ? 1 - tx : tx;
    }
}
