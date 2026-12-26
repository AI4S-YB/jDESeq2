package org.deseq2.math;

import static java.lang.Math.abs;
import static java.lang.Math.max;
import static java.lang.Math.min;
import static java.lang.Math.sqrt;
import static org.deseq2.math.RMath.gexp;
import static org.deseq2.math.RMath.glog;
import static org.deseq2.math.RMath.glog1p;
import static org.deseq2.math.RMath.gpow;

/**
 * Incomplete beta ratio. R 4.1.2 src/nmath/toms708.c, derived from ACM
 * Algorithm 708 (DiDonato and Morris, TOMS 18, 1992, pp. 360-373), with
 * R Core Team's log-probability and underflow handling. GPL-2.0-or-later.
 *
 * <p>Only the requested tail is returned. All series limits and the
 * arithmetic grouping of the ancillary routines are from this version of R.
 * As in the other numerical translations, R warnings are not emitted.</p>
 */
final strictfp class RToms708 {
    private RToms708() {}

    // toms708.c redefines R_Log1_Exp using its own rexpm1, not libm expm1.
    private static double complementLog(double x) {
        return x > -RDpq.M_LN2 ? glog(-rexpm1(x)) : glog1p(-gexp(x));
    }

    private static double tail(double w, boolean direct, boolean logP) {
        return direct ? w : (logP ? complementLog(w) : 0.5 - w + 0.5);
    }

    // L_end_from_w, L_end_from_w1: w was computed on the original scale.
    private static double fromProbability(double w, boolean direct, boolean logP) {
        return direct ? (logP ? glog(w) : w) : RDpq.dClog(w, logP);
    }

    // bratio:73. Keep the supplied complement, not a recomputed 1 - x.
    static double bratio(double a, double b, double x, double y, boolean lowerTail, boolean logP) {
        // The C routine initializes both tails to R_D__0 for input errors.
        if (!(a >= 0 && b >= 0 && x >= 0 && x <= 1 && y >= 0 && y <= 1)
                || (a == 0 && b == 0) || abs(x + y - 0.5 - 0.5) > 3 * RDpq.DBL_EPSILON) {
            return RDpq.d0(logP);
        }
        if (x == 0.) return a == 0. ? RDpq.d0(logP) : RDpq.dt0(lowerTail, logP);
        if (y == 0.) return b == 0. ? RDpq.d0(logP) : RDpq.dt1(lowerTail, logP);
        if (a == 0.) return RDpq.dt1(lowerTail, logP);
        if (b == 0.) return RDpq.dt0(lowerTail, logP);
        final double eps = 1e-15;
        if (max(a, b) < eps * .001) {
            if (!logP) return lowerTail ? b / (a + b) : a / (a + b);
            if (a < b) return lowerTail ? glog1p(-a / (a + b)) : glog(a / (a + b));
            return lowerTail ? glog(b / (a + b)) : glog1p(-b / (a + b));
        }
        if (min(a, b) <= 1.) {
            return x > 0.5 ? smallShape(b, a, y, x, !lowerTail, logP, eps)
                           : smallShape(a, b, x, y, lowerTail, logP, eps);
        }
        double lambda = Double.isFinite(a + b)
                ? (a > b ? (a + b) * y - b : a - (a + b) * x) : a * y - b * x;
        return lambda < 0 ? largeShapes(b, a, y, x, -lambda, !lowerTail, logP, eps)
                          : largeShapes(a, b, x, y, lambda, lowerTail, logP, eps);
    }

    // bratio: min(a,b) <= 1, after swapping so x <= 1/2.
    private static double smallShape(double a, double b, double x, double y,
                                     boolean lower, boolean logP, double eps) {
        if (b < min(eps, eps * a)) return tail(fpser(a, b, x, eps, logP), lower, logP);
        if (a < min(eps, eps * b) && b * x <= 1.) {
            return fromProbability(apser(a, b, x, eps), !lower, logP);
        }
        if (max(a, b) > 1.) {
            if (b <= 1.) return tail(bpser(a, b, x, eps, logP), lower, logP);
            if (x >= 0.29) return tail(bpser(b, a, y, eps, logP), !lower, logP);
            if (x < 0.1 && gpow(x * b, a) <= 0.7) {
                return tail(bpser(a, b, x, eps, logP), lower, logP);
            }
        } else {
            if (a >= min(0.2, b) || gpow(x, a) <= 0.9) {
                return tail(bpser(a, b, x, eps, logP), lower, logP);
            }
            if (x >= 0.3) return tail(bpser(b, a, y, eps, logP), !lower, logP);
        }
        boolean didBup = b <= 15.;
        double w1 = 0.;
        if (didBup) {
            w1 = bup(b, a, y, x, 20, eps, false);
            b += 20;
        }
        w1 = bgrat(b, a, y, x, w1, 15 * eps, false);
        if (w1 == 0 || (0 < w1 && w1 < RDpq.DBL_MIN)) {
            // L131: redo the sum on log scale, even for non-log output.
            w1 = didBup ? bup(b - 20, a, y, x, 20, eps, true) : Double.NEGATIVE_INFINITY;
            w1 = bgrat(b, a, y, x, w1, 15 * eps, true);
            if (logP) return lower ? complementLog(w1) : w1;
            return lower ? -RMath.gexpm1(w1) : gexp(w1);
        }
        return fromProbability(w1, !lower, logP);
    }

    // bratio L30: a,b > 1, after choosing the sign of lambda.
    private static double largeShapes(double a, double b, double x, double y, double lambda,
                                      boolean lower, boolean logP, double eps) {
        if (b >= 40.) {
            double m = min(a, b);
            double w = m <= 100. || lambda > m * 0.03
                    ? bfrac(a, b, x, y, lambda, eps * 15., logP)
                    : basym(a, b, lambda, eps * 100., logP);
            return tail(w, lower, logP);
        }
        if (b * x <= 0.7 || (logP && lambda > 650.)) {
            return tail(bpser(a, b, x, eps, logP), lower, logP);
        }
        // L140: reduce b to (0, 1], then sum the difference and the remainder.
        int n = (int) b;
        b -= n;
        if (b == 0.) {
            --n;
            b = 1.;
        }
        double w = bup(b, a, y, x, n, eps, false);
        if (w < RDpq.DBL_MIN && logP) return tail(bpser(a, b + n, x, eps, true), lower, true);
        if (x <= 0.7) {
            w += bpser(a, b, x, eps, false);
        } else {
            if (a <= 15.) {
                w += bup(a, b, x, y, 20, eps, false);
                a += 20;
            }
            w = bgrat(a, b, x, y, w, 15 * eps, false);
        }
        return fromProbability(w, lower, logP);
    }

    // toms708.c:426. I_x(a,b) for b < min(eps, eps*a), x <= 1/2.
    private static double fpser(double a, double b, double x, double eps, boolean logP) {
        double ans, c, s, t, an, tol;
        if (logP) {
            ans = a * glog(x);
        } else if (a > eps * 0.001) {
            t = a * glog(x);
            if (t < exparg(1)) {
                return 0.;
            }
            ans = gexp(t);
        } else
            ans = 1.;
        if (logP)
            ans += glog(b) - glog(a);
        else
            ans *= b / a;
        tol = eps / a;
        an = a + 1.;
        t = x;
        s = t / an;
        do {
            an += 1.;
            t = x * t;
            c = t / an;
            s += c;
        } while (abs(c) > tol);
        if (logP)
            ans += glog1p(a * s);
        else
            ans *= a * s + 1.;
        return ans;
    }

    // toms708.c:476. Complementary ratio I_(1-x)(b,a) for very small a.
    private static double apser(double a, double b, double x, double eps) {
        final double g = .577215664901533;
        double tol, c, j, s, t, aj;
        double bx = b * x;
        t = x - bx;
        if (b * eps <= 0.02)
            c = glog(x) + psi(b) + g + t;
        else
            c = glog(bx) + g + t;
        tol = eps * 5. * abs(c);
        j = 1.;
        s = 0.;
        do {
            j += 1.;
            t *= x - bx / j;
            aj = t / j;
            s += aj;
        } while (abs(aj) > tol);
        return -a * (c + s);
    }

    // toms708.c:508. Factor x^a / (a*B(a,b)) followed by the power series.
    private static double bpser(double a, double b, double x, double eps, boolean logP) {
        int i, m;
        double ans, c, t, u, z, a0, b0, apb;
        if (x == 0.) {
            return RDpq.d0(logP);
        }
        a0 = min(a, b);
        if (a0 >= 1.) {
            z = a * glog(x) - betaln(a, b);
            ans = logP ? z - glog(a) : gexp(z) / a;
        }
        else {
            b0 = max(a, b);
            if (b0 < 8.) {
                if (b0 <= 1.) {
                    if (logP) {
                        ans = a * glog(x);
                    } else {
                        ans = gpow(x, a);
                        if (ans == 0.)
                            return ans;
                    }
                    apb = a + b;
                    if (apb > 1.) {
                        u = a + b - 1.;
                        z = (gam1(u) + 1.) / apb;
                    } else {
                        z = gam1(apb) + 1.;
                    }
                    c = (gam1(a) + 1.) * (gam1(b) + 1.) / z;
                    if (logP)
                        ans += glog(c * (b / apb));
                    else
                        ans *=  c * (b / apb);
                } else {
                    u = gamln1(a0);
                    m = (int)(b0 - 1.);
                    if (m >= 1) {
                        c = 1.;
                        for (i = 1; i <= m; ++i) {
                            b0 += -1.;
                            c *= b0 / (a0 + b0);
                        }
                        u += glog(c);
                    }
                    z = a * glog(x) - u;
                    b0 += -1.;
                    apb = a0 + b0;
                    if (apb > 1.) {
                        u = a0 + b0 - 1.;
                        t = (gam1(u) + 1.) / apb;
                    } else {
                        t = gam1(apb) + 1.;
                    }
                    if (logP)
                        ans = z + glog(a0 / a) + glog1p(gam1(b0)) - glog(t);
                    else
                        ans = gexp(z) * (a0 / a) * (gam1(b0) + 1.) / t;
                }
            } else {
                u = gamln1(a0) + algdiv(a0, b0);
                z = a * glog(x) - u;
                if (logP)
                    ans = z + glog(a0 / a);
                else
                    ans = a0 / a * gexp(z);
            }
        }
        if (ans == RDpq.d0(logP) || (!logP && a <= eps * 0.1)) {
            return ans;
        }
        double tol = eps / a,
            n = 0.,
            sum = 0., w;
        c = 1.;
        do {
            n += 1.;
            c *= (0.5 - b / n + 0.5) * x;
            w = c / (a + n);
            sum += w;
        } while (n < 1e7 && abs(w) > tol);
        if (!(a * sum > -1.)) return RDpq.d0(logP);
        return logP ? ans + glog1p(a * sum) : ans * (a * sum + 1.);
    }

    // toms708.c:644. Scaled recurrence for I_x(a,b) - I_x(a+n,b).
    private static double bup(double a, double b, double x, double y, int n, double eps, boolean giveLog) {
        double result;
        int i, k, mu;
        double d, l;
        double apb = a + b,
            ap1 = a + 1.;
        if (n > 1 && a >= 1. && apb >= ap1 * 1.1) {
            mu = (int)abs(exparg(1));
            k = (int) exparg(0);
            if (mu > k)
                mu = k;
            d = gexp(-(double) mu);
        }
        else {
            mu = 0;
            d = 1.;
        }
        result = giveLog
            ? brcmp1(mu, a, b, x, y, true) - glog(a)
            : brcmp1(mu, a, b, x, y, false)  / a;
        if (n == 1 ||
            (giveLog && result == Double.NEGATIVE_INFINITY) || (!giveLog && result == 0.))
            return result;
        int nm1 = n - 1;
        double w = d;
        k = 0;
        if (b > 1.) {
            if (y > 1e-4) {
                double r = (b - 1.) * x / y - a;
                if (r >= 1.)
                    k = (r < nm1) ? (int) r : nm1;
            } else
                k = nm1;
            for (i = 0; i < k; ++i) {
                l = (double) i;
                d *= (apb + l) / (ap1 + l) * x;
                w += d;
            }
        }
        for (i = k; i < nm1; ++i) {
            l = (double) i;
            d *= (apb + l) / (ap1 + l) * x;
            w += d;
            if (d <= eps * w)
                break;
        }
        if (giveLog) {
            result += glog(w);
        } else
            result *= w;
        return result;
    }

    // toms708.c:722. Continued fraction for a,b > 1, lambda >= 0.
    private static double bfrac(double a, double b, double x, double y, double lambda, double eps, boolean logP) {
        double c, e, n, p, r, s, t, w, c0, c1, r0, an, bn, yp1, anp1, bnp1,
            beta, alpha, brc;
        if (!Double.isFinite(lambda)) return RDpq.ML_NAN;
        brc = brcomp(a, b, x, y, logP);
        if (Double.isNaN(brc)) {
            return RDpq.ML_NAN;
        }
        if (!logP && brc == 0.) {
            return 0.;
        }
        c = lambda + 1.;
        c0 = b / a;
        c1 = 1. / a + 1.;
        yp1 = y + 1.;
        n = 0.;
        p = 1.;
        s = a + 1.;
        an = 0.;
        bn = 1.;
        anp1 = 1.;
        bnp1 = c / c1;
        r = c1 / c;
        do {
            n += 1.;
            t = n / a;
            w = n * (b - n) * x;
            e = a / s;
            alpha = p * (p + c0) * e * e * (w * x);
            e = (t + 1.) / (c1 + t + t);
            beta = n + w / s + e * (c + n * yp1);
            p = t + 1.;
            s += 2.;
            t = alpha * an + beta * anp1;
            an = anp1;
            anp1 = t;
            t = alpha * bn + beta * bnp1;
            bn = bnp1;
            bnp1 = t;
            r0 = r;
            r = anp1 / bnp1;
            if (abs(r - r0) <= eps * r)
                break;
            an /= bnp1;
            bn /= bnp1;
            anp1 = r;
            bnp1 = 1.;
        } while (n < 10000);
        return (logP ? brc + glog(r) : brc * r);
    }

    // toms708.c:807. x^a * y^b / B(a,b) for the continued fraction.
    // Do not replace with brcmp1(0,...): the log forms round differently.
    private static double brcomp(double a, double b, double x, double y, boolean logP) {
        final double constant = .398942280401433;
        int i, n;
        double c, e, u, v, z, a0, b0, apb;
        if (x == 0. || y == 0.) {
            return RDpq.d0(logP);
        }
        a0 = min(a, b);
        if (a0 < 8.) {
            double lnx, lny;
            if (x <= .375) {
                lnx = glog(x);
                lny = alnrel(-x);
            }
            else {
                if (y > .375) {
                    lnx = glog(x);
                    lny = glog(y);
                } else {
                    lnx = alnrel(-y);
                    lny = glog(y);
                }
            }
            z = a * lnx + b * lny;
            if (a0 >= 1.) {
                z -= betaln(a, b);
                return RDpq.dExp(z, logP);
            }
            b0 = max(a, b);
            if (b0 >= 8.) {
                u = gamln1(a0) + algdiv(a0, b0);
                return (logP ? glog(a0) + (z - u)  : a0 * gexp(z - u));
            }
            if (b0 <= 1.) {
                double e_z = RDpq.dExp(z, logP);
                if (!logP && e_z == 0.)
                    return 0.;
                apb = a + b;
                if (apb > 1.) {
                    u = a + b - 1.;
                    z = (gam1(u) + 1.) / apb;
                } else {
                    z = gam1(apb) + 1.;
                }
                c = (gam1(a) + 1.) * (gam1(b) + 1.) / z;
                return (logP
                        ? e_z + glog(a0 * c) - glog1p(a0/b0)
                        : e_z * (a0 * c) / (a0 / b0 + 1.));
            }
            u = gamln1(a0);
            n = (int)(b0 - 1.);
            if (n >= 1) {
                c = 1.;
                for (i = 1; i <= n; ++i) {
                    b0 += -1.;
                    c *= b0 / (a0 + b0);
                }
                u = glog(c) + u;
            }
            z -= u;
            b0 += -1.;
            apb = a0 + b0;
            double t;
            if (apb > 1.) {
                u = a0 + b0 - 1.;
                t = (gam1(u) + 1.) / apb;
            } else {
                t = gam1(apb) + 1.;
            }
            return (logP
                    ? glog(a0) + z + glog1p(gam1(b0))  - glog(t)
                    : a0 * gexp(z) * (gam1(b0) + 1.) / t);
        } else {
            double h, x0, y0, lambda;
            if (a <= b) {
                h = a / b;
                x0 = h / (h + 1.);
                y0 = 1. / (h + 1.);
                lambda = a - (a + b) * x;
            } else {
                h = b / a;
                x0 = 1. / (h + 1.);
                y0 = h / (h + 1.);
                lambda = (a + b) * y - b;
            }
            e = -lambda / a;
            if (abs(e) > .6)
                u = e - glog(x / x0);
            else
                u = rlog1(e);
            e = lambda / b;
            if (abs(e) <= .6)
                v = rlog1(e);
            else
                v = e - glog(y / y0);
            z = logP ? -(a * u + b * v) : gexp(-(a * u + b * v));
            return (logP
                   ? -RDpq.M_LN_SQRT_2PI + .5*glog(b * x0) + z - bcorr(a, b)
                   : constant * sqrt(b * x0) * z * gexp(-bcorr(a, b)));
        }
    }

    // toms708.c:944. Scaled prefactor exp(mu) * x^a * y^b / B(a,b) for bup.
    private static double brcmp1(int mu, double a, double b, double x, double y, boolean giveLog) {
        final double constant = .398942280401433;
        double c, t, u, v, z, a0, b0, apb;
        a0 = min(a, b);
        if (a0 < 8.) {
            double lnx, lny;
            if (x <= .375) {
                lnx = glog(x);
                lny = alnrel(-x);
            } else if (y > .375) {
                lnx = glog(x);
                lny = glog(y);
            } else {
                lnx = alnrel(-y);
                lny = glog(y);
            }
            z = a * lnx + b * lny;
            if (a0 >= 1.) {
                z -= betaln(a, b);
                return esum(mu, z, giveLog);
            }
            b0 = max(a, b);
            if (b0 >= 8.) {
                u = gamln1(a0) + algdiv(a0, b0);
                return giveLog
                    ? glog(a0) + esum(mu, z - u, true)
                    :     a0  * esum(mu, z - u, false);
            } else if (b0 <= 1.) {
                double ans = esum(mu, z, giveLog);
                if (ans == (giveLog ? Double.NEGATIVE_INFINITY : 0.))
                    return ans;
                apb = a + b;
                if (apb > 1.) {
                    u = a + b - 1.;
                    z = (gam1(u) + 1.) / apb;
                } else {
                    z = gam1(apb) + 1.;
                }
                c = giveLog
                    ? glog1p(gam1(a)) + glog1p(gam1(b)) - glog(z)
                    : (gam1(a) + 1.) * (gam1(b) + 1.) / z;
                return giveLog
                    ? ans + glog(a0) + c - glog1p(a0 / b0)
                    : ans * (a0 * c) / (a0 / b0 + 1.);
            }
            u = gamln1(a0);
            int n = (int)(b0 - 1.);
            if (n >= 1) {
                c = 1.;
                for (int i = 1; i <= n; ++i) {
                    b0 += -1.;
                    c *= b0 / (a0 + b0);
                }
                u += glog(c);
            }
            z -= u;
            b0 += -1.;
            apb = a0 + b0;
            if (apb > 1.) {
                t = (gam1(apb - 1.) + 1.) / apb;
            } else {
                t = gam1(apb) + 1.;
            }
            return giveLog
                ? glog(a0)+ esum(mu, z, true) + glog1p(gam1(b0)) - glog(t)
                :     a0 * esum(mu, z, false) * (gam1(b0) + 1.) / t;
        } else {
            double h, x0, y0, lambda;
            if (a > b) {
                h = b / a;
                x0 = 1. / (h + 1.);
                y0 = h / (h + 1.);
                lambda = (a + b) * y - b;
            } else {
                h = a / b;
                x0 = h / (h + 1.);
                y0 = 1. / (h + 1.);
                lambda = a - (a + b) * x;
            }
            double lx0 = -glog1p(b/a);
            double e = -lambda / a;
            if (abs(e) > 0.6) {
                u = e - glog(x / x0);
            } else {
                u = rlog1(e);
            }
            e = lambda / b;
            if (abs(e) > 0.6) {
                v = e - glog(y / y0);
            } else {
                v = rlog1(e);
            }
            z = esum(mu, -(a * u + b * v), giveLog);
            return giveLog
                ? glog(constant)+ (glog(b) + lx0)/2. + z      - bcorr(a, b)
                :     constant * sqrt(b * x0)      * z * gexp(-bcorr(a, b));
        }
    }

    // toms708.c:1093. Add I_x(a,b) to w for a >= 15, b <= 1.
    // Early exits 1..3 leave w alone, while 4 uses the final partial sum.
    private static double bgrat(double a, double b, double x, double y, double w, double eps, boolean logW) {
        final int N_TERMS = 30;
        double[] c = new double[N_TERMS], d = new double[N_TERMS];
        double bm1 = b - 0.5 - 0.5,
            nu = a + bm1 * 0.5,
            lnx = (y > 0.375) ? glog(x) : alnrel(-y),
            z = -nu * lnx;
        if (b * z == 0.) {
            return w;
        }
        double
            logR = glog(b) + glog1p(gam1(b)) + b * glog(z) + nu * lnx,
            logU = logR - (algdiv(b, a) + b * glog(nu)),
            u = gexp(logU);
        if (logU == Double.NEGATIVE_INFINITY) {
            return w;
        }
        boolean uZero = (u == 0.);
        double l = logW
                ? (w == Double.NEGATIVE_INFINITY ? 0. : gexp(w - logU))
                : (w == 0. ? 0. : gexp(glog(w) - logU));
        double
            qr = gratR(b, z, logR, eps),
            v = 0.25 / (nu * nu),
            t2 = lnx * 0.25 * lnx,
            j = qr,
            sum = j,
            t = 1., cn = 1., n2 = 0.;
        for (int n = 1; n <= N_TERMS; ++n) {
            double bp2n = b + n2;
            j = (bp2n * (bp2n + 1.) * j + (z + bp2n + 1.) * t) * v;
            n2 += 2.;
            t *= t2;
            cn /= n2 * (n2 + 1.);
            int nm1 = n - 1;
            c[nm1] = cn;
            double s = 0.;
            if (n > 1) {
                double coef = b - n;
                for (int i = 1; i <= nm1; ++i) {
                    s += coef * c[i - 1] * d[nm1 - i];
                    coef += b;
                }
            }
            d[nm1] = bm1 * cn + s / n;
            double dj = d[nm1] * j;
            sum += dj;
            if (sum <= 0.) {
                return w;
            }
            if (abs(dj) <= eps * (sum + l)) {
                break;
            }
        }
        if (logW)
            w = RPgamma.logspaceAdd(w, logU + glog(sum));
        else
            w += (uZero ? gexp(logU + glog(sum)) : u * sum);
        return w;
    }

    // toms708.c:1209. Scaled upper incomplete gamma Q(a,x) / exp(logR).
    private static double gratR(double a, double x, double logR, double eps) {
        if (a * x == 0.) {
            if (x <= a) {
                 return gexp(-logR);
            } else {
                  return 0.;
            }
        }
        else if (a == 0.5) {
            if (x < 0.25) {
                double p = erf(sqrt(x));
                return (0.5 - p + 0.5)*gexp(-logR);
            } else {
                double sx = sqrt(x),
                    qr = erfc1(1, sx)/sx * RDpq.M_SQRT_PI;
                return qr;
            }
        } else if (x < 1.1) {
            double an = 3.,
                c = x,
                sum = x / (a + 3.),
                tol = eps * 0.1 / (a + 1.), t;
            do {
                an += 1.;
                c *= -(x / an);
                t = c / (a + an);
                sum += t;
            } while (abs(t) > tol);
            double j = a * x * ((sum/6. - 0.5/(a + 2.)) * x + 1./(a + 1.)),
                z = a * glog(x),
                h = gam1(a),
                g = h + 1.;
            if ((x >= 0.25 && (a < x / 2.59)) || (z > -0.13394)) {
                double l = rexpm1(z),
                    q = ((l + 0.5 + 0.5) * j - l) * g - h;
                if (q <= 0.) {
                     return 0.;
                } else {
                    return q * gexp(-logR);
                }
            } else {
                double p = gexp(z) * g * (0.5 - j + 0.5);
                return  (0.5 - p + 0.5) * gexp(-logR);
            }
        } else {
            double a2n_1 = 1.,
                a2n = 1.,
                b2n_1 = x,
                b2n = x + (1. - a),
                c = 1., am0, an0;
            do {
                a2n_1 = x * a2n + c * a2n_1;
                b2n_1 = x * b2n + c * b2n_1;
                am0 = a2n_1 / b2n_1;
                c += 1.;
                double c_a = c - a;
                a2n = a2n_1 + c_a * a2n;
                b2n = b2n_1 + c_a * b2n;
                an0 = a2n / b2n;
            } while (abs(an0 - am0) >= eps * an0);
            return  an0;
        }
    }

    // toms708.c:1310. Central asymptotic expansion for two large shapes.
    private static double basym(double a, double b, double lambda, double eps, boolean logP) {
        final double e0 = 1.12837916709551;
        final double e1 = .353553390593274;
        final double ln_e0 = 0.120782237635245;
        final int NUM_IT = 20;
        double[] a0 = new double[NUM_IT + 1], b0 = new double[NUM_IT + 1];
        double[] c = new double[NUM_IT + 1], d = new double[NUM_IT + 1];
        double f = a * rlog1(-lambda/a) + b * rlog1(lambda/b), t;
        if (logP)
            t = -f;
        else {
            t = gexp(-f);
            if (t == 0.) {
                return 0;
            }
        }
        double z0 = sqrt(f),
            z = z0 / e1 * 0.5,
            z2 = f + f,
            h, r0, r1, w0;
        if (a < b) {
            h = a / b;
            r0 = 1. / (h + 1.);
            r1 = (b - a) / b;
            w0 = 1. / sqrt(a * (h + 1.));
        } else {
            h = b / a;
            r0 = 1. / (h + 1.);
            r1 = (b - a) / a;
            w0 = 1. / sqrt(b * (h + 1.));
        }
        a0[0] = r1 * .66666666666666663;
        c[0] = a0[0] * -0.5;
        d[0] = -c[0];
        double j0 = 0.5 / e0 * erfc1(1, z0),
            j1 = e1,
            sum = j0 + d[0] * w0 * j1;
        double s = 1.,
            h2 = h * h,
            hn = 1.,
            w = w0,
            znm1 = z,
            zn = z2;
        for (int n = 2; n <= NUM_IT; n += 2) {
            hn *= h2;
            a0[n - 1] = r0 * 2. * (h * hn + 1.) / (n + 2.);
            int np1 = n + 1;
            s += hn;
            a0[np1 - 1] = r1 * 2. * s / (n + 3.);
            for (int i = n; i <= np1; ++i) {
                double r = (i + 1.) * -0.5;
                b0[0] = r * a0[0];
                for (int m = 2; m <= i; ++m) {
                    double bsum = 0.;
                    for (int j = 1; j <= m-1; ++j) {
                        int mmj = m - j;
                        bsum += (j * r - mmj) * a0[j - 1] * b0[mmj - 1];
                    }
                    b0[m - 1] = r * a0[m - 1] + bsum / m;
                }
                c[i - 1] = b0[i - 1] / (i + 1.);
                double dsum = 0.;
                for (int j = 1; j <= i-1; ++j) {
                    dsum += d[i - j - 1] * c[j - 1];
                }
                d[i - 1] = -(dsum + c[i - 1]);
            }
            j0 = e1 * znm1 + (n - 1.) * j0;
            j1 = e1 * zn + n * j1;
            znm1 = z2 * znm1;
            zn = z2 * zn;
            w *= w0;
            double t0 = d[n - 1] * w * j0;
            w *= w0;
            double t1 = d[np1 - 1] * w * j1;
            sum += t0 + t1;
            if (abs(t0) + abs(t1) <= eps * sum) {
                break;
            }
        }
        if (logP)
            return ln_e0 + t - bcorr(a, b) + glog(sum);
        else {
            double u = gexp(-bcorr(a, b));
            return e0 * t * u * sum;
        }
    }

    private static double exparg(int l) {
        final double lnb = .69314718055995;
        int m = (l == 0) ? RDpq.DBL_MAX_EXP : RDpq.DBL_MIN_EXP - 1;
        return m * lnb * .99999;
    }

    private static double esum(int mu, double x, boolean giveLog) {
        if (giveLog)
            return x + (double) mu;
        double w;
        if (x > 0.) {
            if (mu > 0)  return gexp((double) mu) * gexp(x);
            w = mu + x;
            if (w < 0.) return gexp((double) mu) * gexp(x);
        }
        else {
            if (mu < 0)  return gexp((double) mu) * gexp(x);
            w = mu + x;
            if (w > 0.) return gexp((double) mu) * gexp(x);
        }
        return gexp(w);
    }

    private static double rexpm1(double x) {
        final double p1 = 9.14041914819518e-10;
        final double p2 = .0238082361044469;
        final double q1 = -.499999999085958;
        final double q2 = .107141568980644;
        final double q3 = -.0119041179760821;
        final double q4 = 5.95130811860248e-4;
        if (abs(x) <= 0.15) {
            return x * (((p2 * x + p1) * x + 1.) /
                        ((((q4 * x + q3) * x + q2) * x + q1) * x + 1.));
        }
        else {
            double w = gexp(x);
            if (x > 0.)
                return w * (0.5 - 1. / w + 0.5);
            else
                return w - 0.5 - 0.5;
        }
    }

    private static double alnrel(double a) {
        if (abs(a) > 0.375)
            return glog(1. + a);
        final double p1 = -1.29418923021993,
            p2 = .405303492862024,
            p3 = -.0178874546012214,
            q1 = -1.62752256355323,
            q2 = .747811014037616,
            q3 = -.0845104217945565;
        double
            t = a / (a + 2.),
            t2 = t * t,
            w = (((p3 * t2 + p2) * t2 + p1) * t2 + 1.) /
            (((q3 * t2 + q2) * t2 + q1) * t2 + 1.);
        return t * 2. * w;
    }

    private static double rlog1(double x) {
        final double a = .0566749439387324;
        final double b = .0456512608815524;
        final double p0 = .333333333333333;
        final double p1 = -.224696413112536;
        final double p2 = .00620886815375787;
        final double q1 = -1.27408923933623;
        final double q2 = .354508718369557;
        double h, r, t, w, w1;
        if (x < -0.39 || x > 0.57) {
            w = x + 0.5 + 0.5;
            return x - glog(w);
        }
        if (x < -0.18) {
            h = x + .3;
            h /= .7;
            w1 = a - h * .3;
        }
        else if (x > 0.18) {
            h = x * .75 - .25;
            w1 = b + h / 3.;
        }
        else {
            h = x;
            w1 = 0.;
        }
        r = h / (h + 2.);
        t = r * r;
        w = ((p2 * t + p1) * t + p0) / ((q2 * t + q1) * t + 1.);
        return t * 2. * (1. / (1. - r) - r * w) + w1;
    }

    private static double erf(double x) {
        final double c = .564189583547756;
        double t, x2, ax, bot, top;
        ax = abs(x);
        if (ax <= 0.5) {
            t = x * x;
            top = (((ERF_A[0] * t + ERF_A[1]) * t + ERF_A[2]) * t + ERF_A[3]) * t + ERF_A[4] + 1.;
            bot = ((ERF_B[0] * t + ERF_B[1]) * t + ERF_B[2]) * t + 1.;
            return x * (top / bot);
        }
        if (ax <= 4.) {
            top = ((((((ERF_P[0] * ax + ERF_P[1]) * ax + ERF_P[2]) * ax + ERF_P[3]) * ax + ERF_P[4]) * ax
                    + ERF_P[5]) * ax + ERF_P[6]) * ax + ERF_P[7];
            bot = ((((((ERF_Q[0] * ax + ERF_Q[1]) * ax + ERF_Q[2]) * ax + ERF_Q[3]) * ax + ERF_Q[4]) * ax
                    + ERF_Q[5]) * ax + ERF_Q[6]) * ax + ERF_Q[7];
            double R = 0.5 - gexp(-x * x) * top / bot + 0.5;
            return (x < 0) ? -R : R;
        }
        if (ax >= 5.8) {
            return x > 0 ? 1 : -1;
        }
        x2 = x * x;
        t = 1. / x2;
        top = (((ERF_R[0] * t + ERF_R[1]) * t + ERF_R[2]) * t + ERF_R[3]) * t + ERF_R[4];
        bot = (((ERF_S[0] * t + ERF_S[1]) * t + ERF_S[2]) * t + ERF_S[3]) * t + 1.;
        t = (c - top / (x2 * bot)) / ax;
        double R = 0.5 - gexp(-x2) * t + 0.5;
        return (x < 0) ? -R : R;
    }

    private static double erfc1(int ind, double x) {
        final double c = .564189583547756;
        double result;
        double e, t, w, bot, top;
        double ax = abs(x);
        if (ax <= 0.5) {
            t = x * x;
                top = (((ERF_A[0] * t + ERF_A[1]) * t + ERF_A[2]) * t + ERF_A[3]) * t + ERF_A[4] + 1.;
                bot = ((ERF_B[0] * t + ERF_B[1]) * t + ERF_B[2]) * t + 1.;
            result = 0.5 - x * (top / bot) + 0.5;
            if (ind != 0) {
                result = gexp(t) * result;
            }
            return result;
        }
        if (ax <= 4.) {
            top = ((((((ERF_P[0] * ax + ERF_P[1]) * ax + ERF_P[2]) * ax + ERF_P[3]) * ax + ERF_P[4]) * ax
                    + ERF_P[5]) * ax + ERF_P[6]) * ax + ERF_P[7];
            bot = ((((((ERF_Q[0] * ax + ERF_Q[1]) * ax + ERF_Q[2]) * ax + ERF_Q[3]) * ax + ERF_Q[4]) * ax
                    + ERF_Q[5]) * ax + ERF_Q[6]) * ax + ERF_Q[7];
            result = top / bot;
        } else {
            if (x <= -5.6) {
                result = 2.;
                if (ind != 0) {
                    result = gexp(x * x) * 2.;
                }
                return result;
            }
            if (ind == 0 && (x > 100. || x * x > -exparg(1))) {
                return 0.;
            }
            t = 1. / (x * x);
            top = (((ERF_R[0] * t + ERF_R[1]) * t + ERF_R[2]) * t + ERF_R[3]) * t + ERF_R[4];
            bot = (((ERF_S[0] * t + ERF_S[1]) * t + ERF_S[2]) * t + ERF_S[3]) * t + 1.;
            result = (c - t * top / bot) / ax;
        }
        if (ind != 0) {
            if (x < 0.)
                result = gexp(x * x) * 2. - result;
        } else {
            w = x * x;
            t = w;
            e = w - t;
            result = (0.5 - e + 0.5) * gexp(-t) * result;
            if (x < 0.)
                result = 2. - result;
        }
        return result;
    }

    private static double gam1(double a) {
        double d, t, w, bot, top;
        t = a;
        d = a - 0.5;
        if (d > 0.)
            t = d - 0.5;
        if (t < 0.) {
            final double s1 = .273076135303957,
                s2 = .0559398236957378;
            top = (((((((GAM1_R[8] * t + GAM1_R[7]) * t + GAM1_R[6]) * t + GAM1_R[5]) * t + GAM1_R[4]
                         ) * t + GAM1_R[3]) * t + GAM1_R[2]) * t + GAM1_R[1]) * t + GAM1_R[0];
            bot = (s2 * t + s1) * t + 1.;
            w = top / bot;
            if (d > 0.)
                return t * w / a;
            else
                return a * (w + 0.5 + 0.5);
        } else if (t == 0) {
            return 0.;
        } else {
            top = (((((GAM1_P[6] * t + GAM1_P[5]) * t + GAM1_P[4]) * t + GAM1_P[3]) * t + GAM1_P[2]
                       ) * t + GAM1_P[1]) * t + GAM1_P[0];
            bot = (((GAM1_Q[4] * t + GAM1_Q[3]) * t + GAM1_Q[2]) * t + GAM1_Q[1]) * t + 1.;
            w = top / bot;
            if (d > 0.)
                return t / a * (w - 0.5 - 0.5);
            else
                return a * w;
        }
    }

    private static double gamln1(double a) {
        double w;
        if (a < 0.6) {
            final double p0 = .577215664901533;
            final double p1 = .844203922187225;
            final double p2 = -.168860593646662;
            final double p3 = -.780427615533591;
            final double p4 = -.402055799310489;
            final double p5 = -.0673562214325671;
            final double p6 = -.00271935708322958;
            final double q1 = 2.88743195473681;
            final double q2 = 3.12755088914843;
            final double q3 = 1.56875193295039;
            final double q4 = .361951990101499;
            final double q5 = .0325038868253937;
            final double q6 = 6.67465618796164e-4;
            w = ((((((p6 * a + p5)* a + p4)* a + p3)* a + p2)* a + p1)* a + p0) /
                ((((((q6 * a + q5)* a + q4)* a + q3)* a + q2)* a + q1)* a + 1.);
            return -(a) * w;
        }
        else {
            final double r0 = .422784335098467;
            final double r1 = .848044614534529;
            final double r2 = .565221050691933;
            final double r3 = .156513060486551;
            final double r4 = .017050248402265;
            final double r5 = 4.97958207639485e-4;
            final double s1 = 1.24313399877507;
            final double s2 = .548042109832463;
            final double s3 = .10155218743983;
            final double s4 = .00713309612391;
            final double s5 = 1.16165475989616e-4;
            double x = a - 0.5 - 0.5;
            w = (((((r5 * x + r4) * x + r3) * x + r2) * x + r1) * x + r0) /
                (((((s5 * x + s4) * x + s3) * x + s2) * x + s1) * x + 1.);
            return x * w;
        }
    }

    private static double psi(double x) {
        final double piov4 = .785398163397448;
        final double dx0 = 1.461632144968362341262659542325721325;
        int i;
        double w, den, xmx0, upper;
        double aug = 0.;
        final double xmax1 = Integer.MAX_VALUE;
        // apser only supplies x > 0: the reflection can only reach nq = 0 or 1.
        if (x < 0.5) {
            if (x <= 1e-9) {
                aug = -1. / x;
            } else {
                boolean cot = x < 0.25;
                w = cot ? x * 4. : 1. - (x - 0.25) * 4.;
                aug = -piov4 * (psiTrigRatio(piov4 * w, cot) * 4.);
            }
            x = 1. - x;
        }
        if (x <= 3.) {
            den = x;
            upper = PSI_P1[0] * x;
            for (i = 1; i <= 5; ++i) {
                den = (den + PSI_Q1[i - 1]) * x;
                upper = (upper + PSI_P1[i]) * x;
            }
            den = (upper + PSI_P1[6]) / (den + PSI_Q1[5]);
            xmx0 = x - dx0;
            return den * xmx0 + aug;
        }
        if (x < xmax1) {
            w = 1. / (x * x);
            den = w;
            upper = PSI_P2[0] * w;
            for (i = 1; i <= 3; ++i) {
                den = (den + PSI_Q2[i - 1]) * w;
                upper = (upper + PSI_P2[i]) * w;
            }
            aug = upper / (den + PSI_Q2[3]) - 0.5 / x + aug;
        }
        return aug + glog(x);
    }

    /*
     * Only for psi's reflection in apser: 0 <= z <= pi/4. Adapted from
     * glibc 2.35 sysdeps/ieee754/dbl-64/{s_sin.c,s_sincos.c,usncs.h,sincostab.c},
     * IBM Accurate Mathematical Library, written by International Business
     * Machines Corp. Copyright (C) 2001-2022 Free Software Foundation, Inc.
     * s_sincos.c: Copyright (C) 1997-2022 Free Software Foundation, Inc.
     * GNU Lesser General Public License version 2.1 or later; distributed
     * WITHOUT ANY WARRANTY. See https://www.gnu.org/licenses/.
     * SHA-256 in the order above (Ubuntu /usr/src/glibc/glibc-2.35.tar.xz):
     *   9aa66cb2c44f976d41c3b14e6daa9708066a6d341fca6d1842b959e4f127905f
     *   b729c2dd7ae2cfeab8295054bc289f2ca02f09929c1e5ed0ac5c3d2bea9d173c
     *   c78fb520931e863618a60dc28206d5393f884ede9cbaffa3758b8dbc11553ee3
     *   1da08546d74c8efd2524c39bd57d26d81fcb7c8f8a920b61ad116fa41bfde218
     * R 4.1.2 x86-64 uses separate cos/sin (FMA) for cot, but a single
     * sincos (uncontracted) for tan. Rounding the two kernels identically
     * changes the last bits. No other trigonometric domains are needed.
     */
    private static double psiTrigRatio(double z, boolean cot) {
        if (z < 0x1p-27) return cot ? 1. / z : z;
        final double sn3 = -1.66666666666664880952546298448555e-1;
        final double sn5 = 8.33333214285722277379541354343671e-3;
        final double cs4 = -4.16666666666664434524222570944589e-2;
        final double cs6 = 1.38888874007937613028114285595617e-3;
        int k = (int) Math.rint(z * 128.);
        int i = k * 4;
        double sn = PSI_TRIG[i], ssn = PSI_TRIG[i + 1];
        double cs = PSI_TRIG[i + 2], ccs = PSI_TRIG[i + 3];
        double x = z - k / 128., xx = x * x;
        double poly3 = madd(cot, xx, sn5, sn3);
        double s = x + x * xx * poly3;
        double c = xx * madd(cot, xx, madd(cot, xx, cs6, cs4), .5);
        double sin;
        if (z < .126) {
            double t = z * z;
            double poly = madd(cot, -0x1.addffc2fcdf59p-26, t, 0x1.71de27b9a7ed9p-19);
            poly = madd(cot, poly, t, -0x1.a01a019db08b8p-13);
            poly = madd(cot, poly, t, 0x1.1111111110ecep-7);
            poly = madd(cot, poly, t, -0x1.5555555555555p-3);
            sin = z + poly * z * t;
        } else {
            double cor = madd(cot, -sn, c, madd(cot, s, ccs, ssn));
            sin = sn + madd(cot, cs, s, cor);
        }
        if (cot) s = Math.fma(x * xx, poly3, x);
        double cor = madd(cot, -cs, c, madd(cot, -s, ssn, ccs));
        double cos = cs + madd(cot, -sn, s, cor);
        return cot ? cos / sin : sin / cos;
    }

    private static double madd(boolean fused, double a, double b, double c) {
        return fused ? Math.fma(a, b, c) : a * b + c;
    }

    // glibc sincostab.c reduction constants, k = 0..101 only:
    // sin(k/128) high, low; cos(k/128) high, low. Coefficients are shared
    // by all angles in each interval; the residual polynomials run above.
    private static final double[] PSI_TRIG = {
            0x0.0p+0, 0x0.0p+0, 0x1.0000000000000p+0, 0x0.0p+0,
            0x1.fffeaaaaeeeefp-8, -0x1.e45e2ec67b77cp-62, 0x1.fffc000155552p-1, 0x1.f4a01a0196daep-55,
            0x1.fffaaaaeeeed5p-7, -0x1.2ab639a9f0777p-63, 0x1.fff000155549fp-1, 0x1.28a28a03a5ef3p-55,
            0x1.7ff7001033255p-6, 0x1.efe2b51527336p-64, 0x1.ffdc006bff7e6p-1, 0x1.ae6dae86977bdp-55,
            0x1.ffeaaaeeee86fp-6, -0x1.cd406fb224ae2p-60, 0x1.ffc00155527d3p-1, -0x1.3b54492d89b5bp-55,
            0x1.3feb2b12d45d5p-5, 0x1.4ec54203d1c11p-60, 0x1.ff9c03414a7bap-1, 0x1.991f4be6c59bfp-57,
            0x1.7fdc01032fba9p-5, -0x1.599bdf46e997ap-59, 0x1.ff7006bfdf99fp-1, -0x1.8b3b560648d5fp-56,
            0x1.bfc6d78586dacp-5, 0x1.8e4fd03dbf236p-62, 0x1.ff3c0c8103a31p-1, 0x1.4856dbddc0e66p-56,
            0x1.ffaaaeeed4edbp-5, -0x1.2d16d32684b69p-59, 0x1.ff0015549f4d3p-1, 0x1.328387b99426fp-55,
            0x1.1fc343d808befp-4, -0x1.f3d32e6f3be4fp-58, 0x1.febc222a8ef9fp-1, 0x1.7934934f54c77p-58,
            0x1.3facb12d1755bp-4, -0x1.921915299468cp-58, 0x1.fe7034129ef6fp-1, -0x1.cbf4337c96f97p-57,
            0x1.5f911fd10b737p-4, -0x1.0184f02be9102p-58, 0x1.fe1c4c3c873ebp-1, -0x1.5a9c9057c4a02p-60,
            0x1.7f701032550e4p-4, 0x1.afc2d1800501ap-60, 0x1.fdc06bf7e6b9bp-1, 0x1.31902b535f8dbp-55,
            0x1.9f4902d55d1f9p-4, 0x1.2696d7eac1dc1p-58, 0x1.fd5c94b43e000p-1, -0x1.2e768cb4f92f9p-57,
            0x1.bf1b78568391dp-4, 0x1.e91841dea4cc8p-58, 0x1.fcf0c800e99b1p-1, 0x1.ea3d786d186acp-57,
            0x1.dee6f16c1cce6p-4, -0x1.50f8e2fb71673p-59, 0x1.fc7d078d1bc88p-1, 0x1.075d2447db685p-55,
            0x1.feaaeee86ee36p-4, -0x1.afcb2bcc6f03bp-59, 0x1.fc015527d5bd3p-1, 0x1.b68f35094efb8p-55,
            0x1.0f3378ddd71d1p-3, 0x1.d8468724f0f9ep-57, 0x1.fb7db2bfe0695p-1, 0x1.21dadf4f65ab1p-55,
            0x1.1f0d3d7afceafp-3, -0x1.6ef95099769a5p-57, 0x1.faf22263c4bd3p-1, -0x1.52ace133a2769p-58,
            0x1.2ee285e4ab88fp-3, -0x1.e4d0f05dee058p-57, 0x1.fa5ea641c36f2p-1, 0x1.04da6ed17cc7cp-59,
            0x1.3eb312c5d66cbp-3, 0x1.47d666b66cb91p-57, 0x1.f9c340a7cc428p-1, 0x1.c5b6b063b7462p-55,
            0x1.4e7ea4dc5f27bp-3, 0x1.949db2ac072fcp-58, 0x1.f91ff40374d01p-1, -0x1.7d03f4d3a9e4cp-57,
            0x1.5e44fcfa126f3p-3, -0x1.6f443063f89b6p-57, 0x1.f874c2e1eecf6p-1, -0x1.c6514e1332b16p-55,
            0x1.6e05dc05a4d4cp-3, -0x1.32c5c8b81c940p-66, 0x1.f7c1afeffde24p-1, -0x1.8f55bc47540b1p-56,
            0x1.7dc102fbaf2b5p-3, 0x1.5ab50e23c97c3p-59, 0x1.f706bdf9ece1cp-1, -0x1.698c80c36dcb4p-55,
            0x1.8d7632efaa944p-3, -0x1.20fa262cbb953p-57, 0x1.f643efeb82acdp-1, 0x1.6b00ac1fe28acp-56,
            0x1.9d252d0cec312p-3, 0x1.9c43d80b1137dp-58, 0x1.f57948cff6797p-1, 0x1.e3a0d3e03b1d5p-57,
            0x1.accdb297a0765p-3, -0x1.9883b57d6cdebp-58, 0x1.f4a6cbd1e3a79p-1, 0x1.13df0edaebb57p-55,
            0x1.bc6f84edc6199p-3, 0x1.9c1a56a7b0cabp-57, 0x1.f3cc7c3b3d16ep-1, -0x1.21a3ad28a3494p-57,
            0x1.cc0a6588289a3p-3, -0x1.868d09bc87c6bp-57, 0x1.f2ea5d753ffedp-1, 0x1.cc4215f56d583p-55,
            0x1.db9e15fb5a5d0p-3, -0x1.32e20d6cc6fc2p-57, 0x1.f20073086649fp-1, 0x1.b940416c1984bp-56,
            0x1.eb2a57f8ae5a3p-3, -0x1.0be06af572cebp-57, 0x1.f10ec09c5873bp-1, 0x1.d9072762c1283p-55,
            0x1.faaeed4f31577p-3, -0x1.15d88508e32b8p-57, 0x1.f01549f7deea1p-1, 0x1.d3c1e99e5cafdp-55,
            0x1.0515cbf65155cp-2, -0x1.9b8c29dfd8ec8p-56, 0x1.ef141300d2f26p-1, -0x1.2aa1b08ded372p-55,
            0x1.0cd00cef36436p-2, -0x1.9fb0a0c93e2b5p-56, 0x1.ee0b1fbc0f11cp-1, -0x1.bfd2380bbc3b1p-59,
            0x1.14861aa94ddebp-2, -0x1.be881b5b615a4p-57, 0x1.ecfa744d5efa1p-1, -0x1.56d0a4af541d0p-58,
            0x1.1c37d64c6b876p-2, 0x1.46076fe0dcff5p-56, 0x1.ebe214f76efa8p-1, -0x1.02f9f12ba543ep-55,
            0x1.23e52111aaf36p-2, -0x1.4f080334eff18p-56, 0x1.eac2061bbaf4fp-1, 0x1.2c1d53e94658dp-57,
            0x1.2b8ddc43eb49fp-2, 0x1.1553899f2d807p-57, 0x1.e99a4c3a7cd83p-1, -0x1.2264b1bc53ce8p-55,
            0x1.3331e94049f87p-2, 0x1.e0cb6b40c302cp-56, 0x1.e86aebf29a9edp-1, 0x1.9397afdbb58a7p-55,
            0x1.3ad129769d3d8p-2, 0x1.03d5504878398p-63, 0x1.e733ea0193d40p-1, -0x1.6428b3546ce13p-55,
            0x1.426b7e69ee697p-2, -0x1.f09c75705c59fp-56, 0x1.e5f54b436e9d0p-1, 0x1.7eb0fd02fc8bcp-55,
            0x1.4a00c9b0f3d20p-2, 0x1.823ba6bb08eadp-56, 0x1.e4af14b2a449cp-1, -0x1.68ca02e8a6833p-55,
            0x1.5190ecf68a77ap-2, 0x1.b357155eef0f3p-56, 0x1.e3614b680d6a5p-1, -0x1.27793aa015237p-56,
            0x1.591bc9fa2f597p-2, 0x1.7c74bac3fe0cbp-57, 0x1.e20bf49acd6c1p-1, -0x1.660aec7ef636cp-58,
            0x1.60a1429078775p-2, 0x1.b1fd80ba89133p-58, 0x1.e0af15a03dbcep-1, 0x1.fe8e702771ae6p-58,
            0x1.682138a38d7f7p-2, -0x1.d889202444aadp-56, 0x1.df4ab3ebd875ep-1, -0x1.e2d8a7e6736c4p-55,
            0x1.6f9b8e33a0255p-2, 0x1.42bc14ee9da0dp-56, 0x1.ddded50f228d6p-1, -0x1.e80c8d42ba2bfp-57,
            0x1.7710255764214p-2, -0x1.6ead7314bb6cep-57, 0x1.dc6b7eb995912p-1, 0x1.4b364776dcd35p-58,
            0x1.7e7ee03c86d4ep-2, -0x1.b63bcdabf5af2p-56, 0x1.daf0b6b888e83p-1, 0x1.a249e2b5e5ceap-55,
            0x1.85e7a12826949p-2, 0x1.8a40e9b5face0p-56, 0x1.d96e82f71a9dcp-1, 0x1.ff61bd5d2039dp-55,
            0x1.8d4a4a774992fp-2, 0x1.44a02ea766326p-56, 0x1.d7e4e97e17b4ap-1, -0x1.3b770352bed94p-57,
            0x1.94a6be9f546c5p-2, -0x1.69ce13e683f58p-56, 0x1.d653f073e4040p-1, -0x1.76236434bec37p-55,
            0x1.9bfce02e80510p-2, 0x1.09e39a320b0a4p-56, 0x1.d4bb9e1c619e0p-1, 0x1.f34bb77858f61p-55,
            0x1.a34c91cc50ccap-2, -0x1.a310e3b50cecdp-58, 0x1.d31bf8d8d7c06p-1, 0x1.e60dd3089cbddp-56,
            0x1.aa95b63a09277p-2, -0x1.6293eb13c0381p-57, 0x1.d1750727d94f0p-1, 0x1.0d52b1ec1a48ep-55,
            0x1.b1d8305321617p-2, -0x1.ae242cb99f519p-56, 0x1.cfc6cfa52ad9fp-1, 0x1.8b5b5508f2a0dp-55,
            0x1.b913e30dbac43p-2, -0x1.e38ad2f6c3ff1p-56, 0x1.ce115909a82e5p-1, 0x1.1f139bb31109ap-55,
            0x1.c048b17b140a3p-2, 0x1.19fe6757e9fa7p-57, 0x1.cc54aa2b2972ep-1, 0x1.4ee162ba83a98p-57,
            0x1.c7767ec7fd19ep-2, -0x1.eb14d1a3d5826p-58, 0x1.ca90c9fc67d0bp-1, -0x1.46a81485e3462p-57,
            0x1.ce9d2e3d4a51fp-2, -0x1.2fc8a12dae298p-57, 0x1.c8c5bf8ce1a84p-1, 0x1.ab3d1a1590123p-56,
            0x1.d5bca34047661p-2, 0x1.28a44a75fc29cp-56, 0x1.c6f39208be53bp-1, -0x1.741dbfbaadb42p-55,
            0x1.dcd4c15329c9ap-2, 0x1.0d4c6e171fd9ap-56, 0x1.c51a48b8b175ep-1, -0x1.1bbb43b9aa880p-57,
            0x1.e3e56c1582a69p-2, -0x1.0a4821099f88fp-58, 0x1.c339eb01ddd81p-1, -0x1.caaf5ee82c5c0p-55,
            0x1.eaee8744b05f0p-2, -0x1.789b43c9b027dp-58, 0x1.c1528065b7d50p-1, -0x1.892111312e828p-55,
            0x1.f1eff6bc4f97bp-2, 0x1.17212f8a7525cp-56, 0x1.bf641081e7536p-1, 0x1.b7bd71628a9a1p-55,
            0x1.f8e99e76abc97p-2, 0x1.9d950af2d00a3p-58, 0x1.bd6ea310294f5p-1, 0x1.31bbcc88c109dp-56,
            0x1.ffdb628d2f57ap-2, 0x1.f4a992e905b6ap-57, 0x1.bb723fe630f32p-1, 0x1.72bd2452d0a39p-56,
            0x1.0362939c69955p-1, -0x1.2d8cd78397b01p-55, 0x1.b96eeef58840ep-1, 0x1.45a3cc78fade0p-58,
            0x1.06d3686946e5bp-1, 0x1.3f5ae4538ff1bp-55, 0x1.b764b84b704c2p-1, -0x1.f5848c21b389bp-55,
            0x1.0a4021e9e1001p-1, -0x1.6f643a13914f6p-55, 0x1.b553a410c104ep-1, 0x1.8ff7947027a16p-58,
            0x1.0da8b26b5672ep-1, -0x1.a58def0bee909p-55, 0x1.b33bba89c8948p-1, 0x1.ea6a51d1f6ca9p-55,
            0x1.110d0c4b69c3bp-1, 0x1.d918998809981p-55, 0x1.b11d04162a4c6p-1, 0x1.1dd561efbc0c2p-56,
            0x1.146d21f8b7f82p-1, 0x1.bf9535e2739a8p-56, 0x1.aef78930bd275p-1, -0x1.f836279746f94p-56,
            0x1.17c8e5f2eedb0p-1, 0x1.35e57102e2488p-57, 0x1.accb526f69de5p-1, 0x1.8fb6a8dd6b6ccp-55,
            0x1.1b204acb02fddp-1, -0x1.f190c70cbb5ffp-58, 0x1.aa98688308913p-1, -0x1.b83d607cd5070p-63,
            0x1.1e7343236574cp-1, 0x1.22a3fa4f41d5ap-56, 0x1.a85ed4373e02dp-1, 0x1.9be06385ec792p-57,
            0x1.21c1c1b0394cfp-1, 0x1.e5b324b23aa31p-58, 0x1.a61e9e72586afp-1, 0x1.58330e2fd453fp-55,
            0x1.250bb93788bbbp-1, 0x1.ea3d02457bccep-56, 0x1.a3d7d0352bdcfp-1, -0x1.68dbaeca19669p-55,
            0x1.28511c917a067p-1, -0x1.01df1d9a16b70p-55, 0x1.a18a729aee445p-1, 0x1.95e25736c0358p-60,
            0x1.2b91dea88421ep-1, -0x1.fa371db216ab0p-55, 0x1.9f368ed912f85p-1, -0x1.1d200c5791606p-55,
            0x1.2ecdf279a3082p-1, 0x1.d3557e0e7e37ep-55, 0x1.9cdc2e3f25e5cp-1, 0x1.3f99112993f62p-55,
            0x1.32054b148bc4fp-1, 0x1.f6b42095a135bp-55, 0x1.9a7b5a36a6514p-1, 0x1.722cfcc9fa7a9p-55,
            0x1.3537db9be0367p-1, 0x1.b327e7af040f0p-57, 0x1.98141c42e1310p-1, 0x1.d1ff80488f08dp-55,
            0x1.386597456282bp-1, -0x1.10fada93b07a8p-56, 0x1.95a67e00cb1fdp-1, -0x1.0befda21f862dp-55,
            0x1.3b8e715a2840ap-1, -0x1.97653a7d2f07bp-56, 0x1.93328926d9e92p-1, -0x1.bb77003600cdap-55,
            0x1.3eb25d36cd53ap-1, -0x1.be570e1570fc0p-58, 0x1.90b84784ddaf7p-1, -0x1.0feb10ab93b87p-56,
            0x1.41d14e4ba6790p-1, 0x1.4608fd287ecf5p-55, 0x1.8e37c303d9ad1p-1, -0x1.463a4b53d4bf8p-57,
            0x1.44eb381cf386bp-1, -0x1.3ed6c1e6a5505p-55, 0x1.8bb105a5dc900p-1, 0x1.863e03e9474c1p-55,
            0x1.48000e431159fp-1, -0x1.b194a7463ed10p-55, 0x1.89241985d871fp-1, 0x1.c48d9c413ed84p-55,
            0x1.4b0fc46aab761p-1, 0x1.0da05738cc59ap-61, 0x1.869108d77a6c6p-1, 0x1.338ffe2bfe9ddp-56,
            0x1.4e1a4e54ed51bp-1, -0x1.a492f89b7c76ap-55, 0x1.83f7dde701ca0p-1, -0x1.152cf609bc6e8p-59,
            0x1.511f9fd7b351cp-1, -0x1.5c0e861c48831p-55, 0x1.8158a31916d5dp-1, -0x1.de8b90b8228dep-57,
            0x1.541facddbb724p-1, 0x1.232c28520d391p-56, 0x1.7eb362eaa1488p-1, 0x1.a1d65a4a5959fp-58,
            0x1.571a6966d59b3p-1, 0x1.c843b4d0fb198p-58, 0x1.7c0827f09e54fp-1, -0x1.c73d6d72aee68p-57,
            0x1.5a0fc98813a12p-1, -0x1.d82e2b7d4227bp-55, 0x1.7956fcd7f6543p-1, -0x1.ab276e9d45ae4p-55,
            0x1.5cffc16bf8f0dp-1, 0x1.96cb370eb578ap-55, 0x1.769fec655211fp-1, -0x1.827d5cf8c68c5p-57,
            0x1.5fea4552a9e57p-1, 0x1.0b6cef7ee20b7p-55, 0x1.73e30174efba1p-1, -0x1.5d3ae3d94ad5fp-57,
            0x1.62cf49921ac79p-1, -0x1.edd9855b6241ap-55, 0x1.712046fa77678p-1, 0x1.425b0a5029c81p-55,
            0x1.65aec2963e755p-1, 0x1.126f96b71053cp-55, 0x1.6e57c800cf55ep-1, 0x1.60286dedbd0a6p-55,
            0x1.6888a4e134b2fp-1, -0x1.6b7d37644d5e6p-55, 0x1.6b898fa9efb5dp-1, 0x1.15ac786ccf4b2p-56,
            0x1.6b5ce50b7821ap-1, -0x1.5d5158f702e0fp-57, 0x1.68b5a92eb6253p-1, -0x1.9a91ad985f89cp-55
    };

    private static double betaln(double a0, double b0) {
        double a = min(a0, b0), b = max(a0, b0);
        if (a >= 8.) {
            double w = bcorr(a, b), h = a / b;
            double u = -(a - 0.5) * glog(h / (h + 1.)), v = b * alnrel(h);
            double z = glog(b) * -0.5 + .918938533204673 + w;
            return u > v ? z - v - u : z - u - v;
        }
        if (a < 1.) return b < 8. ? gamln(a) + (gamln(b) - gamln(a + b)) : gamln(a) + algdiv(a, b);
        double w = 0.;
        if (a < 2.) {
            if (b <= 2.) return gamln(a) + gamln(b) - gsumln(a, b);
            if (b >= 8.) return gamln(a) + algdiv(a, b);
        } else {
            int n = (int) (a - 1.);
            w = 1.;
            if (b > 1e3) {
                for (int i = 1; i <= n; ++i) {
                    a -= 1.;
                    w *= a / (a / b + 1.);
                }
                return glog(w) - n * glog(b) + (gamln(a) + algdiv(a, b));
            }
            for (int i = 1; i <= n; ++i) {
                a -= 1.;
                double h = a / b;
                w *= h / (h + 1.);
            }
            w = glog(w);
            if (b >= 8.) return w + gamln(a) + algdiv(a, b);
        }
        int n = (int) (b - 1.);
        double z = 1.;
        for (int i = 1; i <= n; ++i) {
            b -= 1.;
            z *= b / (a + b);
        }
        return w + glog(z) + (gamln(a) + (gamln(b) - gsumln(a, b)));
    }

    private static double gsumln(double a, double b) {
        double x = a + b - 2.;
        if (x <= 0.25)
            return gamln1(x + 1.);
        if (x <= 1.25)
            return gamln1(x) + alnrel(x);
        return gamln1(x - 1.) + glog(x * (x + 1.));
    }

    private static double bcorr(double a0, double b0) {
        final double c0 = .0833333333333333;
        final double c1 = -.00277777777760991;
        final double c2 = 7.9365066682539e-4;
        final double c3 = -5.9520293135187e-4;
        final double c4 = 8.37308034031215e-4;
        final double c5 = -.00165322962780713;
        double result, r1;
        double a, b, c, h, t, w, x, s3, s5, x2, s7, s9, s11;
        a = min(a0, b0);
        b = max(a0, b0);
        h = a / b;
        c = h / (h + 1.);
        x = 1. / (h + 1.);
        x2 = x * x;
        s3 = x + x2 + 1.;
        s5 = x + x2 * s3 + 1.;
        s7 = x + x2 * s5 + 1.;
        s9 = x + x2 * s7 + 1.;
        s11 = x + x2 * s9 + 1.;
        r1 = 1. / b;
        t = r1 * r1;
        w = ((((c5 * s11 * t + c4 * s9) * t + c3 * s7) * t + c2 * s5) * t + c1 *
                s3) * t + c0;
        w *= c / b;
        r1 = 1. / a;
        t = r1 * r1;
        result = (((((c5 * t + c4) * t + c3) * t + c2) * t + c1) * t + c0) / a +
                w;
        return result;
    }

    private static double algdiv(double a, double b) {
        final double c0 = .0833333333333333;
        final double c1 = -.00277777777760991;
        final double c2 = 7.9365066682539e-4;
        final double c3 = -5.9520293135187e-4;
        final double c4 = 8.37308034031215e-4;
        final double c5 = -.00165322962780713;
        double c, d, h, t, u, v, w, x, s3, s5, x2, s7, s9, s11;
        if (a > b) {
            h = b / a;
            c = 1. / (h + 1.);
            x = h / (h + 1.);
            d = a + (b - 0.5);
        }
        else {
            h = a / b;
            c = h / (h + 1.);
            x = 1. / (h + 1.);
            d = b + (a - 0.5);
        }
        x2 = x * x;
        s3 = x + x2 + 1.;
        s5 = x + x2 * s3 + 1.;
        s7 = x + x2 * s5 + 1.;
        s9 = x + x2 * s7 + 1.;
        s11 = x + x2 * s9 + 1.;
        t = 1./ (b * b);
        w = ((((c5 * s11 * t + c4 * s9) * t + c3 * s7) * t + c2 * s5) * t + c1 *
                s3) * t + c0;
        w *= c / b;
        u = d * alnrel(a / b);
        v = a * (glog(b) - 1.);
        if (u > v)
            return w - v - u;
        else
            return w - u - v;
    }

    private static double gamln(double a) {
        final double d = .418938533204673;
        final double c0 = .0833333333333333;
        final double c1 = -.00277777777760991;
        final double c2 = 7.9365066682539e-4;
        final double c3 = -5.9520293135187e-4;
        final double c4 = 8.37308034031215e-4;
        final double c5 = -.00165322962780713;
        if (a <= 0.8)
            return gamln1(a) - glog(a);
        else if (a <= 2.25)
            return gamln1(a - 0.5 - 0.5);
        else if (a < 10.) {
            int i, n = (int)(a - 1.25);
            double t = a;
            double w = 1.;
            for (i = 1; i <= n; ++i) {
                t += -1.;
                w *= t;
            }
            return gamln1(t - 1.) + glog(w);
        }
        else {
            double t = 1. / (a * a);
            double w = (((((c5 * t + c4) * t + c3) * t + c2) * t + c1) * t + c0) / a;
            return d + w + (a - 0.5) * (glog(a) - 1.);
        }
    }

    private static final double[] ERF_A = {
            7.7105849500132e-5,-.00133733772997339,
            .0323076579225834,.0479137145607681,.128379167095513
    };
    private static final double[] ERF_B = {
            .00301048631703895,.0538971687740286,
            .375795757275549
    };
    private static final double[] ERF_P = {
            -1.36864857382717e-7,.564195517478974,
            7.21175825088309,43.1622272220567,152.98928504694,
            339.320816734344,451.918953711873,300.459261020162
    };
    private static final double[] ERF_Q = {
            1.,12.7827273196294,77.0001529352295,
            277.585444743988,638.980264465631,931.35409485061,
            790.950925327898,300.459260956983
    };
    private static final double[] ERF_R = {
            2.10144126479064,26.2370141675169,
            21.3688200555087,4.6580782871847,.282094791773523
    };
    private static final double[] ERF_S = {
            94.153775055546,187.11481179959,
            99.0191814623914,18.0124575948747
    };
    private static final double[] GAM1_R = {
            -.422784335098468,-.771330383816272,
            -.244757765222226,.118378989872749,9.30357293360349e-4,
            -.0118290993445146,.00223047661158249,2.66505979058923e-4,
            -1.32674909766242e-4
    };
    private static final double[] GAM1_P = {
            .577215664901533,-.409078193005776,
            -.230975380857675,.0597275330452234,.0076696818164949,
            -.00514889771323592,5.89597428611429e-4
    };
    private static final double[] GAM1_Q = {
            1.,.427569613095214,.158451672430138,
            .0261132021441447,.00423244297896961
    };
    private static final double[] PSI_P1 = {
            .0089538502298197,4.77762828042627,
            142.441585084029,1186.45200713425,3633.51846806499,
            4138.10161269013,1305.60269827897
    };
    private static final double[] PSI_Q1 = {
            44.8452573429826,520.752771467162,
            2210.0079924783,3641.27349079381,1908.310765963,
            6.91091682714533e-6
    };
    private static final double[] PSI_P2 = {
            -2.12940445131011,-7.01677227766759,
            -4.48616543918019,-.648157123766197
    };
    private static final double[] PSI_Q2 = {
            32.2703493791143,89.2920700481861,
            54.6117738103215,7.77788548522962
    };
}
