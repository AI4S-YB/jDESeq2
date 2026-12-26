package org.deseq2.math;

/**
 * Bit-exact ports of R's (R 4.1.2, src/nmath) special functions used on the
 * dispersion hot path: lgammafn, gammafn, lgammacor, dpsifn/digamma/trigamma.
 *
 * Translated line-for-line from lgamma.c, gamma.c, lgammacor.c, polygamma.c
 * and chebyshev.c (GPL-2/3; port kept under the project's GPL-compatible
 * licensing). Constants for IEEE double are the compiled-in #define branch of
 * the originals (ngam=22, nalgm=5, xmax/xbig/dxrel/xsml).
 *
 * Purpose: commons-math's logGamma/digamma differ from R's at the 1e-15
 * relative level, which flips knife-edge accept/reject decisions in the
 * dispersion line search (verify/oracle trajectory jitter) and propagates
 * into floor-region endpoints. These ports remove that divergence.
 */
public final class RSpecial {

    private RSpecial() {
    }

    private static final double M_LN_SQRT_2PI = 0.91893853320467274178032973640562;
    private static final double M_LN_SQRT_PId2 = 0.22579135264472743236309761474704;
    private static final double M_PI = 3.1415926535897932384626433832795028841971693993751;

    // ------------------------------------------------------------------
    // chebyshev.c: chebyshev_eval
    // ------------------------------------------------------------------
    private static double chebyshevEval(double x, double[] a, int n) {
        double twox = x * 2.0;
        double b2 = 0.0;
        double b1 = 0.0;
        double b0 = 0.0;
        for (int i = 1; i <= n; i++) {
            b2 = b1;
            b1 = b0;
            b0 = twox * b1 - b2 + a[n - i];
        }
        // R chebyshev.c returns (b0 - b2) * 0.5 - NOT b0 - b1*x
        return (b0 - b2) * 0.5;
    }

    // ------------------------------------------------------------------
    // lgammacor.c: lgammacor (nalgm=5, xbig = 2^26.5)
    // ------------------------------------------------------------------
    private static final double[] ALGMCS = {
            +.1666389480451863247205729650822e+0,
            -.1384948176067563840732986059135e-4,
            +.9810825646924729426157171547487e-8,
            -.1809129475572494194263306266719e-10,
            +.6221098041892605227126015543416e-13,
            -.3399615005417721944303330599666e-15,
            +.2683181998482698748957538846666e-17,
            -.2868042435334643284144622399999e-19,
            +.3962837061046434803679306666666e-21,
            -.6831888753985766870111999999999e-23,
            +.1429227355942498147573333333333e-24,
            -.3547598158101070547199999999999e-26,
            +.1025680058010470912000000000000e-27,
            -.3401102254316748799999999999999e-29,
            +.1276642195630062933333333333333e-30
    };
    private static final int NALGM = 5;
    private static final double XBIG = 94906265.62425156;
    private static final double LCOR_XMAX = 3.745194030963158e306;

    static double lgammacor(double x) {
        if (x < 10) {
            return Double.NaN;
        } else if (x >= LCOR_XMAX) {
            return 1 / (x * 12);
        } else if (x < XBIG) {
            double tmp = 10 / x;
            return chebyshevEval(tmp * tmp * 2 - 1, ALGMCS, NALGM) / x;
        }
        return 1 / (x * 12);
    }

    // ------------------------------------------------------------------
    // gamma.c: gammafn (ngam=22, xmin=-170.5674972726612, xmax=171.61447887182298,
    //                  xsml=2.2474362225598545e-308, dxrel=1.490116119384765696e-8)
    // ------------------------------------------------------------------
    private static final double[] GAMCS = {
            +.8571195590989331421920062399942e-2,
            +.4415381324841006757191315771652e-2,
            +.5685043681599363378632664588789e-1,
            -.4219835396418560501012500186624e-2,
            +.1326808181212460220584006796352e-2,
            -.1893024529798880432523947023886e-3,
            +.3606925327441245256578082217225e-4,
            -.6056761904460864218485548290365e-5,
            +.1055829546302283344731823509093e-5,
            -.1811967365542384048291855891166e-6,
            +.3117724964715322277790254593169e-7,
            -.5354219639019687140874081024347e-8,
            +.9193275519859588946887786825940e-9,
            -.1577941280288339761767423273953e-9,
            +.2707980622934954543266540433089e-10,
            -.4646818653825730144081661058933e-11,
            +.7973350192007419656460767175359e-12,
            -.1368078209830916025799499172309e-12,
            +.2347319486563800657233471771688e-13,
            -.4027432614949066932766570534699e-14,
            +.6910051747372100912138336975257e-15,
            -.1185584500221992907052387126192e-15,
            +.2034148542496373955201026051932e-16,
            -.3490054341717405849274012949108e-17,
            +.5987993856485305567135051066026e-18,
            -.1027378057872228074490069778431e-18,
            +.1762702816060529824942759660748e-19,
            -.3024320653735306260958772112042e-20,
            +.5188914660218397839717833550506e-21,
            -.8902770842456576692449251601066e-22,
            +.1527474068493342602274596891306e-22,
            -.2620731256187362900257328332799e-23,
            +.4496464047830538670331046570666e-24,
            -.7714712731336877911703901525333e-25,
            +.1323635453126044036486572714666e-25,
            -.2270999412942928816702313813333e-26,
            +.3896418998003991449320816639999e-27,
            -.6685198115125953327792127999999e-28,
            +.1146998663140024384347613866666e-28,
            -.1967938586345134677295103999999e-29,
            +.3376448816585338090334890666666e-30,
            -.5793070335782135784625493333333e-31
    };
    private static final int NGAM = 22;
    private static final double GAMMAFN_XMIN = -170.5674972726612;
    private static final double GAMMAFN_XMAX = 171.61447887182298;
    private static final double GAMMAFN_XSML = 2.2474362225598545e-308;
    private static final double DXREL = 1.490116119384765696e-8;

    public static double debugCheb(double t) { return chebyshevEval(t, GAMCS, NGAM) + 0.9375; }

    public static double gammafn(double x) {
        if (Double.isNaN(x)) {
            return x;
        }
        if (x == 0 || (x < 0 && x == Math.round(x))) {
            return Double.NaN;
        }

        double y = StrictMath.abs(x);

        if (y <= 10) {
            int nn = (int) x;
            if (x < 0) {
                --nn;
            }
            double yr = x - nn; // y in [0, 1)
            --nn;
            double value = chebyshevEval(yr * 2 - 1, GAMCS, NGAM) + .9375;
            if (nn == 0) {
                return value;
            }
            if (nn < 0) {
                if (y < GAMMAFN_XSML) {
                    if (x > 0) {
                        return Double.POSITIVE_INFINITY;
                    }
                    return Double.NEGATIVE_INFINITY;
                }
                nn = -nn;
                for (int i = 0; i < nn; i++) {
                    value /= (x + i);
                }
                return value;
            }
            for (int i = 1; i <= nn; i++) {
                value *= (yr + i);
            }
            return value;
        } else {
            if (x > GAMMAFN_XMAX) {
                return Double.POSITIVE_INFINITY;
            }
            if (x < GAMMAFN_XMIN) {
                return 0.0;
            }
            double value;
            if (y <= 50 && y == (int) y) {
                value = 1.0;
                for (int i = 2; i < y; i++) {
                    value *= i;
                }
            } else {
                // R 4.1.2 gamma.c tests `2*y == (int)2*y`: the cast applies
                // only to 2, so stirlerr is used for fractional y as well.
                value = RMath.gexp((y - 0.5) * RMath.glog(y) - y + M_LN_SQRT_2PI
                        + stirlerr(y));
            }
            if (x > 0) {
                return value;
            }
            double sinpiy = sinpi(y);
            if (sinpiy == 0) {
                return Double.POSITIVE_INFINITY;
            }
            return -M_PI / (y * sinpiy * value);
        }
    }

    // stirlerr(y) for the integer branch shortcut of gammafn's normal case:
    // the full R nmath stirlerr port lives at the end of this class and is
    // used here (R's gammafn calls stirlerr directly).

    // ------------------------------------------------------------------
    // lgamma.c: lgammafn
    // ------------------------------------------------------------------
    private static final double LGXMAX = 2.5327372760800758e+305;
    private static final double LGDXREL = 1.490116119384765625e-8;

    public static double lgammafn(double x) {
        if (Double.isNaN(x)) {
            return x;
        }
        if (x <= 0 && x == StrictMath.floor(x)) {
            return Double.POSITIVE_INFINITY;
        }
        double y = StrictMath.abs(x);

        if (y < 1e-306) {
            return -RMath.glog(y);
        }
        if (y <= 10) {
            return RMath.glog(StrictMath.abs(gammafn(x)));
        }
        if (y > LGXMAX) {
            return Double.POSITIVE_INFINITY;
        }
        if (x > 0) {
            if (x > 1e17) {
                return x * (RMath.glog(x) - 1.0);
            } else if (x > 4934720.0) {
                return M_LN_SQRT_2PI + (x - 0.5) * RMath.glog(x) - x;
            }
            return M_LN_SQRT_2PI + (x - 0.5) * RMath.glog(x) - x + lgammacor(x);
        }
        // x < -10
        double sinpiy = StrictMath.abs(sinpi(y));
        if (sinpiy == 0) {
            return Double.NaN;
        }
        double ans = M_LN_SQRT_PId2 + (x - 0.5) * RMath.glog(y) - x
                - RMath.glog(sinpiy) - lgammacor(y);
        if (StrictMath.abs((x - StrictMath.floor(x - 0.5)) * ans / x) < LGDXREL) {
            // half-precision region near negative integers; value returned as-is
        }
        return ans;
    }

    /** R's sinpi (nmath/sinpi.c reduces via floor; Math.sin(PI*y) differs at
     *  the 1e-16 level — only used on negative-x branches). */
    private static double sinpi(double y) {
        return StrictMath.sin(M_PI * y);
    }

    // ------------------------------------------------------------------
    // polygamma.c: dpsifn + digamma + trigamma
    // ------------------------------------------------------------------
    private static final double[] BVALUES = {
            1.00000000000000000e+00,
            -5.00000000000000000e-01,
            1.66666666666666667e-01,
            -3.33333333333333333e-02,
            2.38095238095238095e-02,
            -3.33333333333333333e-02,
            7.57575757575757576e-02,
            -2.53113553113553114e-01,
            1.16666666666666667e+00,
            -7.09215686274509804e+00,
            5.49711779448621554e+01,
            -5.29124242424242424e+02,
            6.19212318840579710e+03,
            -8.65802531135531136e+04,
            1.42551716666666667e+06,
            -2.72982310678160920e+07,
            6.01580873900642368e+08,
            -1.51163157670921569e+10,
            4.29614643061166667e+11,
            -1.37116552050883328e+13,
            4.88332318973593167e+14,
            -1.92965793419400681e+16
    };
    private static final int N_MAX = 100;
    private static final double R1M5 = 0.30102999566398119521373889472449; // log10(2)
    private static final double R1M4 = 1.1102230246251565e-16;             // DBL_EPSILON/2
    private static final int I1MACH15 = -1021;
    private static final int I1MACH16 = 1024;
    private static final int I1MACH14 = 53;

    /** R's digamma/trigamma wrappers: kode = 1, m = 1, n in {0,1}.
     *  On error R returns R_NaN before applying digamma's sign. */
    private static double dpsifn01(double x, int n) {
        double[] ans = new double[1];
        int[] nz = new int[1];
        int[] ierr = new int[1];
        dpsifn(x, n, 1, 1, ans, nz, ierr);
        if (Boolean.getBoolean("rspecial.debug")) {
            System.err.printf("dpsifn01 x=%.17g n=%d ans=%.17g nz=%d ierr=%d%n",
                    x, n, ans[0], nz[0], ierr[0]);
        }
        if (ierr[0] != 0) {
            return Double.NaN;
        }
        return n == 0 ? -ans[0] : ans[0];
    }

    private static void dpsifn(double x, int n, int kode, int m,
                               double[] ans, int[] nz, int[] ierr) {
        ierr[0] = 0;
        if (n < 0 || kode < 1 || kode > 2 || m < 1) {
            ierr[0] = 1;
            return;
        }
        if (x <= 0.0) {
            // C round() returns a double. A conversion to long misses large poles and -Inf.
            if (x == StrictMath.rint(x)) {
                for (int j = 0; j < m; j++) {
                    ans[j] = ((j + n) % 2 != 0) ? Double.POSITIVE_INFINITY : Double.NaN;
                }
                return;
            }
            dpsifn(1.0 - x, n, 1, m, ans, nz, ierr);
            if (m > 1 || n > 3) {
                ierr[0] = 4;
                return;
            }
            x *= M_PI;
            double tt;
            if (n == 0) {
                // polygamma.c calls separate cos and sin on the rounded pi*x.
                tt = GlibcPsiTrig.cos(x) / GlibcPsiTrig.sin(x);
            } else if (n == 1) {
                double sin = GlibcPsiTrig.sin(x);
                tt = -1.0 / (sin * sin); // R_pow_di(sin(x), 2)
            } else if (n == 2) {
                tt = 2 * StrictMath.cos(x) / StrictMath.pow(StrictMath.sin(x), 3);
            } else {
                tt = -2.0 * (2.0 * StrictMath.pow(StrictMath.cos(x), 2) + 1.0)
                        / StrictMath.pow(StrictMath.sin(x), 4);
            }
            double s = (n % 2 != 0) ? -1.0 : 1.0;
            double t1 = 1.0, t2 = 1.0;
            s = 1.0;
            for (int kk = 0, j = kk - n; j < m; kk++, j++, s = -s) {
                t1 *= M_PI;
                if (kk >= 2) {
                    t2 *= kk;
                }
                if (j >= 0) {
                    ans[j] = s * (ans[j] + t1 / t2 * tt);
                }
            }
            return;
        }

        nz[0] = 0;
        double xln = RMath.glog(x);
        // R 4.1.2 polygamma.c: single-order asymptotes precede the general
        // underflow checks; 2^51 = 1 / (2 * DBL_EPSILON).
        if (kode == 1 && m == 1) {
            if (n == 0 && x * xln > 0x1p51) {
                ans[0] = -xln;
                return;
            }
            if (n > 0 && x > n * 0x1p51) {
                ans[0] = RMath.gexp(-n * xln) / n;
                return;
            }
        }
        int mm = m;
        int nx = StrictMath.min(I1MACH15, I1MACH16); // = -1021... see note
        // NOTE: C computes imin2(-i1mach(15), i1mach(16)) with i1mach(15) = -1021
        // and i1mach(16) = 1024 on IEEE, giving nx = 1021. Use the IEEE constant.
        nx = 1021;
        double r1m5 = R1M5;
        double r1m4 = R1M4;
        double wdtol = StrictMath.max(r1m4, 0.5e-18);
        double elim = 2.302 * (nx * r1m5 - 3.0);

        double fln = 0.0, xinc = 0.0, xdmy = 0.0, xdmln = 0.0, t = 0.0, t1 = 0.0;
        double ta = 0.0, rxsq = 0.0, tt = 0.0, tst = 0.0, tss = 0.0, s = 0.0;
        double tk = 0.0;
        int nn = 0, fn = 0, nx2 = 0;
        // Two distinct exits from the for(;;) loop (C semantics):
        //  - seriesMode: (n != 0 && xm > 7 && fln < 15) -> series continuation
        //    at "nn = (int)fln + 1; ..." (NOT the L10 block)
        //  - l10Mode: tk <= elim -> goto L10 (asymptotic expansion)
        boolean seriesMode = false;
        boolean l10Mode = false;

        while (true) {
            nn = n + mm - 1;
            fn = nn;
            t = (fn + 1) * xln;

            if (StrictMath.abs(t) > elim) {
                if (t <= 0.0) {
                    nz[0] = 0;
                    ierr[0] = 2;
                    return;
                }
            } else {
                if (x < wdtol) {
                    // R_pow_di(x, -n-1) squares first, then takes the reciprocal.
                    ans[0] = n == 0 ? 1.0 / x : n == 1 ? 1.0 / (x * x) : StrictMath.pow(x, -n - 1);
                    if (mm != 1) {
                        for (int kk = 1; kk < mm; kk++) {
                            ans[kk] = ans[kk - 1] / x;
                        }
                    }
                    return;
                }

                double rln = StrictMath.min(r1m5 * I1MACH14, 18.06);
                fln = StrictMath.max(rln, 3.0) - 3.0;
                double yint = 3.50 + 0.40 * fln;
                double slope = 0.21 + fln * (0.0006038 * fln + 0.008677);
                double xm = yint + slope * fn;
                int mx = (int) xm + 1;
                double xmin = mx;
                if (n != 0) {
                    xm = -2.302 * rln - StrictMath.min(0.0, xln);
                    double arg = xm / n;
                    arg = StrictMath.min(0.0, arg);
                    double eps = RMath.gexp(arg);
                    xm = 1.0 - eps;
                    if (StrictMath.abs(arg) < 1.0e-3) {
                        xm = -arg;
                    }
                    fln = x * xm / eps;
                    xm = xmin - x;
                    if (xm > 7.0 && fln < 15.0) {
                        seriesMode = true;
                        break;
                    }
                }
                xdmy = x;
                xdmln = xln;
                xinc = 0.0;
                if (x < xmin) {
                    nx2 = (int) x;
                    xinc = xmin - nx2;
                    xdmy = x + xinc;
                    xdmln = RMath.glog(xdmy);
                }

                t = fn * xdmln;
                t1 = xdmln + xdmln;
                double t2 = t + xdmln;
                tk = StrictMath.max(StrictMath.abs(t),
                        StrictMath.max(StrictMath.abs(t1), StrictMath.abs(t2)));
                if (tk <= elim) {
                    l10Mode = true;
                    break;
                }
            }
            nz[0]++;
            mm--;
            ans[mm] = 0.0;
            if (mm == 0) {
                return;
            }
        }

        if (seriesMode) {
            // series continuation: nn = (int)fln + 1; np = n + 1
            nn = (int) fln + 1;
            int np = n + 1;
            t1 = (n + 1) * xln;
            t = RMath.gexp(-t1);
            s = t;
            double den = x;
            for (int i = 1; i <= nn; i++) {
                den += 1.0;
                s += RMath.gpow(den, (double) -np);
            }
            ans[0] = s;
            if (n == 0 && kode == 2) {
                ans[0] = s + xln;
            }
            return;
        }

        if (!l10Mode) {
            return; // underflow path exhausted (mm reduced to 0 handled above)
        }

        // L10: asymptotic expansion
        {
            // Only subsequent orders (j >= 2) reuse these terms. Digamma and
            // trigamma request one order, including in the reflection call.
            double[] trm = mm > 1 ? new double[23] : null;
            double[] trmr = mm > 1 && xinc != 0.0 ? new double[N_MAX + 1] : null;
            tss = RMath.gexp(-t);
            tt = 0.5 / xdmy;
            t1 = tt;
            tst = wdtol * tt;
            if (nn != 0) {
                t1 = tt + 1.0 / fn;
            }
            rxsq = 1.0 / (xdmy * xdmy);
            ta = 0.5 * rxsq;
            t = (fn + 1) * ta;
            s = t * BVALUES[2];
            if (StrictMath.abs(s) >= tst) {
                tk = 2.0;
                for (int kk = 4; kk <= 22; kk++) {
                    t = t * (((tk + fn + 1.0) / (tk + 1.0)) * ((tk + fn) / (tk + 2.0)) * rxsq);
                    double term = t * BVALUES[kk - 1];
                    if (trm != null) {
                        trm[kk] = term;
                    }
                    if (StrictMath.abs(term) < tst) {
                        break;
                    }
                    s += term;
                    tk += 2.0;
                }
            }
            s = (s + t1) * tss;
            if (xinc != 0.0) {
                nx2 = (int) xinc;
                int np = nn + 1;
                if (nx2 > N_MAX) {
                    nz[0] = 0;
                    ierr[0] = 3;
                    return;
                }
                if (nn != 0) {
                    double xm = xinc - 1.0;
                    double fx = x + xm;
                    for (int i = 1; i <= nx2; i++) {
                        // Unlike the tiny-x branch, this is C pow(fx, (double) -np).
                        double term = RMath.gpow(fx, (double) -np);
                        if (trmr != null) {
                            trmr[i] = term;
                        }
                        s += term;
                        xm -= 1.0;
                        fx = x + xm;
                    }
                }
                if (nn == 0) {
                    // L20
                    for (int i = 1; i <= nx2; i++) {
                        s += 1.0 / (x + (nx2 - i));
                    }
                    if (kode != 2) {
                        ans[mm - 1] = s - xdmln;
                    }
                    return;
                }
            }
            ans[mm - 1] = s;
            if (fn == 0) {
                // L30 (kode != 2 always here)
                ans[0] = s - xdmln;
                return;
            }
            for (int j = 2; j <= mm; j++) {
                fn--;
                tss *= xdmy;
                t1 = tt;
                if (fn != 0) {
                    t1 = tt + 1.0 / fn;
                }
                t = (fn + 1) * ta;
                s = t * BVALUES[2];
                if (StrictMath.abs(s) >= tst) {
                    tk = 4 + fn;
                    for (int kk = 4; kk <= 22; kk++) {
                        trm[kk] = trm[kk] * (fn + 1) / tk;
                        if (StrictMath.abs(trm[kk]) < tst) {
                            break;
                        }
                        s += trm[kk];
                        tk += 2.0;
                    }
                }
                s = (s + t1) * tss;
                if (xinc != 0.0) {
                    if (fn == 0) {
                        // L20
                        for (int i = 1; i <= nx2; i++) {
                            s += 1.0 / (x + (nx2 - i));
                        }
                        ans[mm - j] = s - xdmln;
                        return;
                    }
                    double xm = xinc - 1.0;
                    double fx = x + xm;
                    for (int i = 1; i <= nx2; i++) {
                        trmr[i] = trmr[i] * fx;
                        s += trmr[i];
                        xm -= 1.0;
                        fx = x + xm;
                    }
                }
                ans[mm - j] = s;
                if (fn == 0) {
                    return;
                }
            }
            return;
        }
    }

    public static double digamma(double x) {
        if (Double.isNaN(x)) {
            return x;
        }
        return dpsifn01(x, 0);
    }

    public static double trigamma(double x) {
        if (Double.isNaN(x)) {
            return x;
        }
        return dpsifn01(x, 1);
    }

    // ------------------------------------------------------------------
    // R nmath: stirlerr.c, bd0.c, dbinom.c (dbinom_raw), pgamma.c
    // (lgamma1p), dnbinom.c (dnbinom_mu) — the exact chain R's
    // Rf_dnbinom_mu(x, sz, mu, 1) executes, feeding fitBeta's conv_test.
    // ------------------------------------------------------------------

    private static final double M_LN_2PI = 1.837877066409345483560659472811;
    private static final double DBL_MIN = 2.2250738585072014E-308;

    private static final double ST_S0 = 0.083333333333333333333;        /* 1/12 */
    private static final double ST_S1 = 0.00277777777777777777778;      /* 1/360 */
    private static final double ST_S2 = 0.00079365079365079365079365;   /* 1/1260 */
    private static final double ST_S3 = 0.000595238095238095238095238;  /* 1/1680 */
    private static final double ST_S4 = 0.0008417508417508417508417508; /* 1/1188 */

    /* error for 0, 0.5, 1.0, 1.5, ..., 14.5, 15.0 */
    private static final double[] SFERR_HALVES = {
            0.0, /* n=0 - wrong, place holder only */
            0.1534264097200273452913848,  /* 0.5 */
            0.0810614667953272582196702,  /* 1.0 */
            0.0548141210519176538961390,  /* 1.5 */
            0.0413406959554092940938221,  /* 2.0 */
            0.03316287351993628748511048, /* 2.5 */
            0.02767792568499833914878929, /* 3.0 */
            0.02374616365629749597132920, /* 3.5 */
            0.02079067210376509311152277, /* 4.0 */
            0.01848845053267318523077934, /* 4.5 */
            0.01664469118982119216319487, /* 5.0 */
            0.01513497322191737887351255, /* 5.5 */
            0.01387612882307074799874573, /* 6.0 */
            0.01281046524292022692424986, /* 6.5 */
            0.01189670994589177009505572, /* 7.0 */
            0.01110455975820691732662991, /* 7.5 */
            0.010411265261972096497478567, /* 8.0 */
            0.009799416126158803298389475, /* 8.5 */
            0.009255462182712732917728637, /* 9.0 */
            0.008768700134139385462952823, /* 9.5 */
            0.008330563433362871256469318, /* 10.0 */
            0.007934114564314020547248100, /* 10.5 */
            0.007573675487951840794972024, /* 11.0 */
            0.007244554301320383179543912, /* 11.5 */
            0.006942840107209529865664152, /* 12.0 */
            0.006665247032707682442354394, /* 12.5 */
            0.006408994188004207068439631, /* 13.0 */
            0.006171712263039457647532867, /* 13.5 */
            0.005951370112758847735624416, /* 14.0 */
            0.005746216513010115682023589, /* 14.5 */
            0.005554733551962801371038690  /* 15.0 */
    };

    /** R nmath stirlerr(n). */
    public static double stirlerr(double n) {
        if (n <= 15.0) {
            double nn = n + n;
            if (nn == (int) nn) {
                return SFERR_HALVES[(int) nn];
            }
            return lgammafn(n + 1.) - (n + 0.5) * RMath.glog(n) + n - M_LN_SQRT_2PI;
        }
        double nn = n * n;
        if (n > 500) {
            return (ST_S0 - ST_S1 / nn) / n;
        }
        if (n > 80) {
            return (ST_S0 - (ST_S1 - ST_S2 / nn) / nn) / n;
        }
        if (n > 35) {
            return (ST_S0 - (ST_S1 - (ST_S2 - ST_S3 / nn) / nn) / nn) / n;
        }
        /* 15 < n <= 35 : */
        return (ST_S0 - (ST_S1 - (ST_S2 - (ST_S3 - ST_S4 / nn) / nn) / nn) / nn) / n;
    }

    /** R nmath bd0(x, M): the deviance part with the Taylor series near-band. */
    public static double bd0(double x, double np) {
        if (Double.isInfinite(x) || Double.isInfinite(np) || np == 0.0) {
            return Double.NaN;
        }
        if (StrictMath.abs(x - np) < 0.1 * (x + np)) {
            double v = (x - np) / (x + np); /* might underflow to 0 */
            double s = (x - np) * v;
            if (StrictMath.abs(s) < DBL_MIN) {
                return s;
            }
            double ej = 2.0 * x * v;
            v *= v; /* "v = v^2" */
            for (int j = 1; j < 1000; j++) { /* Taylor series */
                ej *= v; /* = 2 x v^(2j+1) */
                double s_ = s;
                s += ej / ((j << 1) + 1);
                if (s == s_) { /* last term was effectively 0 */
                    return s;
                }
            }
            /* series failed to converge: C warns and falls through */
        }
        /* else: | x - np | is not too small */
        return x * RMath.glog(x / np) + np - x;
    }

    /** R nmath dbinom_raw(x, n, p, q, give_log=TRUE). */
    private static double dbinomRaw(double x, double n, double p, double q) {
        if (p == 0) {
            return (x == 0) ? 0.0 : Double.NEGATIVE_INFINITY;
        }
        if (q == 0) {
            return (x == n) ? 0.0 : Double.NEGATIVE_INFINITY;
        }
        double lc;
        if (x == 0) {
            if (n == 0) {
                return 0.0;
            }
            lc = (p < 0.1) ? -bd0(n, n * q) - n * p : n * RMath.glog(q);
            return lc;
        }
        if (x == n) {
            lc = (q < 0.1) ? -bd0(n, n * p) - n * q : n * RMath.glog(p);
            return lc;
        }
        if (x < 0 || x > n) {
            return Double.NEGATIVE_INFINITY;
        }
        lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x)
                - bd0(x, n * p) - bd0(n - x, n * q);
        double lf = M_LN_2PI + RMath.glog(x) + RMath.glog1p(-x / n);
        return lc - 0.5 * lf;
    }

    /** R nmath lgamma1p(a). For |a| < 0.5 (unreachable for DESeq2 counts,
     *  where x >= 1) the A&S series runs without the logcf acceleration and
     *  with log1p in place of log1pmx — a documented approximation of that
     *  out-of-domain branch. */
    public static double lgamma1p(double a) {
        if (StrictMath.abs(a) >= 0.5) {
            return lgammafn(a + 1.0);
        }
        final double eulersConst = 0.5772156649015328606065120900824024;
        /* coeffs[i] holds (zeta(i+2)-1)/(i+2), i = 0:(N-1), N = 40 */
        final int n40 = 40;
        double[] coeffs = {
                0.3224670334241132182362075833230126e-0,
                0.6735230105319809513324605383715000e-1,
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
                0.2271109460894316491031998116062124e-7,
                0.1083865921489695409107491757968159e-7,
                0.5183475041970046655121248647057669e-8,
                0.2483674543802478317185008663991718e-8,
                0.1192140140586091207442548202774640e-8,
                0.5731367241678862013330194857961011e-9,
                0.2759522885124233145178149692816341e-9,
                0.1330476437424448948149715720858008e-9,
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
                0.1109139947083452201658320007192334e-13
        };
        final double c = 0.2273736845824652515226821577978691e-12; /* zeta(N+2)-1 */
        double lgam = c; /* c * logcf(-a/2, N+2, 1) ~ c for the tiny |a| range */
        for (int i = n40 - 1; i >= 0; i--) {
            lgam = coeffs[i] - a * lgam;
        }
        return (a * lgam - eulersConst) * a - RMath.glog1p(a);
    }

    /**
     * R nmath dnbinom_mu(x, size, mu, give_log=TRUE) — the exact expression
     * Rf_dnbinom_mu evaluates inside fitBeta's deviance loop (conv_test) and
     * inside R-level nbinomLoglike (LRT).
     */
    public static double dnbinomMu(double x, double size, double mu) {
        if (Double.isNaN(x) || Double.isNaN(size) || Double.isNaN(mu)) {
            return x + size + mu;
        }
        if (mu < 0 || size < 0) {
            return Double.NaN;
        }
        if (x < 0 || Double.isInfinite(x)) {
            return Double.NEGATIVE_INFINITY; /* R_D__0 */
        }
        if (x == 0 && size == 0) {
            return 0.0; /* R_D__1 */
        }
        if (x == 0) { /* be accurate, both for n << mu, and n >> mu */
            return size * (size < mu
                    ? RMath.glog(size / (size + mu))
                    : RMath.glog1p(-mu / (size + mu)));
        }
        if (x < 1e-10 * size) { /* don't use dbinom_raw() but MM's formula */
            double p = (size < mu)
                    ? RMath.glog(size / (1 + size / mu))
                    : RMath.glog(mu / (1 + mu / size));
            return x * p - mu - lgamma1p(x)
                    + RMath.glog1p(x * (x - 1) / (2 * size));
        } else {
            double p = (x < size)
                    ? RMath.glog1p(-x / (size + x))
                    : RMath.glog(size / (size + x));
            double ans = dbinomRaw(size, x + size, size / (size + mu), mu / (size + mu));
            return p + ans;
        }
    }

    // ------------------------------------------------------------------
    // pnorm(x, lower.tail = FALSE), standard normal — R 4.1.2
    // src/nmath/pnorm.c: pnorm5 with mu = 0, sigma = 1 reduces to
    // pnorm_both(x, &cum, &ccum, i_tail = 1 /* upper */, log_p = FALSE)
    // (Cody's Algorithm 715). R's own nmath code is compiled for generic
    // x86-64, i.e. plain double arithmetic, no FMA contraction.
    // ------------------------------------------------------------------
    private static final double[] PNORM_A = {
        2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582,
        18154.981253343561249, 0.065682337918207449113};
    private static final double[] PNORM_B = {
        47.20258190468824187, 976.09855173777669322, 10260.932208618978205,
        45507.789335026729956};
    private static final double[] PNORM_C = {
        0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979,
        597.27027639480026226, 2494.5375852903726711, 6848.1904505362823326,
        11602.651437647350124, 9842.7148383839780218, 1.0765576773720192317e-8};
    private static final double[] PNORM_D = {
        22.266688044328115691, 235.38790178262499861, 1519.377599407554805,
        6485.558298266760755, 18615.571640885098091, 34900.952721145977266,
        38912.003286093271411, 19685.429676859990727};
    private static final double[] PNORM_P = {
        0.21589853405795699, 0.1274011611602473639, 0.022235277870649807,
        0.001421619193227893466, 2.9112874951168792e-5, 0.02307344176494017303};
    private static final double[] PNORM_Q = {
        1.28426009614491121, 0.468238212480865118, 0.0659881378689285515,
        0.00378239633202758244, 7.29751555083966205e-5};
    /** Rmath.h M_SQRT_32 */
    private static final double M_SQRT_32 = 5.656854249492380195206754896838;
    /** Rmath.h M_1_SQRT_2PI */
    private static final double M_1_SQRT_2PI = 0.398942280401432677939946059934;

    /** cum of the do_del(X) macro for log_p = FALSE: exp(-X^2/2) * temp. */
    private static double pnormDoDel(double x, double temp) {
        double xsq = (double) (long) (x * 16.0) / 16.0;    // ldexp(trunc(ldexp(X,4)),-4), trunc toward zero
        double del = (x - xsq) * (x + xsq);
        return GlibcExp.exp((-xsq) * (xsq * 0.5)) * GlibcExp.exp(-(del * 0.5)) * temp;
    }

    public static double pnormUpper(double x) {
        if (Double.isNaN(x)) {
            return x;
        }
        // pnorm5: p = (x - mu)/sigma = x; !R_FINITE(p) -> (x < mu) ? R_DT_0 : R_DT_1,
        // and R_DT_0/R_DT_1 are the LOWER-tail values (0/1) flipped for upper.tail
        if (Double.isInfinite(x)) {
            return x < 0 ? 1.0 : 0.0;
        }
        final double eps = 0x1p-53;    // DBL_EPSILON * 0.5
        double y = Math.abs(x);
        if (y <= 0.67448975) {
            double xnum;
            double xden;
            if (y > eps) {
                double xsq = x * x;
                xnum = PNORM_A[4] * xsq;
                xden = xsq;
                for (int i = 0; i < 3; ++i) {
                    xnum = (xnum + PNORM_A[i]) * xsq;
                    xden = (xden + PNORM_B[i]) * xsq;
                }
            } else {
                xnum = 0.0;
                xden = 0.0;
            }
            double temp = x * (xnum + PNORM_A[3]) / (xden + PNORM_B[3]);
            return 0.5 - temp;                               // *ccum (upper only)
        } else if (y <= M_SQRT_32) {
            double xnum = PNORM_C[8] * y;
            double xden = y;
            for (int i = 0; i < 7; ++i) {
                xnum = (xnum + PNORM_C[i]) * y;
                xden = (xden + PNORM_D[i]) * y;
            }
            double temp = (xnum + PNORM_C[7]) / (xden + PNORM_D[7]);
            double cum = pnormDoDel(y, temp);
            // swap_tail: for x > 0 the upper tail is the small one
            return x > 0.0 ? cum : 1.0 - cum;
        } else if (-8.2924 < x && x < 37.5193) {           // (upper && ...) branch
            double xsq = 1.0 / (x * x);
            double xnum = PNORM_P[5] * xsq;
            double xden = xsq;
            for (int i = 0; i < 4; ++i) {
                xnum = (xnum + PNORM_P[i]) * xsq;
                xden = (xden + PNORM_Q[i]) * xsq;
            }
            double temp = xsq * (xnum + PNORM_P[4]) / (xden + PNORM_Q[4]);
            temp = (M_1_SQRT_2PI - temp) / y;
            double cum = pnormDoDel(x, temp);              // do_del(X) with X = x here
            return x > 0.0 ? cum : 1.0 - cum;
        }
        // large |x|: probs are 0 or 1
        return x > 0 ? 0.0 : 1.0;
    }
}
