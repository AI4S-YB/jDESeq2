package org.deseq2.math;

import static org.deseq2.math.RMath.gexp;
import static org.deseq2.math.RMath.glog;
import static org.deseq2.math.RMath.glog1p;

/**
 * R 4.1.2 qf(.99, 2, d) for positive integer d, the two-group Cook's cutoff.
 * This is deliberately not a general beta quantile. Although I_x(a,1) = x^a,
 * the closed-form quantile rounds differently from R even at d=4.
 *
 * Derived from src/nmath/{qf,qbeta,lbeta,pbeta,toms708,qgamma}.c. Copyright
 * (C) 1998 Ross Ihaka, The R Core Team and The R Foundation; GPL-2.0-or-later.
 * TOMS 708: DiDonato and Morris, ACM Trans. Math. Software 18 (1992).
 */
public strictfp final class RCooksCutoff {
    private RCooksCutoff() {}

    private static final double PROB = 0.99;
    private static final double TAIL = 0.5 - PROB + 0.5;
    private static final double LOG_TAIL = glog1p(-PROB);

    public static double twoGroup(int residualDf) {
        if (residualDf <= 0) throw new IllegalArgumentException("Expected positive residual df");
        if (residualDf > 400000) return chiSquareLimit();
        double a = residualDf / 2.0;
        return (1.0 / betaQuantile(a) - 1.0) * a;
    }

    // qbeta(.99, a, 1, lower.tail=FALSE). No tail swap; R's accuracy
    // expression always underflows to acu_min at the fixed probability.
    private static double betaQuantile(double a) {
        double lb = logBeta(a);
        double u = (LOG_TAIL + glog(a) + lb) / a;
        boolean logX = u < -0.01;
        double x;
        if (logX) {
            // qbeta.c:236-255, correction r=0 since the other shape is 1.
            x = gexp(u);
        } else {
            double h = Math.sqrt(-2 * LOG_TAIL);
            double y = h - (2.30753 + 0.27061 * h) / (1 + (0.99229 + 0.04481 * h) * h);
            double t = 1.0 / 3.0;
            double chi = 2 * RDpq.powDi(1 + t * (-t + y), 3);
            x = 1 - 2 / (4 * a / chi + 1);
        }
        double prev = 1, adj = 1, last = 0;
        for (int i = 0; i < 1000; i++) {
            double y = betaCdf(x, a, logX);
            double w = logX ? (y - LOG_TAIL) * gexp(y - u + lb + (1 - a) * u)
                    : (y - TAIL) * gexp(lb + (1 - a) * glog(x));
            if (i >= 4 && w * last <= 0) prev = Math.max(Math.abs(adj), 3e-308);
            double current = logX ? u : x;
            double g = 1, next;
            for (int j = 0; ; j++) {
                if (j == 1000) throw new ArithmeticException("Cook cutoff step failed");
                adj = g * w;
                next = current - adj;
                if ((!logX && i < 4 || Math.abs(adj) < prev)
                        && (logX ? next <= 0 : next > 0 && next < 1)) break;
                g /= 3;
            }
            double delta = Math.abs(next - current);
            if (logX) delta = Math.min(delta, Math.abs(adj));
            if (prev <= 1e-300 || Math.abs(w) <= 1e-300 || delta <= 4e-16 * Math.abs(next + current)) {
                if (!logX) return next;
                // qbeta.c:575-584: one final Newton step on the original scale.
                x = gexp(next);
                return x - (betaCdf(x, a, false) - TAIL) * gexp(lb + (1 - a) * glog(x));
            }
            if (logX) u = next;
            x = logX ? gexp(u) : next;
            last = w;
        }
        throw new ArithmeticException("Cook cutoff quantile did not converge");
    }

    // lbeta.c and TOMS 708 betaln are two different numerical paths.
    private static double logBeta(double a) {
        if (a < 10) return glog(RSpecial.gammafn(a) / RSpecial.gammafn(a + 1));
        double corr = RSpecial.lgammacor(a) - RSpecial.lgammacor(a + 1);
        return corr + 1 - glog(a + 1) + (a - 0.5) * glog1p(-1 / (a + 1));
    }

    // bratio(a,1,x,1-x): bpser with zero series, or bup and bgrat on
    // the exchanged side. The checked quantiles never reach tiny b*x.
    private static double betaCdf(double x, double a, boolean logP) {
        double y = 0.5 - x + 0.5;
        if (a == 0.5) return logP ? a * glog(x) : RMath.gpow(x, a);
        if (x <= 0.5 || y >= 0.29) {
            double z = a * glog(x) - betaLnOne(a);
            return logP ? z - glog(a) : gexp(z) / a;
        }
        if (y < 0.1 && y * a <= 0.7) throw new ArithmeticException("Unexpected Cook cutoff tail");
        double lnx = alnrel(-y);
        double w = 0;
        if (a <= 15) {
            // bup(a,1,x,y,20): ratios (a+b+i)/(a+1+i) are exactly one.
            double d = 1, sum = 1;
            for (int k = 1; k < 20; k++) {
                d *= x;
                sum += d;
                if (d <= 1e-15 * sum) break;
            }
            w = gexp(a * lnx + glog(y) - betaLnOne(a)) / a * sum;
            a += 20;
        }
        // bgrat(a,1): bm1=0 so the expansion stops at its first term.
        double z = -a * lnx;
        double logR = glog(z) + a * lnx;
        double factor = gexp(logR - (algdivOne(a) + glog(a)));
        w += factor * gratRatioOne(z);
        return logP ? glog(w) : w;
    }

    private static double gratRatioOne(double z) {
        // grat_r(1,z) always takes the continued fraction branch (z >= 1.1).
        double am = 1, an = 1, bm = z, bn = z;
        for (int c = 1; c <= 1000; c++) {
            am = z * an + c * am;
            bm = z * bn + c * bm;
            double before = am / bm;
            an = am + c * an;
            bn = bm + c * bn;
            double after = an / bn;
            if (Math.abs(after - before) < 15 * 1e-15 * after) return after;
        }
        throw new ArithmeticException("Cook cutoff continued fraction did not converge");
    }

    private static double betaLnOne(double a) {
        if (a >= 8) return algdivOne(a);
        if (a == 1) return 0;
        if (a == 2) return -alnrel(1);
        double product = 1;
        int n = (int) (a - 1);
        for (int k = 0; k < n; k++) {
            a -= 1;
            product *= a / (1 + a);
        }
        if (a == 1) return glog(product);
        // A half-integer reduces to 1.5. Keep the gamma term in both
        // operands: gamln(1.5) - gsumln(1,1.5) need not be -log(1.5).
        double h = gammaLnOneHalf();
        return glog(product) + (h - (h + alnrel(0.5)));
    }

    private static double gammaLnOneHalf() {
        // gamln1(0.5) in toms708.c:1777-1793.
        double p = (((((-.00271935708322958 * .5 - .0673562214325671) * .5 - .402055799310489)
                * .5 - .780427615533591) * .5 - .168860593646662) * .5 + .844203922187225) * .5 + .577215664901533;
        double q = (((((6.67465618796164e-4 * .5 + .0325038868253937) * .5 + .361951990101499)
                * .5 + 1.56875193295039) * .5 + 3.12755088914843) * .5 + 2.88743195473681) * .5 + 1;
        return -0.5 * (p / q);
    }

    private static double algdivOne(double b) {
        double h = 1 / b, c = h / (h + 1), x = 1 / (h + 1), x2 = x * x;
        double s3 = x + x2 + 1;
        double s5 = x + x2 * s3 + 1;
        double s7 = x + x2 * s5 + 1;
        double s9 = x + x2 * s7 + 1;
        double s11 = x + x2 * s9 + 1;
        double t = 1 / (b * b);
        double w = ((((-.00165322962780713 * s11 * t + 8.37308034031215e-4 * s9) * t
                - 5.9520293135187e-4 * s7) * t + 7.9365066682539e-4 * s5) * t
                - .00277777777760991 * s3) * t + .0833333333333333;
        w *= c / b;
        double u = (b + .5) * alnrel(h), v = glog(b) - 1;
        return u > v ? w - v - u : w - u - v;
    }

    private static double alnrel(double a) {
        if (Math.abs(a) > 0.375) return glog(1 + a);
        double t = a / (a + 2), u = t * t;
        double num = ((-.0178874546012214 * u + .405303492862024) * u - 1.29418923021993) * u + 1;
        double den = ((-.0845104217945565 * u + .747811014037616) * u - 1.62752256355323) * u + 1;
        return t * 2 * (num / den);
    }

    // qf.c:43: qchisq(.99,2)/2. qgamma.c's Wilson-Hilferty start,
    // AS 91 series and log refinement specialized to shape=1 (c=0).
    private static double chiSquareLimit() {
        double z = RPnorm.qnorm5(PROB, 0, 1, true, false);
        double ch = 2 * RMath.gpow(z * Math.sqrt(1.0 / 9) + 1 - 1.0 / 9, 3);
        for (int i = 0; i < 1000; i++) {
            double old = ch;
            double half = 0.5 * ch;
            double t = (PROB - RPgamma.pgammaRaw(half, 1, true, false)) * gexp(RDpq.M_LN2 + half);
            double a = 0.5 * t;
            double s1 = (210 + a * (140 + a * (105 + a * (84 + a * (70 + 60 * a))))) * (1.0 / 420);
            ch += t * (1 + 0.5 * t * s1);
            if (Math.abs(ch - old) < 5e-7 * ch) break;
        }
        double p = glog(PROB);
        double logP = RPgamma.pgamma(ch, 1, 2, true, true);
        double difference = logP - p;
        if (Math.abs(difference) >= Math.abs(1e-15 * p)) {
            double next = ch - difference * gexp(logP - (-ch / 2 - RDpq.M_LN2));
            if (Math.abs(RPgamma.pgamma(next, 1, 2, true, true) - p) <= Math.abs(difference)) ch = next;
        }
        return ch / 2;
    }
}
