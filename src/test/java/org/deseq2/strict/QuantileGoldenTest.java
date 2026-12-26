package org.deseq2.strict;

import org.deseq2.math.RBeta;
import org.deseq2.math.RF;
import org.deseq2.math.RQbeta;
import org.deseq2.math.RStudentT;
import org.junit.Test;

import static org.junit.Assert.assertEquals;

/** WSL R 4.1.2: sprintf("%a", value), or writeBin(value, raw(), endian="big") for NA. */
public class QuantileGoldenTest {
    private static final double INF = Double.POSITIVE_INFINITY;
    private static final double NA = Double.longBitsToDouble(0x7ff00000000007a2L);
    private static final double LOG_99 = -0x1.495453e6fd4bcp-7; // R log(.99)

    private static void bits(String label, double expected, double actual) {
        assertEquals(label, Double.doubleToRawLongBits(expected), Double.doubleToRawLongBits(actual));
    }

    private interface Tail {
        double evaluate(boolean lower, boolean log);
    }

    // R's flags are scalar: f(TRUE,FALSE), f(FALSE,FALSE), f(TRUE,TRUE), f(FALSE,TRUE).
    private static void modes(String label, Tail f, double lower, double upper, double logLower, double logUpper) {
        bits(label + " lower", lower, f.evaluate(true, false));
        bits(label + " upper", upper, f.evaluate(false, false));
        bits(label + " log lower", logLower, f.evaluate(true, true));
        bits(label + " log upper", logUpper, f.evaluate(false, true));
    }

    private static void cutoff(int p, int n, double expected) {
        bits("qf(.99, " + p + ", " + (n - p) + ")", expected, RF.qf(.99, p, n - p, true, false));
    }

    @Test public void cooksQuantilesOutsideTheTwoCoefficientShortcut() {
        cutoff(1, 2, 0x1.fa85c841e16f8p+11);
        cutoff(3, 4, 0x1.51b5a1d9286bdp+12);
        cutoff(3, 6, 0x1.d74e9f8c9a757p+4);
        cutoff(4, 12, 0x1.c0638f343751cp+2);
        cutoff(5, 7, 0x1.8d327ac6a0efap+6);
        cutoff(6, 9, 0x1.be920d7312a89p+4);
        cutoff(17, 128, 0x1.10ed8e2089bf9p+1);
        // qf changes algorithm strictly above 400000, on either axis.
        cutoff(3, 400003, 0x1.e40dccd06a2ebp+1);
        cutoff(3, 400004, 0x1.e40c329a93231p+1);
        cutoff(400000, 400007, 0x1.69923f1316ea1p+2);
        cutoff(400001, 400008, 0x1.6991cfad16aeep+2);
        cutoff(400000, 800000, 0x1.01e3e5e07ce66p+0);
        cutoff(400001, 800002, 0x1.0155642aad9f2p+0);
        cutoff(400002, 800003, 0x1.0156347fbcc0ep+0);
    }

    @Test public void fTailsThroughBetaAndBothChiSquareLimits() {
        // qf(.99,3,6), qf(log(.99),3,6,log.p=TRUE) and qf(.01,3,6,lower.tail=FALSE) differ.
        modes("qf(3,6)", (l, g) -> RF.qf(g ? LOG_99 : .99, 3, 6, l, g),
                0x1.38f1fa2e57e6p+3, 0x1.2582096c8914p-5, 0x1.38f1fa2e57e61p+3, 0x1.2582096c8914p-5);
        bits("upper .01", 0x1.38f1fa2e57e62p+3, RF.qf(.01, 3, 6, false, false));
        modes("qf(.5,1.5)", (l, g) -> RF.qf(g ? -4 : .125, .5, 1.5, l, g),
                0x1.24506d438f8p-10, 0x1.002346c18ac9ap+3, 0x1.13ddd43p-21, 0x1.ec9140c02c4b2p+6);
        modes("qf(3,400001)", (l, g) -> RF.qf(g ? -4 : .125, 3, 400001, l, g),
                0x1.d8a64860a7cdbp-3, 0x1.e9c3662fed808p+0, 0x1.daefe2ef6a4adp-5, 0x1.abeeb30609fcdp+1);
        modes("qf(400001,7)", (l, g) -> RF.qf(g ? -4 : .125, 400001, 7, l, g),
                0x1.3c6d7b6b04264p-1, 0x1.2072cfcd3af1fp+1, 0x1.a9204ca89b998p-2, 0x1.2726411def9f9p+2);
        modes("qf(Inf,Inf)", (l, g) -> RF.qf(g ? -4 : .125, INF, INF, l, g), 1, 1, 1, 1);
    }

    @Test public void quantileEndpointsAndPointMasses() {
        modes("qf zero", (l, g) -> RF.qf(0, 3, 7, l, g), 0, INF, INF, 0);
        modes("qf one/-Inf", (l, g) -> RF.qf(g ? -INF : 1, 3, 7, l, g), INF, 0, 0, INF);
        modes("qbeta zero", (l, g) -> RQbeta.qbeta(0, 0, 3, l, g), 0, 1, 1, 0);
        modes("qbeta one/-Inf", (l, g) -> RQbeta.qbeta(g ? -INF : 1, 3, 7, l, g), 1, 0, 0, 1);
        // For two point masses R compares the supplied p even in the upper tail.
        bits("qbeta(0,0) upper", 0, RQbeta.qbeta(.25, 0, 0, false, false));
        bits("qbeta(0,0) tie", .5, RQbeta.qbeta(.5, 0, 0, false, false));
        modes("pbeta(Inf,Inf) below", (l, g) -> RBeta.pbeta(.25, INF, INF, l, g), 0, 1, -INF, 0);
        modes("pbeta(Inf,Inf) at", (l, g) -> RBeta.pbeta(.5, INF, INF, l, g), 1, 0, 0, -INF);
    }

    @Test public void tTailsAtBetaSwitchAndLargeArgumentLimit() {
        modes("pt x*x < df", (l, g) -> RStudentT.pt(Math.nextDown(1.0), 1, l, g),
                0x1.7fffffffffffep-1, 0x1.0000000000005p-2, -0x1.269621134db99p-2, -0x1.62e42fefa39eap+0);
        modes("pt x*x == df", (l, g) -> RStudentT.pt(1, 1, l, g),
                0x1.8000000000002p-1, 0x1.ffffffffffff8p-3, -0x1.269621134db8cp-2, -0x1.62e42fefa39f4p+0);
        modes("pt negative, fractional df", (l, g) -> RStudentT.pt(-1.75, 3.5, l, g),
                0x1.52433e8531112p-4, 0x1.d5b7982f59ddep-1, -0x1.3f3989d93d988p+1, -0x1.610cd721395c6p-4);
        modes("pt below nx switch", (l, g) -> RStudentT.pt(Math.nextDown(1e50), 1, l, g),
                1, 0x1.30e15b63b98e1p-168, -0x1.30e15b63b98cap-168, -0x1.d1188f66ef379p+6);
        modes("pt nx > 1e100", (l, g) -> RStudentT.pt(1e50, 1, l, g),
                1, 0x1.30e15b63b98cap-168, -0x1.30e15b63b98cap-168, -0x1.d1188f66ef379p+6);
        modes("pt underflow", (l, g) -> RStudentT.pt(1e60, 7, l, g), 1, 0, -0.0, -0x1.e119ecebd3105p+9);
        modes("pt normal limit", (l, g) -> RStudentT.pt(.75, INF, l, g),
                0x1.8bf77fea5316cp-1, 0x1.d0220056b3a4fp-3, -0x1.0729814d5233fp-2, -0x1.7c04cc981c29cp+0);
        modes("pt -Inf", (l, g) -> RStudentT.pt(-INF, 3, l, g), 0, 1, -INF, 0);
    }

    @Test public void betaQuantileTailSwapAndSubnormalFloor() {
        modes("qbeta Cook shapes", (l, g) -> RQbeta.qbeta(g ? LOG_99 : .99, 3, 1.5, l, g),
                0x1.f6fd428eca78fp-1, 0x1.5bb8bb6bb7d0fp-3, 0x1.f6fd428eca78fp-1, 0x1.5bb8bb6bb7d0ep-3);
        modes("qbeta median", (l, g) -> RQbeta.qbeta(g ? -0x1.62e42fefa39efp-1 : .5, 2.5, 3, l, g),
                0x1.cb6eebe14c965p-2, 0x1.cb6eebe14c965p-2, 0x1.cb6eebe14c967p-2, 0x1.cb6eebe14c967p-2);
        bits("qbeta past median", 0x1.cb6eebe14c964p-2, RQbeta.qbeta(Math.nextUp(.5), 2.5, 3, true, false));
        modes("qbeta extreme", (l, g) -> RQbeta.qbeta(g ? -1000 : Math.nextDown(1.0), .5, 1.5, l, g),
                0x1.ffffffffa60e1p-1, 0x1.3bd3cc9be45cep-107, 0x0.7ffffffffffbap-1022, 1);
    }

    @Test public void betaTailsAtSeriesSwitchAndUnderflow() {
        modes("pbeta below .29", (l, g) -> RBeta.pbeta(Math.nextDown(.29), .5, 9, l, g),
                0x1.f8add92d146f3p-1, 0x1.d489b4bae433cp-7, -0x1.d7eb7fd73fa93p-7, -0x1.0fd8869850e2ep+2);
        modes("pbeta at .29", (l, g) -> RBeta.pbeta(.29, .5, 9, l, g),
                0x1.f8add92d146f4p-1, 0x1.d489b4bae431fp-7, -0x1.d7eb7fd73fa76p-7, -0x1.0fd8869850e32p+2);
        modes("pbeta large shapes", (l, g) -> RBeta.pbeta(.4, 200, 300, l, g),
                0x1.013e52d75657dp-1, 0x1.fd835a5153506p-2, -0x1.606914cbf24f2p-1, -0x1.656262b98c851p-1);
        modes("pbeta near one", (l, g) -> RBeta.pbeta(Math.nextDown(1.0), 1.5, 3, l, g),
                1, 0x1.1800000000014p-158, -0x1.180000000001fp-158, -0x1.b5b5e7e1a2628p+6);
        modes("pbeta underflow", (l, g) -> RBeta.pbeta(.125, 400, 3, l, g), 0, 1, -0x1.9a5f731e2b941p+9, -0.0);
    }

    @Test public void domainErrorsAreNaNButRMissingTakesPrecedence() {
        cutoff(3, 3, Double.NaN);
        bits("qf zero df before boundary", Double.NaN, RF.qf(0, 0, 4, true, false));
        bits("qf negative p", Double.NaN, RF.qf(-.01, 3, 6, true, false));
        bits("qf positive log p", Double.NaN, RF.qf(.01, 3, 6, true, true));
        bits("pt invalid df", Double.NaN, RStudentT.pt(.5, -1, false, false));
        bits("qbeta negative shape", Double.NaN, RQbeta.qbeta(.5, -1, 3, true, false));
        bits("pbeta negative shape", Double.NaN, RBeta.pbeta(.5, -1, 3, true, false));
        bits("qf NA", NA, RF.qf(NA, Double.NaN, 5, true, false));
        bits("pt NA", NA, RStudentT.pt(Double.NaN, NA, false, true));
        bits("qbeta NA", NA, RQbeta.qbeta(.5, Double.NaN, NA, true, false));
        bits("pbeta NA", NA, RBeta.pbeta(.5, Double.NaN, NA, false, true));
    }
}
