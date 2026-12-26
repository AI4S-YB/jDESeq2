package org.deseq2.math;

import org.junit.Test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/**
 * Bit-level regression for {@link X87Sum}: R 4.1.2 sum() LDOUBLE (x87
 * 80-bit) semantics — summary.c rsum: sequential 80-bit accumulation,
 * then if (s &gt; DBL_MAX) +Inf; else if (s &lt; -DBL_MAX) -Inf; else (double) s.
 *
 * Every case below is an oracle-derived counterexample: each one used to
 * fail against the previous Neumaier double-double implementation or pins
 * a special-case branch (clamp, tie-to-even, NA payload, indefinite NaN,
 * cancellation, denormals). The 625+3000-case randomized R batteries live
 * in verify/work/t03/ (sum_oracle.R, sum_stress.R) — both ran 100%.
 */
public class X87SumTest {

    private static final long MAX_BITS = 0x7FEFFFFFFFFFFFFFL;
    private static final double MAX = Double.longBitsToDouble(MAX_BITS);
    /** R NA_REAL payload: low 32 mantissa bits = 1954 (0x7a2). */
    private static final double R_NA =
            Double.longBitsToDouble(0x7ff00000000007a2L);

    private static double sum(double... x) {
        return X87Sum.sum(x);
    }

    private static void assertBits(String msg, double expected, double actual) {
        assertEquals(msg,
                Double.doubleToRawLongBits(expected),
                Double.doubleToRawLongBits(actual));
    }

    private static void assertNaPayload(String msg, double actual) {
        assertTrue(msg + " not NaN", Double.isNaN(actual));
        assertEquals(msg + " payload not R NA",
                0x7a2, (int) Double.doubleToRawLongBits(actual));
    }

    private static void assertNonNaNaN(String msg, double actual) {
        assertTrue(msg + " not NaN", Double.isNaN(actual));
        assertTrue(msg + " unexpectedly carries the R NA payload",
                (int) Double.doubleToRawLongBits(actual) != 0x7a2);
    }

    /** 2^64 + 1 ties to even at 64-bit significand -> 2^64; then -2^64 -> +0. */
    @Test
    public void tieToEvenAt64BitSignificand() {
        double two64 = Double.longBitsToDouble(0x43F0000000000000L);
        assertBits("2^64+1-2^64", 0.0, sum(two64, 1.0, -two64));
    }

    /** 2^63 + 1 is exact in 80-bit (64-bit significand) -> then -2^63 -> 1. */
    @Test
    public void exact63BitPlusOne() {
        double two63 = Double.longBitsToDouble(0x43E0000000000000L);
        assertBits("2^63+1-2^63", 1.0, sum(two63, 1.0, -two63));
    }

    /** x87 sum overflows to 2^1025-2^972 > DBL_MAX -> rsum clamps to +Inf. */
    @Test
    public void maxPlusMaxClampsToInf() {
        assertBits("MAX+MAX", Double.POSITIVE_INFINITY, sum(MAX, MAX));
    }

    /** s = MAX exactly after MAX+MAX-MAX -> not > DBL_MAX -> MAX (not Inf). */
    @Test
    public void maxPlusMaxMinusMax() {
        assertBits("MAX+MAX-MAX", MAX, sum(MAX, MAX, -MAX));
    }

    /**
     * s = MAX + 2^960 lies in (DBL_MAX, 2^1024): a plain (double) cast would
     * round to MAX, but rsum's s > DBL_MAX clamp gives +Inf — the semantic
     * that motivated reading the real summary.c source.
     */
    @Test
    public void maxPlusSmallPowerClampsToInf() {
        double two960 = Double.longBitsToDouble(0x7BF0000000000000L);
        assertBits("MAX+2^960", Double.POSITIVE_INFINITY, sum(MAX, two960));
    }

    @Test
    public void maxPlusOneSticky() {
        assertBits("MAX+1", MAX, sum(MAX, 1.0));
    }

    @Test
    public void singleInfinities() {
        assertBits("+Inf", Double.POSITIVE_INFINITY, sum(Double.POSITIVE_INFINITY));
        assertBits("-Inf", Double.NEGATIVE_INFINITY, sum(Double.NEGATIVE_INFINITY));
    }

    /** Inf - Inf -> the x87 indefinite QNaN (sign 1, payload 0xC000...). */
    @Test
    public void infMinusInfIndefiniteNaN() {
        double r = sum(Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY);
        assertNonNaNaN("Inf-Inf", r);
        assertEquals("Inf-Inf payload",
                0xFFF8000000000000L, Double.doubleToRawLongBits(r));
    }

    /** R's NA payload survives the chain: 1 + NA + Inf -> NA. */
    @Test
    public void naPayloadSurvives() {
        assertNaPayload("1+NA+Inf", sum(1.0, R_NA, Double.POSITIVE_INFINITY));
        assertNaPayload("1+NA", sum(1.0, R_NA));
        assertNaPayload("NA+1", sum(R_NA, 1.0));
    }

    /** Plain NaN inputs propagate (payload low word 0, not the NA payload). */
    @Test
    public void plainNanPropagates() {
        assertNonNaNaN("NaN+1", sum(Double.NaN, 1.0));
        assertNonNaNaN("1+NaN", sum(1.0, Double.NaN));
    }

    @Test
    public void overflowThenCancellation() {
        double v = Double.longBitsToDouble(0x7E37E43C8800759CL); // ~1e308
        assertBits("v+v-v", v, sum(v, v, -v));
        assertBits("-v-v+v", -v, sum(-v, -v, v));
    }

    @Test
    public void orderMattersAt64BitTie() {
        // All four lines verified verbatim against R 4.1.2 (oracle lines 16-19)
        double two64 = Double.longBitsToDouble(0x43F0000000000000L);
        assertBits("2^64+1 -> 2^64", two64, sum(two64, 1.0));
        assertBits("1+2^64-2^64", 0.0, sum(1.0, two64, -two64));
        assertBits("-2^64+2^64+1", 1.0, sum(-two64, two64, 1.0));
        assertBits("2^64-2^64-2", -2.0, sum(two64, -two64, -2.0));
    }

    @Test
    public void denormalAccumulation() {
        double min = Double.longBitsToDouble(1L);           // 2^-1074
        assertBits("2^-1074+2^-1074", Double.longBitsToDouble(2L), sum(min, min));
        assertBits("-2^-1074+2^-1074", 0.0, sum(-min, min));
        double two53 = Double.longBitsToDouble(0x4340000000000000L); // 2^53
        assertBits("2^53+1", two53, sum(two53, 1.0));
    }

    /** x + (-x) = +0 under RNE; the LDOUBLE accumulator starts at +0, so
     *  (-0) elements never make the total -0 (matches x87 FADD rules). */
    @Test
    public void zeroRules() {
        assertBits("v+(-v)", 0.0, sum(123.456, -123.456));
        assertBits("empty", 0.0, new X87Sum().sum());
        double negZero = Double.longBitsToDouble(0x8000000000000000L);
        assertBits("-0+-0 via +0 accumulator", 0.0, sum(negZero, negZero));
        assertBits("+0+-0", 0.0, sum(0.0, negZero));
        assertBits("[−0]", 0.0, sum(negZero));
    }

    /**
     * A distant huge operand dominates: the result is exactly the bigger
     * operand (B contributes < 0.5 ulp and no tie is possible for d >= 65).
     */
    @Test
    public void distantHugeOperandDominates() {
        double big = Double.longBitsToDouble(0x7FEE1475B75B4E38L); // ~2^987
        double r = sum(1.5, -2.25, 3.125, big, -1e-90);
        assertBits("huge dominates", big, r);
        double r2 = sum(big, 1.5, -2.25, 3.125, -1e-90);
        assertBits("huge first", big, r2);
    }

    /** Exact same-exponent cancellation: (4096 + 2^-40) - 4096 = 2^-40. */
    @Test
    public void exactCancellationLeavesTail() {
        double a = Double.longBitsToDouble(0x40B0000000000001L); // 4096+2^-40
        double b = Double.longBitsToDouble(0x40B0000000000000L); // 4096
        assertBits("A-B = 2^-40", Double.longBitsToDouble(0x3D70000000000000L),
                sum(a, -b));
    }
}
