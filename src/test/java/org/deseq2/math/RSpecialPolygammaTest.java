package org.deseq2.math;

import org.junit.Test;
import static org.junit.Assert.assertEquals;

/** Reference bits from R 4.1.2 on Linux x86-64 (glibc 2.35), not decimal strings.
 * Rows are zero-based indices in verify/oracle/polygamma_inputs.py. */
public class RSpecialPolygammaTest {
    private static void check(long input, long digamma, long trigamma) {
        double x = Double.longBitsToDouble(input);
        assertEquals("digamma " + x, digamma, Double.doubleToRawLongBits(RSpecial.digamma(x)));
        assertEquals("trigamma " + x, trigamma, Double.doubleToRawLongBits(RSpecial.trigamma(x)));
    }

    @Test public void powersAndSingleOrderAsymptotes() {
        check(0x20ca2fe76a3f9475L, 0xdf138d352e5096afL, 0x7e37e43c8800759bL); // 54: R_pow_di
        check(0x40017619a89c4d34L, 0x3fe119194a7de6e6L, 0x3fe2836e48816117L); // 340: libm pow
        check(0x5fb317e5ef3ab326L, 0x407604ba725ebfb4L, 0x202ad0cc33744dcfL); // 244
    }

    @Test public void polesAndSignedNaNs() {
        check(0x0000000000000001L, 0x7ff8000000000000L, 0x7ff8000000000000L); // 5: ierr
        check(0x0000000000000000L, 0xfff8000000000000L, 0x7ff0000000000000L); // 6: pole
        check(0xc3e0000000000001L, 0xfff8000000000000L, 0x7ff0000000000000L); // 231: < Long.MIN
        check(0x7ff0000000000000L, 0x7ff0000000000000L, 0L); // 2
        check(0xfff0000000000000L, 0xfff8000000000000L, 0x7ff0000000000000L); // 3
        check(0xfff8000000000000L, 0xfff8000000000000L, 0xfff8000000000000L); // 1
    }

    @Test public void reflectionOnRoundedPiTimesX() {
        check(0xc0054e998134f42cL, 0xbfe3ae80cea5348aL, 0x4029622907bf7dffL); // 717
        check(0xc02b83b3c06adc90L, 0xbfe42a923ecd86bcL, 0x40349bb58ce257c7L); // 597
        check(0xc30c6bf52633ffffL, 0x403f16678a3c340aL, 0x4035c7e20e475ab0L); // 209: branred
    }
}
