package org.deseq2.strict;

import java.util.function.DoubleUnaryOperator;
import org.deseq2.math.GlibcHyperbolic;
import org.deseq2.math.GlibcLog2;
import org.junit.Test;

import static org.junit.Assert.assertEquals;

/** Linux x86-64 R 4.1.2 / glibc 2.35, raw binary64, including the NA quiet bit. */
public class TransformMathGoldenTest {
    // TM01 from transform_math_oracle.R: x, log2(x), asinh(x), sinh(x).
    private static final long[][] CASES = {
        {0x8000000000000000L, 0xfff0000000000000L, 0x8000000000000000L, 0x8000000000000000L}, // -0
        {0x3ff0000000000000L, 0x0000000000000000L, 0x3fec34366179d427L, 0x3ff2cd9fc44eb982L}, // 1
        {0x4000000000000000L, 0x3ff0000000000000L, 0x3ff719218313d087L, 0x400d03cf63b6e1a0L}, // 2
        {0xbff0000000000000L, 0x7ff8000000000000L, 0xbfec34366179d427L, 0xbff2cd9fc44eb982L}, // -1
        {0xfff0000000000000L, 0x7ff8000000000000L, 0xfff0000000000000L, 0xfff0000000000000L}, // -Inf
        {0x0000000000000001L, 0xc090c80000000000L, 0x0000000000000001L, 0x0000000000000001L}, // min subnormal
        {0x7fefffffffffffffL, 0x4090000000000000L, 0x408633ce8fb9f87dL, 0x7ff0000000000000L}, // max finite
        {0x3feea4af00000000L, 0xbfb00007a842d2bdL, 0x3feb3c0061539fbbL, 0x3ff1c5e6f03b2b8eL}, // log2 near-one lower
        {0x3ff0b55900000000L, 0x3fb0000cb1ea2be2L, 0x3fed31dbfc4cb314L, 0x3ff3ea44aa13516fL}, // log2 near-one upper
        {0x3e30000000000000L, 0xc03c000000000000L, 0x3e30000000000000L, 0x3e30000000000000L}, // 2^-28
        {0x41b0000000000000L, 0x403c000000000000L, 0x403419ecb712c481L, 0x7ff0000000000000L}, // 2^28
        {0x4036000000000000L, 0x4011d6753e032ea1L, 0x400e4713d0abf553L, 0x41dab5adb9c43600L}, // 22
        {0x7ff8000000000000L, 0x7ff8000000000000L, 0x7ff8000000000000L, 0x7ff8000000000000L}, // NaN
        {0x7ff00000000007a2L, 0x7ff00000000007a2L, 0x7ff00000000007a2L, 0x7ff00000000007a2L}, // NA_real_
        // Additional live R probes using the same expression with x from readBin(..., endian="big").
        {0x408633ce8fb9f87dL, 0x4022f1fe1bdbae69L, 0x401d094cf61c34cdL, 0x7feffffffffffd3bL}, // last finite sinh
        {0x408633ce8fb9f87eL, 0x4022f1fe1bdbae69L, 0x401d094cf61c34cdL, 0x7ff0000000000000L}, // next double
        {0x7ff80000000007a2L, 0x7ff00000000007a2L, 0x7ff80000000007a2L, 0x7ff80000000007a2L}, // quiet NA
        {0x7ff8000000001234L, 0x7ff8000000000000L, 0x7ff8000000001234L, 0x7ff8000000001234L}, // custom NaN
    };

    private static void check(int column, DoubleUnaryOperator function) {
        for (long[] row : CASES) {
            double x = Double.longBitsToDouble(row[0]);
            long actual = Double.doubleToRawLongBits(function.applyAsDouble(x));
            assertEquals("x=0x" + Long.toHexString(row[0]), row[column], actual);
        }
    }

    @Test public void log2() { check(1, GlibcLog2::log2); }
    @Test public void asinh() { check(2, GlibcHyperbolic::asinh); }
    @Test public void sinh() { check(3, GlibcHyperbolic::sinh); }
}
