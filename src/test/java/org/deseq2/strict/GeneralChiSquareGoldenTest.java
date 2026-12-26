package org.deseq2.strict;

import org.deseq2.analysis.LRTTest;
import org.deseq2.math.RChiSquare;
import org.junit.Test;

import static org.junit.Assert.assertEquals;

/** Live R 4.1.2 central chi-square boundary results, four tail/log modes. */
public class GeneralChiSquareGoldenTest {
    // Statistic, df, upper, lower, log upper, log lower (raw binary64).
    private static final long[][] CASES = {
        {0x3fd0000000000000L, 0x3fb999999999999aL, 0x3fb45e0034bca562L, 0x3fed743ff9686b53L, 0xc00440011f3e571fL, 0xbfb5391d3ccde8d2L}, // small_x
        {0x3fd0000000000000L, 0x4034000000000000L, 0x3fefffffffffffffL, 0x3cb081fdefc9a2d4L, 0xbcb081fdefc9a2a2L, 0xc0420196a8d8e2f1L}, // small_x_alph_gt_1
        {0x3fffffffffffffffL, 0x4010000000000000L, 0x3fe78b56362cef38L, 0x3fd0e95393a62190L, 0xbfd3a37a020b8c21L, 0xbff54b56bd567292L}, // just_below_x_switch
        {0x4000000000000000L, 0x4010000000000000L, 0x3fe78b56362cef38L, 0x3fd0e95393a6218fL, 0xbfd3a37a020b8c20L, 0xbff54b56bd567293L}, // at_x_switch
        {0x4030000000000000L, 0x4044000000000000L, 0x3feffded8c3148dfL, 0x3f30939e75b90a7cL, 0xbf309427e01eb493L, 0xc0209091921133d2L}, // upper_series
        {0x4008000000000000L, 0x3fb999999999999aL, 0x3f75dac693795d6aL, 0x3fefd44a72d90d45L, 0xc014eef4a2840b44L, 0xbf75e9c13538a3acL}, // lower_fraction
        {0x4020000000000000L, 0x4004000000000000L, 0x3f9ed7aecb1d3d49L, 0x3fef094289a71616L, 0xc00c054788529eb4L, 0xbf9f51088320f68cL}, // lower_series
        {0x408f400000000000L, 0x408f400000000000L, 0x3fdf9e8fdc6c4a98L, 0x3fe030b811c9dab5L, 0xbfe69048ab17b63dL, 0xbfe5cd66099cf22eL}, // poisson_asymptotic
        {0x40c0680000000000L, 0x40c3880000000000L, 0x3ff0000000000000L, 0x3928b62ee7beb01bL, 0xb928b62ee7beb01bL, 0xc052c793270f7ddcL}, // asymptotic_left
        {0x40c70c0000000000L, 0x40c3880000000000L, 0x3916ab967c531e88L, 0x3ff0000000000000L, 0xc052f974512bd8bfL, 0xb916ab967c531e88L}, // asymptotic_right
        {0x4097200000000000L, 0x4008000000000000L, 0x0000000000000a2cL, 0x3ff0000000000000L, 0xc087049a0bb9b88fL, 0x8000000000000a2cL}, // subnormal_upper
        {0x4097700000000000L, 0x4008000000000000L, 0x0000000000000000L, 0x3ff0000000000000L, 0xc087548c51acd0ecL, 0x8000000000000000L}, // retry_rounds_to_zero
        {0x0000000000000002L, 0x3ff0000000000000L, 0x3ff0000000000000L, 0x1e620dd750429b6dL, 0x9e620dd750429bc1L, 0xc07741968b126877L}, // subnormal_statistic
        {0x0000000000000000L, 0x0000000000000000L, 0x3ff0000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0xfff0000000000000L}, // df_zero_at_zero
        {0x4000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x3ff0000000000000L, 0xfff0000000000000L, 0x0000000000000000L}, // df_zero_positive_x
        {0x4000000000000000L, 0x0000000000000001L, 0x0000000000000000L, 0x3ff0000000000000L, 0xfff0000000000000L, 0x0000000000000000L}, // df_underflows_to_zero
        {0x4000000000000000L, 0xbff0000000000000L, 0x7ff8000000000000L, 0x7ff8000000000000L, 0x7ff8000000000000L, 0x7ff8000000000000L}, // df_negative
        {0x4000000000000000L, 0x7ff0000000000000L, 0x3ff0000000000000L, 0x0000000000000000L, 0x8000000000000000L, 0xfff0000000000000L}, // df_infinite_at_finite_x
        {0x7ff0000000000000L, 0x7ff0000000000000L, 0x0000000000000000L, 0x3ff0000000000000L, 0xfff0000000000000L, 0x0000000000000000L}, // df_infinite_at_infinity
        {0x4000000000000000L, 0x7ff8000000000000L, 0x7ff8000000000000L, 0x7ff8000000000000L, 0x7ff8000000000000L, 0x7ff8000000000000L}, // df_nan
        {0x7ff8000000000000L, 0x7ff00000000007a2L, 0x7ff00000000007a2L, 0x7ff00000000007a2L, 0x7ff00000000007a2L, 0x7ff00000000007a2L}, // df_NA_takes_precedence
        {0x7ff00000000007a2L, 0x7ff8000000000000L, 0x7ff00000000007a2L, 0x7ff00000000007a2L, 0x7ff00000000007a2L, 0x7ff00000000007a2L}, // df_NaN_x_NA
    };

    @Test public void bothTailsInProbabilityAndLogSpace() {
        for (long[] row : CASES) {
            double x = Double.longBitsToDouble(row[0]);
            double df = Double.longBitsToDouble(row[1]);
            for (int i = 0; i < 4; i++) {
                long actual = Double.doubleToRawLongBits(RChiSquare.pchisq(x, df, (i & 1) != 0, i >= 2));
                assertEquals("pchisq(" + x + ", " + df + "), mode " + i, row[2 + i], actual);
            }
            assertEquals(row[2], Double.doubleToRawLongBits(LRTTest.chiSqUpperTail(x, df)));
        }
    }
}
