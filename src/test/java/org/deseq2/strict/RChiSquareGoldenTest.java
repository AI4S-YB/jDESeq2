package org.deseq2.strict;

import org.deseq2.math.RChiSquare;
import org.junit.Test;
import static org.junit.Assert.*;

/** R 4.1.2 pchisq(x, df, lower.tail=FALSE), explicit finite/edge vectors. */
public class RChiSquareGoldenTest {
    @Test
    public void supportedTailsMatchRRawBits() {
        long[] x = {0xbff0000000000000L,0L,0x000012688b70e62bL,0x3d719799812dea11L,
            0x3fb999999999999aL,0x3ff0000000000000L,0x4000000000000000L,
            0x4008000000000000L,0x4024000000000000L,0x4059000000000000L,
            0x408f400000000000L,0x4097700000000000L,0x7ff0000000000000L,0x7ff8000000000000L};
        long[][] p = {
            {0x3ff0000000000000L,0x3ff0000000000000L,0x3ff0000000000000L,0x3feffffe53a394bbL,
             0x3fe80efd054c7f8fL,0x3fd44ed0bb7cb20cL,0x3fc4226162fbddbeL,0x3fb550d2c7fcb8ebL,
             0x3f59a5c5e03484e5L,0x3b326c75e84fb107L,0x1284492bfc25ee38L,0L,0L,0x7ff8000000000000L},
            {0x3ff0000000000000L,0x3ff0000000000000L,0x3ff0000000000000L,0x3ff0000000000000L,
             0x3fefbd21d63c12dfL,0x3fe9a3db24d7e4a1L,0x3fe25127dd76d583L,0x3fd910630b17f8d6L,
             0x3f9303004281ebe9L,0x3b9d5b7430034a09L,0x1323d996f4cddfb9L,0L,0L,0x7ff8000000000000L}
        };
        for (int k = 0; k < 2; k++) {
            int df = 1 + 2*k;
            assertTrue(RChiSquare.supportsDegreesOfFreedom(df));
            for (int i = 0; i < x.length; i++) {
                StrictHex.assertBits("pchisq df=" + df + " i=" + i, p[k][i],
                        RChiSquare.upperTail(StrictHex.D(x[i]), df));
            }
        }
    }

    @Test(expected = UnsupportedOperationException.class)
    public void unsupportedDegreesAreNotSilentlyCalledExact() {
        assertFalse(RChiSquare.supportsDegreesOfFreedom(2));
        RChiSquare.upperTail(1, 2);
    }
}
