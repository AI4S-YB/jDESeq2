package org.deseq2.math;

import org.junit.Assert;
import org.junit.Test;

public class GlibcPowGoldenTest {
    @Test
    public void contractsTheFinalLogCorrection() {
        // Pinned glibc 2.35, runtime pow call (not a folded 1/x).
        double x = Double.longBitsToDouble(0x402fdd80686d1af7L);
        Assert.assertEquals(0x3fb01152787acfd5L, Double.doubleToRawLongBits(GlibcPow.pow(x, -1.0)));
    }
}
