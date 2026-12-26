package org.deseq2.strict;

import org.deseq2.math.RSpecial;
import org.junit.Test;

/** Explicit special-value vectors from pnorm_bits_oracle.R, not random subsampling. */
public class PnormBoundaryTest {
    @Test
    public void upperTailSpecialValuesAndBranchEdges() {
        long[][] cases = {
            {0x0000000000000000L, 0x3fe0000000000000L},
            {0x8000000000000000L, 0x3fe0000000000000L},
            {0x7ff0000000000000L, 0x0000000000000000L},
            {0xfff0000000000000L, 0x3ff0000000000000L},
            {0x7ff8000000000000L, 0x7ff8000000000000L},
            {0x00000000000007e8L, 0x3fe0000000000000L},
            {0x80000000000007e8L, 0x3fe0000000000000L},
            {0x3fe5956b87379746L, 0x3fd00000001120b2L},
            {0xbfe5956b87379746L, 0x3fe7fffffff76fa7L},
            {0x4016a09e667f3bcdL, 0x3e408ddd13bd35dcL},
            {0xc016a09e667f3bcdL, 0x3feffffffbdc88bbL},
            {0x402095b573eab368L, 0x3c8ffd51a11d841fL},
            {0xc02095b573eab368L, 0x3ff0000000000000L},
            {0x4042c2786c22680aL, 0x0000000000000000L},
            {0xc042c2786c22680aL, 0x3ff0000000000000L},
            {0x4059000000000000L, 0x0000000000000000L},
            {0xc059000000000000L, 0x3ff0000000000000L}
        };
        for (long[] v : cases) {
            StrictHex.assertBits("pnorm " + Long.toHexString(v[0]), v[1], RSpecial.pnormUpper(StrictHex.D(v[0])));
        }
    }
}
