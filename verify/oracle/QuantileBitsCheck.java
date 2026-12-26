package org.deseq2.math;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

/** Check QF02 independently of the historical RDIS qf vector-flag error. */
public final class QuantileBitsCheck {
    private static final int CHI = 181332, F = 447732, EXTRA = 77940, AUX = 181565;
    private static final int Q = 20 + 48 * CHI, A = Q + 56 * F;
    private int bad;

    private static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    private void check(String group, int row, double got, long wanted) {
        long actual = Double.doubleToRawLongBits(got);
        if (actual != wanted && ++bad <= 10) {
            System.out.printf("MISMATCH %s row=%d R=%016x Java=%016x%n", group, row, wanted, actual);
        }
    }

    private void run(ByteBuffer original, ByteBuffer q) throws IOException {
        require(original.limit() == A + 48*AUX && original.getInt() == 0x52444953 && original.getInt() == 1
                && original.getInt() == CHI && original.getInt() == F && original.getInt() == AUX, "Invalid RDIS");
        require(q.limit() == 12 + 48*(F + EXTRA) && q.getInt() == 0x51463032 && q.getInt() == F
                && q.getInt() == EXTRA, "Invalid QF02 header or length");
        int historicalDiff = 0;
        int[] flags = new int[4];
        for (int i = 0; i < F + EXTRA; i++) {
            double p = q.getDouble(), d1 = q.getDouble(), d2 = q.getDouble();
            double lt = q.getDouble(), lp = q.getDouble();
            long expected = q.getLong();
            require((lt == 0 || lt == 1) && (lp == 0 || lp == 1), "Invalid tail/log flags");
            flags[(int) (lt + 2*lp)]++;
            if (i < F) {
                int start = Q + 8*i;
                for (int col = 0; col < 5; col++) {
                    require(original.getLong(start + 8*F*col) == q.getLong(12 + 48*i + 8*col), "QF02 input drift");
                }
                long old = original.getLong(start + 8*F*6);
                // Only the first pair of flags reached R's old scalar C wrapper.
                check("legacy-actual-call", i, RF.qf(p,d1,d2,false,false), old);
                if (old != expected) historicalDiff++;
            } else require(lp == 1 && p < 0 && Double.isFinite(p), "Expected a valid supplemental log probability");
            check("qf", i, RF.qf(p,d1,d2,lt == 1,lp == 1), expected);
        }
        System.out.printf("RDIS_NOMINAL_FLAGS_FAIL mismatches=%d/%d (R vs R); QF02 flags=%s%n",
                historicalDiff, F, Arrays.toString(flags));
        require(historicalDiff == 308708 && Arrays.stream(flags).allMatch(n -> n > 0), "RDIS flag audit changed");
        int[] counts = new int[22];
        int checked = 0;
        for (int i = 0; i < AUX; i++) {
            int pos = A + i * 8, stride = AUX * 8;
            int id = (int) original.getDouble(pos);
            double p = original.getDouble(pos + stride), a = original.getDouble(pos + 2*stride);
            double b = original.getDouble(pos + 3*stride), code = original.getDouble(pos + 4*stride);
            boolean lower = ((int) code & 1) != 0, logP = ((int) code & 2) != 0;
            double value;
            switch (id) {
                case 12: value = RBeta.pbeta(p,a,b,lower,logP); break;
                case 13: value = RQbeta.qbeta(p,a,b,lower,logP); break;
                case 14: value = RQgamma.qgamma(p,a/2,2,lower,logP); break;
                case 15: value = RBeta.lbeta(p,a); break;
                case 20: value = RQgamma.dgamma(p,a,1,lower); break;
                case 21: value = RQgamma.qgamma(p,a,1,lower,logP); break;
                default: continue; // checked by RDistBitsCheck
            }
            counts[id]++;
            checked++;
            check("aux-"+id, i, value, original.getLong(pos + 5*stride));
        }
        require(counts[12] == 18032 && counts[13] == 18000 && counts[14] == 18000 && counts[15] == 3043
                && counts[20] == 6010 && counts[21] == 24000, "Incomplete quantile auxiliaries");
        if (RDpq.coverageOn()) {
            System.out.print(RF.coverageLine() + RQbeta.coverageLine() + RQgamma.coverageLine());
        }
        System.out.printf("QF02 grouped=%d supplemental=%d aux=%d differences=%d%n", F, EXTRA, checked, bad);
        if (bad > 0) throw new AssertionError("Quantile raw-bit differences=" + bad);
    }

    public static void main(String[] args) throws IOException {
        require(args.length == 2 && RMath.GLIBC_EXP, "Expected RDIS QF02 and the glibc math profile");
        new QuantileBitsCheck().run(ByteBuffer.wrap(Files.readAllBytes(Path.of(args[0]))).order(ByteOrder.LITTLE_ENDIAN),
                ByteBuffer.wrap(Files.readAllBytes(Path.of(args[1]))));
    }
}
