package org.deseq2.math;

import java.io.*;

/**
 * Bit-exact Java port of glibc's double log() (sysdeps/ieee754/dbl-64/e_log.c,
 * glibc 2.35 / Ubuntu 22.04, the __ieee754_log_fma variant). The __log_data
 * tables are the runtime bytes extracted from the reference platform's
 * libm.so.6 (offset 0xb01e0), so the constants are exact by construction.
 */
public final class GlibcLog {

    private GlibcLog() {
    }

    private static final double LN2HI;
    private static final double LN2LO;
    private static final double[] A = new double[5];   // poly
    private static final double[] B = new double[11];  // poly1
    private static final double[][] TAB = new double[128][2];  // {invc, logc}

    static {
        try {
            byte[] d = readData();
            LN2HI = Double.longBitsToDouble(getL(d, 0));
            LN2LO = Double.longBitsToDouble(getL(d, 8));
            for (int i = 0; i < 5; i++) {
                A[i] = Double.longBitsToDouble(getL(d, 0x10 + 8 * i));
            }
            for (int i = 0; i < 11; i++) {
                B[i] = Double.longBitsToDouble(getL(d, 0x38 + 8 * i));
            }
            for (int i = 0; i < 128; i++) {
                TAB[i][0] = Double.longBitsToDouble(getL(d, 0x90 + 16 * i));
                TAB[i][1] = Double.longBitsToDouble(getL(d, 0x90 + 16 * i + 8));
            }
        } catch (Exception e) {
            throw new ExceptionInInitializerError(e);
        }
    }

    private static byte[] dataCache;

    private static byte[] readData() throws IOException {
        if (dataCache != null) {
            return dataCache;
        }
        InputStream in = GlibcLog.class.getResourceAsStream("glibc_log_data.bin");
        if (in == null) {
            in = new FileInputStream("src/main/java/org/deseq2/math/glibc_log_data.bin");
        }
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        byte[] buf = new byte[4096];
        int n;
        while ((n = in.read(buf)) > 0) {
            out.write(buf, 0, n);
        }
        in.close();
        dataCache = out.toByteArray();
        return dataCache;
    }

    private static long getL(byte[] d, int off) {
        long v = 0;
        for (int i = 7; i >= 0; i--) {
            v = (v << 8) | (d[off + i] & 0xffL);
        }
        return v;
    }

    public static double log(double x) {
        long ix = Double.doubleToRawLongBits(x);
        long top = ix >>> 48;
        long LO = Double.doubleToRawLongBits(1.0 - 0x1p-4);
        long HI = Double.doubleToRawLongBits(1.0 + 0x1.09p-4);
        if (Long.compareUnsigned(ix - LO, HI - LO) < 0) {   // C: unsigned wrap-around compare
            if (ix == Double.doubleToRawLongBits(1.0)) {
                return 0.0;
            }
            // Near-1 path, contracted exactly as __ieee754_log_fma does
            // (decoded from its disassembly; every a*b+c is one fused op,
            // including the cross-statement y = r3*U + lo):
            //   G = B[2i+1] + r*B[2i+2] + r2*B[2i+3]   (three groups)
            //   S = fma(r3, B[10], Gc); T = fma(r3, S, Gb); U = fma(r3, T, Ga)
            //   rhi = (r + w) - w with r + w fused; hi = fma(rhi2, B0, r);
            //   lo = fma(rhi2, B0, r - hi) fused with (rlo*B0)*(rhi + r).
            // The uncontracted form differed by 1 ulp for ~1e-6 of the inputs
            // in [0.9375, 1.0625] (verify/oracle/libm_sweep.py).
            double r = x - 1.0;
            double r2 = r * r;
            double r3 = r2 * r;
            double gc = StrictMath.fma(r2, B[9], StrictMath.fma(r, B[8], B[7]));
            double gb = StrictMath.fma(r2, B[6], StrictMath.fma(r, B[5], B[4]));
            double ga = StrictMath.fma(r2, B[3], StrictMath.fma(r, B[2], B[1]));
            double u = StrictMath.fma(r3, StrictMath.fma(r3, StrictMath.fma(r3, B[10], gc), gb), ga);
            double w = r * 0x1p27;
            double rhi = StrictMath.fma(r, 0x1p27, r) - w;
            double rlo = r - rhi;
            double rhi2 = rhi * rhi;
            double hi = StrictMath.fma(rhi2, B[0], r);
            double lo = StrictMath.fma(rhi + r, rlo * B[0], StrictMath.fma(rhi2, B[0], r - hi));
            double y = StrictMath.fma(r3, u, lo);
            return hi + y;
        }
        // C e_log.c: top - 0x0010 >= 0x7ff0 - 0x0010 in uint32 — unsigned
        // wrap makes top < 0x10 (zero/subnormal) take this branch too
        if (Long.compareUnsigned(top - 0x10, 0x7ff0 - 0x10) >= 0) {
            if (ix * 2 == 0) {
                return Double.NEGATIVE_INFINITY;
            }
            if (ix == 0x7ff0000000000000L) {
                return x;
            }
            if ((top & 0x8000L) != 0 || (top & 0x7ff0L) == 0x7ff0L) {
                return (x - x) / 0.0;
            }
            ix = Double.doubleToRawLongBits(x * 0x1p52);
            ix -= 52L << 52;
        }
        long tmp = ix - 0x3fe6000000000000L;
        int i = (int) ((tmp >>> 45) % 128);
        int k = (int) (tmp >> 52);
        long iz = ix - (tmp & (0xfffL << 52));
        double invc = TAB[i][0];
        double logc = TAB[i][1];
        double z = Double.longBitsToDouble(iz);
        double kd = k;
        // The Ubuntu libm's __ieee754_log_fma FMA contraction (decoded from
        // the disassembly) — every rounding below is one fused op:
        double r = StrictMath.fma(z, invc, -1.0);
        double w = StrictMath.fma(LN2HI, kd, logc);
        double hi = w + r;
        double r2 = r * r;
        double t1 = w - hi;
        double lo = StrictMath.fma(kd, LN2LO, t1 + r);
        double p34 = StrictMath.fma(r, A[4], A[3]);
        double a12 = StrictMath.fma(A[2], r, A[1]);
        double yNoHi = StrictMath.fma(r * r2, StrictMath.fma(r2, p34, a12),
                StrictMath.fma(r2, A[0], lo));
        return yNoHi + hi;
    }
}
