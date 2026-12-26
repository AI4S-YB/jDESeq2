package org.deseq2.math;

/*
 * glibc 2.35 dbl-64/s_asinh.c and e_sinh.c for the VST integration grid.
 * Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
 * Developed at SunPro, a Sun Microsystems, Inc. business.
 * Permission to use, copy, modify, and distribute this software is freely
 * granted, provided that this notice is preserved.
 */
public strictfp final class GlibcHyperbolic {
    private GlibcHyperbolic() {}

    public static double asinh(double x) {
        double a = Math.abs(x);
        int word = (int) (Double.doubleToRawLongBits(a) >>> 32);
        if (word < 0x3e300000) return x;
        if (word >= 0x7ff00000) return x; // R's Math group preserves input NaN bits.
        double w;
        if (word > 0x41b00000) {
            w = RMath.glog(a) + 0x1.62e42fefa39efp-1;
        } else if (word > 0x40000000) {
            w = RMath.glog(2 * a + 1 / (Math.sqrt(a * a + 1) + a));
        } else {
            double t = a * a;
            w = RMath.glog1p(a + t / (1 + Math.sqrt(1 + t)));
        }
        return Math.copySign(w, x);
    }

    public static double sinh(double x) {
        double a = Math.abs(x);
        long bits = Double.doubleToRawLongBits(a);
        int word = (int) (bits >>> 32);
        if (word >= 0x7ff00000) return x; // R's Math group preserves input NaN bits.
        if (word < 0x3e300000) return x;
        double h = Math.copySign(0.5, x);
        if (word < 0x40360000) {
            double t = RMath.gexpm1(a);
            return word < 0x3ff00000 ? h * (2 * t - t * t / (t + 1)) : h * (t + t / (t + 1));
        }
        if (word < 0x40862e42) return h * RMath.gexp(a);
        if (bits <= 0x408633ce8fb9f87dL) {
            double w = RMath.gexp(0.5 * a);
            return (h * w) * w;
        }
        return Math.copySign(Double.POSITIVE_INFINITY, x);
    }
}
