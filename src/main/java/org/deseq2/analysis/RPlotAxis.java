package org.deseq2.analysis;

import java.util.ArrayList;
import java.util.List;
import org.deseq2.math.GlibcLog;
import org.deseq2.math.GlibcPow;

/**
 * The increasing axes used by the R 4.1.2 default MA plot. Translated from
 * graphics/src/graphics.c (GScale, GMapWin2Fig), main/graphics.c (GLPretty),
 * main/plot.c (CreateAtVector), main/engine.c (GEPretty) and appl/pretty.c.
 * Copyright The R Core Team and The R Foundation; GPL-2.0-or-later.
 */
strictfp final class RPlotAxis {
    private static final int INTERVALS = 5;
    private final boolean logarithmic;
    private final double offset, scale;
    final double low, high;
    final double[] ticks;

    RPlotAxis(double min, double max, boolean log, double from, double to) {
        logarithmic = log;
        if (log) {
            min = log10(min);
            max = log10(max);
        }
        if (!Double.isFinite(min) || !Double.isFinite(max) || max < min) {
            throw new IllegalArgumentException("Invalid MA plot range");
        }
        double extent = Math.max(Math.abs(min), Math.abs(max));
        if (extent == 0) {
            min = -1;
            max = 1;
        } else if (max - min < extent * 16 * 0x1p-52) {
            double expand = extent * (min == max ? 0.4 : 0.01);
            min -= expand;
            max += expand;
        }
        double margin = 0.04 * (max - min);
        min -= margin;
        max += margin;
        if (max <= min || !Double.isFinite(max - min)) {
            throw new IllegalArgumentException("MA plot range cannot be represented");
        }
        // Window to normalized figure, then figure to device (7 inches at 72 pt/in).
        scale = (to / 504.0 - from / 504.0) / (max - min);
        offset = from / 504.0 - scale * min;
        if (log) {
            double left = GlibcPow.pow(10, min), right = GlibcPow.pow(10, max);
            ticks = logTicks(left, right);
            min = StrictMath.log(left);
            max = StrictMath.log(right);
        } else {
            ticks = linearTicks(min, max);
        }
        // GetAxisLimits expands the *clipping* interval by FLT_EPSILON.
        double fuzz = (max - min) * 0x1p-23;
        low = log ? StrictMath.exp(min - fuzz) : min - fuzz;
        high = log ? StrictMath.exp(max + fuzz) : max + fuzz;
    }

    double device(double value) {
        if (logarithmic) value = log10(value);
        return 504.0 * (offset + value * scale);
    }

    // C_title passes an NPC position through USER and back to the device.
    // On a log axis the pow/log round trip can affect the final hundredth.
    double titlePosition(double position) {
        double user = (position / 504.0 - offset) / scale;
        return device(logarithmic ? GlibcPow.pow(10.0, user) : user);
    }

    /* Positive-input reduction from glibc 2.35 e_log10.c.
     * Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
     * Developed at SunPro, a Sun Microsystems, Inc. business.
     * Permission to use, copy, modify, and distribute this software is freely
     * granted, provided that this notice is preserved.
     */
    static double log10(double x) {
        if (!(x > 0) || !Double.isFinite(x)) return StrictMath.log10(x);
        int k = 0;
        if (x < Double.MIN_NORMAL) {
            x *= 0x1p54;
            k = -54;
        }
        long bits = Double.doubleToRawLongBits(x);
        k += (int) (bits >>> 52) - 1023;
        int adjust = k < 0 ? 1 : 0;
        double m = Double.longBitsToDouble((bits & 0xfffffffffffffL) | ((1023L - adjust) << 52));
        double y = k + adjust;
        double z = y * 3.69423907715893078616e-13 + 4.34294481903251816668e-1 * GlibcLog.log(m);
        return z + y * 3.01029995663611771306e-1;
    }

    private static double[] logTicks(double left, double right) {
        if (!(left > 0) || !Double.isFinite(right)) {
            throw new IllegalArgumentException("MA plot log range overflows");
        }
        int first = (int) Math.ceil(log10(left));
        int last = (int) Math.floor(log10(right));
        if (last <= first && right / left > 10) {
            first = (int) Math.ceil(log10(left) - 0.5);
            last = (int) Math.floor(log10(right) + 0.5);
        }
        if (last <= first) return linearTicks(left, right);
        List<Double> at = new ArrayList<>();
        double tick = GlibcPow.pow(10, first);
        left *= 1 - 1e-12;
        right *= 1 + 1e-12;
        int decades = last - first;
        if (decades > 3) {
            int step = Math.max(1, decades / INTERVALS);
            double span = log10(right) - log10(tick);
            while (step > 1 && INTERVALS * step > span) step--;
            double extra = span - INTERVALS * step;
            if (extra > 3) tick *= GlibcPow.pow(10, Math.floor(extra / 2));
            double factor = GlibcPow.pow(10, step);
            for (; tick < right; tick *= factor) at.add(tick);
        } else {
            boolean dense = decades <= 2;
            // The first decade may begin below the viewing window. The axis
            // line is clipped separately from its ticks/labels in C_axis.
            if (dense && 0.2 * tick >= left) at.add(0.2 * tick);
            if (0.5 * tick >= left) at.add(0.5 * tick);
            for (; tick <= right; tick *= 10) {
                at.add(tick);
                if (dense && 2 * tick <= right) at.add(2 * tick);
                if (5 * tick <= right) at.add(5 * tick);
            }
        }
        if (at.isEmpty()) throw new IllegalArgumentException("Empty MA log axis");
        return at.stream().mapToDouble(Double::doubleValue).toArray();
    }

    private static double[] linearTicks(double lo, double hi) {
        double cell = (hi - lo) / INTERVALS;
        double base = GlibcPow.pow(10, Math.floor(log10(cell)));
        if (!(base > 0) || !Double.isFinite(base)) {
            throw new IllegalArgumentException("MA plot tick interval cannot be represented");
        }
        // R_pretty with the graphics-specific biases 0.8 and 1.7.
        double unit = base;
        if (2 * base - cell < 0.8 * (cell - unit)) {
            unit = 2 * base;
            if (5 * base - cell < 1.7 * (cell - unit)) {
                unit = 5 * base;
                if (10 * base - cell < 0.8 * (cell - unit)) unit = 10 * base;
            }
        }
        double start = Math.floor(lo / unit + 1e-10);
        double end = Math.ceil(hi / unit - 1e-10);
        if (start * unit < lo - 1e-10 * unit) start++;
        if (end > start + 1 && end * unit > hi + 1e-10 * unit) end--;
        int n = (int) (end - start);
        if (n < 1 || n > 100) throw new IllegalArgumentException("Invalid MA tick count");
        double[] at = new double[n + 1];
        double range = end * unit - start * unit;
        for (int i = 0; i <= n; i++) {
            double x = start * unit + (i / (double) n) * range;
            at[i] = Math.abs(x) < Math.abs(range) / (100.0 * n) ? 0 : x;
        }
        return at;
    }
}
