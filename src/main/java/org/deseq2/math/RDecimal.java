package org.deseq2.math;

import java.math.BigDecimal;
import java.math.BigInteger;

/**
 * R 4.1.2's decimal conversion for ordinary CSV matrix values: round to
 * x87 long double in R_strtod5, then round again on conversion to double.
 * This covers at most 19 significant digits and effective scales -27..27;
 * the digit accumulator and the powers of ten are exact in 64 significand
 * bits throughout this range. Other inputs retain Double.parseDouble behavior.
 */
public final class RDecimal {
    private RDecimal() {}

    public static double parse(String token) {
        double value = Double.parseDouble(token);
        if (!Double.isFinite(value) || value == 0) return value;

        BigDecimal decimal;
        try {
            decimal = new BigDecimal(token);
        } catch (NumberFormatException ignored) {
            // Preserve the existing syntax for hexadecimal and suffixed doubles.
            return value;
        }
        int scale = decimal.scale();
        if (decimal.precision() > 19 || scale < -27 || scale > 27 || scale == 0) return value;
        BigInteger n = decimal.unscaledValue().abs();
        BigInteger d = BigInteger.ONE;
        if (scale > 0) d = BigInteger.TEN.pow(scale);
        if (scale < 0) n = n.multiply(BigInteger.TEN.pow(-scale));

        // Find e = floor(log2(n/d)) and round the scaled significand to even.
        int e = n.bitLength() - d.bitLength();
        int cmp = e < 0 ? n.shiftLeft(-e).compareTo(d) : n.compareTo(d.shiftLeft(e));
        if (cmp < 0) e--;
        int shift = 63 - e;
        BigInteger divisor = d.shiftLeft(Math.max(0, -shift));
        BigInteger[] qr = n.shiftLeft(Math.max(0, shift)).divideAndRemainder(divisor);
        cmp = qr[1].shiftLeft(1).compareTo(divisor);
        BigInteger sig = qr[0];
        if (cmp > 0 || (cmp == 0 && sig.testBit(0))) sig = sig.add(BigInteger.ONE);
        // The cast supplies the second rounding; scaling in this range is exact.
        return Math.copySign(Math.scalb(sig.doubleValue(), -shift), value);
    }
}
