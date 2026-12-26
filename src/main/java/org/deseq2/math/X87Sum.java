package org.deseq2.math;

/**
 * Faithful emulation of R 4.1.2 {@code sum()} over double vectors
 * (src/main/summary.c {@code rsum}), which accumulates in C {@code LDOUBLE}:
 * the x87 80-bit extended format on the reference platform.
 *
 * <p>Replicated semantics (verified bit-level against WSL R 4.1.2, glibc
 * 2.35, x86-64 — 625-case oracle in verify/work/t03/sum_oracle.R):
 * <ol>
 * <li>Sequential 80-bit accumulation: every {@code s += x[i]} is an x87
 *     FADD — exact sum rounded to a 64-bit significand, round-to-nearest-even,
 *     with IEEE special-case rules (NaN payload propagation with source-1
 *     priority, Inf + (-Inf) = the x87 "indefinite" QNaN, x + (-x) = +0,
 *     (+0) + (-0) = +0).</li>
 * <li>Final conversion is NOT a plain (double) cast:
 *     {@code if (s > DBL_MAX) +Inf; else if (s < -DBL_MAX) -Inf;
 *     else (double) s;} — so an 80-bit sum in the narrow window
 *     (DBL_MAX, 2^1024) clamps to infinity where a direct cast would round
 *     to DBL_MAX (e.g. sum(MAX, 2^960) = Inf, not MAX).</li>
 * <li>R's NA_REAL payload (low 32 mantissa bits 0x7a2) survives the
 *     accumulation chain, so a vector containing NA yields a NaN whose
 *     payload still identifies as NA to R's is.na/is.nan pair.</li>
 * </ol>
 *
 * <p>The previous Neumaier double-double implementation was NOT equivalent:
 * it keeps lost low bits exactly (sum(2^64, 1, -2^64) gave 1 instead of 0,
 * because 2^64+1 ties to even and rounds back to 2^64 in 80-bit), it lacks
 * the DBL_MAX clamp, and its final single rounding cannot reproduce the
 * per-step x87 rounding of long cancellation chains.
 */
public final class X87Sum {

    private static final byte FINITE = 0, ZERO = 1, INF = 2, NAN = 3;
    /** x87 quiet-bit position inside the 64-bit significand. */
    private static final long X87_QUIET = 1L << 62;
    /** x87 "real indefinite" QNaN mantissa (Inf - Inf, 0/0 on x87). */
    private static final long X87_INDEFINITE = 0xC000000000000000L;
    /** R NA_REAL low mantissa word (1954). */
    static final int R_NA_LOW_WORD = 0x7a2;
    private static final long DBL_MAX_BITS = 0x7FEFFFFFFFFFFFFFL;

    // ---- accumulator state (one 80-bit value) ----
    private byte cls = ZERO;
    private boolean neg = false;   // sign (finite/zero/inf/nan)
    private int exp;               // unbiased exponent (finite; value = sig·2^(exp-63))
    private long sig;              // normalized 64-bit significand, bit 63 set
    private long nanPayload;       // x87 mantissa bits 62..0 (quiet bit at 62)

    /** Creates an accumulator holding R's initial LDOUBLE zero (+0.0). */
    public X87Sum() {
    }

    /** {@code s += v} with x87 80-bit FADD semantics. */
    public X87Sum add(double v) {
        long bits = Double.doubleToRawLongBits(v);
        boolean vNeg = bits < 0;
        int ve = (int) ((bits >>> 52) & 0x7FF);
        long vm = bits & 0xFFFFFFFFFFFFFL;
        byte vcls;
        int vexp = 0;
        long vsig = 0;
        long vnan = 0;
        if (ve == 0x7FF) {
            if (vm == 0) {
                vcls = INF;
            } else {
                vcls = NAN;
                vnan = (vm << 11) | X87_QUIET;   // quiet any SNaN (e.g. R's NA payload)
            }
        } else if (ve == 0) {
            if (vm == 0) {
                vcls = ZERO;
            } else {
                // denormal double: exact in 80-bit, normalized
                int bl = 64 - Long.numberOfLeadingZeros(vm);
                vsig = vm << (64 - bl);
                vexp = bl - 1075;
                vcls = FINITE;
            }
        } else {
            vsig = (vm | (1L << 52)) << 11;
            vexp = ve - 1023;
            vcls = FINITE;
        }
        return fadd(vNeg, vcls, vexp, vsig, vnan);
    }

    /**
     * x87 FADD of a general 80-bit operand: {@code this += o}, with {@code this}
     * as source operand 1 (NaN payload priority, Inf handling). The
     * finite+finite alignment below is written for full 64-bit significands,
     * so it serves both {@link #add(double)} and this method.
     */
    public X87Sum add(X87Sum o) {
        return fadd(o.neg, o.cls, o.exp, o.sig, o.nanPayload);
    }

    /** An exact copy of this 80-bit value. */
    public X87Sum copy() {
        X87Sum c = new X87Sum();
        c.cls = cls;
        c.neg = neg;
        c.exp = exp;
        c.sig = sig;
        c.nanPayload = nanPayload;
        return c;
    }

    /** The 80-bit value of a double, with no addition (keeps the sign of zero). */
    public static X87Sum of(double v) {
        X87Sum c = new X87Sum();
        c.add(v);
        if (c.cls == ZERO && 1.0 / v < 0.0) {
            c.neg = true;                  // (+0) + (-0) is +0 in RNE: restore -0
        }
        return c;
    }

    /** {@code -this} (exact sign flip; NaN payload untouched). */
    public X87Sum negate() {
        X87Sum c = copy();
        if (c.cls != NAN) {
            c.neg = !c.neg;
        }
        return c;
    }

    private X87Sum fadd(boolean vNeg, byte vcls, int vexp, long vsig, long vnan) {
        // ---- special classes (x87 FADD operand rules, src1 = accumulator) ----
        if (cls == NAN) {
            return this;                              // src1 NaN wins, already quiet
        }
        if (vcls == NAN) {
            cls = NAN;
            neg = vNeg;
            nanPayload = vnan;
            return this;
        }
        if (cls == INF) {
            if (vcls == INF && vNeg != neg) {
                setIndefinite();
            }
            return this;                              // Inf ± finite / same-sign Inf
        }
        if (vcls == INF) {
            cls = INF;
            neg = vNeg;
            return this;
        }
        if (cls == ZERO && vcls == ZERO) {
            // RNE: (+0)+(+0) = +0, (-0)+(-0) = -0, opposite signs -> +0
            neg = neg && vNeg;
            return this;
        }
        if (cls == ZERO) {
            cls = FINITE;
            neg = vNeg;
            exp = vexp;
            sig = vsig;
            return this;
        }
        if (vcls == ZERO) {
            return this;
        }

        // ---- finite + finite ----
        // order by magnitude: A = bigger (strictly, since normalized), B = smaller
        boolean aBig;
        int d;
        if (exp != vexp) {
            aBig = exp > vexp;
            d = aBig ? exp - vexp : vexp - exp;
        } else if (sig != vsig) {
            aBig = Long.compareUnsigned(sig, vsig) > 0;
            d = 0;
        } else if (neg != vNeg) {
            // exact cancellation of opposite signs: x87 RNE gives +0
            cls = ZERO;
            neg = false;
            return this;
        } else {
            // same value, same sign: d = 0 same-sign add (always carries)
            aBig = true;
            d = 0;
        }
        long bigSig = aBig ? sig : vsig;
        int bigExp = aBig ? exp : vexp;
        boolean bigNeg = aBig ? neg : vNeg;
        long smallSig = aBig ? vsig : sig;

        if (d >= 65) {
            // |B| contributes strictly less than 0.5 ulp of A in both the
            // add and subtract paths (and no exact tie is possible for
            // d >= 65) -> the result is exactly A, the bigger operand.
            if (!aBig) {
                cls = FINITE;
                neg = vNeg;
                exp = vexp;
                sig = vsig;
            }
            return this;
        }

        long bAl;          // B aligned to bigExp (low bits dropped)
        int roundB;        // bit just below bAl (guard)
        boolean stickyB;   // any bit below the guard
        long tailVal;      // exact value of the dropped low bits
        if (d >= 64) {
            bAl = 0;
            roundB = (int) ((smallSig >>> 63) & 1L);
            stickyB = (smallSig & ((1L << 63) - 1)) != 0;
            tailVal = smallSig;                    // all bits dropped
        } else if (d == 0) {
            bAl = smallSig;
            roundB = 0;
            stickyB = false;
            tailVal = 0;
        } else {
            bAl = smallSig >>> d;
            roundB = (int) ((smallSig >>> (d - 1)) & 1L);
            stickyB = (smallSig & ((1L << (d - 1)) - 1)) != 0;
            tailVal = smallSig & ((1L << d) - 1);
        }

        if (neg == vNeg) {
            // ---- add magnitudes ----
            long sum = bigSig + bAl;
            boolean carry = bAl != 0 && Long.compareUnsigned(sum, bAl) < 0;
            int e2 = bigExp;
            long sigC;
            if (carry) {
                // true sum is 2^64 + wrapped: shift right one, guard = old bit0
                sigC = (sum >>> 1) | (1L << 63);
                e2 = bigExp + 1;
                boolean guard = (sum & 1L) != 0;
                if (guard && (stickyB || (sigC & 1L) == 1)) {
                    sigC++;
                }
            } else {
                sigC = sum;
                if (roundB == 1 && (stickyB || (sigC & 1L) == 1)) {
                    sigC++;
                }
            }
            if (sigC == 0) {                       // rounded up from all-ones
                sigC = 1L << 63;
                e2++;
            }
            cls = FINITE;
            neg = bigNeg;
            exp = e2;
            sig = sigC;
            return this;
        }

        // ---- subtract magnitudes (|A| > |B| strictly for d >= 1; d == 0
        //      with equal sigs was exact-cancel above) ----
        boolean tailNonZero = tailVal != 0;
        long borrow = tailNonZero ? 1 : 0;
        long diff = bigSig - bAl - borrow;         // >= 0 (proved: |A| > |B|)
        int e2;
        long sigC;
        if (diff == 0) {
            // result = (2^d - tailVal)·2^(bigExp-63-d), exact in 80-bit
            long g = (d >= 64) ? -tailVal                  // two's complement = 2^64 - tailVal < 2^63
                               : ((1L << d) - tailVal);    // d <= 63: fits
            int k = Long.numberOfLeadingZeros(g);
            sigC = g << k;
            e2 = bigExp - d - k;
        } else {
            long g = tailNonZero
                    ? ((d >= 64) ? -tailVal : ((1L << d) - tailVal))
                    : 0;                               // fraction f = g·2^-d
            int m = 64 - Long.numberOfLeadingZeros(diff);
            if (m == 64) {
                sigC = diff;
                e2 = bigExp;
                boolean guard;
                boolean sticky;
                if (g == 0) {
                    guard = false;
                    sticky = false;
                } else {
                    guard = ((g >>> (d - 1)) & 1L) == 1L;
                    // f = 1 - tail·2^-d; guard set -> sticky unless f == 0.5 exactly
                    sticky = guard ? (g != (1L << (d - 1))) : true;
                }
                if (guard && (sticky || (sigC & 1L) == 1L)) {
                    sigC++;
                }
                if (sigC == 0) {
                    sigC = 1L << 63;
                    e2++;
                }
            } else {
                int k = 64 - m;
                long fTop;
                boolean guard;
                boolean sticky;
                if (g == 0) {
                    fTop = 0;
                    guard = false;
                    sticky = false;
                } else if (k >= d) {
                    fTop = g << (k - d);               // f consumed exactly
                    guard = false;
                    sticky = false;
                } else {
                    fTop = g >>> (d - k);
                    int rem = d - k;                   // >= 1
                    guard = ((g >>> (rem - 1)) & 1L) == 1L;
                    sticky = rem == 1 ? false
                            : (g & ((1L << (rem - 1)) - 1)) != 0;
                }
                sigC = (diff << k) | fTop;
                e2 = bigExp - k;
                if (guard && (sticky || (sigC & 1L) == 1L)) {
                    sigC++;
                }
                if (sigC == 0) {
                    sigC = 1L << 63;
                    e2++;
                }
            }
        }
        // renormalize (cancellation can leave bit63 clear)
        int nz = Long.numberOfLeadingZeros(sigC);
        if (nz > 0) {
            sigC <<= nz;
            e2 -= nz;
        }
        cls = FINITE;
        neg = bigNeg;
        exp = e2;
        sig = sigC;
        return this;
    }

    private void setIndefinite() {
        cls = NAN;
        neg = true;
        nanPayload = X87_INDEFINITE;   // already quiet
    }

    /**
     * R rsum's final conversion:
     * {@code if (s > DBL_MAX) +Inf; else if (s < -DBL_MAX) -Inf; else (double) s}.
     */
    public double sum() {
        switch (cls) {
            case NAN:
                return toDoubleNan();
            case INF:
                return neg ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
            case ZERO:
                return neg ? -0.0 : 0.0;
            default:
                break;
        }
        // finite: strict compare against DBL_MAX = (2^64 - 2048)·2^960
        // (as 80-bit: sig 0xFFFFFFFFFFFFF800, exp 1023)
        boolean gt;
        if (exp != 1023) {
            gt = exp > 1023;
        } else {
            gt = Long.compareUnsigned(sig, 0xFFFFFFFFFFFFF800L) > 0;
        }
        if (gt) {
            return neg ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
        }
        return toDoubleFinite(neg, exp, sig);
    }

    /**
     * Plain C cast {@code (double) s} of the 80-bit value (round to nearest
     * even, overflow to Inf) — without the DBL_MAX clamp of {@link #sum()}.
     * This is what {@code rowMeans} and {@code mean} return.
     */
    public double toDouble() {
        switch (cls) {
            case NAN:
                return toDoubleNan();
            case INF:
                return neg ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
            case ZERO:
                return neg ? -0.0 : 0.0;
            default:
                return toDoubleFinite(neg, exp, sig);
        }
    }

    /**
     * {@code this /= n} with x87 80-bit FDIV semantics for an integer
     * {@code n >= 1} (the C code divides by an integer count, which the x87
     * loads exactly): the quotient is rounded once to a 64-bit significand,
     * round-to-nearest-even. Used by {@code rowMeans} ({@code sum /= cnt})
     * and {@code mean} ({@code s /= n}).
     */
    public X87Sum divLong(long n) {
        if (n < 1) {
            throw new IllegalArgumentException("divLong: n must be >= 1");
        }
        if (cls == NAN) {
            return this;
        }
        if (cls == INF) {
            return this;
        }
        if (cls == ZERO) {
            return this;                         // +/-0 / n = +/-0
        }
        if (n == 1) {
            return this;
        }
        if (n > (1L << 31)) {
            return divLongBig(n);
        }
        // sig in [2^63, 2^64): the significand of sig/n
        long q = Long.divideUnsigned(sig, n);    // integer part, >= 1 when n <= 2^63
        long r = Long.remainderUnsigned(sig, n);
        if (r == 0) {
            // exact: renormalise the integer part
            int k = Long.numberOfLeadingZeros(q);
            sig = q << k;
            exp -= k;
            return this;
        }
        int bits = 64 - Long.numberOfLeadingZeros(q);
        int need = 64 - bits;                    // fraction bits of the significand
        // fraction r/n, generated in exact 32-bit chunks with remainder tracking
        long rem = r;
        long chunk = 0;
        long stickyAny = 0;
        long frac = 0;
        int got = 0;
        while (got <= need) {                    // need + 1 bits (the guard bit)
            long scaled = rem << 32;             // rem < n <= 2^63: no overflow for n <= 2^31
            chunk = scaled / n;
            rem = scaled - chunk * n;
            int take = Math.min(32, need + 1 - got);
            frac = (frac << take) | (chunk >>> (32 - take));
            if (take < 32) {
                stickyAny |= chunk & ((1L << (32 - take)) - 1);
            }
            got += take;
        }
        stickyAny |= rem;
        long sigC = (q << need) | (frac >>> 1);
        boolean guard = (frac & 1L) != 0;
        boolean sticky = stickyAny != 0;
        if (guard && (sticky || (sigC & 1L) == 1L)) {
            sigC++;
            if (sigC == 0) {                     // carried out of 64 bits
                sigC = 1L << 63;
                exp++;
            }
        }
        exp -= need;
        sig = sigC;
        return this;
    }

    /** divLong for huge n: floor(sig*2^128 / n) through BigInteger. */
    private X87Sum divLongBig(long n) {
        java.math.BigInteger num = java.math.BigInteger.ONE.shiftLeft(64);
        if (sig < 0) {
            num = num.add(java.math.BigInteger.valueOf(sig));   // unsigned value of sig
        } else {
            num = java.math.BigInteger.valueOf(sig);
        }
        num = num.shiftLeft(128);
        java.math.BigInteger[] qr = num.divideAndRemainder(java.math.BigInteger.valueOf(n));
        int b = qr[0].bitLength();
        int shift = b - 64;
        long sigC = qr[0].shiftRight(shift).longValue();         // exactly 64 bits
        boolean guard = shift > 0 && qr[0].testBit(shift - 1);
        boolean sticky = qr[1].signum() != 0;
        for (int i = 0; i < shift - 1 && !sticky; i++) {
            sticky = qr[0].testBit(i);
        }
        if (guard && (sticky || (sigC & 1L) == 1L)) {
            sigC++;
            if (sigC == 0) {
                sigC = 1L << 63;
                shift++;
            }
        }
        exp += shift - 128;
        sig = sigC;
        return this;
    }

    /**
     * R {@code rowSums(x)} for one row (do_colsum, OP == 2, na.rm = FALSE):
     * long double accumulation and a plain cast to double. Unlike
     * {@link #sum(double[])} there is no DBL_MAX clamp here — an 80-bit sum
     * beyond DBL_MAX rounds or overflows like a plain conversion.
     */
    public static double rRowSum(double[] x) {
        X87Sum s = new X87Sum();
        for (double v : x) {
            s.add(v);
        }
        return s.toDouble();
    }

    /**
     * genefilter::rowVars of one row (DESeq2's baseVar), i.e. the R code
     * <pre>rowVars &lt;- function(x) rowSums((x - rowMeans(x))^2) / (n - 1)</pre>
     * with {@code rowMeans} and {@code rowSums} as above and the deviations
     * and their squares in plain double arithmetic. Returns NaN for n &lt;= 2
     * (the R code sets those to NA).
     */
    public static double rRowVars(double[] x) {
        int n = x.length;
        if (n <= 1) {
            return Double.NaN;
        }
        double mean = rRowMean(x);
        X87Sum s = new X87Sum();
        for (double v : x) {
            double d = v - mean;
            s.add(d * d);
        }
        return s.toDouble() / (double) (n - 1);
    }

    /**
     * R {@code rowMeans(x)} / {@code colMeans(x)} for one row
     * (src/main/array.c do_colsum, OP == 3, na.rm = FALSE): long double
     * accumulation, one long double division by the length, then a plain
     * cast to double.
     */
    public static double rRowMean(double[] x) {
        X87Sum s = new X87Sum();
        for (double v : x) {
            s.add(v);
        }
        return s.divLong(x.length).toDouble();
    }

    /**
     * R {@code mean(x)} for a double vector without NA
     * (src/main/summary.c real_mean): the two-pass long double algorithm
     * <pre>
     * s = sum(x); s /= n;
     * if (is.finite((double) s)) { t = 0; for (x) t += (x - s); s += t/n; }
     * return (double) s
     * </pre>
     * in which every operation is an 80-bit x87 one.
     */
    public static double rMean(double[] x) {
        int n = x.length;
        X87Sum s = new X87Sum();
        for (double v : x) {
            s.add(v);
        }
        if (n > 0) {
            s.divLong(n);
        }
        if (Double.isFinite(s.toDouble())) {
            X87Sum t = new X87Sum();
            X87Sum negS = s.negate();
            for (double v : x) {
                t.add(of(v).add(negS));          // (x - s) rounded once in 80-bit
            }
            t.divLong(n);
            s.add(t);
        }
        return s.toDouble();
    }

    private double toDoubleNan() {
        // 80-bit mantissa -> double mantissa (top 53 bits), quiet bit 62 -> 51
        long mant = (nanPayload >>> 11) & 0xFFFFFFFFFFFFFL;
        return Double.longBitsToDouble((neg ? (1L << 63) : 0L)
                | 0x7FF0000000000000L | mant);
    }

    private static double toDoubleFinite(boolean neg, int exp, long sig) {
        // round 64-bit sig to 53 bits (RNE)
        long g = sig >>> 11;
        int guard = (int) ((sig >>> 10) & 1L);
        boolean sticky = (sig & ((1L << 10) - 1)) != 0;
        int e = exp;
        if (guard == 1 && (sticky || (g & 1L) == 1L)) {
            g++;
            if (g == (1L << 53)) {                 // rounded up to 2^53
                g >>= 1;
                e++;
            }
        }
        if (e > 1023) {
            return neg ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
        }
        if (e >= -1022) {
            long bits = ((long) (e + 1023) << 52) | (g - (1L << 52));
            return Double.longBitsToDouble(neg ? bits | (1L << 63) : bits);
        }
        // denormal: value = g·2^(e-52) = m·2^-1074 -> m = g >> (−1022 − e)
        int shift = -1022 - e;                     // >= 11 here (e <= -1022)
        if (shift >= 64) {
            // m_exact = g/2^shift < 2^53/2^64 < 0.5 -> rounds to zero
            return neg ? -0.0 : 0.0;
        }
        long m = g >>> shift;
        boolean dGuard = shift == 0 ? false : ((g >>> (shift - 1)) & 1L) == 1L;
        boolean dSticky = shift <= 1 ? false
                : (g & ((1L << (shift - 1)) - 1)) != 0;
        if (dGuard && (dSticky || (m & 1L) == 1L)) {
            m++;
        }
        if (m == (1L << 52)) {                     // rounded up into min normal
            return Double.longBitsToDouble((neg ? (1L << 63) : 0L)
                    | (1L << 52));
        }
        return Double.longBitsToDouble((neg ? (1L << 63) : 0L) | m);
    }

    /** Convenience: R {@code sum(x)} over a full array. */
    public static double sum(double[] x) {
        X87Sum s = new X87Sum();
        for (double v : x) {
            s.add(v);
        }
        return s.sum();
    }
}
