package org.deseq2.analysis;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStream;
import java.io.OutputStreamWriter;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Objects;

/**
 * R 4.1.2/Linux write.table for ordinary typed data-frame columns: quote=FALSE,
 * sep="\t", eol="\n", row.names=FALSE, col.names=TRUE, na="NA", dec=".".
 * UTF-8 without a BOM; independent of Java's locale and line separator.
 *
 * <p>Source translation (R 4.1.2, GPL-2.0-or-later): Copyright (C) 1997-2019
 * The R Core Team; Copyright (C) 2003-2016 The R Foundation; Copyright (C)
 * 1995, 1996 Robert Gentleman and Ross Ihaka. Distributed in this project
 * under GPL-3.0-or-later, without any warranty; see LICENSE.
 * Functions and source line references:
 * <ul>
 * <li>library/utils/R/write.table.R:135-143 passes ordinary atomic columns to
 * C, without converting numeric columns to character.</li>
 * <li>library/utils/src/io.c:973-985,1026,1113-1114,1137-1170 checks isna
 * (both NA and NaN), sets R_print.digits=DBL_DIG=15, and encodes each cell.
 * main/printutils.c:834-836 calls formatReal with n=1 then EncodeReal0.
 * Thus this is PER VALUE, not a common column format, and is NOT the
 * coerceVector/StringFromReal/EncodeRealDrop0 path. A column c(1,2.5,1e-7)
 * writes "1\n2.5\n1e-07\n", not format()'s common scientific notation.</li>
 * <li>main/format.c:306-415 (scientific),427-506 (formatReal) determines the
 * significant digits, fixed width and scientific width. Fixed wins ties:
 * wF &lt;= wE + scipen. scipen comes from PrintDefaults (main/print.c:92-93,108).
 * Redundant zeroes disappear through scientific's nsig calculation, NOT a
 * final stripTrailingZeros. Different cells can have different decimals or
 * notation. Fixed format can retain more than 15 significant digits.</li>
 * <li>main/printutils.c:180-206 (EncodeReal0) normalizes -0, and delegates
 * the final fixed/scientific rounding to snprintf on the ORIGINAL double.
 * Exponents have a sign and at least two digits (three when necessary).
 * Integers stored as doubles take the real path; INTSXP is decimal integer.
 * NA and NaN both write "NA"; infinities write "Inf" and "-Inf".</li>
 * </ul>
 *
 * <p>The reference's scientific() uses x87 binary80 intermediates and glibc
 * 2.35 powl(10,k), not binary64 or an exact-decimal significand rounded once.
 * The tbl[] literals at format.c:286-293 lack L suffixes: notably 1e23..1e27
 * are binary64-rounded before promotion, despite the source's "exact" comment.
 * Binary80 below emulates round-to-nearest-even with a 64-bit significand.
 * Its powl operands are correctly rounded rational powers with the reference
 * libm's one-ulp corrections (auditable by verify/oracle/write_table_scaling.c).
 * Final printf rounding uses exact BigDecimal(double), never valueOf(double).
 * No native code, R executable, default locale, or JDK floating formatter is
 * used at runtime. StrictMath.log10 supplies the initial exponent estimate:
 * it need not be bit-identical to glibc log10; the normalization that follows
 * is retained. All 26 differing floors found in a +/-2048-ulp decimal-power
 * boundary sweep are included in the oracle (digits 1..15).
 * The generic formatReal/formatVector methods use digits
 * 1..22 and nsmall=0; write.table always uses 15, regardless of options(digits).
 *
 * <p>Not a general write.table replacement: no objects/factors, complex/raw,
 * quoting, alternate separators/decimals/encodings, row names, nsmall, or
 * non-default C floating rounding modes. Java long columns are an explicit
 * decimal-integer extension, not R bit64 objects (base R has only int32).
 * Strings may contain tabs/newlines/quotes: like quote=FALSE R, these are
 * emitted verbatim. NUL and malformed UTF-16 cannot represent R UTF-8 strings
 * and are rejected. This class is opt-in; it does not alter RCompatWriter.
 */
public strictfp final class RWriteTable {
    private static final int WRITE_DIGITS = 15;
    private static final BigInteger TEN = BigInteger.TEN;
    private static final RoundingMode EVEN = RoundingMode.HALF_EVEN;
    private static final Binary80[] POWERS = makePowers();
    private static final Binary80[] TABLE = makeTable();

    private RWriteTable() {}

    /** Immutable common vector format, as returned by R's formatReal(nsmall=0). */
    public static final class FormatInfo {
        public final int width;
        public final int decimals;
        /** Zero for fixed; otherwise the minimum number of exponent digits. */
        public final int exponentDigits;

        private FormatInfo(int width, int decimals, int exponentDigits) {
            this.width = width;
            this.decimals = decimals;
            this.exponentDigits = exponentDigits;
        }
    }

    /** An immutable, named typed column. Factories defensively copy arrays. */
    public static final class Column {
        private final String name;
        private final Object values;
        private final boolean[] missing;
        private final int kind;
        private final int size;

        private Column(String name, Object values, boolean[] missing, int kind, int size) {
            this.name = text(Objects.requireNonNull(name, "column name"));
            this.values = values;
            this.kind = kind;
            this.size = size;
            this.missing = mask(missing, size);
        }

        public String name() { return name; }
        public int size() { return size; }
    }

    /** Null string elements are R NA_character_. */
    public static Column strings(String name, String... values) {
        String[] copy = values.clone();
        for (String value : copy) if (value != null) text(value);
        return new Column(name, copy, null, 0, copy.length);
    }

    public static Column doubles(String name, double... values) {
        return doubles(name, values, null);
    }

    /** All NaNs write NA even without a mask; a true mask overrides any value. */
    public static Column doubles(String name, double[] values, boolean[] missing) {
        return new Column(name, values.clone(), missing, 1, values.length);
    }

    /** Integer.MIN_VALUE is R's NA_INTEGER, even without a mask. */
    public static Column integers(String name, int... values) {
        return integers(name, values, null);
    }

    public static Column integers(String name, int[] values, boolean[] missing) {
        return new Column(name, values.clone(), missing, 2, values.length);
    }

    /** Decimal Java int64 extension; unlike int32, there is no reserved NA sentinel. */
    public static Column longs(String name, long... values) {
        return longs(name, values, null);
    }

    public static Column longs(String name, long[] values, boolean[] missing) {
        return new Column(name, values.clone(), missing, 3, values.length);
    }

    public static Column booleans(String name, boolean... values) {
        return booleans(name, values, null);
    }

    public static Column booleans(String name, boolean[] values, boolean[] missing) {
        return new Column(name, values.clone(), missing, 4, values.length);
    }

    public static void write(Path path, Column... columns) throws IOException {
        write(path, 0, columns);
    }

    public static void write(Path path, int scipen, Column... columns) throws IOException {
        validate(columns);
        try (OutputStream out = Files.newOutputStream(path)) {
            write(out, scipen, columns);
        }
    }

    /** Flushes, but does not close, the caller's stream. */
    public static void write(OutputStream out, Column... columns) throws IOException {
        write(out, 0, columns);
    }

    public static void write(OutputStream out, int scipen, Column... columns) throws IOException {
        int rows = validate(columns);
        BufferedWriter writer = new BufferedWriter(new OutputStreamWriter(out, StandardCharsets.UTF_8));
        for (int j = 0; j < columns.length; j++) {
            if (j != 0) writer.write('\t');
            writer.write(columns[j].name);
        }
        writer.write('\n');
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < columns.length; j++) {
                if (j != 0) writer.write('\t');
                writer.write(cell(columns[j], i, scipen));
            }
            writer.write('\n');
        }
        writer.flush();
    }

    /** The write.table scalar path: 15 digits, scipen=0, NaN/NA both "NA". */
    public static String formatValue(double value) {
        return formatValue(value, 0);
    }

    public static String formatValue(double value, int scipen) {
        if (Double.isNaN(value)) return "NA";
        return encode(value, formatReal(new double[]{value}, WRITE_DIGITS, scipen));
    }

    /** Per-cell write.table formatting, not common-width format(). */
    public static String[] formatColumn(double[] values) {
        return formatColumn(values, null, 0);
    }

    public static String[] formatColumn(double[] values, boolean[] missing, int scipen) {
        checkMask(missing, values.length);
        String[] result = new String[values.length];
        for (int i = 0; i < values.length; i++) {
            result[i] = missing != null && missing[i] ? "NA" : formatValue(values[i], scipen);
        }
        return result;
    }

    /** Generic common vector format, translated from formatReal(nsmall=0). */
    public static FormatInfo formatReal(double[] values, int digits, int scipen) {
        if (digits < 1 || digits > 22) throw new IllegalArgumentException("digits must be 1..22");
        int neg = 0;
        int minLeft = Integer.MAX_VALUE;
        int maxLeft = Integer.MIN_VALUE;
        int right = Integer.MIN_VALUE;
        int signedLeft = Integer.MIN_VALUE;
        int maxSignificant = Integer.MIN_VALUE;
        int specialWidth = 0;
        for (double value : values) {
            if (!Double.isFinite(value)) {
                specialWidth = Math.max(specialWidth, Double.isNaN(value)
                        ? (isRNa(value) ? 2 : 3) : (value < 0 ? 4 : 3));
                continue;
            }
            Scientific s = scientific(value, digits);
            int left = s.power + 1 - (s.roundingWidens ? 1 : 0);
            int sign = value < 0 ? 1 : 0;
            neg |= sign;
            right = Math.max(right, s.significant - left);
            maxLeft = Math.max(maxLeft, left);
            minLeft = Math.min(minLeft, left);
            signedLeft = Math.max(signedLeft, sign + Math.max(1, left));
            maxSignificant = Math.max(maxSignificant, s.significant);
        }
        if (maxSignificant == Integer.MIN_VALUE) return new FormatInfo(specialWidth, 0, 0);
        if (maxLeft < 0) signedLeft = 1 + neg;
        right = Math.max(0, right);
        int fixedWidth = signedLeft + right + (right == 0 ? 0 : 1);
        int expDigits = maxLeft > 100 || minLeft <= -99 ? 3 : 2;
        int decimals = maxSignificant - 1;
        int width = neg + (decimals > 0 ? 1 : 0) + decimals + 3 + expDigits;
        if (fixedWidth <= (long) width + scipen) {
            width = fixedWidth;
            decimals = right;
            expDigits = 0;
        }
        return new FormatInfo(Math.max(width, specialWidth), decimals, expDigits);
    }

    /** Common-width format()/axis-label path; unlike write.table it preserves NaN. */
    public static String[] formatVector(double[] values, int digits, int scipen) {
        FormatInfo info = formatReal(values, digits, scipen);
        String[] result = new String[values.length];
        for (int i = 0; i < values.length; i++) result[i] = encode(values[i], info);
        return result;
    }

    private static Scientific scientific(double value, int digits) {
        double r = Math.abs(value);
        if (r == 0) return new Scientific(0, 1, false);
        if (digits >= 16) {
            BigDecimal rounded = new BigDecimal(r).round(new MathContext(digits, EVEN));
            int power = rounded.precision() - rounded.scale() - 1;
            return new Scientific(power, rounded.stripTrailingZeros().precision(), false);
        }
        int kp = (int) StrictMath.floor(StrictMath.log10(r)) - digits + 1;
        Binary80 scaled = Binary80.of(r);
        if (Math.abs(kp) <= 27) {
            if (kp > 0) scaled = scaled.divide(tablePower(kp));
            else if (kp < 0) scaled = scaled.multiply(tablePower(-kp));
        } else {
            scaled = scaled.divide(POWERS[kp + 338]);
        }
        if (scaled.compareTo(tablePower(digits - 1)) < 0) {
            scaled = scaled.multiply(tablePower(1));
            kp--;
        }
        long alpha = scaled.nearestInteger().longValueExact();
        int significant = digits;
        for (int j = 1; j <= digits && alpha % 10 == 0; j++) {
            alpha /= 10;
            significant--;
        }
        if (significant == 0) {
            significant = 1;
            kp++;
        }
        int power = kp + digits - 1;
        int cut = Math.max(0, Math.min(27, digits - power));
        double fuzz = 0.5 / tablePower(cut).toDouble();
        boolean widens = power > 0 && power <= 27
                && Binary80.of(r).compareTo(tablePower(power).subtract(Binary80.of(fuzz))) < 0;
        return new Scientific(power, significant, widens);
    }

    private static String encode(double value, FormatInfo info) {
        String result;
        if (Double.isNaN(value)) result = isRNa(value) ? "NA" : "NaN";
        else if (Double.isInfinite(value)) result = value < 0 ? "-Inf" : "Inf";
        else {
            // EncodeReal0 explicitly discards the sign of negative zero.
            BigDecimal exact = new BigDecimal(value == 0.0 ? 0.0 : value);
            if (info.exponentDigits == 0) {
                result = exact.setScale(info.decimals, EVEN).toPlainString();
            } else {
                BigDecimal rounded = exact.round(new MathContext(info.decimals + 1, EVEN));
                int exp = rounded.signum() == 0 ? 0 : rounded.precision() - rounded.scale() - 1;
                String mantissa = rounded.movePointLeft(exp).setScale(info.decimals, EVEN).toPlainString();
                int abs = Math.abs(exp);
                result = mantissa + "e" + (exp < 0 ? "-" : "+") + (abs < 10 ? "0" : "") + abs;
            }
        }
        if (result.length() >= info.width) return result;
        StringBuilder padded = new StringBuilder(info.width);
        for (int i = result.length(); i < info.width; i++) padded.append(' ');
        return padded.append(result).toString();
    }

    private static boolean isRNa(double value) {
        return Double.isNaN(value) && (int) Double.doubleToRawLongBits(value) == 1954;
    }

    private static String cell(Column c, int i, int scipen) {
        if (c.missing != null && c.missing[i]) return "NA";
        switch (c.kind) {
            case 0:
                String s = ((String[]) c.values)[i];
                return s == null ? "NA" : s;
            case 1: return formatValue(((double[]) c.values)[i], scipen);
            case 2:
                int v = ((int[]) c.values)[i];
                return v == Integer.MIN_VALUE ? "NA" : Integer.toString(v);
            case 3: return Long.toString(((long[]) c.values)[i]);
            case 4: return ((boolean[]) c.values)[i] ? "TRUE" : "FALSE";
            default: throw new AssertionError("Unknown column kind");
        }
    }

    private static int validate(Column[] columns) {
        Objects.requireNonNull(columns, "columns");
        int rows = columns.length == 0 ? 0 : Objects.requireNonNull(columns[0], "column").size;
        for (Column column : columns) {
            if (Objects.requireNonNull(column, "column").size != rows) {
                throw new IllegalArgumentException("Column lengths differ");
            }
        }
        return rows;
    }

    private static void checkMask(boolean[] missing, int size) {
        if (missing != null && missing.length != size) {
            throw new IllegalArgumentException("NA mask length differs from column");
        }
    }

    private static boolean[] mask(boolean[] missing, int size) {
        checkMask(missing, size);
        return missing == null ? null : missing.clone();
    }

    private static String text(String value) {
        for (int i = 0; i < value.length(); i++) {
            char c = value.charAt(i);
            if (c == 0) throw new IllegalArgumentException("R strings cannot contain NUL");
            if (Character.isHighSurrogate(c)) {
                if (++i >= value.length() || !Character.isLowSurrogate(value.charAt(i))) {
                    throw new IllegalArgumentException("Malformed UTF-16");
                }
            } else if (Character.isLowSurrogate(c)) throw new IllegalArgumentException("Malformed UTF-16");
        }
        return value;
    }

    private static final class Scientific {
        final int power;
        final int significant;
        final boolean roundingWidens;
        Scientific(int power, int significant, boolean roundingWidens) {
            this.power = power;
            this.significant = significant;
            this.roundingWidens = roundingWidens;
        }
    }

    private static Binary80 tablePower(int k) {
        return TABLE[k];
    }

    private static Binary80[] makeTable() {
        Binary80[] table = new Binary80[28];
        // R declares a long-double table, but its constants have no L suffix.
        // They are first rounded to binary64, then promoted. In particular,
        // 1e23..1e27 are NOT the correctly rounded binary80 powers of ten.
        for (int k = 0; k <= 27; k++) table[k] = Binary80.of(new BigDecimal(TEN.pow(k)).doubleValue());
        return table;
    }

    private static Binary80[] makePowers() {
        Binary80[] powers = new Binary80[647];
        for (int k = -338; k <= 308; k++) {
            powers[k + 338] = k < 0 ? Binary80.round(BigInteger.ONE, TEN.pow(-k), 0)
                    : Binary80.round(TEN.pow(k), BigInteger.ONE, 0);
        }
        // glibc 2.35 x86-64 powl(10,k), audited against exact rational rounding.
        // |kp| <= 27 uses R's binary64-literal tbl[], not powl, so corrections
        // to negative small powers are unnecessary. Every listed delta is one ulp.
        int[] down = {-306, -285, -275, -271, -253, -250, -249, -223, -196, -194,
                -185, -173, -107, -63, 70, 95, 131, 141, 185, 192, 200, 251, 259, 262, 294};
        int[] up = {-310, -291, -282, -258, -246, -235, -225, -212, -187, -181,
                -137, -100, -79, -61, -37, 43, 73, 104, 136, 143, 152, 158, 164,
                176, 216, 222, 247, 255, 257, 275, 282};
        for (int k : down) powers[k + 338] = powers[k + 338].ulp(-1);
        for (int k : up) powers[k + 338] = powers[k + 338].ulp(1);
        return powers;
    }

    /** Positive finite binary80 operations; all callers stay far from its exponent limits. */
    private static final class Binary80 implements Comparable<Binary80> {
        final BigInteger significand;
        final int exponent;
        Binary80(BigInteger significand, int exponent) {
            this.significand = significand;
            this.exponent = exponent;
        }
        static Binary80 of(double value) {
            long bits = Double.doubleToRawLongBits(value);
            int e = (int) ((bits >>> 52) & 2047);
            long sig = bits & 0xfffffffffffffL;
            if (e != 0) sig |= 1L << 52;
            return round(BigInteger.valueOf(sig), BigInteger.ONE, e == 0 ? -1074 : e - 1075);
        }
        static Binary80 round(BigInteger numerator, BigInteger denominator, int shift) {
            if (numerator.signum() == 0) return new Binary80(BigInteger.ZERO, 0);
            int e = numerator.bitLength() - denominator.bitLength();
            if (compare(numerator, denominator, e) < 0) e--;
            int unit = e - 63;
            BigInteger n = unit < 0 ? numerator.shiftLeft(-unit) : numerator;
            BigInteger d = unit > 0 ? denominator.shiftLeft(unit) : denominator;
            BigInteger sig = nearest(n, d);
            if (sig.bitLength() > 64) { sig = sig.shiftRight(1); unit++; }
            return new Binary80(sig, unit + shift);
        }
        private static int compare(BigInteger n, BigInteger d, int e) {
            return e < 0 ? n.shiftLeft(-e).compareTo(d) : n.compareTo(d.shiftLeft(e));
        }
        private static BigInteger nearest(BigInteger n, BigInteger d) {
            BigInteger[] qr = n.divideAndRemainder(d);
            int cmp = qr[1].shiftLeft(1).compareTo(d);
            return cmp > 0 || (cmp == 0 && qr[0].testBit(0)) ? qr[0].add(BigInteger.ONE) : qr[0];
        }
        Binary80 multiply(Binary80 other) {
            return round(significand.multiply(other.significand), BigInteger.ONE, exponent + other.exponent);
        }
        Binary80 divide(Binary80 other) {
            return round(significand, other.significand, exponent - other.exponent);
        }
        Binary80 subtract(Binary80 other) {
            int e = Math.min(exponent, other.exponent);
            BigInteger diff = significand.shiftLeft(exponent - e)
                    .subtract(other.significand.shiftLeft(other.exponent - e));
            return round(diff, BigInteger.ONE, e);
        }
        Binary80 ulp(int delta) {
            return new Binary80(significand.add(BigInteger.valueOf(delta)), exponent);
        }
        BigInteger nearestInteger() {
            return exponent >= 0 ? significand.shiftLeft(exponent)
                    : nearest(significand, BigInteger.ONE.shiftLeft(-exponent));
        }
        double toDouble() {
            return Math.scalb(significand.doubleValue(), exponent);
        }
        @Override public int compareTo(Binary80 other) {
            int e = Math.min(exponent, other.exponent);
            return significand.shiftLeft(exponent - e).compareTo(other.significand.shiftLeft(other.exponent - e));
        }
    }
}
