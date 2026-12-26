package org.deseq2.analysis;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;

/**
 * Writes CSV files matching R's write.csv(formatC(x, format="g", digits=17))
 * byte format:
 * <ul>
 * <li>Each numeric column: C's %.17g equivalent (17 significant digits,
 *     trailing zeros stripped, scientific notation when exp &lt; -4 or
 *     exp &gt;= 17).</li>
 * <li>Each formatted numeric element has a minimum width of 18 (digits+1),
 *     independently of its neighbours. Text and logical columns are not padded.</li>
 * <li>LF-only line endings (R write.csv on Linux).</li>
 * <li>UTF-8 without BOM.</li>
 * </ul>
 */
public final class RCompatWriter {

    private RCompatWriter() {}

    /** main: gen_reference.R; quoted: gen_reference_apple.R's write.csv defaults. */
    public static boolean quotedReferenceProfile() {
        String profile = System.getProperty("deseq2.csv.profile", "main");
        if (profile.equals("quoted")) return true;
        if (profile.equals("main")) return false;
        throw new IllegalArgumentException("Unknown CSV profile: " + profile);
    }

    /** The main reference uses `%in% TRUE`; the quoted reference keeps logical NA. */
    public static String formatDispersionOutlier(boolean outlier, boolean missing) {
        if (missing) return quotedReferenceProfile() ? "" : "FALSE";
        return outlier ? "TRUE" : "FALSE";
    }

    /**
     * Formats a double the way R's formatC(x, format="g", digits=17) does
     * (C printf("%.17g") semantics). Returns "NA" for R's NA (any NaN whose
     * low word is 1954) and "NaN"
     * for any other NaN.
     */
    public static String formatG17(double x) {
        // formatC(format="g", digits=17) defaults to width=digits+1,
        // independently for every element, not the longest value in a column.
        String value = rawG17(x);
        StringBuilder padded = new StringBuilder(Math.max(18, value.length()));
        for (int i = value.length(); i < 18; i++) padded.append(' ');
        return padded.append(value).toString();
    }

    private static String rawG17(double x) {
        if (Double.isNaN(x)) {
            // R's formatC prints NA for R's NA (any NaN whose low word is 1954,
            // R_IsNA) and NaN for every other NaN
            return org.deseq2.math.RDpq.isNA(x) ? "NA" : "NaN";
        }
        if (x == Double.POSITIVE_INFINITY) {
            return "Inf";
        }
        if (x == Double.NEGATIVE_INFINITY) {
            return "-Inf";
        }
        if (x == 0.0) {
            return Double.doubleToRawLongBits(x) < 0 ? "-0" : "0";
        }
        // Java's %g with precision 17: uses the shortest-round-trip for
        // precision >= 17 in some JDK versions, which does NOT match C's
        // exact %.17g rounding. Use BigDecimal for correctness.
        java.math.BigDecimal bd = new java.math.BigDecimal(x);
        java.math.BigDecimal rounded = bd.round(new java.math.MathContext(17,
                java.math.RoundingMode.HALF_EVEN));
        // Strip trailing zeros from the unscaled value
        java.math.BigDecimal stripped = rounded.stripTrailingZeros();
        String s;
        // Determine if we need scientific notation
        // C %g: exp < -4 or exp >= precision(17)
        int exp = stripped.precision() - stripped.scale() - 1; // decimal exponent
        if (stripped.signum() == 0) {
            exp = 0;
        }
        if (exp < -4 || exp >= 17) {
            // Scientific notation: use %e format with 16 digits after decimal
            s = sciNotation(stripped, 16);
        } else {
            // Fixed notation
            s = stripped.toPlainString();
            // strip trailing zeros after the decimal point (but keep "0")
            if (s.contains(".")) {
                int end = s.length();
                while (end > 0 && s.charAt(end - 1) == '0') {
                    end--;
                }
                if (end > 0 && s.charAt(end - 1) == '.') {
                    end--;  // remove trailing '.'
                }
                s = s.substring(0, end);
            }
        }
        return s;
    }

    /** Formats a BigDecimal in C %e style: d.dddddde±XX (16 after decimal). */
    private static String sciNotation(java.math.BigDecimal v, int fracDigits) {
        // Get the scientific string from BigDecimal
        String raw = v.toString();
        int eIdx = raw.indexOf('E');
        if (eIdx < 0) {
            // convert to scientific manually
            java.math.BigDecimal scaled = v;
            int exp10 = 0;
            if (v.signum() != 0) {
                // normalize to d.dddd form
                int precision = v.precision();
                int scale = v.scale();
                exp10 = precision - scale - 1;
                scaled = v.movePointLeft(exp10);
            }
            String mant = scaled.toPlainString();
            if (mant.contains(".")) {
                // pad/truncate to fracDigits
                int dot = mant.indexOf('.');
                int curFrac = mant.length() - dot - 1;
                if (curFrac < fracDigits) {
                    StringBuilder sb = new StringBuilder(mant);
                    for (int i = curFrac; i < fracDigits; i++) sb.append('0');
                    mant = sb.toString();
                } else if (curFrac > fracDigits) {
                    mant = mant.substring(0, dot + 1 + fracDigits);
                }
            } else {
                StringBuilder sb = new StringBuilder(mant).append('.');
                for (int i = 0; i < fracDigits; i++) sb.append('0');
                mant = sb.toString();
            }
            // strip trailing zeros in the fractional part
            if (mant.contains(".")) {
                int end = mant.length();
                while (end > 0 && mant.charAt(end - 1) == '0') end--;
                if (end > 0 && mant.charAt(end - 1) == '.') end--;
                mant = mant.substring(0, end);
            }
            String sign = exp10 < 0 ? "-" : "+";
            int absExp = Math.abs(exp10);
            return mant + "e" + sign + (absExp < 10 ? "0" : "") + absExp;
        }
        // BigDecimal already uses E notation
        String mant = raw.substring(0, eIdx);
        String expStr = raw.substring(eIdx + 1);
        // pad mantissa to fracDigits
        if (mant.contains(".")) {
            int dot = mant.indexOf('.');
            int curFrac = mant.length() - dot - 1;
            if (curFrac < fracDigits) {
                StringBuilder sb = new StringBuilder(mant);
                for (int i = curFrac; i < fracDigits; i++) sb.append('0');
                mant = sb.toString();
            } else if (curFrac > fracDigits) {
                mant = mant.substring(0, dot + 1 + fracDigits);
            }
        }
        // strip trailing zeros
        if (mant.contains(".")) {
            int end = mant.length();
            while (end > 0 && mant.charAt(end - 1) == '0') end--;
            if (end > 0 && mant.charAt(end - 1) == '.') end--;
            mant = mant.substring(0, end);
        }
        boolean negExp = expStr.startsWith("-");
        int absExp = Integer.parseInt(expStr.replaceFirst("^-", ""));
        return mant + "e" + (negExp ? "-" : "+")
                + (absExp < 10 ? "0" : "") + absExp;
    }

    /**
     * Writes a CSV file with R write.csv byte format.
     *
     * @param path output file path
     * @param header comma-separated column names (no trailing newline)
     * @param rows each row is a String[] of already-formatted cell values
     *             (use formatG17 for numeric columns)
     */
    public static void writeCsv(String path, String header, List<String[]> rows)
            throws IOException {
        writeCsv(path, header, rows, quotedReferenceProfile());
    }

    /** R write.csv for a data.frame of character columns (including formatC results). */
    public static void writeCsv(String path, String header, List<String[]> rows, boolean quote)
            throws IOException {
        String[] columnNames = header.split(",", -1);
        int nCols = columnNames.length;
        for (String[] row : rows) {
            if (row.length != nCols) throw new IllegalArgumentException("CSV row width differs from header");
            for (String cell : row) {
                if (cell == null) throw new IllegalArgumentException("Null CSV cell");
                if (!quote && (cell.indexOf(',') >= 0 || cell.indexOf('\n') >= 0 || cell.indexOf('\r') >= 0)) {
                    throw new IllegalArgumentException("quote=FALSE cannot encode a delimiter in a cell");
                }
            }
        }
        // Numeric cells already carry formatC's per-element padding. Never
        // repad a whole column or change gene/sample/logical text fields.
        Path p = Paths.get(path);
        try (BufferedWriter bw = Files.newBufferedWriter(p, StandardCharsets.UTF_8)) {
            String[] names = header.split(",", -1);
            for (int c = 0; c < names.length; c++) {
                if (c > 0) bw.write(',');
                bw.write(quote ? quoted(names[c]) : names[c]);
            }
            bw.write('\n');
            for (String[] row : rows) {
                StringBuilder sb = new StringBuilder();
                for (int c = 0; c < row.length; c++) {
                    if (c > 0) {
                        sb.append(',');
                    }
                    boolean logicalColumn = columnNames[c].equals("dispOutlier");
                    sb.append(quote && !logicalColumn ? quoted(row[c]) : row[c]);
                }
                bw.write(sb.toString());
                bw.write('\n');
            }
        }
    }

    private static String quoted(String value) {
        return "\"" + value.replace("\"", "\"\"") + "\"";
    }

    /**
     * Optional numeric exports are not padded formatC character columns; like
     * R's format they print NA for R's NA and NaN for every other NaN.
     */
    public static String numericCell(double value) {
        return rawG17(value);
    }

    public static String textCell(String value) {
        return value.indexOf(',') >= 0 || value.indexOf('"') >= 0 || value.indexOf('\n') >= 0
                || value.indexOf('\r') >= 0 ? quoted(value) : value;
    }

    /** UTF-8, LF and locale-independent numeric tokens; failures propagate to the caller. */
    public static void writeMatrix(String path, List<String> genes, List<String> samples, double[][] values)
            throws IOException {
        if (values.length != genes.size()) throw new IllegalArgumentException("Matrix gene count mismatch");
        try (BufferedWriter out = Files.newBufferedWriter(Paths.get(path), StandardCharsets.UTF_8)) {
            out.write("gene");
            for (String sample : samples) out.write(',' + textCell(sample));
            out.write('\n');
            for (int i = 0; i < values.length; i++) {
                if (values[i].length != samples.size()) throw new IllegalArgumentException("Matrix sample count mismatch");
                out.write(textCell(genes.get(i)));
                for (double v : values[i]) out.write(',' + numericCell(v));
                out.write('\n');
            }
        }
    }

    /**
     * Convenience: formats a double column and builds the padded rows.
     */
    public static String[] fmtRow(String gene, double... vals) {
        String[] row = new String[1 + vals.length];
        row[0] = gene;
        for (int i = 0; i < vals.length; i++) {
            row[1 + i] = formatG17(vals[i]);
        }
        return row;
    }
}
