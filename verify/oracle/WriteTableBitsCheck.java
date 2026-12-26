import org.deseq2.analysis.RWriteTable;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.CharacterCodingException;
import java.nio.charset.CodingErrorAction;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.Arrays;

/** Complete-byte oracle comparison. No tolerances, trimming, or newline normalization. */
public final class WriteTableBitsCheck {
    private static final int MAGIC = 0x52575431;
    private static final int END = 0x31454e44;

    public static void main(String[] args) throws Exception {
        if (args.length != 1) throw new IllegalArgumentException("Expected oracle binary path");
        byte[] file = Files.readAllBytes(Paths.get(args[0]));
        Reader in = new Reader(file);
        require(in.integer() == MAGIC && in.integer() == 1, "Bad oracle magic/version");
        int count = in.count("cases", 1000000);
        require(count > 0, "Zero oracle cases");
        long cells = 0;
        long bytes = 0;
        int tables = 0;
        int vectors = 0;
        int mismatches = 0;
        for (int index = 0; index < count; index++) {
            String id = in.text();
            int mode = in.integer();
            int digits = in.integer();
            int scipen = in.integer();
            int rows = in.count("rows", 1000000);
            int cols = in.count("columns", 10000);
            require(mode == 0 || mode == 1, "Unknown mode");
            require(digits >= 1 && digits <= 22, "Invalid digits");
            int width = in.integer();
            int decimals = in.integer();
            int exponent = in.integer();
            RWriteTable.Column[] columns = new RWriteTable.Column[cols];
            double[] vector = null;
            for (int c = 0; c < cols; c++) {
                String name = in.text();
                int kind = in.integer();
                boolean[] missing = new boolean[rows];
                for (int i = 0; i < rows; i++) {
                    int mask = in.octet();
                    require(mask <= 1, "Invalid NA mask");
                    missing[i] = mask != 0;
                }
                if (kind == 0) {
                    String[] x = new String[rows];
                    for (int i = 0; i < rows; i++) {
                        String value = in.text();
                        x[i] = missing[i] ? null : value;
                    }
                    columns[c] = RWriteTable.strings(name, x);
                } else if (kind == 1) {
                    double[] x = new double[rows];
                    for (int i = 0; i < rows; i++) x[i] = in.real();
                    columns[c] = RWriteTable.doubles(name, x, missing);
                    if (mode == 1) {
                        vector = x;
                        for (int i = 0; i < rows; i++) {
                            if (missing[i]) {
                                require(Double.isNaN(x[i]) && (int) Double.doubleToRawLongBits(x[i]) == 1954,
                                        "NA mask disagrees with R NA payload");
                            }
                        }
                    }
                } else if (kind == 2) {
                    int[] x = new int[rows];
                    for (int i = 0; i < rows; i++) x[i] = in.integer();
                    columns[c] = RWriteTable.integers(name, x, missing);
                } else if (kind == 3) {
                    long[] x = new long[rows];
                    for (int i = 0; i < rows; i++) x[i] = in.longInteger();
                    columns[c] = RWriteTable.longs(name, x, missing);
                } else if (kind == 4) {
                    boolean[] x = new boolean[rows];
                    for (int i = 0; i < rows; i++) {
                        int value = in.integer();
                        require(value == 0 || value == 1, "Invalid logical value");
                        x[i] = value == 1;
                    }
                    columns[c] = RWriteTable.booleans(name, x, missing);
                } else throw new IOException("Unknown column type " + kind);
            }
            int length = in.count("expected byte length", in.remaining());
            byte[] expected = in.bytes(length);
            byte[] actual;
            boolean infoMismatch = false;
            if (mode == 0) {
                require(digits == 15 && width == -1 && decimals == -1 && exponent == -1,
                        "Invalid write.table record parameters");
                ByteArrayOutputStream out = new ByteArrayOutputStream();
                RWriteTable.write(out, scipen, columns);
                actual = out.toByteArray();
                tables++;
            } else {
                require(cols == 1 && vector != null, "Invalid generic format record");
                RWriteTable.FormatInfo info = RWriteTable.formatReal(vector, digits, scipen);
                int gotExponent = info.exponentDigits == 0 ? 0 : info.exponentDigits - 1;
                infoMismatch = info.width != width || info.decimals != decimals || gotExponent != exponent;
                String[] formatted = RWriteTable.formatVector(vector, digits, scipen);
                StringBuilder result = new StringBuilder();
                for (String value : formatted) result.append(value).append('\n');
                actual = result.toString().getBytes(StandardCharsets.UTF_8);
                if (infoMismatch && mismatches < 20) {
                    System.out.printf("FORMAT_INFO case=%s digits=%d scipen=%d expected=%d,%d,%d actual=%d,%d,%d%n",
                            id, digits, scipen, width, decimals, exponent,
                            info.width, info.decimals, gotExponent);
                }
                vectors++;
            }
            cells += (long) rows * cols;
            bytes += length;
            if (infoMismatch || !Arrays.equals(expected, actual)) {
                if (mismatches++ < 20) difference(id, expected, actual);
            }
        }
        require(in.integer() == END, "Missing oracle footer");
        require(in.remaining() == 0, "Trailing oracle bytes");
        System.out.printf("WRITE_TABLE_BYTES cases=%d tables=%d format_vectors=%d cells=%d expected_bytes=%d mismatches=%d%n",
                count, tables, vectors, cells, bytes, mismatches);
        if (mismatches != 0) throw new AssertionError("write.table oracle mismatches: " + mismatches);
        System.out.println("WRITE_TABLE_PASS complete output bytes identical");
    }

    private static void difference(String id, byte[] expected, byte[] actual) {
        int offset = 0;
        while (offset < expected.length && offset < actual.length && expected[offset] == actual[offset]) offset++;
        System.out.printf("MISMATCH case=%s first_byte=%d expected_length=%d actual_length=%d expected=%s actual=%s%n",
                id, offset, expected.length, actual.length, at(expected, offset), at(actual, offset));
        System.out.println(" expected_context=" + context(expected, offset));
        System.out.println(" actual_context=" + context(actual, offset));
    }

    private static String at(byte[] data, int offset) {
        return offset == data.length ? "EOF" : String.format("0x%02x", data[offset] & 255);
    }

    private static String context(byte[] data, int offset) {
        String value = new String(data, Math.max(0, offset - 50),
                Math.max(0, Math.min(data.length, offset + 70) - Math.max(0, offset - 50)), StandardCharsets.UTF_8);
        return value.replace("\\", "\\\\").replace("\r", "\\r").replace("\n", "\\n").replace("\t", "\\t");
    }

    private static void require(boolean condition, String message) throws IOException {
        if (!condition) throw new IOException(message);
    }

    private static final class Reader {
        final ByteBuffer buffer;
        Reader(byte[] data) { buffer = ByteBuffer.wrap(data).order(ByteOrder.LITTLE_ENDIAN); }
        int remaining() { return buffer.remaining(); }
        void need(int n) throws IOException { require(n >= 0 && remaining() >= n, "Truncated oracle"); }
        int integer() throws IOException { need(4); return buffer.getInt(); }
        long longInteger() throws IOException { need(8); return buffer.getLong(); }
        double real() throws IOException { return Double.longBitsToDouble(longInteger()); }
        int octet() throws IOException { need(1); return buffer.get() & 255; }
        int count(String what, int limit) throws IOException {
            int n = integer();
            require(n >= 0 && n <= limit, "Invalid " + what + ": " + n);
            return n;
        }
        byte[] bytes(int n) throws IOException { need(n); byte[] b = new byte[n]; buffer.get(b); return b; }
        String text() throws IOException {
            byte[] b = bytes(count("UTF-8 length", remaining()));
            try {
                return StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT)
                        .onUnmappableCharacter(CodingErrorAction.REPORT).decode(ByteBuffer.wrap(b)).toString();
            } catch (CharacterCodingException e) { throw new IOException("Invalid oracle UTF-8", e); }
        }
    }
}
