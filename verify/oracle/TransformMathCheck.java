import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.deseq2.math.GlibcHyperbolic;
import org.deseq2.math.GlibcLog2;

/** Strict TM01 comparison: even a change to an NA/NaN quiet bit is a failure. */
public final class TransformMathCheck {
    private static final int ROWS = 1_000_000;
    private static final String[] NAMES = {"log2", "asinh", "sinh"};

    public static void main(String[] args) throws IOException {
        if (args.length != 1) throw new IllegalArgumentException("Expected one R reference");
        int checked = 0, differences = 0, nanPayloads = 0;
        try (DataInputStream input = new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of(args[0]))))) {
            if (input.readInt() != 0x544d3031 || input.readInt() != ROWS) throw new IOException("Invalid TM01 header");
            for (int i = 0; i < ROWS; i++) {
                long bits = input.readLong();
                double x = Double.longBitsToDouble(bits);
                double[] values = {GlibcLog2.log2(x), GlibcHyperbolic.asinh(x), GlibcHyperbolic.sinh(x)};
                for (int j = 0; j < values.length; j++) {
                    long expected = input.readLong();
                    long actual = Double.doubleToRawLongBits(values[j]);
                    checked++;
                    if (expected == actual) continue;
                    differences++;
                    if (Double.isNaN(values[j]) && Double.isNaN(Double.longBitsToDouble(expected))) nanPayloads++;
                    if (differences <= 10) {
                        System.err.printf("TM01 mismatch row=%d %s x=%016x R=%016x Java=%016x%n",
                                i, NAMES[j], bits, expected, actual);
                    }
                }
            }
            if (input.read() != -1) throw new IOException("Trailing TM01 data");
        } catch (EOFException e) {
            throw new IOException("Truncated TM01 data after " + checked + " results", e);
        }
        System.out.println("TRANSFORM MATH checked=" + checked + " differences=" + differences + " nanPayloads=" + nanPayloads);
        if (differences != 0) throw new AssertionError("Transform math mismatches=" + differences);
    }
}
