import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.deseq2.math.RCooksCutoff;

/** Raw-bit oracle for the production two-coefficient Cook's cutoff only. */
public final class CooksCutoffCheck {
    public static void main(String[] args) throws IOException {
        if (args.length != 1) throw new IllegalArgumentException("Expected fresh R file");
        int differences = 0;
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of(args[0]))))) {
            if (in.readInt() != 0x43463031 || in.readInt() != 400002) throw new IOException("Bad cutoff header");
            for (int i = 1; i <= 400002; i++) {
                int df = i == 400002 ? Integer.MAX_VALUE : i;
                long expected = in.readLong();
                double value = RCooksCutoff.twoGroup(df);
                if (expected != Double.doubleToRawLongBits(value)) {
                    if (++differences <= 20) System.err.printf("d=%d R=%a Java=%a%n", df,
                            Double.longBitsToDouble(expected), value);
                }
            }
            if (in.read() != -1) throw new IOException("Trailing cutoff data");
        }
        System.out.println("COOK_CUTOFF_BITS checked=400002 differences=" + differences);
        if (differences > 0) throw new AssertionError("Cook cutoff mismatch count=" + differences);
    }
}
