import org.deseq2.math.RStudentT;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

/** Independent R 4.1.2 pt() oracle, including signed zero and both R missing categories. */
public final class StudentTBitsCheck {
    public static void main(String[] args) throws IOException {
        if (args.length != 1) throw new IllegalArgumentException("Expected student-t.bits");
        int errors = 0;
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of(args[0]))))) {
            for (int i = 0; i < 91512; i++) {
                double x = in.readDouble(), df = in.readDouble();
                for (int flags = 0; flags < 4; flags++) {
                    long expected = in.readLong();
                    long got = Double.doubleToRawLongBits(RStudentT.pt(x, df, flags < 2, (flags & 1) == 1));
                    if (got != expected && ++errors <= 10) {
                        System.out.printf("MISMATCH pt x=%a df=%a flags=%d R=%016x Java=%016x%n", x, df, flags, expected, got);
                    }
                }
            }
            if (in.read() != -1) throw new IOException("Trailing Student t data");
        }
        System.out.println("PT checked=366048 differences=" + errors);
        if (errors != 0) throw new AssertionError("Student t differences=" + errors);
    }
}
