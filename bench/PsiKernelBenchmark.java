import org.deseq2.math.RSpecial;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;

/** B3 JVM kernel diagnostic, not a Java/R performance comparison. */
public final class PsiKernelBenchmark {
    private static final int N = 199997;
    private static volatile long consumed;

    public static void main(String[] args) throws Exception {
        if (args.length != 2 || !Files.isSameFile(Path.of(args[0]),
                Path.of(RSpecial.class.getProtectionDomain().getCodeSource().getLocation().toURI()))) {
            throw new IOException("Expected candidate JAR and R input stream");
        }
        double[] x = new double[N];
        long[] ref = new long[2*N], words = new long[2*N];
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of(args[1]))))) {
            for (int i = 0; i < N; i++) {
                x[i] = in.readDouble();
                if (x[i] != 2 + i * 0.5) throw new IOException("Unexpected df/2 row: " + i);
                ref[2*i] = in.readLong();
                ref[2*i+1] = in.readLong();
            }
            if (in.read() != -1) throw new IOException("Trailing R data");
        }
        for (int iteration = 0; iteration < 25; iteration++) {
            int offset = (iteration * 1543) % N;
            long start = System.nanoTime();
            for (int i = 0; i < N; i++) {
                int row = offset + i;
                if (row >= N) row -= N;
                double value = x[row];
                words[2*row] = Double.doubleToRawLongBits(RSpecial.digamma(value));
                words[2*row+1] = Double.doubleToRawLongBits(RSpecial.trigamma(value));
            }
            long elapsed = System.nanoTime() - start;
            // Consume every result after the timed loop, including warmup runs.
            long token = 0;
            for (int k = 0; k < ref.length; k++) {
                if (ref[k] != words[k]) throw new AssertionError("R bit difference at " + k);
                token = Long.rotateLeft(token, 7) ^ words[k];
            }
            consumed = token;
            System.out.printf(Locale.ROOT, "%d\t%d\t%d\t%016x%n", iteration, elapsed, ref.length, consumed);
        }
    }
}
