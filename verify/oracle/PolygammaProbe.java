import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.CyclicBarrier;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import org.deseq2.math.RSpecial;

/** Observe only public APIs of the supplied JAR. All values retain raw NaN and zero bits. */
public final class PolygammaProbe {
    private static final int N = 400274;
    private static final int WORKERS = 4;

    private static long dig(double x) {
        return Double.doubleToRawLongBits(RSpecial.digamma(x));
    }

    private static long tri(double x) {
        return Double.doubleToRawLongBits(RSpecial.trigamma(x));
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 3) throw new IllegalArgumentException("expected JAR INPUT OUTPUT");
        Path actual = Path.of(RSpecial.class.getProtectionDomain().getCodeSource().getLocation().toURI());
        if (!Files.isSameFile(actual, Path.of(args[0]))) throw new AssertionError("unexpected JAR: " + actual);
        Path input = Path.of(args[1]);
        if (Files.size(input) != 8L * N) throw new IllegalArgumentException("unexpected input length");
        double[] x = new double[N];
        long[] d = new long[N], t = new long[N];
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(Files.newInputStream(input)));
             DataOutputStream out = new DataOutputStream(new BufferedOutputStream(
                     Files.newOutputStream(Path.of(args[2]), StandardOpenOption.CREATE_NEW)))) {
            for (int i = 0; i < N; i++) {
                x[i] = Double.longBitsToDouble(in.readLong());
                d[i] = dig(x[i]);
                t[i] = tri(x[i]);
                out.writeLong(d[i]);
                out.writeLong(t[i]);
            }
            if (in.read() != -1) throw new AssertionError("trailing input");
        }
        ExecutorService pool = Executors.newFixedThreadPool(WORKERS);
        CyclicBarrier start = new CyclicBarrier(WORKERS);
        List<Future<Void>> tasks = new ArrayList<>();
        try {
            for (int k = 0; k < WORKERS; k++) {
                final int shift = k * N / WORKERS;
                tasks.add(pool.submit(() -> {
                    start.await();
                    for (int j = 0; j < N; j++) {
                        int i = (shift + j) % N;
                        if (tri(x[i]) != t[i] || dig(x[i]) != d[i]) {
                            throw new AssertionError("concurrent raw mismatch at " + i + ": " + x[i]);
                        }
                    }
                    return null;
                }));
            }
            for (Future<Void> task : tasks) task.get();
        } finally {
            pool.shutdownNow();
        }
        System.out.println("PASS workers=" + WORKERS + " concurrent values=" + (2 * N * WORKERS));
    }
}
