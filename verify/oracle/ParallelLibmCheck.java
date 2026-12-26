import org.deseq2.math.GlibcExp;
import org.deseq2.math.GlibcLog;
import org.deseq2.math.GlibcPow;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

/** Replay the existing, external t11 libm sweeps in one multithreaded JVM. */
public final class ParallelLibmCheck {
    private static final int ROWS = 8_000_000;
    private static final int THREADS = 4;

    private static ByteBuffer checked(Path file, int bytes, String expected) throws Exception {
        try (FileChannel channel = FileChannel.open(file)) {
            if (channel.size() != bytes) throw new IOException("Bad stream size: " + file);
            ByteBuffer buffer = channel.map(FileChannel.MapMode.READ_ONLY, 0, bytes).order(ByteOrder.LITTLE_ENDIAN);
            MessageDigest hash = MessageDigest.getInstance("SHA-256");
            hash.update(buffer.duplicate());
            StringBuilder hex = new StringBuilder();
            for (byte b : hash.digest()) hex.append(String.format("%02x", b & 255));
            if (!expected.equals(hex.toString())) throw new IOException("Changed stream: " + file);
            return buffer;
        }
    }

    private static void verify(ExecutorService pool, Path root, String name, String inputHash, String referenceHash)
            throws Exception {
        int width = name.equals("pow") ? 16 : 8;
        ByteBuffer input = checked(root.resolve(name + "_in.bin"), width * ROWS, inputHash);
        ByteBuffer reference = checked(root.resolve(name + "_ref.bin"), 8 * ROWS, referenceHash);
        List<Future<Integer>> results = new ArrayList<>();
        for (int worker = 0; worker < THREADS; worker++) {
            final int offset = worker;
            results.add(pool.submit(() -> {
                int bad = 0;
                for (int i = offset; i < ROWS; i += THREADS) {
                    double x = input.getDouble(i * width);
                    double value;
                    switch (name) {
                        case "exp": value = GlibcExp.exp(x); break;
                        case "log": value = GlibcLog.log(x); break;
                        case "pow": value = GlibcPow.pow(x, input.getDouble(i * width + 8)); break;
                        default: throw new IllegalArgumentException(name);
                    }
                    if (Double.doubleToRawLongBits(value) != reference.getLong(8 * i)) {
                        if (bad++ == 0) System.out.printf("MISMATCH %s row=%d expected=%016x got=%016x%n",
                                name, i, reference.getLong(8 * i), Double.doubleToRawLongBits(value));
                    }
                }
                return bad;
            }));
        }
        int total = 0;
        for (Future<Integer> result : results) total += result.get();
        System.out.printf("LIBM %s workers=%d rows=%d differences=%d reference=%s%n", name, THREADS, ROWS, total, referenceHash);
        if (total != 0) throw new AssertionError("Raw bit mismatches: " + total);
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 1) throw new IllegalArgumentException("Expected libm stream directory");
        Path root = Path.of(args[0]);
        ExecutorService pool = Executors.newFixedThreadPool(THREADS);
        try {
            verify(pool, root, "pow", "b09365d8a71a215e7e91d7272b163f73450908c933fcd023d1289a466169d6ed",
                    "7c7b743c7b4fe739de247e11728eb53ece4e8134da8d2535575fcaaeda35eafa");
            verify(pool, root, "exp", "9a4905418bcbdddb212dcf191386f5a19dd8634dec190540f22eba4fbe80b673",
                    "a150ca569a5bd325146aa647eb426dcfbbeaff8513cdabe30a0a313a0b662502");
            verify(pool, root, "log", "5ab294ea3947ca3b3b997e1d152b5bc8fd95395345174a6a9fa8b48224468792",
                    "bd98d3b106ff553d14d8bb934bd1cde97f1c443c00194d4d181f97bdc0ee03b0");
        } finally {
            pool.shutdownNow();
        }
    }
}
