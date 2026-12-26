package org.deseq2.analysis;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.DiffAnalysis;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;

/** Concurrent, interleaved designs against independent column-major snapshots. */
public final class ParallelAnalysisCheck {
    private static final int WORKERS = 8, STEPS = 20000;
    private static final int[] COUNTS = {4, 8, 17, 5, 20, 70};
    private static final double[] MU = {1.25, 3, 8.7, 2.9, 14, 78};

    private static RealMatrix design(int pattern) {
        RealMatrix x = new Array2DRowRealMatrix(6, 2);
        for (int i = 0; i < 6; i++) {
            x.setEntry(i, 0, 1);
            x.setEntry(i, 1, ((pattern + 1) >> i) & 1);
        }
        return x;
    }

    private static long expected(RealMatrix x) {
        return Double.doubleToRawLongBits(FitDispCore.logPosterior(-1.25, COUNTS, MU,
                FitDispCore.Design.from(x), 0, 1, false, true));
    }

    private static long actual(RealMatrix x) {
        return Double.doubleToRawLongBits(DispersionEstimator.logPosterior(-1.25, COUNTS, MU, 0, 1, false, x, true));
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 0 && args.length != 2) throw new IllegalArgumentException("[FIXTURE NEW_OUTPUT]");
        RealMatrix x = design(0);
        if (expected(x) != actual(x)) throw new AssertionError("Initial design mismatch");
        x.setEntry(3, 1, 1);
        boolean stale = expected(x) != actual(x);
        ExecutorService pool = Executors.newFixedThreadPool(WORKERS);
        CountDownLatch ready = new CountDownLatch(WORKERS), start = new CountDownLatch(1);
        List<Future<Integer>> runs = new ArrayList<>();
        int mismatches = 0;
        // Sharing immutable inputs, not mutating a single matrix during a fit,
        // exposes a key/value pair published through two distinct volatile fields.
        RealMatrix sharedA = design(2), sharedB = design(11);
        try {
            for (int i = 0; i < WORKERS; i++) {
                final int worker = i;
                runs.add(pool.submit(() -> {
                    RealMatrix a = (worker & 1) == 0 ? sharedA : sharedB;
                    RealMatrix b = (worker & 1) == 0 ? sharedB : sharedA;
                    long first = expected(a), second = expected(b);
                    ready.countDown();
                    start.await();
                    if (first == second) throw new AssertionError("Indistinguishable test designs");
                    int bad = 0;
                    for (int j = 0; j < STEPS; j++) {
                        boolean alternate = (j & 1) != 0;
                        if (actual(alternate ? a : b) != (alternate ? first : second)) bad++;
                    }
                    return bad;
                }));
            }
            if (!ready.await(30, TimeUnit.SECONDS)) throw new AssertionError("Workers not ready");
            start.countDown();
            for (Future<Integer> run : runs) mismatches += run.get(120, TimeUnit.SECONDS);
            System.out.printf("DESIGNS workers=%d checked=%d differences=%d staleAfterEdit=%s%n",
                    WORKERS, WORKERS * STEPS, mismatches, stale);
            if (mismatches > 0 || stale) throw new AssertionError("Stale dispersion design");
            if (args.length == 0) return;
            Path fixture = Path.of(args[0]), output = Files.createDirectory(Path.of(args[1]));
            List<Future<Void>> workflows = new ArrayList<>();
            for (int i = 0; i < WORKERS * 2; i++) {
                final Path run = Files.createDirectory(output.resolve(Integer.toString(i)));
                workflows.add(pool.submit(() -> {
                    new DiffAnalysis().runAnalysis(fixture.resolve("counts.tsv").toString(),
                            fixture.resolve("sample.info").toString(), fixture.resolve("comp.info").toString(),
                            "\t", false, run.toString());
                    return null;
                }));
            }
            for (Future<Void> run : workflows) run.get(120, TimeUnit.SECONDS);
            System.out.println("PARALLEL workflows=" + workflows.size());
        } finally {
            start.countDown();
            pool.shutdownNow();
        }
    }
}
