package org.deseq2.analysis;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;

/** AS01: compare unpruned fitted_g and every posterior row, including restored rows. */
public final class AshrBitsCheck {
    private static final String[] CASES = {"MISS", "WEAK", "DESC", "UNIT", "FREQ", "SPRS", "MEDI", "HIGH", "UNDF"};
    // Original rows, grid length, actual full-matrix SQP rows and columns.
    private static final int[][] SIZES = {
        {10, 16, 5, 16}, {6, 7, 6, 7}, {3, 7, 3, 7}, {12, 19, 12, 19}, {33, 19, 33, 19},
        {96, 16, 96, 16}, {96, 19, 96, 19}, {96, 29, 96, 29}, {8, 28, 8, 18}
    };

    private static double[] vector(DataInputStream input, int n) throws IOException {
        double[] values = new double[n];
        for (int i = 0; i < n; i++) values[i] = input.readDouble();
        return values;
    }

    private static int compare(String id, String field, double[] expected, double[] actual) {
        if (expected.length != actual.length) {
            throw new IllegalStateException(id + " " + field + " length R=" + expected.length + " Java=" + actual.length);
        }
        int differences = 0;
        for (int i = 0; i < expected.length; i++) {
            long r = Double.doubleToRawLongBits(expected[i]);
            long j = Double.doubleToRawLongBits(actual[i]);
            if (r != j || !Double.isFinite(expected[i])) {
                differences++;
                System.out.printf("MISMATCH %s %s[%d] R=%016x Java=%016x%n", id, field, i + 1, r, j);
            }
        }
        return differences;
    }

    public static void main(String[] args) throws IOException {
        if (args.length != 1) throw new IllegalArgumentException("Expected one AS01 oracle file");
        int checked = 0, differences = 0, errors = 0;
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of(args[0]))))) {
            if (in.readInt() != 0x41533031 || in.readInt() != CASES.length) throw new IOException("Invalid AS01 header");
            for (int i = 0; i < CASES.length; i++) {
                String id = CASES[i];
                byte[] tag = new byte[4];
                in.readFully(tag);
                if (!id.equals(new String(tag, StandardCharsets.US_ASCII))) throw new IOException("Expected case " + id);
                for (int size : SIZES[i]) {
                    if (in.readInt() != size) throw new IOException("Invalid AS01 dimensions for " + id);
                }
                int n = SIZES[i][0], k = SIZES[i][1];
                double[] bh = vector(in, n), se = vector(in, n);
                double[] mean = vector(in, n), sd = vector(in, n);
                double[] grid = vector(in, k), pi = vector(in, k);
                try {
                    double[] scales = AshrShrink.autoselectGrid(bh, se);
                    int badGrid = compare(id, "fitted_g.sd", grid, scales);
                    double[][] likelihood = AshrShrink.likelihood(bh, se, scales);
                    if (likelihood.length != SIZES[i][2]) throw new IllegalStateException("Wrong SQP row count");
                    int badPi = compare(id, "fitted_g.pi", pi, AshrShrink.fitWeights(likelihood));
                    // Exercise the public path independently; never feed it the R fit.
                    AshrShrink.AshResult fit = AshrShrink.shrink(bh, se);
                    int badMean = compare(id, "PosteriorMean", mean, fit.posteriorMean);
                    int badSD = compare(id, "PosteriorSD", sd, fit.posteriorSD);
                    checked += 2 * (n + k);
                    differences += badGrid + badPi + badMean + badSD;
                    System.out.printf("%s n=%d k=%d differences grid=%d pi=%d mean=%d SD=%d%n",
                            id, n, k, badGrid, badPi, badMean, badSD);
                } catch (RuntimeException failure) {
                    errors++;
                    System.err.println("ERROR " + id);
                    failure.printStackTrace(System.err);
                }
            }
            if (in.read() != -1) throw new IOException("Trailing AS01 data");
        } catch (EOFException e) {
            throw new IOException("Truncated AS01 data", e);
        }
        System.out.printf("AS01 cases=%d checked=%d differences=%d errors=%d%n", CASES.length, checked, differences, errors);
        if (differences != 0 || errors != 0) throw new AssertionError("AS01 comparison failed");
    }
}
