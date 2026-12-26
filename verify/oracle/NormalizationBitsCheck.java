import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

import org.deseq2.analysis.CountsUtils;
import org.deseq2.analysis.SizeFactorEstimator;
import org.deseq2.data.ColData;
import org.deseq2.data.CountMatrix;
import org.deseq2.data.DESeqDataSet;

import static org.deseq2.analysis.SizeFactorEstimator.EstimationType.*;
import static org.deseq2.analysis.SizeFactorEstimator.estimateSizeFactorsForMatrix;

/** Compare every NM01 result as a raw binary64 word, including NA payloads. */
public final class NormalizationBitsCheck {
    private static final int[][] DIMS = {{8,5,4}, {17,3,10}, {96,7,37}, {257,16,90}, {61,31,25}};
    private final DataInputStream in;
    private int id, genes, samples, checked, differences;

    private NormalizationBitsCheck(DataInputStream in) {
        this.in = in;
    }

    public static void main(String[] args) throws IOException {
        if (args.length != 1) throw new IllegalArgumentException("Expected one NM01 file");
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of(args[0]))))) {
            if (in.readInt() != 0x4e4d3031 || in.readInt() != DIMS.length) throw new IOException("Invalid NM01 header");
            NormalizationBitsCheck check = new NormalizationBitsCheck(in);
            for (int[] dims : DIMS) check.runCase(dims);
            if (in.read() != -1) throw new IOException("Trailing NM01 data");
            System.out.printf("NM01 cases=%d checked=%d differences=%d%n", check.id, check.checked, check.differences);
            if (check.differences != 0) throw new AssertionError("NM01 mismatches=" + check.differences);
        } catch (EOFException e) {
            throw new IOException("Truncated NM01 data", e);
        }
    }

    private void runCase(int[] dims) throws IOException {
        id++;
        genes = in.readInt(); samples = in.readInt();
        int nc = in.readInt();
        if (genes != dims[0] || samples != dims[1] || nc != dims[2]) throw new IOException("Invalid NM01 dimensions");
        int[][] k = new int[genes][samples];
        for (int[] row : k) for (int j = 0; j < samples; j++) row[j] = in.readInt();
        int[] ctrl = new int[nc];
        for (int i = 0; i < nc; i++) ctrl[i] = in.readInt() - 1; // R to Java
        double[] geo = readVector(genes), sf = readVector(samples), bp = readVector(genes);
        double[][] avg = readMatrix(), nm = readMatrix();
        List<String> cols = names(samples);
        DESeqDataSet dds = new DESeqDataSet(new CountMatrix(k, names(genes), cols), new ColData(cols), "~1");

        SizeFactorEstimator.estimateSizeFactors(dds);
        vector("ratio", estimateSizeFactorsForMatrix(k), dds.getSizeFactors());
        SizeFactorEstimator.estimateSizeFactors(dds, POSCOUNTS);
        vector("pos.matrix", estimateSizeFactorsForMatrix(k, POSCOUNTS), dds.getSizeFactors());
        SizeFactorEstimator.estimateSizeFactors(dds, POSCOUNTS_DDS);
        vector("pos.dds", estimateSizeFactorsForMatrix(k, POSCOUNTS_DDS), dds.getSizeFactors());
        vector("ratio.ctrl", estimateSizeFactorsForMatrix(k, RATIO, null, ctrl));
        vector("pos.ctrl", estimateSizeFactorsForMatrix(k, POSCOUNTS, null, ctrl));
        vector("dds.ctrl", estimateSizeFactorsForMatrix(k, POSCOUNTS_DDS, geo, ctrl));
        vector("frozen", estimateSizeFactorsForMatrix(k, RATIO, geo, null));
        vector("frozen.ctrl", estimateSizeFactorsForMatrix(k, RATIO, geo, ctrl),
                               estimateSizeFactorsForMatrix(k, POSCOUNTS, geo, ctrl));
        vector("empty", estimateSizeFactorsForMatrix(k, RATIO, null, new int[]{0}));
        vector("frozen.na", estimateSizeFactorsForMatrix(k, RATIO, geo, new int[]{1}));
        matrix("fpm.auto", CountsUtils.fpm(k, null));
        matrix("fpm.robust", CountsUtils.fpm(k, sf));
        matrix("fpm.raw", CountsUtils.fpm(k, sf, false));
        double[] kb = Arrays.stream(bp).map(x -> x / 1000).toArray();
        matrix("legacy.kb", CountsUtils.fpkm(k, sf, kb));
        matrix("bp.robust", CountsUtils.fpkmBasepairs(k, sf, bp));
        matrix("bp.raw", CountsUtils.fpkmBasepairs(k, sf, bp, false));
        matrix("transform", CountsUtils.normTransform(k, sf, 1));
        matrix("tx.fpm", CountsUtils.fpmAvgTxLength(k, avg, true));
        matrix("tx.fpm.raw", CountsUtils.fpmAvgTxLength(k, avg, false));
        matrix("tx.robust", CountsUtils.fpkmAvgTxLength(k, avg));
        matrix("tx.raw", CountsUtils.fpkmAvgTxLength(k, avg, false));
        matrix("norm", SizeFactorEstimator.estimateNormFactors(k, nm));
        matrix("norm.frozen", SizeFactorEstimator.estimateNormFactors(k, nm, geo, ctrl));
        if (id == 1) {
            int[][] sparse = Arrays.copyOf(k, 4);
            try {
                estimateSizeFactorsForMatrix(sparse);
                throw new AssertionError("Accepted all-zero geometric means in ratio mode");
            } catch (IllegalStateException expected) {
                // The R oracle independently checks the same failure.
            }
            vector("sparse.matrix", estimateSizeFactorsForMatrix(sparse, POSCOUNTS));
            vector("sparse.dds", estimateSizeFactorsForMatrix(sparse, POSCOUNTS_DDS));
        }
    }

    private static List<String> names(int n) {
        return IntStream.range(0, n).mapToObj(Integer::toString).collect(Collectors.toList());
    }

    private double[] readVector(int n) throws IOException {
        double[] x = new double[n];
        for (int j = 0; j < n; j++) x[j] = in.readDouble();
        return x;
    }

    private double[][] readMatrix() throws IOException {
        double[][] x = new double[genes][];
        for (int i = 0; i < genes; i++) x[i] = readVector(samples);
        return x;
    }

    private void tag(String name) throws IOException {
        byte[] expected = (name + '\0').getBytes(StandardCharsets.US_ASCII);
        byte[] actual = new byte[expected.length];
        in.readFully(actual);
        if (!Arrays.equals(actual, expected)) throw new IOException("Expected NM01 field " + name);
    }

    private void vector(String name, double[]... alternatives) throws IOException {
        tag(name);
        for (double[] x : alternatives) if (x.length != samples) throw new AssertionError(name + " length");
        for (int j = 0; j < samples; j++) {
            long expected = in.readLong();
            for (int i = 0; i < alternatives.length; i++) compare(name, i, j, expected, alternatives[i][j]);
        }
    }

    private void matrix(String name, double[][] x) throws IOException {
        tag(name);
        if (x.length != genes) throw new AssertionError(name + " rows");
        for (int i = 0; i < genes; i++) {
            if (x[i].length != samples) throw new AssertionError(name + " columns");
            for (int j = 0; j < samples; j++) compare(name, i, j, in.readLong(), x[i][j]);
        }
    }

    private void compare(String name, int i, int j, long expected, double x) {
        checked++;
        long actual = Double.doubleToRawLongBits(x);
        if (actual != expected && ++differences <= 10) {
            System.err.printf("NM01 mismatch case=%d field=%s row=%d col=%d R=%016x Java=%016x%n",
                              id, name, i, j, expected, actual);
        }
    }
}
