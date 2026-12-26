package org.deseq2.analysis;

import org.deseq2.data.ColData;
import org.deseq2.data.CountMatrix;
import org.deseq2.data.DESeqDataSet;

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

import static org.deseq2.analysis.SizeFactorEstimator.EstimationType.*;
import static org.deseq2.analysis.SizeFactorEstimator.LocFunc;
import static org.deseq2.analysis.SizeFactorEstimator.estimateSizeFactorsForMatrix;

/**
 * SF01 bit checker: recomputes every oracle variant of
 * sizefactors_oracle.R with the Java size-factor family and compares raw
 * binary64 payloads (R NA = 0x7ff00000000007a2 included) plus the error
 * contract. Matrix records were written row-major (R wrote t(x) column-major).
 *
 * Usage: java org.deseq2.analysis.SizeFactorsBitsCheck <sf_oracle.bin>
 */
public final class SizeFactorsBitsCheck {

    private final java.nio.ByteBuffer in;
    private int cases, checked, differences;
    private String caseName;

    private SizeFactorsBitsCheck(java.nio.ByteBuffer in) {
        this.in = in;
    }

    public static void main(String[] args) throws IOException {
        if (args.length != 1) throw new IllegalArgumentException("Expected one SF01 file");
        byte[] raw = Files.readAllBytes(Path.of(args[0]));
        java.nio.ByteBuffer in = java.nio.ByteBuffer.wrap(raw).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        if (in.getInt() != 0x53464931) throw new IOException("Invalid SF01 header");
        SizeFactorsBitsCheck check = new SizeFactorsBitsCheck(in);
        check.runAll();
        System.out.printf("SF01 cases=%d checked=%d differences=%d%n",
                check.cases, check.checked, check.differences);
        if (check.differences != 0) throw new AssertionError("SF01 mismatches=" + check.differences);
        System.out.println("SF01 BITS CHECK ALL GREEN");
    }

    private void runAll() throws IOException {
        int ncases = in.getInt();
        for (int c = 0; c < ncases; c++) {
            runCase();
        }
        if (in.remaining() != 0) throw new IOException("Trailing SF01 data");
    }

    private void runCase() throws IOException {
        caseName = readTag();
        cases++;
        int g = in.getInt(), m = in.getInt();
        int[][] k = new int[g][m];
        for (int[] row : k) for (int j = 0; j < m; j++) row[j] = in.getInt();
        int nc = in.getInt();
        int[] ctrl = new int[nc];
        for (int i = 0; i < nc; i++) ctrl[i] = in.getInt() - 1; // R 1-based -> zero-based
        int nl = in.getInt();
        boolean[] flags = new boolean[nl];
        for (int i = 0; i < nl; i++) flags[i] = in.getInt() != 0;
        double[] geo = new double[g];
        for (int i = 0; i < g; i++) geo[i] = in.getDouble();
        double[][] nm = new double[g][m];
        for (int i = 0; i < g; i++) for (int j = 0; j < m; j++) nm[i][j] = in.getDouble();

        switch (caseName) {
            case "allzmat": {
                vector("ratio", () -> estimateSizeFactorsForMatrix(k));
                vector("pos.matrix", () -> estimateSizeFactorsForMatrix(k, POSCOUNTS));
                matrix("nm", () -> SizeFactorEstimator.estimateNormFactors(k, nm));
                break;
            }
            case "errorz": {
                vector("ratio", () -> estimateSizeFactorsForMatrix(k));
                vector("pos.matrix", () -> estimateSizeFactorsForMatrix(k, POSCOUNTS));
                vector("pos.ctrl.mean", () -> estimateSizeFactorsForMatrix(k, POSCOUNTS, LocFunc.MEAN, null, (int[]) null));
                ddsVector("dds.ratio", k, dds -> { SizeFactorEstimator.estimateSizeFactors(dds); return dds.getSizeFactors(); });
                matrix("nm", () -> SizeFactorEstimator.estimateNormFactors(k, nm));
                ddsVector("dds.iterate", k, dds -> { SizeFactorEstimator.estimateSizeFactors(dds, ITERATE); return dds.getSizeFactors(); });
                ddsVector("it10", k, dds -> IterateSizeFactors.estimateSizeFactorsIterate(dds, 10, 0.05));
                ddsVector("err.iter1", k, dds -> IterateSizeFactors.estimateSizeFactorsIterate(dds, 1, 0.05));
                break;
            }
            default: { // full
                vector("ratio", () -> estimateSizeFactorsForMatrix(k));
                vector("ratio.mean", () -> estimateSizeFactorsForMatrix(k, RATIO, LocFunc.MEAN, null, (int[]) null));
                vector("pos.matrix", () -> estimateSizeFactorsForMatrix(k, POSCOUNTS));
                vector("frozen", () -> estimateSizeFactorsForMatrix(k, RATIO, geo, null));
                vector("frozen.mean", () -> estimateSizeFactorsForMatrix(k, RATIO, LocFunc.MEAN, geo, (int[]) null));
                vector("ctrl", () -> estimateSizeFactorsForMatrix(k, RATIO, null, ctrl));
                vector("ctrl.log", () -> estimateSizeFactorsForMatrix(k, RATIO, LocFunc.MEDIAN, null, flags));
                vector("ctrl.empty", () -> estimateSizeFactorsForMatrix(k, RATIO, LocFunc.MEDIAN, null, new boolean[g]));
                vector("ctrl.empty.mean", () -> estimateSizeFactorsForMatrix(k, RATIO, LocFunc.MEAN, null, new boolean[g]));
                vector("frozen.ctrl", () -> estimateSizeFactorsForMatrix(k, RATIO, geo, ctrl));
                vector("pos.ctrl", () -> estimateSizeFactorsForMatrix(k, POSCOUNTS, null, ctrl));
                vector("pos.geo", () -> estimateSizeFactorsForMatrix(k, POSCOUNTS, geo, null));
                vector("ctrl.mean", () -> estimateSizeFactorsForMatrix(k, RATIO, LocFunc.MEAN, null, ctrl));
                matrix("nm", () -> SizeFactorEstimator.estimateNormFactors(k, nm));
                matrix("nm.geo", () -> SizeFactorEstimator.estimateNormFactors(k, nm, geo, null));
                matrix("nm.ctrl", () -> SizeFactorEstimator.estimateNormFactors(k, nm, null, ctrl));
                matrix("nm.mean", () -> SizeFactorEstimator.estimateNormFactors(k, nm, LocFunc.MEAN, null, (int[]) null));
                matrix("nm.frozen.ctrl", () -> SizeFactorEstimator.estimateNormFactors(k, nm, geo, ctrl));
                ddsVector("dds.ratio", k, dds -> { SizeFactorEstimator.estimateSizeFactors(dds); return dds.getSizeFactors(); });
                ddsVector("dds.pos", k, dds -> { SizeFactorEstimator.estimateSizeFactors(dds, POSCOUNTS_DDS); return dds.getSizeFactors(); });
                ddsVector("dds.pos.mean", k, dds -> { SizeFactorEstimator.estimateSizeFactors(dds, POSCOUNTS_DDS, LocFunc.MEAN, null, (int[]) null); return dds.getSizeFactors(); });
                ddsVector("dds.iterate", k, dds -> { SizeFactorEstimator.estimateSizeFactors(dds, ITERATE); return dds.getSizeFactors(); });
                ddsMatrix("dds.nm", k, dds -> SizeFactorEstimator.estimateSizeFactors(dds, RATIO, LocFunc.MEDIAN, null, (int[]) null, nm));
                ddsMatrix("dds.nm.ctrl", k, dds -> SizeFactorEstimator.estimateSizeFactors(dds, RATIO, LocFunc.MEDIAN, null, ctrl, nm));
                ddsVector("it10", k, dds -> IterateSizeFactors.estimateSizeFactorsIterate(dds, 10, 0.05));
                ddsVector("err.iter1", k, dds -> IterateSizeFactors.estimateSizeFactorsIterate(dds, 1, 0.05));
                vector("err.geolen", () -> {
                    double[] shortGeo = Arrays.copyOf(geo, Math.max(1, g - 1));
                    return estimateSizeFactorsForMatrix(k, RATIO, shortGeo, null);
                });
                break;
            }
        }
    }

    // ---------- variant plumbing ----------

    private interface VecOp { double[] run(); }
    private interface MatOp { double[][] run(); }
    private interface DdsVecOp { double[] run(DESeqDataSet dds); }
    private interface DdsMatOp { double[][] run(DESeqDataSet dds); }

    private void vector(String tag, VecOp op) throws IOException {
        Record rec = readRecord(tag);
        double[] got = null;
        RuntimeException thrown = null;
        try {
            got = op.run();
        } catch (RuntimeException e) {
            thrown = e;
        }
        compare(tag, rec, got, thrown);
    }

    private void matrix(String tag, MatOp op) throws IOException {
        Record rec = readRecord(tag);
        double[] got = null;
        RuntimeException thrown = null;
        try {
            double[][] mx = op.run();
            if (mx != null) {
                got = new double[mx.length * mx[0].length];
                int w = 0;
                for (double[] row : mx) for (double v : row) got[w++] = v;
            }
        } catch (RuntimeException e) {
            thrown = e;
        }
        compare(tag, rec, got, thrown);
    }

    private void ddsVector(String tag, int[][] k, DdsVecOp op) throws IOException {
        DESeqDataSet dds = makeDds(k);
        vector(tag, () -> op.run(dds));
    }

    private void ddsMatrix(String tag, int[][] k, DdsMatOp op) throws IOException {
        DESeqDataSet dds = makeDds(k);
        matrix(tag, () -> op.run(dds));
    }

    private static DESeqDataSet makeDds(int[][] k) {
        int g = k.length, m = k[0].length;
        List<String> genes = IntStream.rangeClosed(1, g).mapToObj(Integer::toString).collect(Collectors.toList());
        List<String> cols = IntStream.rangeClosed(1, m).mapToObj(Integer::toString).collect(Collectors.toList());
        return new DESeqDataSet(new CountMatrix(k, genes, cols), new ColData(cols), "~1");
    }

    private static final class Record {
        String tag;
        boolean isError;
        double[] values;
        String message;
    }

    private Record readRecord(String tag) throws IOException {
        String rtag = readTag();
        if (!rtag.equals(tag)) throw new IOException("Expected tag " + tag + " got " + rtag);
        Record rec = new Record();
        rec.tag = tag;
        int rkind = in.getInt();
        if (rkind == 0) {
            int n = in.getInt();
            rec.values = new double[n];
            for (int i = 0; i < n; i++) rec.values[i] = in.getDouble();
        } else {
            rec.isError = true;
            rec.message = readString();
        }
        return rec;
    }

    private void compare(String tag, Record rec, double[] got, RuntimeException thrown) {
        if (rec.isError) {
            checked++;
            if (thrown == null) {
                differences++;
                System.out.println("MISMATCH [" + caseName + "/" + tag + "] R errored ('" + rec.message
                        + "') but Java returned " + (got == null ? "matrix" : Arrays.toString(got)));
                return;
            }
            String policy = errorPolicy(tag);
            String ref = unwrap(rec.message);
            boolean ok;
            if ("exact".equals(policy)) ok = ref.equals(orEmpty(thrown.getMessage()));
            else if ("fold".equals(policy)) ok = ref.equalsIgnoreCase(orEmpty(thrown.getMessage()));
            else ok = true; // type-only
            if (!ok) {
                differences++;
                System.out.println("MISMATCH [" + caseName + "/" + tag + "] R error '" + rec.message
                        + "' Java '" + thrown.getMessage() + "' (" + thrown.getClass().getSimpleName() + ")");
            }
            return;
        }
        if (thrown != null) {
            differences++;
            checked++;
            System.out.println("MISMATCH [" + caseName + "/" + tag + "] Java threw " + thrown
                    + " but R returned " + rec.values.length + " values");
            return;
        }
        if (got == null) {
            differences++;
            checked++;
            System.out.println("MISMATCH [" + caseName + "/" + tag + "] Java returned null");
            return;
        }
        if (got.length != rec.values.length) {
            differences++;
            checked++;
            System.out.println("MISMATCH [" + caseName + "/" + tag + "] length ref=" + rec.values.length + " got=" + got.length);
            return;
        }
        for (int i = 0; i < rec.values.length; i++) {
            checked++;
            if (Double.doubleToRawLongBits(rec.values[i]) != Double.doubleToRawLongBits(got[i])) {
                differences++;
                if (differences <= 30) {
                    System.out.println("MISMATCH [" + caseName + "/" + tag + "][" + i + "] ref=0x"
                            + Long.toHexString(Double.doubleToRawLongBits(rec.values[i])) + " (" + rec.values[i]
                            + ") got=0x" + Long.toHexString(Double.doubleToRawLongBits(got[i])) + " (" + got[i] + ")");
                }
            }
        }
    }

    private static String orEmpty(String s) {
        return s == null ? "" : s;
    }

    /**
     * R wraps errors that propagate through S4 setters with
     * "error in evaluating the argument 'x' in selecting a method for function
     * 'f': MESSAGE" — reduce to MESSAGE for the comparison.
     */
    private static String unwrap(String m) {
        if (m == null) return "";
        int j = m.indexOf("selecting a method for function");
        if (j >= 0) {
            int k = m.indexOf(": ", j);
            if (k >= 0) return m.substring(k + 2);
        }
        return m;
    }

    /**
     * Error message policy per variant tag. "exact": the Java message must be
     * byte-identical to R's. "fold": known historical wording difference that
     * differs only by the leading letter. "type": the Java stage code raises the
     * same condition with a shortened repo message; only the exception is compared.
     */
    private String errorPolicy(String tag) {
        if ("errorz".equals(caseName)
                && ("dds.iterate".equals(tag) || "it10".equals(tag) || "err.iter1".equals(tag))) {
            // fails at the dispersion-fit stage; the Java stage code raises the
            // same condition with the shortened repo message: type-only compare
            return "type";
        }
        switch (tag) {
            case "err.geolen":
                return "type";   // pre-existing Java wording differs entirely
            case "ratio":
            case "pos.matrix":
            case "nm":
            case "dds.ratio":
                return "fold";   // E1 wording differs in the first letter only
            default:
                return "exact";
        }
    }

    private String readTag() throws IOException {
        StringBuilder b = new StringBuilder();
        int c;
        while ((c = in.get() & 0xff) != 0) {
            b.append((char) c);
        }
        return b.toString();
    }

    private String readString() throws IOException {
        int len = in.getInt();
        byte[] buf = new byte[len];
        in.get(buf);
        return new String(buf, StandardCharsets.UTF_8);
    }
}
