package org.deseq2.analysis;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.math.RDpq;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/** Compare the six fields of real DESeq2 results(), without CSV formatting. */
public final class WaldHypothesesCheck {
    private static final double[] DF = {0, .125, .5, 2, 3, 4, 12, 250, Double.POSITIVE_INFINITY, RDpq.NA_REAL};
    private static final double[][] PAIR = {null, {0,1}, {0,-1}, {1,-.5}, {-1,.5}};
    private static final double[][] MULTI = {null, {0,0,0,1}, {0,1,0,-1}, {0,-1,0,1},
            {0,1,-.5,-.5}, {.125,-.5,0,1.5}};
    private final DataInputStream in;
    private int errors, checked, groups, coefficients;

    private WaldHypothesesCheck(DataInputStream in) { this.in = in; }

    private static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    private void label(String expected) throws IOException {
        byte[] bytes = expected.getBytes(StandardCharsets.UTF_8);
        require(in.readInt() == bytes.length && Arrays.equals(bytes, in.readNBytes(bytes.length)),
                "Unexpected WD01 key/order: " + expected);
    }

    private void compare(String context, String gene, int field, double actual) throws IOException {
        long wanted = in.readLong(), got = Double.doubleToRawLongBits(actual);
        if (wanted != got && ++errors <= 10) {
            System.out.printf("MISMATCH %s gene=%s field=%d R=%016x Java=%016x%n", context, gene, field, wanted, got);
        }
    }

    private void verify(String name, List<String> lines, int p) throws IOException {
        int n = p * 3, m = lines.size() - 1;
        label(name);
        require(in.readInt() == p && in.readInt() == m, "WD01 shape mismatch");
        int[][] counts = new int[m][n];
        double[] sf = new double[n], lambda = new double[p], custom = new double[m];
        double[][] design = new double[n][p];
        List<String> genes = new ArrayList<>();
        for (int s = 0; s < n; s++) {
            sf[s] = (s + 1) / 16.0 + .75;
            design[s][0] = design[s][s / 3] = 1;
        }
        RealMatrix x = new Array2DRowRealMatrix(design);
        NegativeBinomialGLM.GLMResult[] fits = new NegativeBinomialGLM.GLMResult[m];
        Arrays.fill(lambda, 1e-6);
        for (int i = 0; i < m; i++) {
            String[] fields = lines.get(i + 1).split(",", -1);
            require(fields.length == 13, "Expected twelve locked count columns");
            label(fields[0]);
            genes.add(fields[0]);
            custom[i] = DF[i % DF.length];
            for (int s = 0; s < n; s++) counts[i][s] = Integer.parseInt(fields[s + 1]);
        }
        for (int i = 0; i < m; i++) {
            double alpha = .01 + (i + 1) % 14 / 10.0;
            double[] init = NegativeBinomialGLM.createOLSInitialBeta(counts[i], sf, x);
            fits[i] = NegativeBinomialGLM.fitGLM(counts[i], x, sf, alpha, init, lambda);
            boolean allZero = Arrays.stream(counts[i]).allMatch(v -> v == 0);
            for (int j = 0; j < p; j++) {
                double beta = fits[i].betaLog2 == null ? fits[i].beta[j] * (1 / Math.log(2)) : fits[i].betaLog2[j];
                compare("coef", genes.get(i), j, allZero ? RDpq.NA_REAL : beta);
                coefficients++;
            }
        }
        double[][] contrasts = p == 2 ? PAIR : MULTI;
        for (int mode = 0; mode < 4; mode++) {
            double[] df = mode < 2 ? new double[0] : mode == 2 ? new double[]{2.5} : custom;
            for (int j = 0; j < contrasts.length; j++) {
                for (WaldHypothesis.Alternative alt : WaldHypothesis.Alternative.values()) {
                    for (double threshold : new double[]{0, .75}) {
                        if (threshold == 0 && alt == WaldHypothesis.Alternative.lessAbs) continue;
                        require(in.readInt() == mode && in.readInt() == j, "WD01 test order mismatch");
                        label(alt.name());
                        require(in.readDouble() == threshold, "WD01 threshold mismatch");
                        WaldHypothesis test = new WaldHypothesis(threshold, alt, mode != 0, df);
                        DESeqResults result = DESeqResults.fromGLMResults(genes, fits, counts, sf, p - 1,
                                x, contrasts[j], null, test);
                        require(genes.equals(result.getGeneNames()), "WD01 output key/order mismatch");
                        double[][] cols = {result.getBaseMean(), result.getLog2FoldChange(), result.getLfcSE(),
                                result.getWaldStatistic(), result.getPvalue(), result.getPadj()};
                        String id = name + "/p" + p + "/df" + mode + "/c" + j + "/" + alt + "/" + threshold;
                        for (int i = 0; i < m; i++) {
                            for (int c = 0; c < cols.length; c++) {
                                compare(id, genes.get(i), c, cols[c][i]);
                                checked++;
                            }
                        }
                        groups++;
                    }
                }
            }
        }
    }

    public static void main(String[] args) throws IOException {
        require(args.length == 2, "Expected CORPUS WD01_FILE");
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of(args[1]))))) {
            require(in.readInt() == 0x57443031, "Wrong WD01 magic");
            WaldHypothesesCheck check = new WaldHypothesesCheck(in);
            for (String name : new String[]{"tiny_rand", "sparse_peaks", "high_count"}) {
                List<String> lines = Files.readAllLines(Path.of(args[0], name, "counts.csv"));
                check.verify(name, lines, 2);
                check.verify(name, lines, 4);
            }
            require(in.read() == -1, "Trailing WD01 data");
            require(check.groups == 924 && check.checked == 351120 && check.coefficients == 1140, "Incomplete WD01");
            System.out.printf("WD01 groups=%d coefficients=%d values=%d differences=%d%n",
                    check.groups, check.coefficients, check.checked, check.errors);
            if (check.errors != 0) throw new AssertionError("Wald bit differences=" + check.errors);
        }
    }
}
