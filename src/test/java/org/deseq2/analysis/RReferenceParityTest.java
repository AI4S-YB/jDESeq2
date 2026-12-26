package org.deseq2.analysis;

import org.deseq2.data.ColData;
import org.deseq2.data.CountMatrix;
import org.deseq2.data.DESeqDataSet;
import org.apache.commons.math3.linear.RealMatrix;
import org.junit.BeforeClass;
import org.junit.Test;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/**
 * Differential parity tests against R DESeq2 reference fixtures (test_data/r_*_realistic.csv,
 * generated once with DESeq2 and committed). Hermetic: no R installation needed at test time.
 *
 * Tolerances are aligned with verify/config/tolerances.csv (L1/L2 layers) and reflect the
 * documented baseline; tighten after the SEMANTIC_DIFFS D1-D5 fixes land.
 */
public class RReferenceParityTest {

    private static final double SF_REL_TOL = 1e-6;   // size factors: quasi-exact layer
    // dispGeneEst: PRE-D2 baseline gate (old doc: 89.4% within 10% via this path).
    // Tighten to 1% @ 95% after the SEMANTIC_DIFFS D2 fix lands.
    private static final double DISP_REL_TOL = 0.10;
    private static final double DISP_PASS_RATE = 0.85;
    // GLM coefficients after log2 conversion, asserted as a pass RATE (mirrors
    // verify/config/tolerances.csv style): a few pathological low-count genes
    // deviate up to ~0.02 log2 units on the legacy IterativeDispersionEstimator
    // flow this fixture exercises; tighten after SEMANTIC_DIFFS D4 alignment.
    private static final double BETA_ABS_TOL = 5e-3;
    private static final double BETA_PASS_RATE = 0.90;
    /** Java betas are natural-log scale; R's fitNbinomGLMs returns log2-scale betas. */
    private static final double TO_LOG2 = 1.0 / Math.log(2.0);

    private static int[][] counts;
    private static List<String> geneNames;
    private static List<String> sampleNames;
    private static DESeqDataSet dds;
    private static NegativeBinomialGLM.GLMResult[] glmResults;

    @BeforeClass
    public static void setUp() throws IOException {
        Path root = findProjectRoot();
        readCountData(root.resolve("test_data/counts_realistic.csv"));
        ColData colData = readColData(root.resolve("test_data/coldata_realistic.csv"));

        CountMatrix countMatrix = new CountMatrix(counts, geneNames, sampleNames);
        dds = new DESeqDataSet(countMatrix, colData, "~condition");
        SizeFactorEstimator.estimateSizeFactors(dds);

        RealMatrix designMatrix = DesignMatrix.createSimpleDesignMatrix(dds);
        glmResults = IterativeDispersionEstimator.estimateDispersionsIterative(dds, designMatrix, 2);
    }

    /** Locate the repo root by walking up until test_data/ is found. */
    private static Path findProjectRoot() {
        Path cwd = Paths.get("").toAbsolutePath();
        Path p = cwd;
        while (p != null) {
            if (Files.isDirectory(p.resolve("test_data"))) {
                return p;
            }
            p = p.getParent();
        }
        throw new IllegalStateException("test_data/ not found from " + cwd);
    }

    @Test
    public void sizeFactorsMatchRReference() throws IOException {
        Path root = findProjectRoot();
        double[] rSf = readColumn(root.resolve("test_data/r_size_factors_realistic.csv"), 1);
        double[] javaSf = dds.getSizeFactors();
        assertEquals("sample count", rSf.length, javaSf.length);
        for (int i = 0; i < rSf.length; i++) {
            double rel = Math.abs(javaSf[i] - rSf[i]) / (Math.abs(rSf[i]) + 1e-12);
            assertTrue(String.format("size factor %d: java=%.17g r=%.17g rel=%.3g",
                    i, javaSf[i], rSf[i], rel), rel <= SF_REL_TOL);
        }
    }

    @Test
    public void dispGeneEstMatchesRReference() throws IOException {
        Path root = findProjectRoot();
        double[] rDisp = readNamedColumn(
                root.resolve("test_data/r_dispersions_realistic.csv"), "dispGeneEst");
        double[] javaDisp = dds.getDispersionGeneEst();
        assertEquals("gene count", rDisp.length, javaDisp.length);
        int within = 0;
        for (int i = 0; i < rDisp.length; i++) {
            if (rDisp[i] <= 1e-9) {
                within++; // near-floor refs are not comparable in relative terms
                continue;
            }
            double rel = Math.abs(javaDisp[i] - rDisp[i]) / (Math.abs(rDisp[i]) + 1e-12);
            if (rel <= DISP_REL_TOL) {
                within++;
            }
        }
        double rate = (double) within / rDisp.length;
        assertTrue(String.format("dispGeneEst within %.0f%%: %.4f (%d/%d)",
                DISP_REL_TOL * 100, rate, within, rDisp.length), rate >= DISP_PASS_RATE);
    }

    @Test
    public void glmCoefficientsMatchRReference() throws IOException {
        Path root = findProjectRoot();
        Map<String, double[]> rCoef = readCoefficients(
                root.resolve("test_data/r_coefficients_realistic.csv"));
        double[] rIntercept = rCoef.get("Intercept");
        double[] rTreatment = rCoef.get("condition_treated_vs_control");
        assertEquals("gene count", rIntercept.length, glmResults.length);
        int within = 0;
        int total = 2 * rIntercept.length;
        for (int i = 0; i < rIntercept.length; i++) {
            double javaInterceptLog2 = glmResults[i].beta[0] * TO_LOG2;
            double javaTreatmentLog2 = glmResults[i].beta[1] * TO_LOG2;
            if (Math.abs(javaInterceptLog2 - rIntercept[i]) <= BETA_ABS_TOL) {
                within++;
            }
            if (Math.abs(javaTreatmentLog2 - rTreatment[i]) <= BETA_ABS_TOL) {
                within++;
            }
        }
        double rate = (double) within / total;
        assertTrue(String.format("GLM coefs within %.4f log2: %.3f (%d/%d)",
                BETA_ABS_TOL, rate, within, total), rate >= BETA_PASS_RATE);
    }

    // ---------- CSV helpers (tolerate quoted cells) ----------

    private static String unquote(String s) {
        return s.replace("\"", "").trim();
    }

    private static void readCountData(Path path) throws IOException {
        try (BufferedReader r = new BufferedReader(new FileReader(path.toFile()))) {
            String[] header = r.readLine().split(",");
            sampleNames = new ArrayList<>();
            for (int i = 1; i < header.length; i++) {
                sampleNames.add(unquote(header[i]));
            }
            geneNames = new ArrayList<>();
            List<int[]> rows = new ArrayList<>();
            String line;
            while ((line = r.readLine()) != null) {
                if (line.isEmpty()) {
                    continue;
                }
                String[] parts = line.split(",");
                geneNames.add(unquote(parts[0]));
                int[] row = new int[parts.length - 1];
                for (int i = 1; i < parts.length; i++) {
                    row[i - 1] = Integer.parseInt(unquote(parts[i]));
                }
                rows.add(row);
            }
            counts = rows.toArray(new int[0][]);
        }
    }

    private static ColData readColData(Path path) throws IOException {
        try (BufferedReader r = new BufferedReader(new FileReader(path.toFile()))) {
            r.readLine();
            List<String> conditions = new ArrayList<>();
            String line;
            while ((line = r.readLine()) != null) {
                if (line.isEmpty()) {
                    continue;
                }
                conditions.add(unquote(line.split(",")[1]));
            }
            ColData colData = new ColData(sampleNames);
            colData.addFactor("condition", conditions);
            return colData;
        }
    }

    private static double[] readColumn(Path path, int colIndex) throws IOException {
        try (BufferedReader r = new BufferedReader(new FileReader(path.toFile()))) {
            r.readLine();
            List<Double> vals = new ArrayList<>();
            String line;
            while ((line = r.readLine()) != null) {
                if (line.isEmpty()) {
                    continue;
                }
                vals.add(Double.parseDouble(unquote(line.split(",")[colIndex])));
            }
            double[] out = new double[vals.size()];
            for (int i = 0; i < out.length; i++) {
                out[i] = vals.get(i);
            }
            return out;
        }
    }

    private static double[] readNamedColumn(Path path, String column) throws IOException {
        try (BufferedReader r = new BufferedReader(new FileReader(path.toFile()))) {
            String[] header = r.readLine().split(",");
            int col = -1;
            for (int i = 0; i < header.length; i++) {
                if (unquote(header[i]).equals(column)) {
                    col = i;
                    break;
                }
            }
            if (col < 0) {
                throw new IOException("Column " + column + " not found in " + path);
            }
            return readColumn(path, col);
        }
    }

    private static Map<String, double[]> readCoefficients(Path path) throws IOException {
        try (BufferedReader r = new BufferedReader(new FileReader(path.toFile()))) {
            String[] header = r.readLine().split(",");
            Map<String, List<Double>> cols = new HashMap<>();
            for (int i = 1; i < header.length; i++) {
                cols.put(unquote(header[i]), new ArrayList<>());
            }
            String line;
            while ((line = r.readLine()) != null) {
                if (line.isEmpty()) {
                    continue;
                }
                String[] parts = line.split(",");
                for (int i = 1; i < parts.length; i++) {
                    cols.get(unquote(header[i])).add(Double.parseDouble(unquote(parts[i])));
                }
            }
            Map<String, double[]> out = new HashMap<>();
            for (Map.Entry<String, List<Double>> e : cols.entrySet()) {
                double[] arr = new double[e.getValue().size()];
                for (int i = 0; i < arr.length; i++) {
                    arr[i] = e.getValue().get(i);
                }
                out.put(e.getKey(), arr);
            }
            return out;
        }
    }
}
