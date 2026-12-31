package org.deseq2.analysis;

import org.junit.Assert;
import org.junit.Test;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

/**
 * Raw-bit goldens for the general-design DESeq() equivalent with a
 * gene-by-sample normalization-factor matrix and observation weights
 * (DESeq2 1.34.0, R 4.1.2, WSL; reproduce with
 * verify/oracle/general_design_oracle.R).
 *
 * The goldens live at verify/golden/general_design/ (walked up from the
 * working directory); the absolute location can be overridden with
 * -Ddeseq2.golden.dir. A missing golden fails the build: nothing is skipped.
 *
 * Comparison rule: raw IEEE-754 bit equality, any NaN (including R's NA
 * 0x7ff00000000007a2) equal to any other NaN, signed zeros distinct.
 */
public class GeneralDesignGoldenTest {

    private static Path goldenDir() {
        String override = System.getProperty("deseq2.golden.dir");
        if (override != null && !override.isEmpty()) {
            Path p = new File(override).toPath();
            if (!Files.isDirectory(p)) {
                throw new IllegalStateException("golden dir override missing: " + override);
            }
            return p;
        }
        Path cwd = new File("").toPath().toAbsolutePath();
        Path p = cwd;
        while (p != null) {
            Path candidate = p.resolve("verify/golden/general_design");
            if (Files.isDirectory(candidate)) {
                return candidate;
            }
            p = p.getParent();
        }
        throw new IllegalStateException("verify/golden/general_design not found from " + cwd);
    }

    private static final class Files {
        static boolean exists(Path p) {
            return java.nio.file.Files.exists(p);
        }

        static boolean isDirectory(Path p) {
            return java.nio.file.Files.isDirectory(p);
        }
    }

    // ------------------------------------------------------------------
    // golden reader (binary layout of general_design_oracle.R)
    // ------------------------------------------------------------------

    private static final class Golden {
        int genes, samples, p;
        boolean hasNF, hasW, hasSF, poscounts, useT, lrt, fitLocal, heuristic2lvl;
        int[] varCoef;
        double[][] varContrast;
        double[] varLfcThreshold;
        int[] varAlt;
        int[][] counts;
        double[][] nf;
        double[] sf;
        double[][] w;
        double[][] mm;
        double[][] reduced;
        int pRed;
        double[] sfRef, baseMeanRef, baseVarRef, allZeroRef;
        double[] wfRef, wMaxRef, alphaInitRef, muGeneRef;
        double[] dgeRef, dgiRef, dfitRef, dIterRef, dmapRef, doutRef, dispRef;
        double varLogRef, priorVarRef;
        double[] muRef, hRef, cooksRef, robustRef, maxCooksRef;
        double[][] betaRef, seRef, statRef, pvalRef;
        double[] lsRef, lpRef, convRef, iterRef, devRef, tdfRef;
        boolean refitRef;
        double cutoffRef;
        double[] repRef, trimRef, newCountsRef, replRef;
        double[][] resRef;
    }

    /** Length-prefixed section reader; pads to expect with NaN and skips extras. */
    private static double[] readSecPad(ByteBuffer b, int expect) {
        int len = b.getInt();
        double[] v = new double[expect];
        java.util.Arrays.fill(v, Double.NaN);
        int n = Math.min(len, expect);
        for (int i = 0; i < n; i++) {
            v[i] = b.getDouble();
        }
        for (int i = expect; i < len; i++) {
            b.getDouble();
        }
        return v;
    }

    private static double[][] readMatrixSec(ByteBuffer b, int rows, int cols) {
        int len = b.getInt();
        double[] cm = new double[rows * cols];
        java.util.Arrays.fill(cm, Double.NaN);
        int take = Math.min(len, rows * cols);
        for (int k = 0; k < take; k++) {
            cm[k] = b.getDouble();
        }
        for (int k = rows * cols; k < len; k++) {
            b.getDouble();
        }
        double[][] m = new double[rows][cols];
        for (int j = 0; j < cols; j++) {
            for (int i = 0; i < rows; i++) {
                m[i][j] = cm[j * rows + i];
            }
        }
        return m;
    }

    private static Golden read(String dir, String id) throws IOException {
        ByteBuffer in = map(new File(dir, id + ".in.bin"));
        Golden g = new Golden();
        g.genes = in.getInt();
        g.samples = in.getInt();
        g.p = in.getInt();
        g.hasNF = in.getInt() != 0;
        g.hasW = in.getInt() != 0;
        g.hasSF = in.getInt() != 0;
        g.poscounts = in.getInt() != 0;
        g.useT = in.getInt() != 0;
        g.lrt = in.getInt() != 0;
        g.fitLocal = in.getInt() != 0;
        g.heuristic2lvl = in.getInt() != 0;
        int nv = in.getInt();
        g.varCoef = new int[nv];
        g.varContrast = new double[nv][];
        g.varLfcThreshold = new double[nv];
        g.varAlt = new int[nv];
        for (int v = 0; v < nv; v++) {
            g.varCoef[v] = in.getInt();
            boolean hasContrast = in.getInt() != 0;
            g.varContrast[v] = hasContrast ? new double[g.p] : null;
            if (hasContrast) {
                for (int j = 0; j < g.p; j++) {
                    g.varContrast[v][j] = in.getDouble();
                }
            }
            g.varLfcThreshold[v] = in.getDouble();
            g.varAlt[v] = in.getInt();
        }
        g.counts = readIntMatrix(in, g.genes, g.samples);
        if (g.hasNF) g.nf = readMatrixRowMajor(in, g.genes, g.samples);
        if (g.hasSF) g.sf = readVec(in, g.samples);
        if (g.hasW) g.w = readMatrixRowMajor(in, g.genes, g.samples);
        g.mm = readMatrixRowMajor(in, g.samples, g.p);
        if (g.lrt) {
            g.pRed = in.getInt();
            g.reduced = readMatrixRowMajor(in, g.samples, g.pRed);
        }

        ByteBuffer out = map(new File(dir, id + ".out.bin"));
        int G = g.genes, M = g.samples, p = g.p;
        g.sfRef = readSecPad(out, M);
        g.baseMeanRef = readSecPad(out, G);
        g.baseVarRef = readSecPad(out, G);
        g.allZeroRef = readSecPad(out, G);
        if (g.hasW) {
            g.wfRef = readSecPad(out, G);
            g.wMaxRef = readSecPad(out, G * M);
        }
        g.alphaInitRef = readSecPad(out, G);
        g.muGeneRef = readSecPad(out, G * M);
        g.dgeRef = readSecPad(out, G);
        g.dgiRef = readSecPad(out, G);
        g.dfitRef = readSecPad(out, G);
        g.dIterRef = readSecPad(out, G);
        g.dmapRef = readSecPad(out, G);
        g.doutRef = readSecPad(out, G);
        g.dispRef = readSecPad(out, G);
        g.varLogRef = readSecPad(out, 1)[0];
        g.priorVarRef = readSecPad(out, 1)[0];
        g.muRef = readSecPad(out, G * M);
        g.hRef = readSecPad(out, G * M);
        g.cooksRef = readSecPad(out, G * M);
        g.robustRef = readSecPad(out, G);
        g.maxCooksRef = readSecPad(out, G);
        g.betaRef = new double[p][];
        g.seRef = new double[p][];
        for (int j = 0; j < p; j++) {
            g.betaRef[j] = readSecPad(out, G);
            g.seRef[j] = readSecPad(out, G);
        }
        if (!g.lrt) {
            g.statRef = new double[p][];
            g.pvalRef = new double[p][];
            for (int j = 0; j < p; j++) {
                g.statRef[j] = readSecPad(out, G);
                g.pvalRef[j] = readSecPad(out, G);
            }
        } else {
            g.lsRef = readSecPad(out, G);
            g.lpRef = readSecPad(out, G);
        }
        g.convRef = readSecPad(out, G);
        g.iterRef = readSecPad(out, G);
        g.devRef = readSecPad(out, G);
        if (g.useT) g.tdfRef = readSecPad(out, G);
        g.refitRef = out.getInt() != 0;
        if (g.refitRef) {
            g.cutoffRef = readSecPad(out, 1)[0];
            g.repRef = readSecPad(out, G);
            g.trimRef = readSecPad(out, G);
            g.newCountsRef = readSecPad(out, G * M);
            g.replRef = readSecPad(out, M);
        }
        int nvOut = out.getInt();
        g.resRef = new double[6 * nvOut][];
        for (int v = 0; v < nvOut; v++) {
            for (int k = 0; k < 6; k++) {
                g.resRef[6 * v + k] = readSecPad(out, G);
            }
        }
        return g;
    }

    private static ByteBuffer map(File f) throws IOException {
        try (FileChannel ch = new FileInputStream(f).getChannel()) {
            return ch.map(FileChannel.MapMode.READ_ONLY, 0, ch.size())
                    .order(ByteOrder.LITTLE_ENDIAN);
        }
    }

    private static int[][] readIntMatrix(ByteBuffer b, int rows, int cols) {
        double[] cm = new double[rows * cols];
        for (int k = 0; k < rows * cols; k++) {
            cm[k] = b.getDouble();
        }
        int[][] m = new int[rows][cols];
        for (int j = 0; j < cols; j++) {
            for (int i = 0; i < rows; i++) {
                m[i][j] = (int) cm[j * rows + i];
            }
        }
        return m;
    }

    private static double[][] readMatrixRowMajor(ByteBuffer b, int rows, int cols) {
        double[] cm = new double[rows * cols];
        for (int k = 0; k < rows * cols; k++) {
            cm[k] = b.getDouble();
        }
        double[][] m = new double[rows][cols];
        for (int j = 0; j < cols; j++) {
            for (int i = 0; i < rows; i++) {
                m[i][j] = cm[j * rows + i];
            }
        }
        return m;
    }

    private static double[] readVec(ByteBuffer b, int n) {
        double[] v = new double[n];
        for (int i = 0; i < n; i++) {
            v[i] = b.getDouble();
        }
        return v;
    }

    // ------------------------------------------------------------------
    // comparison
    // ------------------------------------------------------------------

    private static boolean bitsEq(double a, double b) {
        if (Double.isNaN(a) && Double.isNaN(b)) {
            return true;
        }
        return Double.doubleToRawLongBits(a) == Double.doubleToRawLongBits(b);
    }

    private static void cmp(String what, double[] ref, double[] got, boolean[] skip,
                            long[] counter, List<String> fails) {
        Assert.assertEquals(what + " length", ref.length, got.length);
        for (int i = 0; i < ref.length; i++) {
            if (skip != null && skip[i]) {
                continue;
            }
            counter[0]++;
            if (!bitsEq(ref[i], got[i])) {
                fails.add(what + "[" + i + "] ref=" + ref[i] + " got=" + got[i]);
            }
        }
    }

    /** ref is [coefficient][gene] (the dump order); got is [gene][coefficient]. */
    private static void cmp2d(String what, double[][] ref, double[][] got, int rows, int cols,
                              long[] counter, List<String> fails) {
        for (int j = 0; j < cols; j++) {
            double[] r = ref[j];
            double[] g = new double[rows];
            for (int i = 0; i < rows; i++) {
                g[i] = got[i][j];
            }
            cmp(what + ":c" + j, r, g, null, counter, fails);
        }
    }

    private static double[] toDouble(boolean[] b) {
        double[] out = new double[b.length];
        for (int i = 0; i < b.length; i++) {
            out[i] = b[i] ? 1 : 0;
        }
        return out;
    }

    private static double[] flatten(double[][] m) {
        int rows = m.length;
        int cols = rows > 0 ? m[0].length : 0;
        double[] out = new double[rows * cols];
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                out[j * rows + i] = m[i][j];
            }
        }
        return out;
    }

    private static double[] flattenInt(int[][] m) {
        int rows = m.length;
        int cols = rows > 0 ? m[0].length : 0;
        double[] out = new double[rows * cols];
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                out[j * rows + i] = m[i][j];
            }
        }
        return out;
    }

    /** Runs one golden case and asserts bit equality on every section. */
    private void checkCase(String id) throws IOException {
        Path dir = goldenDir();
        if (!Files.exists(dir.resolve(id + ".in.bin"))) {
            throw new IllegalStateException("golden case missing: " + id);
        }
        Golden g = read(dir.toString(), id);
        int G = g.genes, M = g.samples, p = g.p;

        GeneralDesignAnalysis.Config cfg = new GeneralDesignAnalysis.Config();
        cfg.counts = g.counts;
        cfg.modelMatrix = g.mm;
        cfg.modelMatrixNames = new String[p];
        for (int j = 0; j < p; j++) {
            cfg.modelMatrixNames[j] = "C" + j;
        }
        cfg.normalizationFactors = g.nf;
        cfg.sizeFactors = g.sf;
        cfg.sfType = g.poscounts ? "poscounts" : "ratio";
        cfg.weights = g.w;
        cfg.useT = g.useT;
        cfg.lrt = g.lrt;
        cfg.reducedMatrix = g.reduced;
        cfg.fitType = g.fitLocal ? "local" : "parametric";
        cfg.twoLevelHeuristic = g.heuristic2lvl;
        List<String> geneNames = new ArrayList<>();
        for (int i = 1; i <= G; i++) {
            geneNames.add("g" + i);
        }
        List<String> sampleNames = new ArrayList<>();
        for (int s = 1; s <= M; s++) {
            sampleNames.add("s" + s);
        }
        cfg.geneNames = geneNames;
        cfg.sampleNames = sampleNames;

        GeneralDesignAnalysis.Analysis run = GeneralDesignAnalysis.run(cfg);

        long[] counter = {0};
        List<String> fails = new ArrayList<>();
        boolean[] nzSkip = new boolean[G];
        for (int i = 0; i < G; i++) {
            nzSkip[i] = !Double.isNaN(g.allZeroRef[i]) && g.allZeroRef[i] != 0;
        }
        cmp(id + ".sizeFactors", g.sfRef, run.sizeFactors, null, counter, fails);
        cmp(id + ".baseMean", g.baseMeanRef, run.baseMean, null, counter, fails);
        cmp(id + ".baseVar", g.baseVarRef, run.baseVar, null, counter, fails);
        cmp(id + ".allZero", g.allZeroRef, toDouble(run.allZero), null, counter, fails);
        if (g.hasW) {
            cmp(id + ".weightsFail", g.wfRef, toDouble(run.weightsFail), null, counter, fails);
            cmp(id + ".weightsMax", g.wMaxRef, flatten(run.weightsMax), null, counter, fails);
        }
        cmp(id + ".alphaInit", g.alphaInitRef, run.alphaInit, nzSkip, counter, fails);
        cmp(id + ".muGeneEst", g.muGeneRef, flatten(run.muGeneEst), null, counter, fails);
        cmp(id + ".dispGeneEst", g.dgeRef, run.dispGeneEst, null, counter, fails);
        cmp(id + ".dispGeneIter", g.dgiRef, run.dispGeneIter, null, counter, fails);
        cmp(id + ".dispFit", g.dfitRef, run.dispFit, null, counter, fails);
        cmp(id + ".dispIterMAP", g.dIterRef, run.dispIterMAP, null, counter, fails);
        cmp(id + ".dispMAP", g.dmapRef, run.dispMAP, null, counter, fails);
        cmp(id + ".dispOutlier", g.doutRef, toDouble(run.dispOutlier), nzSkip, counter, fails);
        cmp(id + ".dispersion", g.dispRef, run.dispersion, null, counter, fails);
        cmp(id + ".varLogDispEsts", new double[]{g.varLogRef},
                new double[]{run.varLogDispEsts}, null, counter, fails);
        cmp(id + ".dispPriorVar", new double[]{g.priorVarRef},
                new double[]{run.dispPriorVar}, null, counter, fails);
        cmp(id + ".muAssay", g.muRef, flatten(run.muAssay), null, counter, fails);
        cmp(id + ".hatAssay", g.hRef, flatten(run.hatAssay), null, counter, fails);
        cmp(id + ".cooks", g.cooksRef, flatten(run.cooks), null, counter, fails);
        cmp(id + ".dispRobust", g.robustRef, run.dispRobust, null, counter, fails);
        cmp(id + ".maxCooks", g.maxCooksRef, run.maxCooks, null, counter, fails);
        cmp2d(id + ".betaMatrix", g.betaRef, run.betaMatrixLog2, G, p, counter, fails);
        cmp2d(id + ".betaSE", g.seRef, run.betaSELog2, G, p, counter, fails);
        if (!g.lrt) {
            cmp2d(id + ".waldStatistic", g.statRef, run.waldStatistic, G, p, counter, fails);
            cmp2d(id + ".waldPvalue", g.pvalRef, run.waldPvalue, G, p, counter, fails);
        } else {
            cmp(id + ".lrtStatistic", g.lsRef, run.lrtStatistic, null, counter, fails);
            cmp(id + ".lrtPvalue", g.lpRef, run.lrtPvalue, null, counter, fails);
        }
        cmp(id + ".betaConv", g.convRef, toDouble(run.betaConv), nzSkip, counter, fails);
        cmp(id + ".betaIter", g.iterRef, run.betaIter, null, counter, fails);
        cmp(id + ".deviance", g.devRef, run.deviance, null, counter, fails);
        if (g.useT) {
            cmp(id + ".tDegreesFreedom", g.tdfRef, run.tDegreesFreedom, null, counter, fails);
        }
        Assert.assertEquals(id + ".hasRefit", g.refitRef, run.refitCountsWritten);
        if (g.refitRef && run.refitCountsWritten) {
            cmp(id + ".cooksCutoff", new double[]{g.cutoffRef},
                    new double[]{run.cooksCutoffUsed}, null, counter, fails);
            cmp(id + ".replace", g.repRef, toDouble(run.replace), nzSkip, counter, fails);
            cmp(id + ".trimBaseMean", g.trimRef, run.trimBaseMean, null, counter, fails);
            cmp(id + ".newCounts", g.newCountsRef, flattenInt(run.newCounts), null, counter, fails);
            cmp(id + ".replaceable", g.replRef, toDouble(run.replaceable), null, counter, fails);
        }
        int nv = g.varCoef.length;
        String[] alts = {"greaterAbs", "lessAbs", "greater", "less"};
        for (int v = 0; v < nv; v++) {
            GeneralDesignAnalysis.Config vcfg = new GeneralDesignAnalysis.Config();
            vcfg.counts = cfg.counts;
            vcfg.modelMatrix = cfg.modelMatrix;
            vcfg.modelMatrixNames = cfg.modelMatrixNames;
            vcfg.normalizationFactors = cfg.normalizationFactors;
            vcfg.sizeFactors = cfg.sizeFactors;
            vcfg.sfType = cfg.sfType;
            vcfg.weights = cfg.weights;
            vcfg.useT = cfg.useT;
            vcfg.lrt = cfg.lrt;
            vcfg.reducedMatrix = cfg.reducedMatrix;
            vcfg.fitType = cfg.fitType;
            vcfg.twoLevelHeuristic = cfg.twoLevelHeuristic;
            vcfg.geneNames = cfg.geneNames;
            vcfg.sampleNames = cfg.sampleNames;
            vcfg.coefIndex = g.varCoef[v];
            vcfg.contrast = g.varContrast[v];
            vcfg.lfcThreshold = g.varLfcThreshold[v];
            vcfg.altHypothesis = alts[g.varAlt[v]];
            DESeqResults res = GeneralDesignAnalysis.results(run, vcfg);
            cmp(id + ".res" + v + ".baseMean", g.resRef[6 * v], res.getBaseMean(),
                    null, counter, fails);
            cmp(id + ".res" + v + ".log2FoldChange", g.resRef[6 * v + 1], res.getLog2FoldChange(),
                    null, counter, fails);
            cmp(id + ".res" + v + ".lfcSE", g.resRef[6 * v + 2], res.getLfcSE(),
                    null, counter, fails);
            cmp(id + ".res" + v + ".stat", g.resRef[6 * v + 3], res.getWaldStatistic(),
                    null, counter, fails);
            cmp(id + ".res" + v + ".pvalue", g.resRef[6 * v + 4], res.getPvalue(),
                    null, counter, fails);
            cmp(id + ".res" + v + ".padj", g.resRef[6 * v + 5], res.getPadj(),
                    null, counter, fails);
        }
        if (!fails.isEmpty()) {
            StringBuilder sb = new StringBuilder(id + ": " + fails.size()
                    + " bit mismatches of " + counter[0] + " values; first failures:\n");
            for (int i = 0; i < Math.min(fails.size(), 10); i++) {
                sb.append("  ").append(fails.get(i)).append('\n');
            }
            Assert.fail(sb.toString());
        }
    }

    // ------------------------------------------------------------------

    @Test
    public void aTwoGroupPlain() throws IOException {
        checkCase("a_twogroup");
    }

    @Test
    public void bNormalizationFactorsOnly() throws IOException {
        checkCase("b_nf");
    }

    @Test
    public void cWeightsOnly() throws IOException {
        checkCase("c_weights");
    }

    @Test
    public void dNfAndWeights() throws IOException {
        checkCase("d_nf_weights");
    }

    @Test
    public void a2BatchCondition() throws IOException {
        checkCase("a_batch");
    }

    @Test
    public void d2BatchConditionNfWeights() throws IOException {
        checkCase("d_batch_nf_weights");
    }

    @Test
    public void eContinuousCovariateWeights() throws IOException {
        checkCase("e_continuous_w");
    }

    @Test
    public void fInteractionDesign() throws IOException {
        checkCase("f_interaction");
    }

    @Test
    public void gInterceptOnly() throws IOException {
        checkCase("g_intercept");
    }

    @Test
    public void hUseTWeights() throws IOException {
        checkCase("h_useT_weights");
    }

    @Test
    public void mUseTRefit() throws IOException {
        checkCase("m_useT_refit");
    }

    @Test
    public void nLrtRefit() throws IOException {
        checkCase("n_lrt_refit");
    }

    @Test
    public void wide48LrtRefit() throws IOException {
        checkCase("wide48_lrt_refit");
    }

    @Test
    public void wide48LrtUsesStoredCooksWithoutRefit() throws IOException {
        Golden g = read(goldenDir().toString(), "wide48_lrt_refit");
        GeneralDesignAnalysis.Config cfg = new GeneralDesignAnalysis.Config();
        cfg.counts = g.counts;
        cfg.modelMatrix = g.mm;
        cfg.reducedMatrix = g.reduced;
        cfg.lrt = true;
        cfg.minReplicatesForReplace = 49;
        GeneralDesignAnalysis.Analysis run = GeneralDesignAnalysis.run(cfg);
        Assert.assertFalse(run.refitHappened);
        Assert.assertNull(run.refitCooksForFilter);

        // All four cells have 12 samples. The frozen unzeroed R Cook's assay
        // and cutoff reproduce the R p-value NA mask with replacement disabled.
        List<Integer> mismatches = new ArrayList<>();
        double[] pvalue = run.results.getPvalue();
        for (int i = 0; i < g.genes; i++) {
            double maxCook = Double.NEGATIVE_INFINITY;
            for (int s = 0; s < g.samples; s++) {
                maxCook = Math.max(maxCook, g.cooksRef[s * g.genes + i]);
            }
            boolean expectedNA = g.allZeroRef[i] == 1.0 || maxCook > g.cutoffRef;
            if (expectedNA != Double.isNaN(pvalue[i])) {
                mismatches.add(i + 1);
            }
        }
        Assert.assertTrue("Wrong p-value NA mask at 1-based rows " + mismatches, mismatches.isEmpty());
    }

    @Test
    public void oCrPow() throws IOException {
        checkCase("o_cr_pow");
    }

    @Test
    public void iRefitWithoutOutliers() throws IOException {
        checkCase("i_refit");
    }

    @Test
    public void jLrtPlain() throws IOException {
        checkCase("j_lrt");
    }

    @Test
    public void kLrtWeights() throws IOException {
        checkCase("k_lrt_weights");
    }

    @Test
    public void lPoscountsSizeFactors() throws IOException {
        checkCase("l_poscounts");
    }
}
