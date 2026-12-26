import org.deseq2.analysis.GeneralDesignAnalysis;
import org.deseq2.math.RDpq;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.util.ArrayList;
import java.util.List;

/**
 * Bit-level check of GeneralDesignAnalysis (the general-design DESeq()
 * equivalent) against the dump produced by oracle/general_design_oracle.R
 * (real DESeq2 1.34.0 in WSL R 4.1.2).
 *
 * Usage: java GeneralDesignBitsCheck <goldenDir> <caseId> [<caseId>...]
 *   or  java GeneralDesignBitsCheck <goldenDir> ALL
 *
 * Comparison rule (T11 convention): values are equal when their raw bits are
 * equal; any NaN (including R's NA 0x7ff00000000007a2) equals any other NaN.
 * Signed zeros are distinct.
 */
public class GeneralDesignBitsCheck {

    static long compared = 0;
    static long mismatches = 0;
    static final List<String> reports = new ArrayList<>();
    static long maxReports = 25;

    static boolean eq(double a, double b) {
        compared++;
        if (Double.isNaN(a) && Double.isNaN(b)) {
            return true;
        }
        return Double.doubleToRawLongBits(a) == Double.doubleToRawLongBits(b);
    }

    static void cmp(String what, double[] ref, double[] got, boolean[] skip) {
        if (ref.length != got.length) {
            mismatches++;
            report(what + " LENGTH ref=" + ref.length + " got=" + got.length);
            return;
        }
        for (int i = 0; i < ref.length; i++) {
            if (skip != null && skip[i]) {
                continue;
            }
            if (!eq(ref[i], got[i])) {
                mismatches++;
                if (reports.size() < maxReports) {
                    report(what + "[" + i + "] ref=" + hex(ref[i]) + " (" + ref[i]
                            + ") got=" + hex(got[i]) + " (" + got[i] + ")");
                }
            }
        }
    }

    /** ref is [coefficient][gene] (the dump order); got is [gene][coefficient]. */
    static void cmp2d(String what, double[][] ref, double[][] got, int rows, int cols,
                      boolean[] skipRows) {
        for (int j = 0; j < cols; j++) {
            double[] r = ref[j];
            double[] g = new double[rows];
            for (int i = 0; i < rows; i++) {
                g[i] = got[i][j];
            }
            cmp(what + ":c" + j, r, g, skipRows);
        }
    }

    static void report(String s) {
        reports.add(s);
    }

    static String hex(double v) {
        return Long.toHexString(Double.doubleToRawLongBits(v));
    }

    // ------------------------------------------------------------------

    static final class Case {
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
        double[][] mm;          // samples x p (row-major)
        double[][] reduced;     // samples x pRed
        int pRed;
        // outputs
        ByteBuffer out;
    }

    static final long R_NA = 0x7ff00000000007a2L;

    public static void main(String[] args) throws Exception {
        String dir = args[0];
        List<String> cases = new ArrayList<>();
        if (args.length >= 2 && args[1].equals("ALL")) {
            File[] files = new File(dir).listFiles((d, n) -> n.endsWith(".in.bin"));
            java.util.Arrays.sort(files);
            for (File f : files) {
                cases.add(f.getName().replace(".in.bin", ""));
            }
        } else {
            for (int i = 1; i < args.length; i++) {
                cases.add(args[i]);
            }
        }
        if (args.length >= 3 && args[2].matches("\\d+")) {
            maxReports = Long.parseLong(args[2]);
        }

        long totalCompared = 0;
        long totalMismatch = 0;
        for (String id : cases) {
            compared = 0;
            mismatches = 0;
            reports.clear();
            runCase(dir, id);
            System.out.println("CASE " + id + ": values compared " + compared
                    + ", mismatches " + mismatches);
            for (String r : reports) {
                System.out.println("   " + r);
            }
            totalCompared += compared;
            totalMismatch += mismatches;
        }
        System.out.println("TOTAL: values compared " + totalCompared
                + ", mismatches " + totalMismatch);
        System.out.println(totalMismatch == 0 ? "CHECK_OK" : "CHECK_FAILED");
        if (totalMismatch != 0) {
            System.exit(1);
        }
    }

    static Case readCase(String dir, String id) throws IOException {
        ByteBuffer b = map(new File(dir, id + ".in.bin"));
        Case c = new Case();
        c.genes = b.getInt();
        c.samples = b.getInt();
        c.p = b.getInt();
        c.hasNF = b.getInt() != 0;
        c.hasW = b.getInt() != 0;
        c.hasSF = b.getInt() != 0;
        c.poscounts = b.getInt() != 0;
        c.useT = b.getInt() != 0;
        c.lrt = b.getInt() != 0;
        c.fitLocal = b.getInt() != 0;
        c.heuristic2lvl = b.getInt() != 0;
        int nv = b.getInt();
        c.varCoef = new int[nv];
        c.varContrast = new double[nv][];
        c.varLfcThreshold = new double[nv];
        c.varAlt = new int[nv];
        for (int v = 0; v < nv; v++) {
            c.varCoef[v] = b.getInt();
            boolean hasContrast = b.getInt() != 0;
            c.varContrast[v] = hasContrast ? new double[c.p] : null;
            if (hasContrast) {
                for (int j = 0; j < c.p; j++) {
                    c.varContrast[v][j] = b.getDouble();
                }
            }
            c.varLfcThreshold[v] = b.getDouble();
            c.varAlt[v] = b.getInt();
        }
        c.counts = readIntMatrix(b, c.genes, c.samples);
        if (c.hasNF) c.nf = readMatrixRowMajor(b, c.genes, c.samples);
        if (c.hasSF) c.sf = readVec(b, c.samples);
        if (c.hasW) c.w = readMatrixRowMajor(b, c.genes, c.samples);
        c.mm = readMatrixRowMajor(b, c.samples, c.p);
        if (c.lrt) {
            c.pRed = b.getInt();
            c.reduced = readMatrixRowMajor(b, c.samples, c.pRed);
        }
        c.out = map(new File(dir, id + ".out.bin"));
        return c;
    }

    static ByteBuffer map(File f) throws IOException {
        try (FileChannel ch = new FileInputStream(f).getChannel()) {
            return ch.map(FileChannel.MapMode.READ_ONLY, 0, ch.size())
                    .order(ByteOrder.LITTLE_ENDIAN);
        }
    }

    /** R column-major doubles -> row-major int[counts]. */
    static int[][] readIntMatrix(ByteBuffer b, int rows, int cols) {
        double[] colMajor = new double[rows * cols];
        for (int k = 0; k < rows * cols; k++) {
            colMajor[k] = b.getDouble();
        }
        int[][] m = new int[rows][cols];
        for (int j = 0; j < cols; j++) {
            for (int i = 0; i < rows; i++) {
                m[i][j] = (int) colMajor[j * rows + i];
            }
        }
        return m;
    }

    static double[][] readMatrixRowMajor(ByteBuffer b, int rows, int cols) {
        double[] colMajor = new double[rows * cols];
        for (int k = 0; k < rows * cols; k++) {
            colMajor[k] = b.getDouble();
        }
        double[][] m = new double[rows][cols];
        for (int j = 0; j < cols; j++) {
            for (int i = 0; i < rows; i++) {
                m[i][j] = colMajor[j * rows + i];
            }
        }
        return m;
    }

    static double[] readVec(ByteBuffer b, int n) {
        double[] v = new double[n];
        for (int i = 0; i < n; i++) {
            v[i] = b.getDouble();
        }
        return v;
    }

    /** Length-prefixed section reader; pads to expect with NaN and skips extras. */
    static double[] readSecPad(ByteBuffer b, int expect) {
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

    static double[][] readMatrixSec(ByteBuffer b, int rows, int cols) {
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

    static void runCase(String dir, String id) throws Exception {
        Case c = readCase(dir, id);
        int G = c.genes, M = c.samples, p = c.p;

        List<String> geneNames = new ArrayList<>();
        for (int i = 1; i <= G; i++) {
            geneNames.add("g" + i);
        }
        List<String> sampleNames = new ArrayList<>();
        for (int s = 1; s <= M; s++) {
            sampleNames.add("s" + s);
        }

        // ---- read every reference section up front ----
        double[] sfRef = readSecPad(c.out, M);
        double[] baseMeanRef = readSecPad(c.out, G);
        double[] baseVarRef = readSecPad(c.out, G);
        double[] allZeroRef = readSecPad(c.out, G);
        boolean[] nzSkip = new boolean[G];
        for (int i = 0; i < G; i++) {
            nzSkip[i] = !Double.isNaN(allZeroRef[i]) && allZeroRef[i] != 0;
        }
        double[] wfRef = c.hasW ? readSecPad(c.out, G) : null;
        double[] wMaxRef = c.hasW ? readSecPad(c.out, G * M) : null;
        double[] alphaInitRef = readSecPad(c.out, G);
        double[] muGeneRef = readSecPad(c.out, G * M);
        double[] dgeRef = readSecPad(c.out, G);
        double[] dgiRef = readSecPad(c.out, G);
        double[] dfitRef = readSecPad(c.out, G);
        double[] dIterRef = readSecPad(c.out, G);
        double[] dmapRef = readSecPad(c.out, G);
        double[] doutRef = readSecPad(c.out, G);
        double[] dispRef = readSecPad(c.out, G);
        double vleRef = readSecPad(c.out, 1)[0];
        double dpvRef = readSecPad(c.out, 1)[0];
        double[] muRef = readSecPad(c.out, G * M);
        double[] hRef = readSecPad(c.out, G * M);
        double[] cooksRef = readSecPad(c.out, G * M);
        double[] robustRef = readSecPad(c.out, G);
        double[] maxCooksRef = readSecPad(c.out, G);
        double[][] betaRef = new double[p][];
        double[][] seRef = new double[p][];
        for (int j = 0; j < p; j++) {
            betaRef[j] = readSecPad(c.out, G);
            seRef[j] = readSecPad(c.out, G);
        }
        double[][] statRef = null;
        double[][] pvalRef = null;
        double[] lsRef = null;
        double[] lpRef = null;
        if (!c.lrt) {
            statRef = new double[p][];
            pvalRef = new double[p][];
            for (int j = 0; j < p; j++) {
                statRef[j] = readSecPad(c.out, G);
                pvalRef[j] = readSecPad(c.out, G);
            }
        } else {
            lsRef = readSecPad(c.out, G);
            lpRef = readSecPad(c.out, G);
        }
        double[] convRef = readSecPad(c.out, G);
        double[] iterRef = readSecPad(c.out, G);
        double[] devRef = readSecPad(c.out, G);
        double[] tdfRef = c.useT ? readSecPad(c.out, G) : null;
        int hasRefitRef = c.out.getInt();
        boolean refitRef = hasRefitRef != 0;
        double cutoffRef = 0;
        double[] repRef = null;
        double[] trimRef = null;
        double[] newCountsRef = null;
        double[] replRef = null;
        if (refitRef) {
            cutoffRef = readSecPad(c.out, 1)[0];
            repRef = readSecPad(c.out, G);
            trimRef = readSecPad(c.out, G);
            newCountsRef = readSecPad(c.out, G * M);
            replRef = readSecPad(c.out, M);
        }
        int nvOut = c.out.getInt();

        // ---- run the pipeline once and compare everything ----
        GeneralDesignAnalysis.Config cfg = makeConfig(c, geneNames, sampleNames, 0);
        GeneralDesignAnalysis.Analysis run = GeneralDesignAnalysis.run(cfg);

        cmp(id + ".sizeFactors", sfRef, run.sizeFactors, null);
        cmp(id + ".baseMean", baseMeanRef, run.baseMean, null);
        cmp(id + ".baseVar", baseVarRef, run.baseVar, null);
        cmp(id + ".allZero", allZeroRef, toDouble(run.allZero), null);
        if (c.hasW) {
            cmp(id + ".weightsFail", wfRef, toDouble(run.weightsFail), null);
            cmp(id + ".weightsMax", wMaxRef, flatten(run.weightsMax), null);
        }
        cmp(id + ".alphaInit", alphaInitRef, run.alphaInit, nzSkip);
        cmp(id + ".muGeneEst", muGeneRef, flatten(run.muGeneEst), null);
        cmp(id + ".dispGeneEst", dgeRef, run.dispGeneEst, null);
        cmp(id + ".dispGeneIter", dgiRef, run.dispGeneIter, null);
        cmp(id + ".dispFit", dfitRef, run.dispFit, null);
        cmp(id + ".dispIterMAP", dIterRef, run.dispIterMAP, null);
        cmp(id + ".dispMAP", dmapRef, run.dispMAP, null);
        cmp(id + ".dispOutlier", doutRef, toDouble(run.dispOutlier), nzSkip);
        cmp(id + ".dispersion", dispRef, run.dispersion, null);
        if (!eq(vleRef, run.varLogDispEsts)) {
            mismatches++;
            report(id + ".varLogDispEsts ref=" + vleRef + " got=" + run.varLogDispEsts);
        }
        if (!eq(dpvRef, run.dispPriorVar)) {
            mismatches++;
            report(id + ".dispPriorVar ref=" + dpvRef + " got=" + run.dispPriorVar);
        }
        cmp(id + ".muAssay", muRef, flatten(run.muAssay), null);
        cmp(id + ".hatAssay", hRef, flatten(run.hatAssay), null);
        cmp(id + ".cooks", cooksRef, flatten(run.cooks), null);
        cmp(id + ".dispRobust", robustRef, run.dispRobust, null);
        cmp(id + ".maxCooks", maxCooksRef, run.maxCooks, null);
        cmp2d(id + ".betaMatrix", betaRef, run.betaMatrixLog2, G, p, null);
        cmp2d(id + ".betaSE", seRef, run.betaSELog2, G, p, null);
        if (!c.lrt) {
            cmp2d(id + ".waldStatistic", statRef, run.waldStatistic, G, p, null);
            cmp2d(id + ".waldPvalue", pvalRef, run.waldPvalue, G, p, null);
        } else {
            cmp(id + ".lrtStatistic", lsRef, run.lrtStatistic, null);
            cmp(id + ".lrtPvalue", lpRef, run.lrtPvalue, null);
        }
        cmp(id + ".betaConv", convRef, toDouble(run.betaConv), nzSkip);
        cmp(id + ".betaIter", iterRef, run.betaIter, null);
        cmp(id + ".deviance", devRef, run.deviance, null);
        if (c.useT) {
            cmp(id + ".tDegreesFreedom", tdfRef, run.tDegreesFreedom, null);
        }
        if (refitRef != run.refitCountsWritten) {
            mismatches++;
            report(id + ".hasRefit ref=" + refitRef + " got=" + run.refitHappened);
        }
        if (refitRef && run.refitCountsWritten) {
            if (!eq(cutoffRef, run.cooksCutoffUsed)) {
                mismatches++;
                report(id + ".cooksCutoff ref=" + cutoffRef + " got=" + run.cooksCutoffUsed);
            }
            cmp(id + ".replace", repRef, toDouble(run.replace), nzSkip);
            cmp(id + ".trimBaseMean", trimRef, run.trimBaseMean, null);
            cmp(id + ".newCounts", newCountsRef, flattenInt(run.newCounts), null);
            cmp(id + ".replaceable", replRef, toDouble(run.replaceable), null);
        }

        // ---- results variants (same pipeline state, different options) ----
        for (int v = 0; v < nvOut; v++) {
            double[] rBase = readSecPad(c.out, G);
            double[] rLfc = readSecPad(c.out, G);
            double[] rSe = readSecPad(c.out, G);
            double[] rStat = readSecPad(c.out, G);
            double[] rP = readSecPad(c.out, G);
            double[] rPadj = readSecPad(c.out, G);
            GeneralDesignAnalysis.Config vcfg = makeConfig(c, geneNames, sampleNames, v);
            org.deseq2.analysis.DESeqResults res = GeneralDesignAnalysis.results(run, vcfg);
            cmp(id + ".res" + v + ".baseMean", rBase, res.getBaseMean(), null);
            cmp(id + ".res" + v + ".log2FoldChange", rLfc, res.getLog2FoldChange(), null);
            cmp(id + ".res" + v + ".lfcSE", rSe, res.getLfcSE(), null);
            cmp(id + ".res" + v + ".stat", rStat, res.getWaldStatistic(), null);
            cmp(id + ".res" + v + ".pvalue", rP, res.getPvalue(), null);
            cmp(id + ".res" + v + ".padj", rPadj, res.getPadj(), null);
        }
    }

    static GeneralDesignAnalysis.Config makeConfig(Case c, List<String> geneNames,
                                                   List<String> sampleNames, int variant) {
        GeneralDesignAnalysis.Config cfg = new GeneralDesignAnalysis.Config();
        cfg.counts = c.counts;
        cfg.modelMatrix = c.mm;
        cfg.modelMatrixNames = new String[c.p];
        for (int j = 0; j < c.p; j++) {
            cfg.modelMatrixNames[j] = "C" + j;
        }
        cfg.normalizationFactors = c.nf;
        cfg.sizeFactors = c.sf;
        cfg.sfType = c.poscounts ? "poscounts" : "ratio";
        cfg.weights = c.w;
        cfg.useT = c.useT;
        cfg.lrt = c.lrt;
        cfg.reducedMatrix = c.reduced;
        cfg.fitType = c.fitLocal ? "local" : "parametric";
        cfg.twoLevelHeuristic = c.heuristic2lvl;
        if (variant >= 0) {
            cfg.coefIndex = c.varCoef[variant];
            cfg.contrast = c.varContrast[variant];
            cfg.lfcThreshold = c.varLfcThreshold[variant];
            String[] alts = {"greaterAbs", "lessAbs", "greater", "less"};
            cfg.altHypothesis = alts[c.varAlt[variant]];
        }
        cfg.geneNames = geneNames;
        cfg.sampleNames = sampleNames;
        return cfg;
    }

    static double[] toDouble(boolean[] b) {
        double[] out = new double[b.length];
        for (int i = 0; i < b.length; i++) {
            out[i] = b[i] ? 1 : 0;
        }
        return out;
    }

    static double[] flatten(double[][] m) {
        int rows = m.length;
        int cols = rows > 0 ? m[0].length : 0;
        double[] out = new double[rows * cols];
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                out[j * rows + i] = m[i][j];   // back to column-major
            }
        }
        return out;
    }

    static double[] flattenInt(int[][] m) {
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
}
