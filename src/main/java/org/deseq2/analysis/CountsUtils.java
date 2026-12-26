package org.deseq2.analysis;

import org.deseq2.math.GlibcLog2;
import org.deseq2.math.RMath;
import org.deseq2.math.X87Sum;

/** Count-space utilities for genes (rows) by samples (columns), DESeq2 helper.R. */
public final class CountsUtils {

    private CountsUtils() {
    }

    /** Robust FPM without an avgTxLength assay. */
    public static double[][] fpm(int[][] counts, double[] sizeFactors) {
        return fpm(counts, sizeFactors, true);
    }

    /**
     * helper.R:363-376. Robust library sizes use sf * exp(mean(log(colSums(k))));
     * null factors request automatic ratio estimation. With robust=false the
     * factors are ignored, and library sizes are just the column sums.
     */
    public static double[][] fpm(int[][] counts, double[] sizeFactors, boolean robust) {
        return fpm(counts, sizeFactors, robust, null);
    }

    private static double[][] fpm(int[][] counts, double[] sizeFactors, boolean robust, double[][] avgTxLength) {
        int m = sampleCount(counts);
        if (avgTxLength != null) checkPositiveMatrix(avgTxLength, counts.length, m, "avgTxLength");
        double[] library = new double[m];
        for (int j = 0; j < m; j++) {
            for (int[] row : counts) library[j] += row[j];
        }
        if (robust && avgTxLength == null) {
            if (sizeFactors == null) sizeFactors = SizeFactorEstimator.estimateSizeFactorsForMatrix(counts);
            if (sizeFactors.length != m) throw new IllegalArgumentException("Expected one size factor per sample");
            for (int j = 0; j < m; j++) library[j] = RMath.glog(library[j]);
            double gm = RMath.gexp(X87Sum.rMean(library));
            for (int j = 0; j < m; j++) library[j] = sizeFactors[j] * gm;
        }
        double[][] out = new double[counts.length][m];
        for (int i = 0; i < counts.length; i++) {
            for (int j = 0; j < m; j++) out[i][j] = 1e6 * (counts[i][j] / library[j]);
        }
        return out;
    }

    /**
     * FPM with an avgTxLength assay uses raw library sizes for BOTH robust settings.
     * Lengths (bp, genes by samples) enter the calculation only at the FPKM step.
     */
    public static double[][] fpmAvgTxLength(int[][] counts, double[][] avgTxLength, boolean robust) {
        if (avgTxLength == null) throw new IllegalArgumentException("Missing avgTxLength");
        return fpm(counts, null, robust, avgTxLength);
    }

    /** Legacy kilobase API: fpm / geneLengthKb. Do not convert through base pairs. */
    public static double[][] fpkm(int[][] counts, double[] sizeFactors, double[] geneLengthKb) {
        double[][] f = fpm(counts, sizeFactors);
        for (int i = 0; i < f.length; i++) {
            for (int j = 0; j < f[i].length; j++) {
                f[i][j] /= geneLengthKb[i];
            }
        }
        return f;
    }

    /** Robust FPKM with one length in base pairs per gene. */
    public static double[][] fpkmBasepairs(int[][] counts, double[] sizeFactors, double[] basepairs) {
        return fpkmBasepairs(counts, sizeFactors, basepairs, true);
    }

    /** helper.R:307: divide FPM by base pairs BEFORE multiplying by 1000. */
    public static double[][] fpkmBasepairs(int[][] counts, double[] sizeFactors, double[] basepairs,
                                           boolean robust) {
        if (basepairs == null || basepairs.length != counts.length) {
            throw new IllegalArgumentException("Expected one basepair length per gene");
        }
        double[][] f = fpm(counts, sizeFactors, robust);
        for (int i = 0; i < f.length; i++) {
            if (!Double.isFinite(basepairs[i]) || basepairs[i] <= 0) {
                throw new IllegalArgumentException("Basepair lengths must be finite and positive");
            }
            for (int j = 0; j < f[i].length; j++) f[i][j] = 1e3 * (f[i][j] / basepairs[i]);
        }
        return f;
    }

    /** Robust FPKM with a gene-by-sample average transcript length assay (bp). */
    public static double[][] fpkmAvgTxLength(int[][] counts, double[][] avgTxLength) {
        return fpkmAvgTxLength(counts, avgTxLength, true);
    }

    /**
     * helper.R:276-287: multiply raw FPM by 1000 BEFORE dividing by avgTxLength.
     * Robust mode estimates fresh ratio factors on this fractional expression
     * matrix, not on the original counts and not on rounded expression values.
     */
    public static double[][] fpkmAvgTxLength(int[][] counts, double[][] avgTxLength, boolean robust) {
        double[][] exprs = fpmAvgTxLength(counts, avgTxLength, robust);
        for (int i = 0; i < exprs.length; i++) {
            for (int j = 0; j < exprs[i].length; j++) exprs[i][j] = 1e3 * exprs[i][j] / avgTxLength[i][j];
        }
        if (robust) {
            double[] sf = SizeFactorEstimator.estimateSizeFactorsForMatrix(exprs);
            for (double[] row : exprs) {
                for (int j = 0; j < row.length; j++) row[j] /= sf[j];
            }
        }
        return exprs;
    }

    static int sampleCount(int[][] counts) {
        if (counts == null || counts.length == 0 || counts[0] == null || counts[0].length == 0) {
            throw new IllegalArgumentException("counts must be a nonempty matrix");
        }
        int m = counts[0].length;
        for (int[] row : counts) {
            if (row == null || row.length != m) throw new IllegalArgumentException("Ragged counts");
            for (int x : row) if (x < 0) throw new IllegalArgumentException("Negative count");
        }
        return m;
    }

    static void checkPositiveMatrix(double[][] matrix, int genes, int samples, String name) {
        if (matrix == null || matrix.length != genes) throw new IllegalArgumentException("Wrong row count: " + name);
        for (double[] row : matrix) {
            if (row == null || row.length != samples) throw new IllegalArgumentException("Wrong column count: " + name);
            for (double x : row) {
                if (!Double.isFinite(x) || x <= 0) throw new IllegalArgumentException(name + " must be finite and positive");
            }
        }
    }

    /** normTransform: log2(counts / sf + pc). */
    public static double[][] normTransform(int[][] counts, double[] sizeFactors, double pc) {
        int g = counts.length;
        int m = sizeFactors.length;
        double[][] out = new double[g][m];
        for (int i = 0; i < g; i++) {
            for (int j = 0; j < m; j++) {
                out[i][j] = GlibcLog2.log2(counts[i][j] / sizeFactors[j] + pc);
            }
        }
        return out;
    }
}
