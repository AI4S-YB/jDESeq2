package org.deseq2.analysis;

import org.deseq2.data.DESeqDataSet;
import org.deseq2.math.MathUtils;
import org.deseq2.math.RDpq;
import org.deseq2.math.RMath;
import org.deseq2.math.X87Sum;

import java.util.Arrays;

/** Median-ratio size factors for genes (rows) by samples (columns). */
public class SizeFactorEstimator {

    public enum EstimationType {
        /** Standard median ratio using rowMeans(log(counts)). */
        RATIO,
        /** Matrix type="poscounts": zero log contributions, no centering by default. */
        POSCOUNTS,
        /** DESeqDataSet type="poscounts": compute and supply geometric means, then center. */
        POSCOUNTS_DDS,
        /** DESeqDataSet type="iterate" (core.R estimateSizeFactorsIterate). The
         *  locfunc/geoMeans/controlGenes/normMatrix arguments are silently ignored
         *  for this type, exactly as in methods.R:378-379. */
        ITERATE
    }

    /**
     * The named location estimators this port can stand in for R's arbitrary
     * {@code locfunc} argument (core.R:534). R accepts any function; a Java
     * caller can only supply one of these named ones.
     */
    public enum LocFunc {
        /** stats::median: odd n takes the middle order statistic, even n takes
         *  mean() of the two middle values (R's long-double mean). */
        MEDIAN,
        /** stats::mean: long-double sum / n (no trim). */
        MEAN;

        /** Resolves a command-line locfunc name. R functions other than these
         *  two cannot be supplied to the Java port. */
        public static LocFunc parse(String name) {
            if (name == null || name.equals("median")) return MEDIAN;
            if (name.equals("mean")) return MEAN;
            throw new IllegalArgumentException(
                "Unsupported locfunc '" + name + "': the Java port supports only the named"
                + " functions \"median\" (DESeq2 default, stats::median) and \"mean\""
                + " (stats::mean); any other R function cannot be supplied");
        }
    }

    /** Estimate and store the sample size factors. POSCOUNTS retains its matrix semantics. */
    public static void estimateSizeFactors(DESeqDataSet dds, EstimationType type) {
        if (type == EstimationType.ITERATE) {
            // methods.R:378: sizeFactors(object) <- estimateSizeFactorsIterate(object);
            // the remaining arguments (locfunc, geoMeans, controlGenes, normMatrix)
            // are not read on this branch.
            dds.setSizeFactors(IterateSizeFactors.estimateSizeFactorsIterate(dds));
            return;
        }
        double[] sf = estimateSizeFactorsForMatrix(dds.getCounts().getCounts(), type);
        for (int j = 0; j < sf.length; j++) {
            if (type == EstimationType.POSCOUNTS_DDS && (!Double.isFinite(sf[j]) || sf[j] <= 0)) {
                throw new IllegalStateException("DDS size factors must be finite and positive");
            }
            // The original Java POSCOUNTS setter used canonical NaN for empty samples.
            if (type == EstimationType.POSCOUNTS && Double.isNaN(sf[j])) sf[j] = Double.NaN;
        }
        dds.setSizeFactors(sf);
    }

    /** Estimate and store the default (uncentered) ratio factors. */
    public static void estimateSizeFactors(DESeqDataSet dds) {
        estimateSizeFactors(dds, EstimationType.RATIO);
    }

    /** The optional arguments of estimateSizeFactors beyond the type. */
    public static final class SizeFactorSpec {
        public static final SizeFactorSpec DEFAULT = new SizeFactorSpec(null, null, null);
        /** null means R's default (stats::median) */
        public final LocFunc locfunc;
        /** null estimates the geometric means; otherwise one entry per gene */
        public final double[] geoMeans;
        /** null uses every gene; otherwise 0-based gene indices, duplicates kept as in R */
        public final int[] controlGenes;

        public SizeFactorSpec(LocFunc locfunc, double[] geoMeans, int[] controlGenes) {
            this.locfunc = locfunc;
            this.geoMeans = geoMeans;
            this.controlGenes = controlGenes;
        }

        public boolean isDefault() {
            return locfunc == null && geoMeans == null && controlGenes == null;
        }
    }

    /** {@link #estimateSizeFactors(DESeqDataSet, EstimationType)} with the optional
     *  arguments; they are not read for ITERATE, as in R. */
    public static void estimateSizeFactors(DESeqDataSet dds, EstimationType type, SizeFactorSpec spec) {
        if (spec == null || spec.isDefault()) {
            estimateSizeFactors(dds, type);
        } else {
            estimateSizeFactors(dds, type, spec.locfunc == null ? LocFunc.MEDIAN : spec.locfunc,
                    spec.geoMeans, spec.controlGenes);
        }
    }

    /**
     * DESeqDataSet estimateSizeFactors (methods.R:367-406) with the named locfunc,
     * user geoMeans and controlGenes. For {@code type == ITERATE} the remaining
     * arguments are ignored, as in R. This overload cannot take a normMatrix:
     * the base DESeqDataSet has no normalizationFactors storage, so normMatrix
     * callers use the {@link #estimateSizeFactors(DESeqDataSet, EstimationType,
     * LocFunc, double[], int[], double[][])} overload that returns the matrix.
     */
    public static void estimateSizeFactors(DESeqDataSet dds, EstimationType type,
                                           LocFunc locfunc, double[] geoMeans, int[] controlGenes) {
        if (type == EstimationType.ITERATE) {
            estimateSizeFactors(dds, type);
            return;
        }
        double[] sf = estimateSizeFactorsForMatrix(dds.getCounts().getCounts(), type,
                locfunc, geoMeans, controlGenes);
        for (int j = 0; j < sf.length; j++) {
            if (type == EstimationType.POSCOUNTS_DDS && (!Double.isFinite(sf[j]) || sf[j] <= 0)) {
                throw new IllegalStateException("DDS size factors must be finite and positive");
            }
            if (type == EstimationType.POSCOUNTS && Double.isNaN(sf[j])) sf[j] = Double.NaN;
        }
        dds.setSizeFactors(sf);
    }

    /** Logical controlGenes variant of the dataset-level estimator. */
    public static void estimateSizeFactors(DESeqDataSet dds, EstimationType type,
                                           LocFunc locfunc, double[] geoMeans, boolean[] controlGenes) {
        estimateSizeFactors(dds, type, locfunc, geoMeans, controlIndices(controlGenes, dds.getNumGenes()));
    }

    /**
     * DESeqDataSet estimateSizeFactors with a user normMatrix (methods.R:396-402):
     * normalization factors are estimated on counts / normMatrix and the result
     * matrix is returned for storage. The base DESeqDataSet in this snapshot has
     * no normalizationFactors slot (per-gene rows are being added separately), so
     * the command line should call this and store the returned matrix through the
     * dataset once that setter is available. ITERATE ignores the normMatrix
     * argument and stores size factors, as in R.
     *
     * @return the normalization factors R would assign via
     *         normalizationFactors(object) &lt;- value, or null for ITERATE
     */
    public static double[][] estimateSizeFactors(DESeqDataSet dds, EstimationType type,
                                                 LocFunc locfunc, double[] geoMeans,
                                                 int[] controlGenes, double[][] normMatrix) {
        if (type == EstimationType.ITERATE) {
            estimateSizeFactors(dds, type);
            return null;
        }
        return estimateNormFactors(dds.getCounts().getCounts(), normMatrix,
                locfunc, geoMeans, controlGenes);
    }

    /** Logical controlGenes variant of the normMatrix estimator. */
    public static double[][] estimateSizeFactors(DESeqDataSet dds, EstimationType type,
                                                 LocFunc locfunc, double[] geoMeans,
                                                 boolean[] controlGenes, double[][] normMatrix) {
        return estimateSizeFactors(dds, type, locfunc, geoMeans,
                controlIndices(controlGenes, dds.getNumGenes()), normMatrix);
    }

    public static double[] estimateSizeFactorsForMatrix(int[][] counts) {
        return estimateSizeFactorsForMatrix(counts, EstimationType.RATIO);
    }

    public static double[] estimateSizeFactorsForMatrix(int[][] counts, EstimationType type) {
        return estimateSizeFactorsForMatrix(counts, type, null, null);
    }

    /**
     * DESeq2 1.34.0 core.R:534-576, with an explicit methods.R:381-386 mode.
     * Returns one factor per column; a sample with no usable ratios has R's NA.
     *
     * @param counts nonnegative counts, genes by samples
     * @param type POSCOUNTS_DDS recomputes geoMeans from counts even when supplied,
     *             just like the DDS method; the other two modes use supplied means first
     * @param geoMeans unlogged geometric means for ALL rows, or null to compute them.
     *                 Supplied means trigger centering; nonfinite log means are excluded.
     * @param controlGenes zero-based row indices, or null for all genes. Repeated indices
     *                     count repeatedly. Subsetting follows the global all-infinite check.
     */
    public static double[] estimateSizeFactorsForMatrix(int[][] counts, EstimationType type,
                                                        double[] geoMeans, int[] controlGenes) {
        int samples = CountsUtils.sampleCount(counts);
        return estimate(counts.length, samples, (i, j) -> counts[i][j], type, geoMeans,
                controlGenes, LocFunc.MEDIAN, false);
    }

    /**
     * core.R:534-576 with an explicit named locfunc. locfunc names other than
     * "median" and "mean" throw IllegalArgumentException (R accepts any function;
     * the Java port cannot represent arbitrary R functions).
     */
    public static double[] estimateSizeFactorsForMatrix(int[][] counts, EstimationType type,
                                                        LocFunc locfunc, double[] geoMeans,
                                                        int[] controlGenes) {
        int samples = CountsUtils.sampleCount(counts);
        return estimate(counts.length, samples, (i, j) -> counts[i][j], type, geoMeans,
                controlGenes, locfunc, true);
    }

    /** Logical controlGenes variant; R recycles a short logical index cyclically. */
    public static double[] estimateSizeFactorsForMatrix(int[][] counts, EstimationType type,
                                                        LocFunc locfunc, double[] geoMeans,
                                                        boolean[] controlGenes) {
        int samples = CountsUtils.sampleCount(counts);
        return estimateSizeFactorsForMatrix(counts, type, locfunc, geoMeans,
                controlIndices(controlGenes, counts.length));
    }

    /** Default ratio factors without rounding fractional expression values to integers. */
    public static double[] estimateSizeFactorsForMatrix(double[][] counts) {
        return estimateSizeFactorsForMatrix(counts, EstimationType.RATIO);
    }

    public static double[] estimateSizeFactorsForMatrix(double[][] counts, EstimationType type) {
        return estimateSizeFactorsForMatrix(counts, type, null, null);
    }

    /** As for integer counts: geoMeans are unlogged and controlGenes are zero-based. */
    public static double[] estimateSizeFactorsForMatrix(double[][] counts, EstimationType type,
                                                        double[] geoMeans, int[] controlGenes) {
        if (counts == null || counts.length == 0 || counts[0] == null || counts[0].length == 0) {
            throw new IllegalArgumentException("counts must be a nonempty matrix");
        }
        int samples = counts[0].length;
        for (double[] row : counts) {
            if (row == null || row.length != samples) throw new IllegalArgumentException("Ragged counts");
            for (double x : row) {
                if (!Double.isFinite(x) || x < 0) throw new IllegalArgumentException("Invalid count");
            }
        }
        return estimate(counts.length, samples, (i, j) -> counts[i][j], type, geoMeans,
                controlGenes, LocFunc.MEDIAN, false);
    }

    /** core.R:534-576 on fractional counts with an explicit named locfunc. */
    public static double[] estimateSizeFactorsForMatrix(double[][] counts, EstimationType type,
                                                        LocFunc locfunc, double[] geoMeans,
                                                        int[] controlGenes) {
        if (counts == null || counts.length == 0 || counts[0] == null || counts[0].length == 0) {
            throw new IllegalArgumentException("counts must be a nonempty matrix");
        }
        int samples = counts[0].length;
        for (double[] row : counts) {
            if (row == null || row.length != samples) throw new IllegalArgumentException("Ragged counts");
            for (double x : row) {
                if (!Double.isFinite(x) || x < 0) throw new IllegalArgumentException("Invalid count");
            }
        }
        return estimate(counts.length, samples, (i, j) -> counts[i][j], type, geoMeans,
                controlGenes, locfunc, true);
    }

    /** Logical controlGenes variant for fractional counts. */
    public static double[] estimateSizeFactorsForMatrix(double[][] counts, EstimationType type,
                                                        LocFunc locfunc, double[] geoMeans,
                                                        boolean[] controlGenes) {
        if (counts == null) throw new IllegalArgumentException("counts must be a nonempty matrix");
        return estimateSizeFactorsForMatrix(counts, type, locfunc, geoMeans,
                controlIndices(controlGenes, counts.length));
    }

    /**
     * R logical row indexing over the full-length vector: TRUE selects a row,
     * a short vector recycles cyclically, FALSE everywhere selects nothing.
     */
    private static int[] controlIndices(boolean[] controlGenes, int genes) {
        if (controlGenes == null) return null;
        java.util.ArrayList<Integer> sel = new java.util.ArrayList<>();
        for (int i = 0; i < genes; i++) {
            if (controlGenes[i % controlGenes.length]) sel.add(i);
        }
        int[] out = new int[sel.size()];
        for (int i = 0; i < out.length; i++) out[i] = sel.get(i);
        return out;
    }

    // Share the arithmetic without materializing a second, double-sized copy of raw counts.
    @FunctionalInterface
    private interface Matrix {
        double get(int row, int col);
    }

    private static double[] estimate(int genes, int samples, Matrix counts, EstimationType type,
                                     double[] geoMeans, int[] controlGenes, LocFunc locfunc,
                                     boolean rExactMedian) {
        if (type == null) throw new IllegalArgumentException("Missing estimation type");
        if (type == EstimationType.ITERATE) {
            throw new IllegalArgumentException("ITERATE is a DESeqDataSet-level estimation mode;"
                + " call IterateSizeFactors.estimateSizeFactorsIterate(dds)");
        }
        if (locfunc == null) throw new IllegalArgumentException("Missing locfunc");
        boolean dds = type == EstimationType.POSCOUNTS_DDS;
        boolean frozen = !dds && geoMeans != null;
        if (frozen && geoMeans.length != genes) {
            throw new IllegalArgumentException("geoMeans must have one entry per gene");
        }
        double[] logMeans = new double[genes];
        boolean allInfinite = true;
        for (int i = 0; i < genes; i++) {
            logMeans[i] = frozen ? RMath.glog(geoMeans[i]) : logMean(counts, i, samples, type);
            if (!Double.isInfinite(logMeans[i])) allInfinite = false;
        }
        if (allInfinite) {
            throw new IllegalStateException(
                "Every gene contains at least one zero, cannot compute log geometric means");
        }
        if (controlGenes != null) {
            for (int i : controlGenes) {
                if (i < 0 || i >= genes) throw new IllegalArgumentException("Invalid zero-based controlGenes index: " + i);
            }
        }

        double[] sf = new double[samples];
        double[] ratios = new double[controlGenes == null ? genes : controlGenes.length];
        for (int j = 0; j < samples; j++) {
            int n = 0;
            for (int k = 0; k < ratios.length; k++) {
                int i = controlGenes == null ? k : controlGenes[k];
                double x = counts.get(i, j);
                if (Double.isFinite(logMeans[i]) && x > 0) ratios[n++] = RMath.glog(x) - logMeans[i];
            }
            if (n == 0) {
                // R over an empty ratio vector: median(numeric(0)) is NA (R's NA
                // payload 0x7ff00000000007a2) while mean(numeric(0)) is the x87
                // 0L/0L indefinite NaN (0xfff8000000000000); exp preserves it.
                sf[j] = rExactMedian && locfunc == LocFunc.MEAN
                    ? RMath.gexp(Double.longBitsToDouble(0xfff8000000000000L))
                    : RDpq.NA_REAL;
            } else {
                sf[j] = RMath.gexp(locate(ratios, n, locfunc, rExactMedian));
            }
        }
        // Only incoming geoMeans (including those computed by the DDS wrapper) stabilize sf.
        if (frozen || dds) {
            double[] logs = new double[samples];
            for (int j = 0; j < samples; j++) logs[j] = RMath.glog(sf[j]);
            double gm = RMath.gexp(X87Sum.rMean(logs));
            for (int j = 0; j < samples; j++) sf[j] /= gm;
        }
        return sf;
    }

    /** R's locfunc over the first n ratios. */
    private static double locate(double[] ratios, int n, LocFunc locfunc, boolean rExactMedian) {
        if (locfunc == LocFunc.MEAN) {
            return X87Sum.rMean(Arrays.copyOf(ratios, n));
        }
        double[] sorted = Arrays.copyOf(ratios, n);
        Arrays.sort(sorted);
        if (n % 2 == 1) {
            return sorted[n / 2];
        }
        if (rExactMedian) {
            // median.default: mean of the two middle order statistics via R's
            // long-double mean (stats::mean.default calls .Internal(mean)).
            return X87Sum.rMean(new double[]{sorted[n / 2 - 1], sorted[n / 2]});
        }
        return MathUtils.median(sorted);
    }

    private static double logMean(Matrix counts, int i, int samples, EstimationType type) {
        X87Sum sum = new X87Sum();
        boolean allZero = true;
        for (int j = 0; j < samples; j++) {
            double x = counts.get(i, j);
            if (x == 0) {
                if (type == EstimationType.RATIO) return Double.NEGATIVE_INFINITY;
            } else {
                allZero = false;
                sum.add(RMath.glog(x));
            }
        }
        if (allZero) return Double.NEGATIVE_INFINITY;
        if (type == EstimationType.POSCOUNTS_DDS) {
            // sum() rounds to double BEFORE division by the full row length. The DDS
            // wrapper passes exp(...) as geoMeans; core.R takes log() of it again.
            return RMath.glog(RMath.gexp(sum.sum() / samples));
        }
        // Matrix rowMeans() instead divides in long double, then rounds once.
        return sum.divLong(samples).toDouble();
    }

    /** Standalone core.R:2143-2147 calculation, not a GLM or dataset setter. */
    public static double[][] estimateNormFactors(int[][] counts, double[][] normMatrix) {
        return estimateNormFactors(counts, normMatrix, null, null);
    }

    /**
     * Estimate size factors on counts / normMatrix, multiply into normMatrix, and
     * center each resulting row. Input is the actual positive normMatrix, not raw
     * avgTxLength. Optional geoMeans are unlogged; controlGenes are zero-based.
     * Neither the inputs nor any fitted model are modified.
     */
    public static double[][] estimateNormFactors(int[][] counts, double[][] normMatrix,
                                                  double[] geoMeans, int[] controlGenes) {
        return estimateNormFactors(counts, normMatrix, LocFunc.MEDIAN, geoMeans, controlGenes);
    }

    /**
     * core.R:2143-2147 with the named locfunc: sf on counts/normMatrix,
     * nf = t(t(normMatrix)*sf), nf / exp(rowMeans(log(nf))).
     */
    public static double[][] estimateNormFactors(int[][] counts, double[][] normMatrix,
                                                  LocFunc locfunc, double[] geoMeans,
                                                  int[] controlGenes) {
        int m = CountsUtils.sampleCount(counts);
        CountsUtils.checkPositiveMatrix(normMatrix, counts.length, m, "normMatrix");
        double[][] nf = new double[counts.length][m];
        for (int i = 0; i < counts.length; i++) {
            for (int j = 0; j < m; j++) nf[i][j] = counts[i][j] / normMatrix[i][j];
        }
        double[] sf = estimateSizeFactorsForMatrix(nf, EstimationType.RATIO, locfunc,
                geoMeans, controlGenes);
        double[] logs = new double[m];
        for (int i = 0; i < nf.length; i++) {
            for (int j = 0; j < m; j++) {
                nf[i][j] = normMatrix[i][j] * sf[j];
                logs[j] = RMath.glog(nf[i][j]);
            }
            double gm = RMath.gexp(X87Sum.rRowMean(logs));
            for (int j = 0; j < m; j++) nf[i][j] /= gm;
        }
        return nf;
    }

    /** Logical controlGenes variant of the normMatrix path. */
    public static double[][] estimateNormFactors(int[][] counts, double[][] normMatrix,
                                                  LocFunc locfunc, double[] geoMeans,
                                                  boolean[] controlGenes) {
        return estimateNormFactors(counts, normMatrix, locfunc, geoMeans,
                controlIndices(controlGenes, counts.length));
    }
}
