package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.math.RMath;

/** DESeq2 1.34.0 results.R: getContrast and contrastAllZeroNumeric. */
final class NumericContrast {
    private static final double LN2 = RMath.glog(2.0);
    private static final double LOG2E = 1.0 / LN2;
    private final double[] c;
    private final FitDispCore.Design design;
    private final boolean[] participating;
    // getContrast with a normalization-factor matrix and/or observation
    // weights: the nf row replaces the size factors and the max-normalized
    // weight row goes into fitBeta(maxit=0)
    private final double[][] nfMatrix;
    private final double[][] weights;

    NumericContrast(RealMatrix matrix, double[] contrast) {
        this(matrix, contrast, null, null);
    }

    NumericContrast(RealMatrix matrix, double[] contrast, double[][] nfMatrix, double[][] weights) {
        if (contrast.length != matrix.getColumnDimension()) {
            throw new IllegalArgumentException("Expected one contrast value per coefficient");
        }
        c = contrast.clone();
        boolean pos = false, neg = false;
        for (double v : c) {
            if (!Double.isFinite(v)) throw new IllegalArgumentException("Non-finite contrast");
            pos |= v > 0;
            neg |= v < 0;
        }
        if (!pos && !neg) throw new IllegalArgumentException("Contrast may not be all zero");
        design = FitDispCore.Design.from(matrix);
        participating = pos && neg ? new boolean[design.n] : null;
        if (participating != null) {
            for (int i = 0; i < design.n; i++) {
                double value = 0;
                for (int j = 0; j < c.length; j++) if (c[j] != 0) value += design.cols[j][i];
                participating[i] = value != 0;
            }
        }
        this.nfMatrix = nfMatrix;
        this.weights = weights;
    }

    boolean allZero(int[] counts) {
        if (participating == null) return false;
        for (int i = 0; i < counts.length; i++) if (participating[i] && counts[i] != 0) return false;
        return true;
    }

    void estimate(int row, NegativeBinomialGLM.GLMResult fit, int[] counts, double[] sizeFactors,
                  double[] lfc, double[] se) {
        estimate(row, fit, counts, sizeFactors, lfc, se,
                weights != null ? weights[row] : null);
    }

    /**
     * @param weightsRow the weights row for the fitBeta(maxit=0) re-run. NOTE
     *                   the reference quirk (results.R getContrast): R passes
     *                   the FULL weights matrix while y/nf/beta are objectNZ,
     *                   so armadillo reads weights.row(nzPosition) — the row of
     *                   the gene at that POSITION, not the gene's own row. The
     *                   caller reproduces this by passing
     *                   weights[nzPosition(gene)].
     */
    void estimate(int row, NegativeBinomialGLM.GLMResult fit, int[] counts, double[] sizeFactors,
                  double[] lfc, double[] se, double[] weightsRow) {
        double[] nfRow = nfMatrix != null ? nfMatrix[row] : null;
        double[] nf = nfRow != null ? nfRow : sizeFactors;
        if (fit.beta == null || fit.beta.length != c.length || counts.length != design.n) {
            throw new IllegalArgumentException("Contrast, fitted coefficients and design do not agree");
        }
        double[] beta = fit.beta;
        double[][] sigma = fit.betaCovariance;
        if (fit.priorPrecision != null) {
            // getContrast does not use the cached fit covariance: convert the stored
            // log2 coefficients back to ln, then run fitBeta(maxit=0, minmu=.5).
            beta = new double[c.length];
            double[] lambda = new double[c.length];
            for (int j = 0; j < c.length; j++) {
                beta[j] = LN2 * (fit.betaLog2 == null ? LOG2E * fit.beta[j] : fit.betaLog2[j]);
                lambda[j] = 1 / (LN2 * LN2 * (1 / fit.priorPrecision[j]));
            }
            sigma = FitBetaCore.fitBeta(counts, nf, design, fit.dispersion,
                    beta, lambda, 1e-8, 0, 0.5, weightsRow).sigma;
        }
        if (sigma == null) throw new IllegalArgumentException("Numeric contrast requires a fitted covariance");
        double numerator = 0, variance = 0;
        for (int j = 0; j < c.length; j++) {
            numerator += c[j] * beta[j];
            double column = 0;
            for (int i = 0; i < c.length; i++) column += c[i] * sigma[i][j];
            variance += column * c[j];
        }
        lfc[row] = numerator * LOG2E;
        se[row] = Math.sqrt(variance) * LOG2E;
    }
}
