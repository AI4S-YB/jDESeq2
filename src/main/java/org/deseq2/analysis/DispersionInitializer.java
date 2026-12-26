package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.data.DESeqDataSet;
import org.deseq2.math.ArmaLapack;
import org.deseq2.math.LinpackRef;
import org.deseq2.math.X87Sum;

import java.util.Arrays;

/**
 * Initial dispersion estimates matching R DESeq2's roughDispEstimate and
 * momentsDispEstimate (core.R:2406-2432), bit-exact with R 4.1.2.
 *
 * <p>The linear algebra is R's own, not a generic library's:
 * <pre>
 * linearModelMu <- function(y, x) {
 *   qrx <- qr(x)                 # LINPACK dqrdc2 (tol 1e-7)
 *   Q <- qr.Q(qrx)               # qr.qy -> dqrqy -> dqrsl job=10000 on the identity
 *   Rinv <- solve(qr.R(qrx))     # LAPACK dgesv (dgetrf2 + dgetrs)
 *   (y %*% Q) %*% t(x %*% Rinv)  # reference BLAS: sequential contraction
 * }
 * </pre>
 * and the reductions are R's long double ones: {@code rowSums} / {@code
 * rowMeans} accumulate in an x87 80-bit LDOUBLE (src/main/array.c
 * do_colsum), {@code mean} is the two-pass LDOUBLE algorithm of
 * src/main/summary.c real_mean, and {@code baseVar} is genefilter's
 * {@code rowVars} = {@code rowSums((x - rowMeans(x))^2) / (n - 1)}.
 */
public class DispersionInitializer {

    private DispersionInitializer() {
    }

    /**
     * Rough dispersion estimate using residuals from linear model.
     *
     * R implementation (core.R:2406-2421):
     * <pre>
     * mu <- linearModelMu(y, x)
     * mu <- pmax(1, mu)
     * est &lt;- rowSums( ((y - mu)^2 - mu) / mu^2 ) / (m - p)
     * pmax(est, 0)
     * </pre>
     *
     * @param normalizedCounts normalized count matrix (genes × samples)
     * @param designMatrix design matrix (samples × coefficients)
     * @return rough dispersion estimates for each gene
     */
    public static double[] roughDispEstimate(double[][] normalizedCounts, RealMatrix designMatrix) {
        int numGenes = normalizedCounts.length;
        int m = designMatrix.getRowDimension();  // num samples
        int p = designMatrix.getColumnDimension(); // num coefficients

        double[][] mu = linearModelMu(normalizedCounts, designMatrix);

        double[] roughDisp = new double[numGenes];
        double[] terms = new double[m];
        for (int i = 0; i < numGenes; i++) {
            double[] y = normalizedCounts[i];
            double[] mui = mu[i];
            for (int j = 0; j < m; j++) {
                double muIJ = mui[j] < 1.0 ? 1.0 : mui[j];        // pmax(1, mu)
                double r = y[j] - muIJ;
                r = r * r;                                        // (y - mu)^2
                r = r - muIJ;
                terms[j] = r / (muIJ * muIJ);
            }
            // rowSums: LDOUBLE accumulation, plain cast; then / (m - p)
            double est = X87Sum.rRowSum(terms) / (double) (m - p);
            roughDisp[i] = Math.max(est, 0.0);                    // pmax(est, 0); NA propagates
        }

        return roughDisp;
    }

    /**
     * Moments-based dispersion estimate.
     *
     * R implementation (core.R:2423-2432):
     * <pre>
     * xim &lt;- mean(1/sizeFactors(object))
     * bv &lt;- mcols(object)$baseVar
     * bm &lt;- mcols(object)$baseMean
     * (bv - xim*bm)/bm^2
     * </pre>
     * A gene with zero counts has baseMean 0 and baseVar 0, so its estimate
     * is 0/0 = NaN exactly as in R (such genes are not in objectNZ).
     *
     * @param dds DESeqDataSet with baseMean and baseVar
     * @return moments-based dispersion estimates
     */
    public static double[] momentsDispEstimate(DESeqDataSet dds) {
        return momentsDispEstimate(dds, null);
    }

    /**
     * momentsDispEstimate with the gene-est exclusion mask. With a
     * normalization-factor matrix R evaluates
     * {@code mean(1/colMeans(normalizationFactors(objectNZ)))} on objectNZ —
     * the all-zero (and weightsFail) rows are REMOVED before the column means,
     * which changes xim; the size-factor branch is row-independent.
     *
     * @param excludeRows rows to drop from colMeans (mcols$allZero), or null
     */
    public static double[] momentsDispEstimate(DESeqDataSet dds, boolean[] excludeRows) {
        if (dds.hasNormalizationFactors()) {
            // R core.R:2424-2427: xim <- mean(1/colMeans(normalizationFactors(object)));
            // colMeans reduces over the genes per sample (LDOUBLE); the 3-arg
            // overload below applies 1/x and the two-pass LDOUBLE mean itself,
            // so hand it the colMeans (NOT their reciprocals).
            double[][] nf = dds.getNormalizationFactors();
            int genes = nf.length;
            int samples = dds.getNumSamples();
            int used = 0;
            for (int i = 0; i < genes; i++) {
                if (excludeRows == null || !excludeRows[i]) {
                    used++;
                }
            }
            double[] colSums = new double[samples];
            for (int s = 0; s < samples; s++) {
                org.deseq2.math.X87Sum sum = new org.deseq2.math.X87Sum();
                for (int i = 0; i < genes; i++) {
                    if (excludeRows != null && excludeRows[i]) {
                        continue;
                    }
                    sum.add(nf[i][s]);
                }
                colSums[s] = sum.divLong(used).toDouble();
            }
            return momentsDispEstimate(colSums, dds.getBaseMeans(), dds.getBaseVars());
        }
        return momentsDispEstimate(dds.getSizeFactors(), dds.getBaseMeans(), dds.getBaseVars());
    }

    /**
     * momentsDispEstimate on its inputs: size factors, baseMean
     * ({@code rowMeans} of the normalized counts) and baseVar
     * (genefilter {@code rowVars} of the normalized counts).
     */
    public static double[] momentsDispEstimate(double[] sizeFactors, double[] baseMeans,
                                               double[] baseVars) {
        int numGenes = baseMeans.length;

        // xim = mean(1/sizeFactors): R's two-pass long double mean
        double[] inv = new double[sizeFactors.length];
        for (int j = 0; j < sizeFactors.length; j++) {
            inv[j] = 1.0 / sizeFactors[j];
        }
        double xim = X87Sum.rMean(inv);

        double[] momentsDisp = new double[numGenes];
        for (int i = 0; i < numGenes; i++) {
            momentsDisp[i] = (baseVars[i] - xim * baseMeans[i]) / (baseMeans[i] * baseMeans[i]);
        }

        return momentsDisp;
    }

    /**
     * Linear model fitted values, R's linearModelMu (core.R:2438-2447):
     * {@code (y %*% Q) %*% t(x %*% Rinv)} with Q and Rinv from {@code qr(x)}.
     *
     * @param y matrix (genes × samples)
     * @param x design matrix (samples × coefficients)
     * @return fitted values (genes × samples); multiply by the size factors
     *         for linearModelMuNormalized
     */
    public static double[][] linearModelMu(double[][] y, RealMatrix x) {
        int numGenes = y.length;
        int n = x.getRowDimension();
        int p = x.getColumnDimension();
        int ncols = Math.min(n, p);

        // qr(x): .Fortran(dqrdc2, x, n, n, p, tol = 1e-7, rank, qraux, pivot, work)
        double[][] xr = new double[n][p];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < p; j++) {
                xr[i][j] = x.getEntry(i, j);
            }
        }
        double[] qraux = new double[p];
        int[] jpvt = new int[p];
        for (int j = 0; j < p; j++) {
            jpvt[j] = j;
        }
        double[][] work = new double[p][2];
        int rank = LinpackRef.dqrdc2(xr, n, p, 1e-7, qraux, jpvt, work);
        double[] qrauxK = Arrays.copyOf(qraux, rank);

        // Q <- qr.Q(qrx): qr.qy(qr, diag(1, n, ncols)) -> dqrqy -> dqrsl job = 10000
        double[][] q = new double[n][ncols];
        double[] ej = new double[n];
        for (int j = 0; j < ncols; j++) {
            Arrays.fill(ej, 0.0);
            ej[j] = 1.0;
            double[] qj = LinpackRef.dqrdc2Qy(xr, qrauxK, ej);
            for (int i = 0; i < n; i++) {
                q[i][j] = qj[i];
            }
        }

        // R <- qr.R(qrx): upper p x p triangle of the stored factorization
        double[][] r = new double[ncols][ncols];
        for (int i = 0; i < ncols; i++) {
            for (int j = i; j < ncols; j++) {
                r[i][j] = xr[i][j];
            }
        }
        // Rinv <- solve(R): LAPACK dgesv (errors in R when exactly singular)
        double[][] rinv = ArmaLapack.dgesvInverse(r);
        if (rinv == null) {
            throw new IllegalStateException("Lapack routine dgesv: system is exactly singular");
        }

        // x %*% Rinv (n x p)
        double[][] xRinv = new double[n][ncols];
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < ncols; k++) {
                double sum = 0.0;
                for (int j = 0; j < ncols; j++) {
                    sum += x.getEntry(i, j) * rinv[j][k];
                }
                xRinv[i][k] = sum;
            }
        }

        // (y %*% Q) %*% t(x %*% Rinv)
        double[][] mu = new double[numGenes][n];
        double[] yQ = new double[ncols];
        for (int i = 0; i < numGenes; i++) {
            double[] yi = y[i];
            for (int k = 0; k < ncols; k++) {
                double sum = 0.0;
                for (int j = 0; j < n; j++) {
                    sum += yi[j] * q[j][k];
                }
                yQ[k] = sum;
            }
            double[] mui = mu[i];
            for (int j = 0; j < n; j++) {
                double sum = 0.0;
                double[] xri = xRinv[j];
                for (int k = 0; k < ncols; k++) {
                    sum += yQ[k] * xri[k];
                }
                mui[j] = sum;
            }
        }

        return mu;
    }

    /**
     * Initial alpha values: {@code alpha_hat <- pmin(roughDisp, momentsDisp)},
     * bounded by {@code pmin(pmax(minDisp, alpha_hat), maxDisp)}
     * (core.R:712-727). NaN propagates like R's pmin/pmax.
     *
     * @param dds DESeqDataSet
     * @param designMatrix design matrix
     * @param minDisp minimum dispersion (default 1e-8)
     * @param maxDisp maximum dispersion (default max(10, ncol))
     * @return initial alpha values for each gene
     */
    public static double[] getInitialAlpha(DESeqDataSet dds, RealMatrix designMatrix,
                                           double minDisp, double maxDisp) {
        return getInitialAlpha(dds, designMatrix, minDisp, maxDisp, null);
    }

    /**
     * Initial alpha values computed as the gene-est stage sees them:
     * {@code pmin(pmax(minDisp, pmin(roughDisp, momentsDisp)), maxDisp)} with
     * momentsDisp's nf xim computed over the non-excluded rows
     * (core.R:714-716 runs both estimates on objectNZ).
     *
     * @param excludeRows the gene-est exclusion mask (mcols$allZero), or null
     */
    public static double[] getInitialAlpha(DESeqDataSet dds, RealMatrix designMatrix,
                                           double minDisp, double maxDisp, boolean[] excludeRows) {
        int numGenes = dds.getNumGenes();

        // normalized counts (counts(objectNZ, normalized = TRUE))
        int numSamples = dds.getNumSamples();
        double[][] normalizedCounts = new double[numGenes][numSamples];
        for (int i = 0; i < numGenes; i++) {
            normalizedCounts[i] = dds.getNormalizedCounts(i);
        }

        double[] roughDisp = roughDispEstimate(normalizedCounts, designMatrix);
        double[] momentsDisp = momentsDispEstimate(dds, excludeRows);

        double[] alphaInit = new double[numGenes];
        for (int i = 0; i < numGenes; i++) {
            double alpha = Math.min(roughDisp[i], momentsDisp[i]);
            alphaInit[i] = Math.max(minDisp, Math.min(alpha, maxDisp));
        }

        return alphaInit;
    }
}
