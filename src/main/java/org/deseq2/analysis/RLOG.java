package org.deseq2.analysis;

import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.math.GlibcLog2;
import org.deseq2.math.GlibcPow;
import org.deseq2.math.LinpackRef;
import org.deseq2.math.RMath;
import org.deseq2.math.X87Sum;

import java.util.Arrays;

/**
 * rlog (DESeq2 rlog.R, blind=TRUE flow):
 *
 *  1. blind dispersions: design ~1, estimateDispersionsGeneEst +
 *     estimateDispersionsFit (parametric, local fallback); the fitted trend
 *     dispFit feeds everything below (no MAP).
 *  2. rlogData: a per-sample model matrix [Intercept, sample1..sampleN]
 *     (unidentifiable by design; the Normal prior regularizes it),
 *     scalar betaPriorVar = matchWeightedUpperQuantileForVariance over the
 *     flattened log2(norm + 0.5) - log2(baseMean + 0.5) values with weights
 *     1/(1/baseMean + dispFit) repeated per sample;
 *     lambda = 1/priorVar per column (Intercept widened to 1e-6), natural
 *     scale via the D6 conversion.
 *  3. per-gene IRLS with alpha = dispFit[g] and betaTol = 1e-4;
 *     output = X beta_log2 = log2 posterior mean per sample.
 *  4. all-zero genes produce a row of zeros.
 */
public final class RLOG {

    private RLOG() {
    }

    public static class RlogResult {
        public double[][] normalizedData;   // genes x samples (log2 scale)
        public double betaPriorVar;
        /** attr(normalizedData, "intercept"): the fitted intercept column on
         *  the log2 scale with -Inf for the all-zero rows. R only sets this
         *  attribute when the model matrix has an "Intercept" column, i.e.
         *  for the default flow; it is null for the user-intercept flow. */
        public double[] interceptAttr;
    }

    /**
     * R rlogData (intercept missing / blind flow):
     * model.matrix(~samples)[-1, ] over levels {null_level, 1..m} — an
     * m x (m+1) matrix [Intercept, samples1..samples_m]; rank m of m+1
     * columns (rank-deficient), regularized by the ridge.
     */
    static double[][] buildSampleMatrix(int m) {
        double[][] x = new double[m][m + 1];
        for (int s = 0; s < m; s++) {
            x[s][0] = 1.0;
            x[s][s + 1] = 1.0;
        }
        return x;
    }

    /** Full overload with explicit size factors. */
    public static RlogResult rlog(double[][] normCounts, int[][] rawCounts,
                                  double[] dispFit, boolean[] allZero,
                                  double[] sizeFactors) {
        int g = normCounts.length;
        int m = sizeFactors.length;
        RlogResult res = new RlogResult();
        res.normalizedData = new double[g][m];

        int p = m + 1; // [Intercept, samples1..samples_m]
        RealMatrix mm = org.apache.commons.math3.linear.MatrixUtils.createRealMatrix(buildSampleMatrix(m));

        // Each row mean contributes to every sample and to the IRLS warm start.
        int nonzero = 0;
        double[] means = new double[g];
        for (int i = 0; i < g; i++) {
            if (!allZero[i]) {
                means[i] = X87Sum.rRowMean(normCounts[i]);
                nonzero++;
            }
        }
        double[] bx = new double[Math.multiplyExact(nonzero, m)];
        double[] bw = new double[bx.length];
        int row = 0;
        for (int i = 0; i < g; i++) {
            if (allZero[i]) continue;
            double center = GlibcLog2.log2(means[i] + 0.5);
            double weight = 1.0 / (1.0 / means[i] + dispFit[i]);
            for (int s = 0; s < m; s++) {
                int k = s * nonzero + row; // R flattens matrices column first.
                bx[k] = GlibcLog2.log2(normCounts[i][s] + 0.5) - center;
                bw[k] = weight;
            }
            row++;
        }
        res.betaPriorVar = LFCShrink.weightedPriorVariance(bx, bw);

        // R passes lambda on the LOG2 scale (1/priorVar; Intercept widened
        // to 1e-6); fitGLM performs the D6 /ln2^2 conversion internally.
        double[] ridge = new double[p];
        Arrays.fill(ridge, 1.0 / res.betaPriorVar);
        ridge[0] = 1e-6;

        // R fitNbinomGLMs.R rank-deficient branch (qrx$rank < ncol): beta
        // warm start = 0 except Intercept = log(mean normalized counts).
        res.interceptAttr = new double[g];
        for (int i = 0; i < g; i++) {
            if (allZero[i]) {
                // buildMatrixWithNARows + fittedIntercept[is.na(..)] <- -Inf
                res.interceptAttr[i] = Double.NEGATIVE_INFINITY;
                continue;
            }
            double[] betaInit = new double[p];
            betaInit[0] = means[i] > 0 ? RMath.glog(means[i]) : 0.0;
            NegativeBinomialGLM.GLMResult fit = NegativeBinomialGLM.fitGLM(
                    rawCounts[i], mm, sizeFactors, dispFit[i],
                    betaInit, ridge, 1e-4, false);
            double factor = 1.0 / StrictMath.log(2.0);
            for (int s = 0; s < m; s++) {
                res.normalizedData[i][s] = fit.betaLog2 == null
                        ? fit.beta[0] * factor + fit.beta[s + 1] * factor
                        : fit.betaLog2[0] + fit.betaLog2[s + 1];
            }
            res.interceptAttr[i] = fit.betaLog2 == null
                    ? fit.beta[0] * factor
                    : fit.betaLog2[0];
        }
        return res;
    }

    // =====================================================================
    // Frozen rlog contracts (rlog.R 129-164 + rlogData 172-272): blind=FALSE
    // reuses the caller's dispFit (no re-estimation); a user intercept
    // switches the model matrix to ~0 + samples, scales the normalization
    // factors by 2^intercept and re-marks the infinite-intercept rows as
    // all-zero; a user betaPriorVar skips
    // matchWeightedUpperQuantileForVariance.
    // =====================================================================

    /** Error R raises for an intercept of the wrong length. */
    public static final String ERR_INTERCEPT_LENGTH =
            "intercept should be as long as the number of rows of object";

    /** Error R raises when a row that is not all zero has no dispersion fit. */
    public static final String ERR_NA_DISPFIT = "all(!is.na(mcols(objectNZ)$dispFit)) is not TRUE";

    private static void requireDispFit(boolean[] allZero, double[] dispFit) {
        for (int i = 0; i < allZero.length; i++) {
            if (!allZero[i] && Double.isNaN(dispFit[i])) {
                throw new IllegalStateException(ERR_NA_DISPFIT);
            }
        }
    }

    /**
     * R rlogData(object, intercept, betaPriorVar) for a DESeqDataSet that
     * already carries size factors, mcols dispFit, baseMean and allZero.
     * All state comes in as arguments; nothing is re-estimated, which is the
     * blind=FALSE + stored-dispFit reuse contract.
     *
     * @param rawCounts raw counts, genes x samples
     * @param dispFit mcols(object)$dispFit per gene
     * @param baseMean mcols(object)$baseMean per gene (rowMeans of the
     *                 normalized counts with the ORIGINAL size factors)
     * @param sizeFactors sizeFactors(object)
     * @param intercept user intercept = log2 of the previous dataset's mean
     *                  normalized counts, or null for the default flow
     *                  (model.matrix(~samples) with the Intercept column)
     * @param betaPriorVar user prior variance, or null to estimate it
     *                     (matchWeightedUpperQuantileForVariance)
     */
    public static RlogResult rlog(int[][] rawCounts, double[] dispFit, double[] baseMean,
                                  double[] sizeFactors, double[] intercept,
                                  Double betaPriorVar) {
        int g = rawCounts.length;
        int m = sizeFactors.length;
        if (intercept != null && intercept.length != g) {
            throw new IllegalArgumentException(ERR_INTERCEPT_LENGTH);
        }
        RlogResult res = new RlogResult();
        res.normalizedData = new double[g][m];

        boolean[] allZero = new boolean[g];
        for (int i = 0; i < g; i++) {
            allZero[i] = baseMean[i] == 0.0;
        }
        requireDispFit(allZero, dispFit);

        if (intercept == null) {
            // ---------- default flow ----------
            int p = m + 1;
            RealMatrix mm = MatrixUtils.createRealMatrix(buildSampleMatrix(m));

            int nonzero = 0;
            double[] means = new double[g];
            for (int i = 0; i < g; i++) {
                if (!allZero[i]) {
                    means[i] = X87Sum.rRowMean(divBy(rawCounts[i], sizeFactors));
                    nonzero++;
                }
            }
            double pv;
            if (betaPriorVar == null) {
                double[] bx = new double[Math.multiplyExact(nonzero, m)];
                double[] bw = new double[bx.length];
                int row = 0;
                for (int i = 0; i < g; i++) {
                    if (allZero[i]) {
                        continue;
                    }
                    double center = GlibcLog2.log2(means[i] + 0.5);
                    double weight = 1.0 / (1.0 / means[i] + dispFit[i]);
                    for (int s = 0; s < m; s++) {
                        int k = s * nonzero + row; // R flattens column first
                        bx[k] = GlibcLog2.log2(rawCounts[i][s] / sizeFactors[s] + 0.5) - center;
                        bw[k] = weight;
                    }
                    row++;
                }
                pv = LFCShrink.weightedPriorVariance(bx, bw);
            } else {
                pv = betaPriorVar;
            }
            res.betaPriorVar = pv;

            double[] ridge = new double[p];
            Arrays.fill(ridge, 1.0 / pv);
            ridge[0] = 1e-6;

            res.interceptAttr = new double[g];
            for (int i = 0; i < g; i++) {
                if (allZero[i]) {
                    res.interceptAttr[i] = Double.NEGATIVE_INFINITY;
                    continue;
                }
                double[] betaInit = new double[p];
                betaInit[0] = means[i] > 0 ? RMath.glog(means[i]) : 0.0;
                NegativeBinomialGLM.GLMResult fit = NegativeBinomialGLM.fitGLM(
                        rawCounts[i], mm, sizeFactors, dispFit[i],
                        betaInit, ridge, 1e-4, false);
                double factor = 1.0 / StrictMath.log(2.0);
                for (int s = 0; s < m; s++) {
                    res.normalizedData[i][s] = fit.betaLog2 == null
                            ? fit.beta[0] * factor + fit.beta[s + 1] * factor
                            : fit.betaLog2[0] + fit.betaLog2[s + 1];
                }
                res.interceptAttr[i] = fit.betaLog2 == null
                        ? fit.beta[0] * factor
                        : fit.betaLog2[0];
            }
            return res;
        }

        // ---------- user-intercept (frozen) flow ----------
        // rlogData: samplesVector <- factor(as.character(seq_len(ncol)),
        // levels=unique(...)) keeps NATURAL level order, and factor() on an
        // existing factor keeps its levels, so model.matrix(~ 0 + samples) is
        // the plain identity in sample order (colnames samples1..samplesm).
        String[] levelOrder = new String[m];
        for (int s = 0; s < m; s++) {
            levelOrder[s] = Integer.toString(s + 1);
        }
        // model.matrix(~ 0 + samples): one 1 per sample row, natural order.
        RealMatrix mm = MatrixUtils.createRealMatrix(sampleIdentityMatrix(levelOrder));
        int p = m;

        // infinite intercepts mark the rows that were all zero in the
        // previous dataset; they are replaced by -10 and the rows drop out.
        boolean[] infinite = new boolean[g];
        double[] icpt = new double[g];
        int nKept = 0;
        for (int i = 0; i < g; i++) {
            infinite[i] = !Double.isFinite(intercept[i]);
            icpt[i] = infinite[i] ? -10.0 : intercept[i];
            if (!infinite[i]) {
                nKept++;
            }
        }
        // normalizationFactors(object) <- nf * 2^intercept (per gene row)
        double[][] nfRow = new double[g][];
        for (int i = 0; i < g; i++) {
            double p2 = rPow2(icpt[i]);
            double[] row = new double[m];
            for (int j = 0; j < m; j++) {
                row[j] = sizeFactors[j] * p2;
            }
            nfRow[i] = row;
        }
        // mcols(object)$allZero <- infiniteIntercept (replaces the old one)
        boolean[] allZero2 = infinite;
        // R's stopifnot(all(!is.na(mcols(objectNZ)$dispFit))): a row that is
        // all zero here but had a finite intercept in the earlier dataset
        // stays in objectNZ with a missing dispersion fit.
        requireDispFit(allZero2, dispFit);

        double pv;
        if (betaPriorVar == null) {
            double[] bx = new double[Math.multiplyExact(nKept, m)];
            double[] bw = new double[bx.length];
            int row = 0;
            for (int i = 0; i < g; i++) {
                if (allZero2[i]) {
                    continue;
                }
                double center = GlibcLog2.log2(baseMean[i] + 0.5);
                double weight = 1.0 / (1.0 / baseMean[i] + dispFit[i]);
                for (int s = 0; s < m; s++) {
                    int k = s * nKept + row; // R flattens column first
                    // counts(objectNZ, normalized=TRUE) uses the NEW nf
                    bx[k] = GlibcLog2.log2(rawCounts[i][s] / nfRow[i][s] + 0.5) - center;
                    bw[k] = weight;
                }
                row++;
            }
            pv = LFCShrink.weightedPriorVariance(bx, bw);
        } else {
            pv = betaPriorVar;
        }
        res.betaPriorVar = pv;

        // lambda <- 1/rep(betaPriorVar, ncol(modelMatrix)); no "Intercept"
        // column, so no wide prior anywhere.
        double[] ridge = new double[p];
        Arrays.fill(ridge, 1.0 / pv);

        // Full-rank warm start: beta_mat <- t(solve(R, t(Q) %*% y)) with
        // y = t(log(counts(normalized=TRUE) + .1)) on the NEW nf.
        boolean[] keep = new boolean[g];
        for (int i = 0; i < g; i++) {
            keep[i] = !infinite[i];
        }
        double[][] betaInitAll = qrOlsWarmStart(levelOrder, m, p, rawCounts, nfRow, keep);

        for (int i = 0; i < g; i++) {
            if (allZero2[i]) {
                continue;
            }
            NegativeBinomialGLM.GLMResult fit = NegativeBinomialGLM.fitGLM(
                    rawCounts[i], mm, nfRow[i], dispFit[i],
                    betaInitAll[i], ridge, 1e-4, false);
            double factor = 1.0 / StrictMath.log(2.0);
            // normalizedDataNZ <- t(modelMatrix %*% t(fit$betaMatrix)):
            // out[i][s] = sum_k mm[s][k] * betaLog2[i][k] (exact for the
            // 0/1 identity: each row sum has a single nonzero term).
            for (int s = 0; s < m; s++) {
                double acc = 0.0;
                for (int k = 0; k < p; k++) {
                    double b = fit.betaLog2 == null ? fit.beta[k] * factor : fit.betaLog2[k];
                    acc += mm.getEntry(s, k) * b;
                }
                res.normalizedData[i][s] = acc;
            }
        }
        // buildMatrixWithZeroRows: allZero rows stay 0.0.
        // normalizedData <- normalizedData + ifelse(infiniteIntercept, 0, intercept)
        for (int i = 0; i < g; i++) {
            if (allZero2[i]) {
                continue;
            }
            for (int s = 0; s < m; s++) {
                res.normalizedData[i][s] += intercept[i];
            }
        }
        // No "Intercept" in modelMatrixNames: R sets no intercept attribute.
        return res;
    }

    /** The plain identity in sample order: rlogData's factor keeps the
     *  natural levels of as.character(seq_len(m)), so column c is sample c. */
    private static double[][] sampleIdentityMatrix(String[] levelOrder) {
        int m = levelOrder.length;
        double[][] x = new double[m][m];
        for (int s = 0; s < m; s++) {
            x[s][s] = 1.0;
        }
        return x;
    }

    /** R_pow(2.0, y) (src/main/arithmetic.c R_pow) with x = 2.0 fixed. */
    private static double rPow2(double y) {
        if (y == 2.0) {
            return 4.0;                       // x * x
        }
        if (y == 0.0) {
            return 1.0;                       // y == 0.
        }
        if (!Double.isNaN(y) && Double.isFinite(y)) {
            return GlibcPow.pow(2.0, y);      // R_FINITE(x) &amp;&amp; R_FINITE(y)
        }
        if (Double.isNaN(y)) {
            return 2.0 + y;                   // ISNAN: x + y
        }
        if (y > 0.0) {
            return Double.POSITIVE_INFINITY;  // y == +Inf, x >= 1
        }
        if (y < 0.0) {
            return 0.0;                       // y == -Inf, x >= 1
        }
        return Double.NaN;
    }

    /**
     * fitNbinomGLMs' full-rank warm start for the ~0 + samples matrix:
     * qrx &lt;- qr(modelMatrix); beta_mat &lt;- t(solve(qr.R(qrx), t(qr.Q(qrx)) %*% y))
     * with y = t(log(counts(normalized=TRUE) + 0.1)) per kept gene.
     * Returns betaInit[keptGene][column] on the natural log scale.
     */
    private static double[][] qrOlsWarmStart(String[] levelOrder, int m, int p,
                                             int[][] rawCounts, double[][] nfRow,
                                             boolean[] keep) {
        double[][] a = new double[m][p];
        for (int s = 0; s < m; s++) {
            a[s][s] = 1.0;
        }
        double[] qraux = new double[p];
        int[] jpvt = new int[p];
        for (int c = 0; c < p; c++) {
            jpvt[c] = c + 1;
        }
        double[][] work = new double[p][2];
        LinpackRef.dqrdc2(a, m, p, 1e-7, qraux, jpvt, work);
        // Q via qr.qy on the identity columns (complete = FALSE: rank columns;
        // the ~0+samples matrix is full rank, so Q is m x m).
        double[][] q = new double[m][m];
        for (int c = 0; c < m; c++) {
            double[] e = new double[m];
            e[c] = 1.0;
            double[] qc = LinpackRef.dqrdc2Qy(a, qraux, e);
            for (int r = 0; r < m; r++) {
                q[r][c] = qc[r];
            }
        }
        // qr.R: the upper triangle of the stored matrix (lower.tri zeroed).
        double[][] r = new double[m][m];
        for (int i = 0; i < m; i++) {
            for (int j = i; j < m; j++) {
                r[i][j] = a[i][j];
            }
        }

        double[][] betaInit = new double[rawCounts.length][];
        double[] qy = new double[m];       // t(Q) %*% y for one gene
        double[] rhs = new double[m];      // working copy for gesv
        for (int i = 0; i < rawCounts.length; i++) {
            if (!keep[i]) {
                continue;
            }
            // z = t(Q) %*% y
            for (int k = 0; k < m; k++) {
                double acc = 0.0;
                for (int s2 = 0; s2 < m; s2++) {
                    acc += q[s2][k] * RMath.glog(rawCounts[i][s2] / nfRow[i][s2] + 0.1);
                }
                qy[k] = acc;
            }
            // solve(R, z) via LAPACK dgesv (R calls it with all rhs columns at
            // once; per column is exact for the same LU)
            double[][] lu = new double[m][m];
            for (int i2 = 0; i2 < m; i2++) {
                System.arraycopy(r[i2], 0, lu[i2], 0, m);
            }
            System.arraycopy(qy, 0, rhs, 0, m);
            LinpackRef.gesv(lu, rhs, m);
            betaInit[i] = rhs.clone();
        }
        return betaInit;
    }

    /** counts[i] / sizeFactors elementwise. */
    private static double[] divBy(int[] counts, double[] sizeFactors) {
        double[] out = new double[counts.length];
        for (int j = 0; j < counts.length; j++) {
            out[j] = counts[j] / sizeFactors[j];
        }
        return out;
    }
}
