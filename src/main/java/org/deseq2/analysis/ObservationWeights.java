package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.data.DESeqDataSet;
import org.deseq2.math.LinpackRef;

/**
 * Port of DESeq2 1.34.0 core.R {@code getAndCheckWeights} (core.R:2681-2736):
 *
 * <pre>
 *   useWeights <- "weights" %in% assayNames(object)
 *   weights <- unname(assays(object)[["weights"]])
 *   stopifnot(all(weights >= 0))
 *   weights <- weights / apply(weights, 1, max)
 *   # once per object (attr(object,"weightsOK")):
 *   full.rank <- qr(modelMatrix)$rank == m
 *   for i:  test1 <- qr(weights[i,] * modelMatrix)$rank == m
 *           mm.sub <- modelMatrix[weights[i,] &gt; weightThreshold, , drop=FALSE]
 *           mm.sub <- mm.sub[, colSums(abs(mm.sub)) &gt; 0, drop=FALSE]
 *           test2 <- qr(mm.sub)$rank == ncol(mm.sub)
 *   rows failing -&gt; weightsFail = TRUE and mcols$allZero &lt;- TRUE
 *   attr(object, "weightsOK") &lt;- TRUE
 * </pre>
 *
 * {@code qr()$rank} is LINPACK dqrdc2 with tol 1e-7 (as R's qr.default uses).
 * Without a weights assay the result is {@code useWeights = false} and the
 * per-gene rows are null, exactly like R's {@code matrix(1, nrow, ncol)}.
 */
public final class ObservationWeights {

    /** Max-normalized weights per gene (genes x samples), null when unused. */
    public final double[][] row;
    public final boolean useWeights;
    /** R mcols(dds)$weightsFail; null when no weights or the check already ran. */
    public final boolean[] weightsFail;

    private ObservationWeights(double[][] row, boolean useWeights, boolean[] weightsFail) {
        this.row = row;
        this.useWeights = useWeights;
        this.weightsFail = weightsFail;
    }

    /**
     * The weights list of getAndCheckWeights. The first call for a data set
     * (before {@link DESeqDataSet#markWeightsChecked()}) runs the rank checks,
     * stores {@code weightsFail} on the data set and marks it checked; later
     * calls only re-do the max-normalization, like R after the attribute is set.
     *
     * @param dds             data set; {@link DESeqDataSet#hasObservationWeights()}
     *                        decides the useWeights branch
     * @param modelMatrix     the model matrix (samples x coefficients)
     * @param weightThreshold R's weightThreshold (1e-2 everywhere in DESeq())
     */
    public static ObservationWeights of(DESeqDataSet dds, RealMatrix modelMatrix,
                                        double weightThreshold) {
        if (!dds.hasObservationWeights()) {
            return new ObservationWeights(null, false, null);
        }
        double[][] raw = dds.getObservationWeights();
        int genes = raw.length;
        int samples = modelMatrix.getRowDimension();
        int m = modelMatrix.getColumnDimension();
        double[][] w = new double[genes][];
        for (int i = 0; i < genes; i++) {
            double max = raw[i][0];
            for (int s = 1; s < samples; s++) {
                if (raw[i][s] > max) {
                    max = raw[i][s];
                }
            }
            if (!(max > 0)) {
                // R: apply(weights,1,max) == 0 gives 0/0 = NaN, which already
                // fails stopifnot(all(weights >= 0)) upstream in the setter.
                throw new IllegalArgumentException(
                    "weights row with all zeros (R: weights/max with max == 0 is NaN)");
            }
            double[] wi = new double[samples];
            for (int s = 0; s < samples; s++) {
                wi[s] = raw[i][s] / max;
            }
            w[i] = wi;
        }

        boolean[] fail = dds.getWeightsFail();
        if (!dds.isWeightsChecked()) {
            // full.rank <- qr(modelMatrix)$rank == m
            double[][] xr = new double[samples][m];
            for (int i = 0; i < samples; i++) {
                for (int j = 0; j < m; j++) {
                    xr[i][j] = modelMatrix.getEntry(i, j);
                }
            }
            double[] qraux = new double[m];
            int[] jpvt = new int[m];
            for (int j = 0; j < m; j++) {
                jpvt[j] = j;
            }
            double[][] work = new double[m][2];
            int rank = LinpackRef.dqrdc2(xr, samples, m, 1e-7, qraux, jpvt, work);
            boolean fullRank = rank == m;

            fail = new boolean[genes];
            if (fullRank) {
                for (int i = 0; i < genes; i++) {
                    // test1 <- qr(weights[i,] * modelMatrix)$rank == m
                    double[][] wmm = new double[samples][m];
                    for (int s = 0; s < samples; s++) {
                        for (int j = 0; j < m; j++) {
                            wmm[s][j] = w[i][s] * modelMatrix.getEntry(s, j);
                        }
                    }
                    double[] q1 = new double[m];
                    int[] p1 = new int[m];
                    for (int j = 0; j < m; j++) {
                        p1[j] = j;
                    }
                    double[][] wk1 = new double[m][2];
                    int rank1 = LinpackRef.dqrdc2(wmm, samples, m, 1e-7, q1, p1, wk1);
                    boolean test1 = rank1 == m;

                    // test2 over the subset with weights > weightThreshold and
                    // the columns with nonzero column sums
                    boolean[] keepRow = new boolean[samples];
                    int nKept = 0;
                    for (int s = 0; s < samples; s++) {
                        keepRow[s] = w[i][s] > weightThreshold;
                        if (keepRow[s]) {
                            nKept++;
                        }
                    }
                    boolean[] keepCol = new boolean[m];
                    int nCol = 0;
                    for (int j = 0; j < m; j++) {
                        double colSum = 0.0;
                        for (int s = 0; s < samples; s++) {
                            if (keepRow[s]) {
                                colSum += Math.abs(modelMatrix.getEntry(s, j));
                            }
                        }
                        keepCol[j] = colSum > 0.0;
                        if (keepCol[j]) {
                            nCol++;
                        }
                    }
                    boolean test2;
                    if (nKept == 0 || nCol == 0) {
                        // qr of an empty matrix: R gives rank 0; ncol(mm.sub) == 0
                        // would make test2 TRUE, but nKept == 0 makes the row
                        // degenerate for test1 already
                        test2 = nCol == 0;
                    } else {
                        double[][] sub = new double[nKept][nCol];
                        int r = 0;
                        for (int s = 0; s < samples; s++) {
                            if (!keepRow[s]) {
                                continue;
                            }
                            int c = 0;
                            for (int j = 0; j < m; j++) {
                                if (keepCol[j]) {
                                    sub[r][c++] = modelMatrix.getEntry(s, j);
                                }
                            }
                            r++;
                        }
                        double[] q2 = new double[nCol];
                        int[] p2 = new int[nCol];
                        for (int j = 0; j < nCol; j++) {
                            p2[j] = j;
                        }
                        double[][] wk2 = new double[nCol][2];
                        int rank2 = LinpackRef.dqrdc2(sub, nKept, nCol, 1e-7, q2, p2, wk2);
                        test2 = rank2 == nCol;
                    }
                    fail[i] = !(test1 & test2);
                }
            } else {
                // not full rank (betaPrior=TRUE compatibility): weights.ok is a
                // per-gene vector, num.zero counts the samples with
                // weights[i,s] * modelMatrix[s,j] == 0 for that gene
                java.util.Arrays.fill(fail, false);
                for (int j = 0; j < m; j++) {
                    for (int i = 0; i < genes; i++) {
                        int numZero = 0;
                        for (int s = 0; s < samples; s++) {
                            if (w[i][s] * modelMatrix.getEntry(s, j) == 0.0) {
                                numZero++;
                            }
                        }
                        if (numZero == samples) {
                            fail[i] = true;
                        }
                    }
                }
            }
            dds.setWeightsFail(fail);
            dds.markWeightsChecked();
        }
        return new ObservationWeights(w, true, fail);
    }
}
