package org.deseq2.analysis;

import org.deseq2.math.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;

import java.util.*;

/**
 * Port of R DESeq2's outlier replacement machinery (core.R):
 * calculateCooksDistance, nOrMoreInCell, replaceOutliers, and the
 * robustMethodOfMomentsDisp dispersion used for the Cook's cutoff.
 *
 * Only active when a design cell has >= minReplicates (7) samples
 * (DESeq(): sufficientReps -> refitWithoutOutliers).
 */
public final class ReplaceOutliers {

    private ReplaceOutliers() {
    }

    /** R's mean(x, trim=f): sort, drop floor(n*f) from each end, mean. */
    public static double trimmedMean(double[] v, double trim) {
        double[] s = v.clone();
        Arrays.sort(s);
        int n = s.length;
        int k = (int) StrictMath.floor(n * trim);
        int lo = k;
        int hi = n - k; // exclusive
        if (lo >= hi) {
            return s.length > 0 ? s[n / 2] : 0.0;
        }
        double sum = 0.0;
        for (int i = lo; i < hi; i++) {
            sum += s[i];
        }
        return sum / (hi - lo);
    }

    /**
     * nOrMoreInCell: with a 2-group design (control block then treated block),
     * a sample is "replaceable" when its group has >= n replicates.
     *
     * @param nCtrl  number of control samples
     * @param nTrt   number of treated samples
     * @param n      minimum replicates (7)
     * @return length nCtrl+nTrt flags
     */
    public static boolean[] replaceableFlags(int nCtrl, int nTrt, int n) {
        boolean[] out = new boolean[nCtrl + nTrt];
        Arrays.fill(out, 0, nCtrl, nCtrl >= n);
        Arrays.fill(out, nCtrl, nCtrl + nTrt, nTrt >= n);
        return out;
    }

    /**
     * robustMethodOfMomentsDisp (core.R): per-cell trimmed variance (with the
     * trim/scale bins from trimfn), max across cells; alpha = (v - m)/m^2,
     * floored at 0.04 (NOT the usual 1e-8).
     *
     * @param countsNorm normalized counts (genes x samples)
     * @param groupOf    group index per sample (0-based, contiguous cells)
     * @param nGroups    number of groups
     */
    public static double[] robustMethodOfMomentsDisp(double[][] countsNorm,
                                                     int[] groupOf, int nGroups) {
        int nGenes = countsNorm.length;
        int nSamples = nSamples(countsNorm);

        boolean threeOrMore = false;
        for (int g = 0; g < nGroups; g++) {
            int cnt = 0;
            for (int s : groupOf) {
                if (groupOf[s] == g) {
                    cnt++;
                }
            }
            if (cnt >= 3) {
                threeOrMore = true;
            }
        }

        double[] v = new double[nGenes];
        if (threeOrMore) {
            // trimmedCellVariance: per-cell trimmed mean -> squared error ->
            // per-cell trimmed mean of sqerror, scaled by the trimfn scale;
            // take the max across cells
            double[][] cellMean = new double[nGenes][nGroups];
            int[] cellN = new int[nGroups];
            for (int g = 0; g < nGroups; g++) {
                for (int s = 0; s < nSamples; s++) {
                    if (groupOf[s] == g) {
                        cellN[g]++;
                    }
                }
            }
            for (int g = 0; g < nGroups; g++) {
                if (cellN[g] == 0) {
                    continue;
                }
                double trim = trimRatio(cellN[g]);
                double[] col = new double[cellN[g]];
                for (int i = 0; i < nGenes; i++) {
                    int t = 0;
                    for (int s = 0; s < nSamples; s++) {
                        if (groupOf[s] == g) {
                            col[t++] = countsNorm[i][s];
                        }
                    }
                    cellMean[i][g] = trimmedMean(col, trim);
                }
            }
            double[] best = new double[nGenes];
            Arrays.fill(best, Double.NEGATIVE_INFINITY);
            for (int g = 0; g < nGroups; g++) {
                if (cellN[g] == 0) {
                    continue;
                }
                double trim = trimRatio(cellN[g]);
                double scale = trimScale(cellN[g]);
                double[] col = new double[cellN[g]];
                for (int i = 0; i < nGenes; i++) {
                    int t = 0;
                    for (int s = 0; s < nSamples; s++) {
                        if (groupOf[s] == g) {
                            col[t++] = countsNorm[i][s];
                        }
                    }
                    double tm = cellMean[i][g];
                    double[] se = new double[t];
                    for (int s2 = 0; s2 < t; s2++) {
                        se[s2] = (col[s2] - tm) * (col[s2] - tm);
                    }
                    double varEst = scale * trimmedMean(se, trim);
                    if (varEst > best[i]) {
                        best[i] = varEst;
                    }
                }
            }
            v = best;
        } else {
            // trimmedVariance: trim=1/8, scale 1.51
            for (int i = 0; i < nGenes; i++) {
                double[] row = countsNorm[i];
                double rm = trimmedMean(row, 1.0 / 8.0);
                double[] se = new double[row.length];
                for (int s = 0; s < row.length; s++) {
                    se[s] = (row[s] - rm) * (row[s] - rm);
                }
                v[i] = 1.51 * trimmedMean(se, 1.0 / 8.0);
            }
        }

        double[] alpha = new double[nGenes];
        for (int i = 0; i < nGenes; i++) {
            double m = 0.0;
            for (int s = 0; s < nSamples; s++) {
                m += countsNorm[i][s];
            }
            m /= nSamples;
            alpha[i] = (v[i] - m) / (m * m);
            // core.R: minDisp = 0.04 for the Cook's dispersion (comment: using
            // 1e-8 would give every same-group count an extreme Cook's distance)
            alpha[i] = StrictMath.max(alpha[i], 0.04);
        }
        return alpha;
    }

    /** R trimfn bins: (0,3.5] -> 1/3; (3.5,23.5] -> 1/4; else 1/8. */
    private static double trimRatio(int n) {
        if (n <= 3) {
            return 1.0 / 3.0;
        }
        if (n <= 23) {
            return 1.0 / 4.0;
        }
        return 1.0 / 8.0;
    }

    private static double trimScale(int n) {
        if (n <= 3) {
            return 2.04;
        }
        if (n <= 23) {
            return 1.86;
        }
        return 1.51;
    }

    private static int nSamples(double[][] m) {
        return m.length > 0 ? m[0].length : 0;
    }

    /** The result of one replaceOutliers pass. */
    public static class Result {
        public boolean[] replace;       // per gene: any Cook's above cutoff
        public boolean[] replaceable;   // per sample: cell has >= minReplicates
        public int[][] newCounts;       // counts with replacements applied (replaceable cols only)
        public int nReplacedGenes;
        public int nReplacedCells;
        public double[][] cooks;        // Cook's distances (genes x samples)
        public double cutoff;
        public double[] dispRobust;     // robustMethodOfMomentsDisp per gene
    }

    /**
     * replaceOutliers (core.R:2053). The caller then refits the pipeline on the
     * replaced genes (refitWithoutOutliers) when nReplacedGenes > 0.
     *
     * @param counts        raw counts (genes x samples)
     * @param mu            fitted means from the Wald-stage GLM (genes x samples)
     * @param hatDiag       hat diagonals from the Wald-stage GLM (per sample)
     * @param alpha         final dispersion per gene
     * @param sizeFactors   size factors
     * @param groupOf       group index per sample
     * @param nGroups       number of groups
     * @param p             number of model coefficients
     * @param minReplicates DESeq minReplicatesForReplace (7)
     */
    public static Result replace(int[][] counts, double[][] mu, double[][] hatDiag,
                                 double[] alpha, double[] sizeFactors,
                                 int[] groupOf, int nGroups, int p, int minReplicates) {
        return replace(counts, mu, hatDiag, alpha, null, sizeFactors,
                groupOf, nGroups, p, minReplicates);
    }

    /**
     * replaceOutliers with a normalization-factor matrix: the normalized counts
     * divide by the nf row and the replacement value is
     * {@code as.integer(trimBaseMean * nf[s])} (core.R:2075-2078); weights play
     * no role here (counts(object, normalized=TRUE) is unweighted).
     *
     * @param nfMatrix nullable genes x samples normalization factors; when null
     *                 {@code sizeFactors} is used
     */
    public static Result replace(int[][] counts, double[][] mu, double[][] hatDiag,
                                 double[] alpha, double[][] nfMatrix, double[] sizeFactors,
                                 int[] groupOf, int nGroups, int p, int minReplicates) {
        int nGenes = counts.length;
        int nSamples = nGenes > 0 ? counts[0].length : 0;
        Result r = new Result();
        r.replace = new boolean[nGenes];
        r.newCounts = new int[nGenes][];
        for (int i = 0; i < nGenes; i++) {
            r.newCounts[i] = counts[i].clone();
        }
        // nOrMoreInCell: samples in groups with >= minReplicates replicates
        r.replaceable = new boolean[nSamples];
        for (int g = 0; g < nGroups; g++) {
            int cnt = countsOf(groupOf, g);
            if (cnt >= minReplicates) {
                for (int s = 0; s < nSamples; s++) {
                    if (groupOf[s] == g) {
                        r.replaceable[s] = true;
                    }
                }
            }
        }

        // normalized counts
        double[][] norm = new double[nGenes][nSamples];
        for (int i = 0; i < nGenes; i++) {
            double[] nf = nfMatrix != null ? nfMatrix[i] : sizeFactors;
            for (int s = 0; s < nSamples; s++) {
                norm[i][s] = counts[i][s] / nf[s];
            }
        }

        // Replacement needs at least one >=7-sample cell, not every cell.
        // Robust variances exclude cells with fewer than three replicates.
        int[] varianceCells = new int[nSamples];
        Arrays.fill(varianceCells, -1);
        int eligibleCells = 0;
        for (int group = 0; group < nGroups; group++) {
            if (countsOf(groupOf, group) >= 3) {
                for (int s = 0; s < nSamples; s++) {
                    if (groupOf[s] == group) varianceCells[s] = eligibleCells;
                }
                eligibleCells++;
            }
        }
        double[] dispRobust = CooksCore.robustMethodOfMomentsDisp(norm, varianceCells, eligibleCells);

        // Cook's distances (calculateCooksDistance) on the unclamped mu assay
        double[][] cooks = CooksCore.cooksDistance(counts, mu, dispRobust, hatDiag, p);

        double cutoff = CooksCore.cutoff(p, nSamples);

        // replacement counts: as.integer(trimBaseMean * sizeFactor), where
        // trimBaseMean = mean(normalized counts, trim = 0.2) with R's arithmetic
        double[] trimBaseMean = new double[nGenes];
        for (int i = 0; i < nGenes; i++) {
            trimBaseMean[i] = CooksCore.trimmedMean(norm[i], 0.2);
        }

        int nRepGenes = 0;
        int nRepCells = 0;
        for (int i = 0; i < nGenes; i++) {
            double[] nf = nfMatrix != null ? nfMatrix[i] : sizeFactors;
            boolean any = false;
            for (int s = 0; s < nSamples; s++) {
                if (cooks[i][s] > cutoff) {
                    any = true;
                    if (r.replaceable[s]) {
                        int replacement = (int) (trimBaseMean[i] * nf[s]);
                        r.newCounts[i][s] = replacement;
                        nRepCells++;
                    }
                }
            }
            r.replace[i] = any;
            if (any) {
                nRepGenes++;
            }
        }
        r.nReplacedGenes = nRepGenes;
        r.nReplacedCells = nRepCells;
        r.cooks = cooks;
        r.cutoff = cutoff;
        r.dispRobust = dispRobust;
        return r;
    }

    /**
     * nOrMoreInCell(modelMatrix, n): per sample, does its design row appear
     * n or more times (cells = unique rows in order of first appearance).
     */
    public static boolean[] replaceableFromDesign(org.apache.commons.math3.linear.RealMatrix design,
                                                  int n) {
        int m = design.getRowDimension();
        int p = design.getColumnDimension();
        java.util.Map<String, Integer> cellIds = new java.util.LinkedHashMap<>();
        int[] cellOf = new int[m];
        for (int s = 0; s < m; s++) {
            StringBuilder sb = new StringBuilder();
            for (int j = 0; j < p; j++) {
                sb.append(design.getEntry(s, j)).append(';');
            }
            cellOf[s] = cellIds.computeIfAbsent(sb.toString(), k -> cellIds.size());
        }
        int[] cellN = new int[cellIds.size()];
        for (int s = 0; s < m; s++) {
            cellN[cellOf[s]]++;
        }
        boolean[] out = new boolean[m];
        for (int s = 0; s < m; s++) {
            out[s] = cellN[cellOf[s]] >= n;
        }
        return out;
    }

    /** cell id per sample (order of first appearance), -1 for cells with < 3 samples. */
    public static int[] bigCells(org.apache.commons.math3.linear.RealMatrix design) {
        int m = design.getRowDimension();
        int p = design.getColumnDimension();
        java.util.Map<String, Integer> cellIds = new java.util.LinkedHashMap<>();
        int[] cellOfAll = new int[m];
        for (int s = 0; s < m; s++) {
            StringBuilder sb = new StringBuilder();
            for (int j = 0; j < p; j++) {
                sb.append(design.getEntry(s, j)).append(';');
            }
            cellOfAll[s] = cellIds.computeIfAbsent(sb.toString(), k -> cellIds.size());
        }
        int[] cellN = new int[cellIds.size()];
        for (int s = 0; s < m; s++) {
            cellN[cellOfAll[s]]++;
        }
        int[] cellOf = new int[m];
        java.util.Arrays.fill(cellOf, -1);
        int nCells = 0;
        for (int s = 0; s < m; s++) {
            if (cellN[cellOfAll[s]] >= 3) {
                cellOf[s] = cellOfAll[s];
                nCells = Math.max(nCells, cellOfAll[s] + 1);
            }
        }
        return cellOf;
    }

    /** number of distinct big cells produced by {@link #bigCells}. */
    public static int nBigCells(org.apache.commons.math3.linear.RealMatrix design) {
        int[] cellOf = bigCells(design);
        int max = -1;
        for (int c : cellOf) {
            max = Math.max(max, c);
        }
        return max + 1;
    }

    private static int countsOf(int[] groupOf, int g) {
        int c = 0;
        for (int s : groupOf) {
            if (s == g) {
                c++;
            }
        }
        return c;
    }

    private static int secondCount(int[] groupOf, int nGroups) {
        if (nGroups < 2) {
            return 0;
        }
        return countsOf(groupOf, 1);
    }
}
