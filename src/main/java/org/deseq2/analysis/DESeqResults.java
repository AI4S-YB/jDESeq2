package org.deseq2.analysis;

import java.util.List;

/**
 * Results of differential expression analysis.
 *
 * Contains all output metrics from DESeq2 analysis:
 * - baseMean: mean normalized counts
 * - log2FoldChange: log2 fold change (treatment vs control)
 * - lfcSE: standard error of log2 fold change
 * - stat: Wald statistic
 * - pvalue: Wald test p-value
 * - padj: FDR-adjusted p-value (Benjamini-Hochberg)
 */
public class DESeqResults {

    private final List<String> geneNames;
    private final double[] baseMean;
    private final double[] log2FoldChange;
    private final double[] lfcSE;
    private final double[] waldStatistic;
    private final double[] pvalue;
    private final double[] padj;

    /**
     * Creates DESeqResults from complete analysis.
     *
     * @param geneNames gene identifiers
     * @param baseMean mean normalized counts
     * @param log2FoldChange log2 fold changes
     * @param lfcSE standard errors of log2FC
     * @param waldStatistic Wald statistics
     * @param pvalue p-values
     * @param padj adjusted p-values
     */
    public DESeqResults(List<String> geneNames,
                       double[] baseMean,
                       double[] log2FoldChange,
                       double[] lfcSE,
                       double[] waldStatistic,
                       double[] pvalue,
                       double[] padj) {
        this.geneNames = geneNames;
        this.baseMean = baseMean;
        this.log2FoldChange = log2FoldChange;
        this.lfcSE = lfcSE;
        this.waldStatistic = waldStatistic;
        this.pvalue = pvalue;
        this.padj = padj;
    }

    // Getters
    public List<String> getGeneNames() { return geneNames; }
    public double[] getBaseMean() { return baseMean; }
    public double[] getLog2FoldChange() { return log2FoldChange; }
    public double[] getLfcSE() { return lfcSE; }
    public double[] getWaldStatistic() { return waldStatistic; }
    public double[] getPvalue() { return pvalue; }
    public double[] getPadj() { return padj; }

    /**
     * Gets number of genes.
     */
    public int getNumGenes() {
        return geneNames.size();
    }

    /**
     * Exports results to CSV string.
     */
    public String toCSV() {
        StringBuilder sb = new StringBuilder();
        sb.append("gene,baseMean,log2FoldChange,lfcSE,stat,pvalue,padj\n");

        for (int i = 0; i < geneNames.size(); i++) {
            // Use high precision for accurate comparison with R
            sb.append(String.format("%s,%.15f,%.15f,%.15f,%.15f,%.15e,%.15e\n",
                geneNames.get(i),
                baseMean[i],
                log2FoldChange[i],
                lfcSE[i],
                waldStatistic[i],
                pvalue[i],
                padj[i]));
        }

        return sb.toString();
    }

    /**
     * Prints summary statistics.
     */
    public void printSummary(double padjThreshold) {
        int numSignificant = 0;
        int numUpregulated = 0;
        int numDownregulated = 0;

        for (int i = 0; i < geneNames.size(); i++) {
            if (!Double.isNaN(padj[i]) && padj[i] < padjThreshold) {
                numSignificant++;
                if (log2FoldChange[i] > 0) {
                    numUpregulated++;
                } else {
                    numDownregulated++;
                }
            }
        }

        System.out.println("\nDifferential Expression Summary (padj < " + padjThreshold + "):");
        System.out.println("  Total genes:        " + geneNames.size());
        System.out.println("  Significant genes:  " + numSignificant);
        System.out.println("  Upregulated:        " + numUpregulated);
        System.out.println("  Downregulated:      " + numDownregulated);
    }

    /**
     * Computes DESeq results from GLM results.
     *
     * @param geneNames gene identifiers
     * @param glmResults GLM fitting results for all genes
     * @param counts count matrix
     * @param sizeFactors size factors
     * @param treatmentCoefIndex index of treatment coefficient (usually 1)
     * @return DESeqResults object
     */
    public static DESeqResults fromGLMResults(List<String> geneNames,
                                             NegativeBinomialGLM.GLMResult[] glmResults,
                                             int[][] counts,
                                             double[] sizeFactors,
                                             int treatmentCoefIndex,
                                             org.apache.commons.math3.linear.RealMatrix designMatrix) {
        return fromGLMResults(geneNames, glmResults, counts, sizeFactors,
                treatmentCoefIndex, designMatrix, null, null);
    }

    public static DESeqResults fromGLMResults(List<String> geneNames,
                                             NegativeBinomialGLM.GLMResult[] glmResults,
                                             int[][] counts,
                                             double[] sizeFactors,
                                             int treatmentCoefIndex,
                                             org.apache.commons.math3.linear.RealMatrix designMatrix,
                                             double[] contrast) {
        return fromGLMResults(geneNames, glmResults, counts, sizeFactors,
                treatmentCoefIndex, designMatrix, contrast, null);
    }

    /**
     * results(dds, contrast=c(...)) support: an arbitrary contrast vector c
     * (natural-log-scale model-matrix coefficients) gives
     * lfc = c'beta (converted to log2), lfcSE = sqrt(c' Sigma c) * log2(e)
     * from the sandwich covariance, stat = lfc/lfcSE (scale-invariant).
     * contrast == null selects the single treatment coefficient (e_c),
     * reproducing the legacy behavior bit-for-bit.
     */
    public static DESeqResults fromGLMResults(List<String> geneNames,
                                             NegativeBinomialGLM.GLMResult[] glmResults,
                                             int[][] counts,
                                             double[] sizeFactors,
                                             int treatmentCoefIndex,
                                             org.apache.commons.math3.linear.RealMatrix designMatrix,
                                             double[] contrast,
                                             double[][] cooksForFilter) {
        return fromGLMResults(geneNames, glmResults, counts, sizeFactors, treatmentCoefIndex,
                designMatrix, contrast, cooksForFilter, WaldHypothesis.fromProperties());
    }

    /** Explicit hypothesis options take precedence over the corpus CLI properties. */
    public static DESeqResults fromGLMResults(List<String> geneNames,
                                             NegativeBinomialGLM.GLMResult[] glmResults,
                                             int[][] counts, double[] sizeFactors, int treatmentCoefIndex,
                                             org.apache.commons.math3.linear.RealMatrix designMatrix,
                                             double[] contrast, double[][] cooksForFilter, WaldHypothesis hypothesis) {
        return fromGLMResults(geneNames, glmResults, counts, sizeFactors, treatmentCoefIndex,
                designMatrix, contrast, cooksForFilter, hypothesis, null);
    }

    /** Additional inputs (results.R beyond the mcols pull): an explicit
     *  allZero vector (weightsFail rows included) which forces NA on the
     *  lfc/se/stat/p columns while baseMean keeps its (weighted) value. */
    public static DESeqResults fromGLMResults(List<String> geneNames,
                                             NegativeBinomialGLM.GLMResult[] glmResults,
                                             int[][] counts, double[] sizeFactors, int treatmentCoefIndex,
                                             org.apache.commons.math3.linear.RealMatrix designMatrix,
                                             double[] contrast, double[][] cooksForFilter, WaldHypothesis hypothesis,
                                             boolean[] allZero) {
        return fromGLMResults(geneNames, glmResults, counts, sizeFactors, treatmentCoefIndex,
                designMatrix, contrast, cooksForFilter, hypothesis, allZero, null, null);
    }

    /** The stored WaldStatistic_/WaldPvalue_ columns of nbinomWaldTest (the
     *  treatment coefficient, merged over the refit genes), or null when the
     *  caller has no stored columns and results() must recompute. */
    public static DESeqResults fromGLMResults(List<String> geneNames,
                                             NegativeBinomialGLM.GLMResult[] glmResults,
                                             int[][] counts, double[] sizeFactors, int treatmentCoefIndex,
                                             org.apache.commons.math3.linear.RealMatrix designMatrix,
                                             double[] contrast, double[][] cooksForFilter, WaldHypothesis hypothesis,
                                             boolean[] allZero, double[] storedStat, double[] storedP) {
        return fromGLMResults(geneNames, glmResults, counts, sizeFactors, treatmentCoefIndex,
                designMatrix, contrast, cooksForFilter, hypothesis, allZero, storedStat, storedP, null);
    }

    /** As above, with mcols$replace flags for the supplied post-replacement counts. */
    public static DESeqResults fromGLMResults(List<String> geneNames,
                                             NegativeBinomialGLM.GLMResult[] glmResults,
                                             int[][] counts, double[] sizeFactors, int treatmentCoefIndex,
                                             org.apache.commons.math3.linear.RealMatrix designMatrix,
                                             double[] contrast, double[][] cooksForFilter, WaldHypothesis hypothesis,
                                             boolean[] allZero, double[] storedStat, double[] storedP,
                                             boolean[] replaced) {
        int numGenes = geneNames.size();
        if (hypothesis == null) throw new IllegalArgumentException("Missing Wald hypothesis");
        hypothesis.checkRows(numGenes);
        int columns = designMatrix.getColumnDimension();
        if (contrast == null && (treatmentCoefIndex < 0 || treatmentCoefIndex >= columns)) {
            throw new IllegalArgumentException("Treatment coefficient outside design matrix");
        }
        if (numGenes == 0 || glmResults.length != numGenes || counts.length != numGenes
                || sizeFactors.length != designMatrix.getRowDimension()) {
            throw new IllegalArgumentException("Wald inputs have inconsistent dimensions");
        }
        int residualDf = designMatrix.getRowDimension() - columns;
        NumericContrast numeric = contrast == null ? null : new NumericContrast(designMatrix, contrast);
        // results() reports the stored columns for a coefficient pull without a
        // lfcThreshold test (results.R 437-445); a contrast or threshold
        // recomputes (results.R 461-479). The stored columns already carry the
        // distribution nbinomWaldTest used — the t tail for the untouched genes
        // and, after a refit, the normal tail for the replaced ones.
        boolean pullStored = contrast == null && storedStat != null && storedP != null
                && hypothesis.reportsStoredColumns();
        double[] baseMean = new double[numGenes];
        double[] log2FoldChange = new double[numGenes];
        double[] lfcSE = new double[numGenes];
        double[] waldStatistic = new double[numGenes];
        double[] pvalue = new double[numGenes];
        final double LOG2_E = 1.0 / StrictMath.log(2);
        for (int i = 0; i < numGenes; i++) {
            baseMean[i] = calculateBaseMean(counts[i], sizeFactors);
            NegativeBinomialGLM.GLMResult fit = glmResults[i];
            boolean contrastZero = false;
            if (baseMean[i] == 0 || (allZero != null && allZero[i])) {
                log2FoldChange[i] = lfcSE[i] = org.deseq2.math.RDpq.NA_REAL;
            } else if (numeric != null) {
                numeric.estimate(i, fit, counts[i], sizeFactors, log2FoldChange, lfcSE);
                contrastZero = numeric.allZero(counts[i]);
                if (contrastZero) log2FoldChange[i] = 0;
            } else {
                // Preserve optimized coefficients in their native log2 representation.
                log2FoldChange[i] = fit.betaLog2 != null ? fit.betaLog2[treatmentCoefIndex]
                        : fit.beta[treatmentCoefIndex] * LOG2_E;
                lfcSE[i] = fit.betaSELog2 != null ? fit.betaSELog2[treatmentCoefIndex]
                        : fit.betaSE[treatmentCoefIndex] * LOG2_E;
            }
            if (pullStored) {
                waldStatistic[i] = storedStat[i];
                pvalue[i] = storedP[i];
            } else if (allZero != null && allZero[i]) {
                // allZero rows carry NA lfc/SE (buildDataFrameWithNARows); a
                // lfcThreshold test recomputes stat/pvalue from those
                hypothesis.test(i, residualDf, log2FoldChange[i], lfcSE[i], false,
                        waldStatistic, pvalue);
            } else {
                hypothesis.test(i, residualDf, log2FoldChange[i], lfcSE[i], contrastZero,
                        waldStatistic, pvalue);
            }
        }

        // pvalue = NA for genes whose max Cook's distance (over samples in
        // >=3-replicate cells) exceeds qf(0.99, p, m - p); 2-level one-variable
        // designs exempt an outlier sample when >=3 other samples have higher
        // counts for that gene.
        applyCooksFilter(geneNames, glmResults, counts, sizeFactors, designMatrix, pvalue,
                cooksForFilter);
        applyReplacementZeros(replaced, baseMean, log2FoldChange, lfcSE, waldStatistic, pvalue);

        double[] padj = IndependentFiltering.applyIndependentFiltering(baseMean, pvalue, 0.1);
        return new DESeqResults(geneNames, baseMean, log2FoldChange, lfcSE,
                               waldStatistic, pvalue, padj);
    }

    /**
     * results() options beyond the mcols pull (results.R): which coefficient
     * (or numeric contrast), the Cook's cutoff, independent filtering, the
     * two-level outlier heuristic switch and the replaced-counts handling.
     */
    public static final class ResultsOptions {
        /** column of betaMatrix for lfc/se (results(name); last by default) */
        public int coefIndex = -1;
        /** results(contrast = c("factor", "reference", "other")) reports -1
         *  times a stored coefficient (cleanContrast flips lfc and Wald stat) */
        public double coefSign = 1.0;
        /** numeric contrast vector (natural-log scale), or null */
        public double[] contrast;
        /** genes x samples normalization-factor matrix, or null */
        public double[][] nfMatrix;
        /** first-fit cooks with the replaceable samples zeroed (refit case), or null */
        public double[][] cooksForFilter;
        /** the UNZEROED first-fit cooks assay (results() restores it after a
         *  refit; the low-count-outlier heuristic's which.max uses it), or null */
        public double[][] cooksAssay;
        /** max-normalized weights rows (getAndCheckWeights output), or null */
        public double[][] weights;
        /** mcols$allZero (raw zeros plus weightsFail), or null (derive from baseMean == 0) */
        public boolean[] allZero;
        /** baseMean from the data set (weighted, nf), or null (compute unweighted) */
        public double[] baseMeanIn;
        /** mcols$replace flags, or null (no replacement happened) */
        public boolean[] replaced;
        /** character contrast pull case: indices of the samples in the two
         *  compared levels (contrastAllZeroCharacter), or null */
        public int[] characterContrastSamples;
        /** stored WaldStatistic_ columns (genes x p, nbinomWaldTest merged
         *  after a refit), or null: results() default branch and the
         *  character-contrast pull cases report these (results.R 437-445) */
        public double[][] waldStatisticIn;
        /** stored WaldPvalue_ columns (genes x p), or null */
        public double[][] waldPvalueIn;
        /** results() low-count-outlier heuristic (one 2-level factor designs only) */
        public boolean twoLevelHeuristic;
        /** Double.NaN: the qf(.99, p, m-p) default; NaN also via this default */
        public double cooksCutoff = Double.NaN;
        public boolean independentFiltering = true;
        public double alpha = 0.1;
    }

    /**
     * results() for a general design (matrix model, optional nf matrix and
     * observation weights): the columns baseMean/log2FoldChange/lfcSE/stat/
     * pvalue/padj of results(dds, ...) after DESeq(test="Wald").
     */
    public static DESeqResults fromGLMResults(List<String> geneNames,
                                              NegativeBinomialGLM.GLMResult[] glmResults,
                                              int[][] counts, double[] sizeFactors,
                                              org.apache.commons.math3.linear.RealMatrix designMatrix,
                                              ResultsOptions opt, WaldHypothesis hypothesis) {
        int numGenes = geneNames.size();
        if (hypothesis == null) throw new IllegalArgumentException("Missing Wald hypothesis");
        hypothesis.checkRows(numGenes);
        int columns = designMatrix.getColumnDimension();
        int coefIndex = opt.coefIndex >= 0 ? opt.coefIndex : columns - 1;
        if (opt.contrast == null && (coefIndex < 0 || coefIndex >= columns)) {
            throw new IllegalArgumentException("Treatment coefficient outside design matrix");
        }
        if (numGenes == 0 || glmResults.length != numGenes || counts.length != numGenes
                || sizeFactors.length != designMatrix.getRowDimension()) {
            throw new IllegalArgumentException("Wald inputs have inconsistent dimensions");
        }
        int m = designMatrix.getRowDimension();
        int p = columns;
        int residualDf = m - p;
        double cutoff = Double.isNaN(opt.cooksCutoff) ? CooksCore.cutoff(p, m) : opt.cooksCutoff;
        NumericContrast numeric = opt.contrast == null ? null
                : new NumericContrast(designMatrix, opt.contrast, opt.nfMatrix, opt.weights);
        boolean flipped = numeric == null && opt.coefSign < 0;
        double[] baseMean = new double[numGenes];
        double[] log2FoldChange = new double[numGenes];
        double[] lfcSE = new double[numGenes];
        double[] waldStatistic = new double[numGenes];
        double[] pvalue = new double[numGenes];
        boolean[] contrastZero = pullFoldChanges(glmResults, counts, sizeFactors, coefIndex, numeric, opt,
                baseMean, log2FoldChange, lfcSE);
        // cleanContrast's contrastAllZero (results.R 902-905, 1183-1189): a
        // character contrast whose two compared levels have all-zero counts
        // zeroes the row (969-974) — the pull case needs the counts rule,
        // because a stored coefficient never reaches contrastAllZeroNumeric.
        // The log2FoldChange is zeroed BEFORE the stat/pvalue loop, so a
        // lfcThreshold test recomputes from the zeroed value like results.R;
        // lfcSE keeps its value.
        boolean[] charZero = null;
        if (opt.characterContrastSamples != null) {
            charZero = new boolean[numGenes];
            for (int i = 0; i < numGenes; i++) {
                charZero[i] = allZeroAtSamples(counts[i], opt.characterContrastSamples);
                if (charZero[i] && !(opt.allZero != null && opt.allZero[i])) {
                    log2FoldChange[i] = 0;
                }
            }
        }
        // results() reports the stored WaldStatistic_/WaldPvalue_ columns when
        // the pulled table is a coefficient (the default branch at results.R
        // 437-445 and the character-contrast pull cases at 861-902): a
        // lfcThreshold test or a numeric/list contrast recomputes instead. The
        // stored columns already carry the distribution nbinomWaldTest used —
        // the t tail for the untouched genes and, after a refit, the normal
        // tail for the replaced ones (refitWithoutOutliers calls nbinomWaldTest
        // without useT). The flip of contrast = c("factor", reference, other)
        // applies to the stored stat as well, but never to the stored p-value
        // (results.R 880: res$stat <- -1 * res$stat).
        boolean pullStored = opt.contrast == null && opt.waldStatisticIn != null
                && opt.waldPvalueIn != null && hypothesis.reportsStoredColumns();
        for (int i = 0; i < numGenes; i++) {
            if (pullStored) {
                double s = opt.waldStatisticIn[i][coefIndex];
                waldStatistic[i] = flipped ? negateStored(s) : s;
                pvalue[i] = opt.waldPvalueIn[i][coefIndex];
                if (charZero != null && charZero[i] && !(opt.allZero != null && opt.allZero[i])) {
                    waldStatistic[i] = 0;
                    pvalue[i] = 1;
                }
            } else if (opt.allZero != null && opt.allZero[i]) {
                // allZero rows: nbinomWaldTest stored NA stat/p (a flipped
                // coefficient multiplies that NA by -1), and a lfcThreshold
                // test then recomputes stat/pvalue from the NA lfc and SE
                hypothesis.test(i, residualDf, org.deseq2.math.RDpq.NA_REAL,
                        org.deseq2.math.RDpq.NA_REAL, false, waldStatistic, pvalue);
                if (flipped && hypothesis.isDefault()) waldStatistic[i] = org.deseq2.math.RDpq.QUIET_NA_REAL;
            } else {
                hypothesis.test(i, residualDf, log2FoldChange[i], lfcSE[i],
                        contrastZero != null && contrastZero[i], waldStatistic, pvalue);
            }
        }

        applyCooksFilterGeneral(geneNames, glmResults, counts, sizeFactors, designMatrix,
                pvalue, opt, cutoff);

        applyReplacementZeros(opt.replaced, baseMean, log2FoldChange, lfcSE, waldStatistic, pvalue);

        double[] padj = opt.independentFiltering
                ? IndependentFiltering.applyIndependentFiltering(baseMean, pvalue, opt.alpha)
                : PAdjust.adjust(pvalue, "BH");
        return new DESeqResults(geneNames, baseMean, log2FoldChange, lfcSE,
                waldStatistic, pvalue, padj);
    }

    private static boolean allZeroAtSamples(int[] counts, int[] samples) {
        for (int s : samples) {
            if (counts[s] != 0) return false;
        }
        return true;
    }

    /** results.R:549-556: apply nowZero after Cook's filtering, before p-value adjustment. */
    private static void applyReplacementZeros(boolean[] replaced, double[] baseMean, double[] log2FoldChange,
                                              double[] lfcSE, double[] stat, double[] pvalue) {
        if (replaced == null) return;
        for (int i = 0; i < baseMean.length; i++) {
            if (replaced[i] && baseMean[i] == 0) {
                log2FoldChange[i] = 0;
                lfcSE[i] = 0;
                stat[i] = 0;
                pvalue[i] = 1;
            }
        }
    }

    /**
     * R's {@code -1 * x} on a stored Wald statistic (results.R 880): the sign
     * flips exactly, and R's NA_real_ — a signalling NaN — comes back quiet
     * with its payload kept (0x7ff00000000007a2 -> 0x7ff80000000007a2).
     */
    private static double negateStored(double v) {
        if (org.deseq2.math.RDpq.isNA(v)) return org.deseq2.math.RDpq.QUIET_NA_REAL;
        return Double.isNaN(v) ? v : -v;
    }

    /**
     * baseMean, log2FoldChange and lfcSE as results() pulls them: the stored
     * coefficient {@code coefIndex} (times {@code opt.coefSign}), or
     * getContrast for a numeric contrast with its all-zero-contrast rule.
     * Returns the all-zero flags of a numeric contrast, else null.
     */
    private static boolean[] pullFoldChanges(NegativeBinomialGLM.GLMResult[] glmResults, int[][] counts,
                                             double[] sizeFactors, int coefIndex, NumericContrast numeric,
                                             ResultsOptions opt, double[] baseMean, double[] log2FoldChange,
                                             double[] lfcSE) {
        int numGenes = baseMean.length;
        boolean[] contrastZero = numeric == null ? null : new boolean[numGenes];
        boolean flipped = numeric == null && opt.coefSign < 0;
        int nzPos = 0;
        final double LOG2_E = 1.0 / StrictMath.log(2);
        for (int i = 0; i < numGenes; i++) {
            baseMean[i] = opt.baseMeanIn != null ? opt.baseMeanIn[i]
                    : calculateBaseMeanNf(counts[i], sizeFactors, opt.nfMatrix == null ? null : opt.nfMatrix[i]);
            boolean excluded = opt.allZero != null && opt.allZero[i];
            NegativeBinomialGLM.GLMResult fit = glmResults[i];
            if (excluded || baseMean[i] == 0) {
                // buildDataFrameWithNARows leaves NA here; cleanContrast's
                // -1 turns it into R's NA after an operation (7ff80000000007a2)
                log2FoldChange[i] = flipped ? org.deseq2.math.RDpq.QUIET_NA_REAL
                        : org.deseq2.math.RDpq.NA_REAL;
                lfcSE[i] = org.deseq2.math.RDpq.NA_REAL;
            } else if (numeric != null) {
                // reference quirk: getContrast passes the FULL weights matrix
                // while y/nf/beta are objectNZ, so the C++ reads
                // weights.row(nzPosition) — the weights of the gene at that
                // position, not the gene's own row
                numeric.estimate(i, fit, counts[i], sizeFactors, log2FoldChange, lfcSE,
                        opt.weights != null ? opt.weights[nzPos] : null);
                contrastZero[i] = numeric.allZero(counts[i]);
                if (contrastZero[i]) log2FoldChange[i] = 0;
            } else {
                log2FoldChange[i] = fit.betaLog2 != null ? fit.betaLog2[coefIndex]
                        : fit.beta[coefIndex] * LOG2_E;
                if (flipped) log2FoldChange[i] = -log2FoldChange[i];
                lfcSE[i] = fit.betaSELog2 != null ? fit.betaSELog2[coefIndex]
                        : fit.betaSE[coefIndex] * LOG2_E;
            }
            if (!excluded) nzPos++;
        }
        return contrastZero;
    }

    /**
     * results() after DESeq(test="LRT"): log2FoldChange/lfcSE are those of
     * the coefficient or the contrast (nbinomLRT stores the full model's
     * columns; a numeric contrast runs getContrast for them), while stat and
     * pvalue are always the LRT statistic and p-value (cleanContrast
     * overwrites them after building the contrast table).
     */
    public static DESeqResults fromLRTResults(List<String> geneNames,
                                              NegativeBinomialGLM.GLMResult[] glmFull,
                                              double[] lrtStatistic, double[] lrtPvalue,
                                              int[][] counts, double[] sizeFactors,
                                              org.apache.commons.math3.linear.RealMatrix designMatrix,
                                              ResultsOptions opt) {
        int numGenes = geneNames.size();
        int columns = designMatrix.getColumnDimension();
        int coefIndex = opt.coefIndex >= 0 ? opt.coefIndex : columns - 1;
        int m = designMatrix.getRowDimension();
        int p = columns;
        double cutoff = Double.isNaN(opt.cooksCutoff) ? CooksCore.cutoff(p, m) : opt.cooksCutoff;
        NumericContrast numeric = opt.contrast == null ? null
                : new NumericContrast(designMatrix, opt.contrast, opt.nfMatrix, opt.weights);
        double[] baseMean = new double[numGenes];
        double[] log2FoldChange = new double[numGenes];
        double[] lfcSE = new double[numGenes];
        double[] stat = new double[numGenes];
        double[] pvalue = new double[numGenes];
        pullFoldChanges(glmFull, counts, sizeFactors, coefIndex, numeric, opt,
                baseMean, log2FoldChange, lfcSE);
        // cleanContrast's contrastAllZero zeroing runs BEFORE the LRT overwrite
        // (results.R 971-976): the character rule zeroes log2FoldChange, whose
        // value the LRT table keeps, while stat/pvalue become the LRT's
        if (opt.characterContrastSamples != null) {
            for (int i = 0; i < numGenes; i++) {
                if (allZeroAtSamples(counts[i], opt.characterContrastSamples)
                        && !(opt.allZero != null && opt.allZero[i])) {
                    log2FoldChange[i] = 0;
                }
            }
        }
        for (int i = 0; i < numGenes; i++) {
            stat[i] = lrtStatistic[i];
            pvalue[i] = lrtPvalue[i];
        }

        applyCooksFilterGeneral(geneNames, glmFull, counts, sizeFactors, designMatrix,
                pvalue, opt, cutoff);

        applyReplacementZeros(opt.replaced, baseMean, log2FoldChange, lfcSE, stat, pvalue);

        double[] padj = opt.independentFiltering
                ? IndependentFiltering.applyIndependentFiltering(baseMean, pvalue, opt.alpha)
                : PAdjust.adjust(pvalue, "BH");
        return new DESeqResults(geneNames, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj);
    }

    /** baseMean = rowMeans(counts / nfRow) (nfRow == sizeFactors when null). */
    private static double calculateBaseMeanNf(int[] counts, double[] sizeFactors, double[] nfRow) {
        double[] norm = new double[counts.length];
        for (int i = 0; i < counts.length; i++) {
            double[] nf = nfRow != null ? nfRow : sizeFactors;
            norm[i] = counts[i] / nf[i];
        }
        return org.deseq2.math.X87Sum.rRowMean(norm);
    }

    /**
     * results()-level Cook's outlier filter for the general pipeline.
     * maxCooks comes from the first-fit cooks (with replaceable samples zeroed
     * after a refit — cooksForFilter), else is recomputed from the final fits
     * exactly like the legacy path; the low-count-outlier heuristic runs only
     * when {@code opt.twoLevelHeuristic} is set (results.R:519-541 gates it on
     * a one-variable 2-level factor formula design).
     */
    private static void applyCooksFilterGeneral(List<String> geneNames,
                                                NegativeBinomialGLM.GLMResult[] glmResults,
                                                int[][] counts, double[] sizeFactors,
                                                org.apache.commons.math3.linear.RealMatrix designMatrix,
                                                double[] pvalue,
                                                ResultsOptions opt, double cutoff) {
        int numGenes = geneNames.size();
        int m = designMatrix.getRowDimension();
        int p = designMatrix.getColumnDimension();
        if (m <= p) {
            return;  // recordMaxCooks: maxCooks all NA -> cooksOutlier all NA
        }

        // cells = unique design rows in order of first appearance
        java.util.Map<String, Integer> cellIds = new java.util.LinkedHashMap<>();
        int[] cellOfAll = new int[m];
        for (int s = 0; s < m; s++) {
            StringBuilder sb = new StringBuilder();
            for (int j = 0; j < p; j++) {
                sb.append(designMatrix.getEntry(s, j)).append(';');
            }
            cellOfAll[s] = cellIds.computeIfAbsent(sb.toString(), k -> cellIds.size());
        }
        int[] cellN = new int[cellIds.size()];
        for (int s = 0; s < m; s++) {
            cellN[cellOfAll[s]]++;
        }
        boolean[] sampleInBigCell = new boolean[m];
        int[] cellOf = new int[m];
        java.util.Arrays.fill(cellOf, -1);
        int nCells = 0;
        boolean anyBigCell = false;
        for (int s = 0; s < m; s++) {
            if (cellN[cellOfAll[s]] >= 3) {
                sampleInBigCell[s] = true;
                cellOf[s] = cellOfAll[s];
                nCells = Math.max(nCells, cellOfAll[s] + 1);
                anyBigCell = true;
            }
        }
        if (!anyBigCell) {
            return;
        }

        double[][] cooks;
        if (opt.cooksForFilter != null) {
            cooks = opt.cooksForFilter;
        } else {
            // robustMethodOfMomentsDisp on counts(normalized = TRUE) —
            // unweighted, nf-based
            double[][] norm = new double[numGenes][m];
            for (int i = 0; i < numGenes; i++) {
                double[] nf = opt.nfMatrix != null ? opt.nfMatrix[i] : sizeFactors;
                for (int s = 0; s < m; s++) {
                    norm[i][s] = counts[i][s] / nf[s];
                }
            }
            double[] dispRobust = CooksCore.robustMethodOfMomentsDisp(norm, cellOf, nCells);
            double[][] mu = new double[numGenes][];
            double[][] hat = new double[numGenes][];
            for (int i = 0; i < numGenes; i++) {
                NegativeBinomialGLM.GLMResult g = glmResults[i];
                if (g == null) {
                    // excluded (allZero) rows: no fit -> NaN cooks, no filtering
                    mu[i] = new double[m];
                    java.util.Arrays.fill(mu[i], Double.NaN);
                    hat[i] = new double[m];
                    java.util.Arrays.fill(hat[i], Double.NaN);
                    continue;
                }
                mu[i] = g.muRaw != null ? g.muRaw : g.mu;
                hat[i] = g.hatDiagonals;
            }
            cooks = CooksCore.cooksDistance(counts, mu, dispRobust, hat, p);
        }
        double[] maxCooks = CooksCore.maxCooks(cooks, sampleInBigCell);

        boolean twoLevelDesign = opt.twoLevelHeuristic && p == 2;
        // results() restores the UNZEROED first-fit cooks assay after a refit;
        // the heuristic's which.max runs over that array
        double[][] heuristicCooks = opt.cooksAssay != null ? opt.cooksAssay : cooks;

        for (int i = 0; i < numGenes; i++) {
            double mc = maxCooks[i];
            if (Double.isNaN(mc) || !(mc > cutoff)) {
                continue;
            }
            if (twoLevelDesign) {
                // dontFilter: the sample with the largest Cook's distance
                // (which.max over ALL samples, first maximum)
                int argmax = -1;
                double fullMax = Double.NEGATIVE_INFINITY;
                for (int s = 0; s < m; s++) {
                    if (!Double.isNaN(heuristicCooks[i][s]) && heuristicCooks[i][s] > fullMax) {
                        fullMax = heuristicCooks[i][s];
                        argmax = s;
                    }
                }
                if (argmax < 0) {
                    continue;
                }
                int outCount = counts[i][argmax];
                int higher = 0;
                for (int s = 0; s < m; s++) {
                    if (counts[i][s] > outCount) {
                        higher++;
                    }
                }
                if (higher >= 3) {
                    continue;
                }
            }
            pvalue[i] = org.deseq2.math.RDpq.NA_REAL;
        }
    }

    /**
     * baseMean = rowMeans(counts / sizeFactors): R accumulates the row in an
     * x87 80-bit long double and divides before the single rounding to
     * double (src/main/array.c do_colsum).
     */
    private static double calculateBaseMean(int[] counts, double[] sizeFactors) {
        double[] norm = new double[counts.length];
        for (int i = 0; i < counts.length; i++) {
            norm[i] = counts[i] / sizeFactors[i];
        }
        return org.deseq2.math.X87Sum.rRowMean(norm);
    }

    /**
     * results()-level Cook's outlier filter (results.R lines 172-205).
     * cutoff = qf(0.99, p, m - p); genes with maxCooks > cutoff get
     * pvalue = NA (which then propagates to padj through independent
     * filtering). maxCooks is taken over samples belonging to cells with
     * >= 3 replicates (recordMaxCooks / nOrMoreInCell). For a one-variable
     * 2-level design an outlier is exempt when at least 3 other samples of
     * the same gene have higher counts than the flagged sample.
     */
    private static void applyCooksFilter(List<String> geneNames,
                                         NegativeBinomialGLM.GLMResult[] glmResults,
                                         int[][] counts,
                                         double[] sizeFactors,
                                         org.apache.commons.math3.linear.RealMatrix designMatrix,
                                         double[] pvalue,
                                         double[][] cooksForFilter) {
        int numGenes = geneNames.size();
        int m = designMatrix.getRowDimension();
        int p = designMatrix.getColumnDimension();
        if (m <= p) {
            return;  // recordMaxCooks: maxCooks all NA -> cooksOutlier all NA
        }

        // cells = unique design rows in order of first appearance
        // (nOrMoreInCell via row_hash); samplesForCooks = cells with >= 3 samples
        java.util.Map<String, Integer> cellIds = new java.util.LinkedHashMap<>();
        int[] cellOfAll = new int[m];
        for (int s = 0; s < m; s++) {
            StringBuilder sb = new StringBuilder();
            for (int j = 0; j < p; j++) {
                sb.append(designMatrix.getEntry(s, j)).append(';');
            }
            cellOfAll[s] = cellIds.computeIfAbsent(sb.toString(), k -> cellIds.size());
        }
        int[] cellN = new int[cellIds.size()];
        for (int s = 0; s < m; s++) {
            cellN[cellOfAll[s]]++;
        }
        boolean[] sampleInBigCell = new boolean[m];
        int[] cellOf = new int[m];
        java.util.Arrays.fill(cellOf, -1);
        int nCells = 0;
        boolean anyBigCell = false;
        for (int s = 0; s < m; s++) {
            if (cellN[cellOfAll[s]] >= 3) {
                sampleInBigCell[s] = true;
                cellOf[s] = cellOfAll[s];
                nCells = Math.max(nCells, cellOfAll[s] + 1);
                anyBigCell = true;
            }
        }
        if (!anyBigCell) {
            return;  // R: maxCooks all NA -> no filtering
        }

        double[][] cooks;
        if (cooksForFilter != null) {
            // refitWithoutOutliers: replaceCooks <- assays(cooks)  [the first
            // fit's]; replaceCooks[, replaceable] <- 0; maxCooks is recomputed
            // from that (all NaN when every sample is replaceable)
            cooks = cooksForFilter;
        } else {
            // robustMethodOfMomentsDisp on counts(normalized = TRUE)
            double[][] norm = new double[numGenes][m];
            for (int i = 0; i < numGenes; i++) {
                for (int s = 0; s < m; s++) {
                    norm[i][s] = counts[i][s] / sizeFactors[s];
                }
            }
            double[] dispRobust = CooksCore.robustMethodOfMomentsDisp(norm, cellOf, nCells);

            // calculateCooksDistance on the "mu" assay (nf * exp(x beta), NOT
            // clamped at minmu) and fitBeta's hat_diagonals
            double[][] mu = new double[numGenes][];
            double[][] hat = new double[numGenes][];
            for (int i = 0; i < numGenes; i++) {
                NegativeBinomialGLM.GLMResult g = glmResults[i];
                mu[i] = g.muRaw != null ? g.muRaw : g.mu;
                hat[i] = g.hatDiagonals;
            }
            cooks = CooksCore.cooksDistance(counts, mu, dispRobust, hat, p);
        }
        double[] maxCooks = CooksCore.maxCooks(cooks, sampleInBigCell);

        double cutoff = CooksCore.cutoff(p, m);
        boolean twoLevelDesign = (p == 2);

        for (int i = 0; i < numGenes; i++) {
            double mc = maxCooks[i];
            if (Double.isNaN(mc) || !(mc > cutoff)) {
                continue;
            }
            if (twoLevelDesign) {
                // dontFilter: the sample with the largest Cook's distance
                // (which.max over ALL samples, first maximum)
                int argmax = -1;
                double fullMax = Double.NEGATIVE_INFINITY;
                for (int s = 0; s < m; s++) {
                    if (!Double.isNaN(cooks[i][s]) && cooks[i][s] > fullMax) {
                        fullMax = cooks[i][s];
                        argmax = s;
                    }
                }
                if (argmax < 0) {
                    continue;
                }
                int outCount = counts[i][argmax];
                int higher = 0;
                for (int s = 0; s < m; s++) {
                    if (counts[i][s] > outCount) {
                        higher++;
                    }
                }
                if (higher >= 3) {
                    continue;
                }
            }
            pvalue[i] = org.deseq2.math.RDpq.NA_REAL;
        }
    }
}
