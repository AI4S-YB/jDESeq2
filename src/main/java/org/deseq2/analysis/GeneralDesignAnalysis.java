package org.deseq2.analysis;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.data.ColData;
import org.deseq2.data.CountMatrix;
import org.deseq2.data.DESeqDataSet;
import org.deseq2.math.RSpecial;
import org.deseq2.math.X87Sum;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * The general-design equivalent of R DESeq2 1.34.0 {@code DESeq()} for a
 * full-rank user-supplied model matrix, with a gene-by-sample
 * normalization-factor matrix and observation weights flowing through every
 * stage (DESeq(core.R:279) → estimateSizeFactors → estimateDispersions →
 * nbinomWaldTest / nbinomLRT → refitWithoutOutliers → results()):
 *
 * <pre>
 *   estimateSizeFactors          (given nf matrix / given size factors / ratio / poscounts)
 *   getBaseMeansAndVariances     rowMeans/rowVars of w * counts/nf   (RAW weights)
 *   getAndCheckWeights           max-normalization + the once-per-object rank checks
 *                                (weightsFail rows join allZero)
 *   estimateDispersionsGeneEst   alpha_hat = pmin(rough, moments) -> GLM mu (weights
 *                                clamped at 1e-6) -> fitDisp -> grid fallback
 *   estimateDispersionsFit       parametric / local / mean curve (+ varLogDispEsts)
 *   estimateDispersionsMAP       fitDisp with prior on the gene-est mu (weights NOT clamped)
 *   nbinomWaldTest / nbinomLRT   fitNbinomGLMs per gene (max-normalized weights),
 *                                Cook's distances, useT df = rowSums(w) - p
 *   refitWithoutOutliers         replaceOutliers + dispersion chain + test refit
 *                                on the replaced genes (>= 7-replicate cells)
 *   results()                    contrast / coefficient, lfcThreshold, altHypothesis,
 *                                Cook's cutoff, nowZero, independent filtering, BH
 * </pre>
 *
 * Every intermediate is exposed on {@link Analysis} for bit-level comparison
 * with R. With no normalization matrix and no weights every stage is bitwise
 * identical to the previously verified stage functions.
 */
public final class GeneralDesignAnalysis {

    /** R's NA_real_: the value buildDataFrameWithNARows writes and write.csv prints as NA */
    static final double NA = org.deseq2.math.RDpq.NA_REAL;

    private GeneralDesignAnalysis() {
    }

    /** Inputs and options of one DESeq() run on an explicit model matrix. */
    public static final class Config {
        /** genes x samples integer counts */
        public int[][] counts;
        /** samples x p model matrix (full rank), samples = counts columns */
        public double[][] modelMatrix;
        /** p coefficient names (results() column names); default C0..C{p-1} */
        public String[] modelMatrixNames;
        /** nullable genes x samples normalization factors (row geometric mean 1 typical) */
        public double[][] normalizationFactors;
        /** nullable given size factors (used when normalizationFactors == null) */
        public double[] sizeFactors;
        /** "ratio" (default) or "poscounts", only when neither nf nor size factors given */
        public String sfType = "ratio";
        /** nullable RAW user weights (genes x samples, all >= 0) */
        public double[][] weights;
        /** "parametric" (default), "local" or "mean" */
        public String fitType = "parametric";
        /** DESeq(useT=TRUE) */
        public boolean useT = false;
        /** results(lfcThreshold=) */
        public double lfcThreshold = 0.0;
        /** results(altHypothesis=) */
        public String altHypothesis = "greaterAbs";
        /** results(contrast = c(...)): one number per coefficient in R's units, or null */
        public double[] contrast;
        /** coefficient index for lfc/se columns; -1 = last */
        public int coefIndex = -1;
        /** results(contrast = c("factor", "base", "other")) pulls a stored
         *  coefficient with its sign flipped (cleanContrast): -1 or +1 */
        public double coefSign = 1.0;
        /** character contrast pull case: indices of the samples in the two
         *  compared levels (contrastAllZeroCharacter, results.R 902-905), or
         *  null for a plain coefficient request */
        public int[] characterContrastSamples;
        /** results(cooksCutoff=); null = qf(.99, p, m-p) */
        public Double cooksCutoff;
        /** results(independentFiltering=) */
        public boolean independentFiltering = true;
        /** results(alpha=) */
        public double alpha = 0.1;
        /** DESeq(test="LRT") with this reduced samples x k matrix */
        public boolean lrt = false;
        public double[][] reducedMatrix;
        /** results() low-count-outlier heuristic (one 2-level factor formula designs) */
        public boolean twoLevelHeuristic = false;
        /** DESeq(minReplicatesForReplace=) */
        public int minReplicatesForReplace = 7;
        /** gene names; default g1..gN */
        public List<String> geneNames;
        /** sample names; default s1..sM */
        public List<String> sampleNames;
    }

    /** Every intermediate of the run, exposed for bit-level comparison. */
    public static final class Analysis {
        public Config config;
        public int numGenes;
        public int numSamples;
        public int p;
        public RealMatrix design;

        // size factors / normalization
        public double[] sizeFactors;
        public double[][] normalizationFactors; // null when absent
        public double[][] weightsRaw;           // null when absent
        public double[][] weightsMax;           // max-normalized rows, null when absent
        public boolean useWeights;
        public boolean[] weightsFail;           // null when no weights

        // getBaseMeansAndVariances
        public double[] baseMean;
        public double[] baseVar;
        public boolean[] allZero;               // raw zeros + weightsFail
        public double[][] normalizedCounts;     // counts / nf row (unweighted)

        // gene-est
        public double[] dispGeneEst;
        public double[] dispGeneIter;
        public double[][] muGeneEst;            // the "mu" assay of the gene-est stage
        public double[] alphaInit;

        // fit + MAP
        public DispersionFit.DispersionFunction dispersionFunction;
        public double[] dispFit;
        public double dispPriorVar;
        public double varLogDispEsts;
        public double[] dispMAP;
        public double[] dispIterMAP;
        public boolean[] dispOutlier;
        public double[] dispersion;

        // test stage (Wald or LRT full fits)
        public NegativeBinomialGLM.GLMResult[] finalGLMs;
        public double[][] muAssay;              // raw nf*exp(x beta), NaN for allZero
        public double[][] hatAssay;
        public double[][] cooks;
        public double[] maxCooks;
        public double[][] betaMatrixLog2;
        public double[][] betaSELog2;
        public double[][] waldStatistic;
        public double[][] waldPvalue;
        public boolean[] betaConv;
        public double[] betaIter;
        public double[] deviance;
        public double[] tDegreesFreedom;        // useT only, else null

        // LRT specifics
        public double[] lrtStatistic;
        public double[] lrtPvalue;
        public boolean[] fullBetaConv;
        public boolean[] reducedBetaConv;

        // refit stage
        public boolean refitHappened;
        /** replaceOutliers ran and at least one gene was flagged: R writes the
         *  replaceCounts assay and mcols$replace whenever nrefit &gt; 0, even
         *  when the refit merge itself was skipped */
        public boolean refitCountsWritten;
        public boolean[] replace;
        public boolean[] replaceable;
        public int[][] newCounts;
        public double[] trimBaseMean;
        public double cooksCutoffUsed;
        public double[] dispRobust;
        /** first-fit cooks with the replaceable samples zeroed (results() maxCooks), null when no refit */
        public double[][] refitCooksForFilter;

        // results()
        public DESeqResults results;
    }

    /** Runs the full DESeq() equivalent. */
    public static Analysis run(Config cfg) {
        int numGenes = cfg.counts.length;
        int numSamples = cfg.modelMatrix.length;
        int p = cfg.modelMatrix[0].length;
        if (cfg.counts[0].length != numSamples) {
            throw new IllegalArgumentException("counts columns must equal model matrix rows");
        }
        if (cfg.lrt && cfg.reducedMatrix == null) {
            throw new IllegalArgumentException("LRT requires a reduced model matrix");
        }

        List<String> geneNames = cfg.geneNames != null ? cfg.geneNames : defaultNames("g", numGenes);
        List<String> sampleNames = cfg.sampleNames != null ? cfg.sampleNames : defaultNames("s", numSamples);

        CountMatrix cm = new CountMatrix(cfg.counts, geneNames, sampleNames);
        ColData colData = new ColData(sampleNames);
        DESeqDataSet dds = new DESeqDataSet(cm, colData, "~generalDesign");

        RealMatrix design = new Array2DRowRealMatrix(cfg.modelMatrix, false);

        // ---- estimateSizeFactors (or given nf / given sf) ----
        if (cfg.normalizationFactors != null) {
            dds.setNormalizationFactors(cfg.normalizationFactors);
        } else if (cfg.sizeFactors != null) {
            dds.setSizeFactors(cfg.sizeFactors);
        } else {
            SizeFactorEstimator.EstimationType t = "poscounts".equals(cfg.sfType)
                    ? SizeFactorEstimator.EstimationType.POSCOUNTS_DDS
                    : SizeFactorEstimator.EstimationType.RATIO;
            SizeFactorEstimator.estimateSizeFactors(dds, t);
        }
        if (cfg.weights != null) {
            dds.setObservationWeights(cfg.weights);
        }

        Analysis out = new Analysis();
        out.config = cfg;
        out.numGenes = numGenes;
        out.numSamples = numSamples;
        out.p = p;
        out.design = design;
        out.sizeFactors = dds.getSizeFactors();
        out.normalizationFactors = dds.getNormalizationFactors();
        out.weightsRaw = dds.getObservationWeights();

        // ---- getBaseMeansAndVariances (RAW weights) ----
        // cts.norm <- wts * counts(normalized = TRUE) when a weights assay exists
        double[] baseMean = new double[numGenes];
        double[] baseVar = new double[numGenes];
        boolean[] allZero = new boolean[numGenes];
        double[][] normCounts = new double[numGenes][];
        for (int i = 0; i < numGenes; i++) {
            double[] nf = dds.nfRow(i);
            int[] y = cfg.counts[i];
            double[] norm = new double[numSamples];
            double zeroSum = 0;
            for (int s = 0; s < numSamples; s++) {
                norm[s] = y[s] / nf[s];
                zeroSum += y[s];
            }
            if (out.weightsRaw != null) {
                for (int s = 0; s < numSamples; s++) {
                    norm[s] = out.weightsRaw[i][s] * norm[s];
                }
            }
            normCounts[i] = norm;
            baseMean[i] = X87Sum.rRowMean(norm);
            baseVar[i] = X87Sum.rRowVars(norm);
            allZero[i] = zeroSum == 0;
        }
        out.normalizedCounts = normCounts;
        out.baseMean = baseMean;
        out.baseVar = baseVar;
        dds.setBaseMeans(baseMean);
        dds.setBaseVars(baseVar);
        dds.setDesignMatrix(design);

        // ---- getAndCheckWeights (once per object: rank checks) ----
        ObservationWeights ow = ObservationWeights.of(dds, design, DispersionEstimator.DEFAULT_WEIGHT_THRESHOLD);
        out.useWeights = ow.useWeights;
        out.weightsMax = ow.row;
        out.weightsFail = ow.weightsFail;
        if (ow.weightsFail != null) {
            // mcols(object)$allZero[!weights.ok] <- TRUE
            for (int i = 0; i < numGenes; i++) {
                if (ow.weightsFail[i]) {
                    allZero[i] = true;
                }
            }
        }
        out.allZero = allZero;
        boolean[] nz = new boolean[numGenes];
        for (int i = 0; i < numGenes; i++) {
            nz[i] = !allZero[i];
        }
        double minDisp = 1e-8;
        double maxDisp = Math.max(10.0, numSamples);

        // ---- estimateDispersionsGeneEst ----
        double[] alphaInit = DispersionInitializer.getInitialAlpha(dds, design, minDisp,
                maxDisp, allZero);
        out.alphaInit = alphaInit;
        NegativeBinomialGLM.GLMResult[] initialGLMs = new NegativeBinomialGLM.GLMResult[numGenes];
        double[] lambda1 = new double[p];
        Arrays.fill(lambda1, 1e-6);
        for (int i = 0; i < numGenes; i++) {
            if (!nz[i]) {
                // placeholder so the all-genes helpers never see null; the
                // gene-est stage skips excluded rows before touching these
                NegativeBinomialGLM.GLMResult na = new NegativeBinomialGLM.GLMResult(p, numSamples);
                Arrays.fill(na.mu, Double.NaN);
                initialGLMs[i] = na;
                continue;
            }
            double[] nf = dds.nfRow(i);
            double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(cfg.counts[i], nf, design);
            // fitNbinomGLMs re-reads the weights assay (max-normalized, NOT
            // clamped) for the mu fit; only fitDispWrapper receives the
            // pmax(weights, 1e-6) clamped copy (core.R:703 vs :744).
            initialGLMs[i] = NegativeBinomialGLM.fitGLM(cfg.counts[i], design, nf,
                    alphaInit[i], betaInit, lambda1, 1e-8, true,
                    ow.useWeights ? ow.row[i] : null);
        }
        DispersionEstimator.GeneEstStage ge = DispersionEstimator.estimateDispersionsGeneEstWithGLM(
                dds, design, initialGLMs, ow, DispersionEstimator.DEFAULT_WEIGHT_THRESHOLD, allZero);
        out.dispGeneEst = ge.dispGeneEst;
        out.dispGeneIter = ge.dispIter;

        // mu assay of the gene-est stage (R core.R:844 <- :745/753, clamped at minmu)
        double[][] mapMu = DispersionEstimator.mapInputMu(dds, design, initialGLMs, ow.useWeights);
        for (int i = 0; i < numGenes; i++) {
            if (!nz[i]) {
                Arrays.fill(mapMu[i], Double.NaN);
            }
        }
        out.muGeneEst = mapMu;

        // ---- estimateDispersionsFit + estimateDispersionsMAP ----
        DispersionMAP.MAPResult map = DispersionMAP.estimateDispersionsComplete(
                dds, design, mapMu, baseMean, out.dispGeneEst, cfg.fitType, minDisp,
                null, null, ow, DispersionMAP.DEFAULT_WEIGHT_THRESHOLD, allZero);
        out.dispersionFunction = map.dispersionFunction;
        out.dispFit = map.dispFit;
        out.dispPriorVar = map.dispPriorVar;
        out.varLogDispEsts = map.dispersionFunction.varLogDispEsts;
        out.dispMAP = map.dispMAP;
        out.dispIterMAP = map.dispIter;
        out.dispOutlier = map.dispOutlier;
        out.dispersion = map.dispersion;
        // buildDataFrameWithNARows: R's NA word for the excluded rows
        for (int i = 0; i < numGenes; i++) {
            if (!nz[i]) {
                out.dispFit[i] = NA;
                out.dispMAP[i] = NA;
                out.dispIterMAP[i] = NA;
                out.dispersion[i] = NA;
                out.dispOutlier[i] = false;
            }
        }
        dds.setDispersionFit(out.dispFit);
        dds.setDispersions(out.dispersion);

        // ---- test stage ----
        if (cfg.lrt) {
            runLRT(cfg, out, dds, design, nz, ow);
        } else {
            runWald(cfg, out, dds, design, nz, ow);
        }

        // ---- refitWithoutOutliers (sufficient replicates) ----
        runRefit(cfg, out, dds, design, nz, ow);

        // ---- results() ----
        out.results = results(out, cfg);

        return out;
    }

    /**
     * results() over a finished {@link Analysis}: rebuilds the results table
     * for different results() options (contrast / lfcThreshold /
     * altHypothesis / coefficient) without redoing the fitting.
     */
    public static DESeqResults results(Analysis out, Config cfg) {
        DESeqResults.ResultsOptions opt = new DESeqResults.ResultsOptions();
        opt.coefIndex = cfg.coefIndex;
        opt.coefSign = cfg.coefSign;
        opt.contrast = cfg.contrast;
        opt.nfMatrix = out.normalizationFactors;
        opt.weights = out.weightsMax;
        opt.allZero = out.allZero;
        opt.baseMeanIn = out.baseMean;
        opt.replaced = out.replace;
        opt.characterContrastSamples = cfg.characterContrastSamples;
        // the stored WaldStatistic_/WaldPvalue_ columns (nbinomWaldTest, merged
        // over the refit genes); results() default branch reports them
        opt.waldStatisticIn = out.waldStatistic;
        opt.waldPvalueIn = out.waldPvalue;
        opt.twoLevelHeuristic = cfg.twoLevelHeuristic;
        opt.cooksCutoff = cfg.cooksCutoff != null ? cfg.cooksCutoff : Double.NaN;
        opt.independentFiltering = cfg.independentFiltering;
        opt.alpha = cfg.alpha;
        opt.cooksForFilter = out.refitCooksForFilter;
        opt.cooksAssay = out.cooks;

        WaldHypothesis hyp = new WaldHypothesis(cfg.lfcThreshold,
                WaldHypothesis.Alternative.valueOf(cfg.altHypothesis), cfg.useT,
                cfg.useT && out.tDegreesFreedom != null ? out.tDegreesFreedom : new double[0]);

        if (cfg.lrt) {
            // nbinomLRT records Cook's distances with gene-est mu, not full-fit mu.
            if (opt.cooksForFilter == null) {
                opt.cooksForFilter = out.cooks;
            }
            return DESeqResults.fromLRTResults(geneNameList(cfg), out.finalGLMs,
                    out.lrtStatistic, out.lrtPvalue, cfg.counts, out.sizeFactors,
                    out.design, opt);
        }
        return DESeqResults.fromGLMResults(geneNameList(cfg), out.finalGLMs,
                cfg.counts, out.sizeFactors, out.design, opt, hyp);
    }

    // ------------------------------------------------------------------
    // nbinomWaldTest
    // ------------------------------------------------------------------

    private static void runWald(Config cfg, Analysis out, DESeqDataSet dds,
                                RealMatrix design, boolean[] nz, ObservationWeights ow) {
        int numGenes = out.numGenes;
        int numSamples = out.numSamples;
        int p = out.p;
        double[] dispersion = out.dispersion;
        double[] lambda1 = new double[p];
        Arrays.fill(lambda1, 1e-6);

        NegativeBinomialGLM.GLMResult[] fits = new NegativeBinomialGLM.GLMResult[numGenes];
        double[][] betaMat = new double[numGenes][p];
        double[][] betaSE = new double[numGenes][p];
        double[][] wStat = new double[numGenes][p];
        double[][] wPval = new double[numGenes][p];
        boolean[] betaConv = new boolean[numGenes];
        double[] betaIter = new double[numGenes];
        double[] deviance = new double[numGenes];
        double[][] muAssay = new double[numGenes][];
        double[][] hatAssay = new double[numGenes][];
        double log2e = 1.0 / RMathLn2();
        double[] naRowStat = new double[p];
        double[] naRowP = new double[p];
        Arrays.fill(naRowStat, NA);
        Arrays.fill(naRowP, NA);

        for (int i = 0; i < numGenes; i++) {
            if (!nz[i]) {
                Arrays.fill(betaMat[i], NA);
                Arrays.fill(betaSE[i], NA);
                wStat[i] = naRowStat.clone();
                wPval[i] = naRowP.clone();
                betaConv[i] = false;
                betaIter[i] = NA;
                deviance[i] = NA;
                muAssay[i] = naRow(numSamples);
                hatAssay[i] = naRow(numSamples);
                continue;
            }
            double[] nf = dds.nfRow(i);
            double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(cfg.counts[i], nf, design);
            NegativeBinomialGLM.GLMResult fit = NegativeBinomialGLM.fitGLM(
                    cfg.counts[i], design, nf, dispersion[i], betaInit, lambda1, 1e-8, true,
                    ow.useWeights ? ow.row[i] : null);
            fits[i] = fit;
            for (int j = 0; j < p; j++) {
                betaMat[i][j] = fit.betaLog2 != null ? fit.betaLog2[j] : fit.beta[j] * log2e;
                double seLog2 = fit.betaSELog2 != null ? fit.betaSELog2[j]
                        : log2e * Math.max(fit.betaSE[j], 0.0);   // betaSE is already sqrt(var)
                betaSE[i][j] = seLog2;
                wStat[i][j] = betaMat[i][j] / seLog2;
            }
            betaConv[i] = fit.converged;
            betaIter[i] = fit.iterations;
            deviance[i] = resultsDeviance(cfg.counts[i], fit, dispersion[i],
                    ow.useWeights ? ow.row[i] : null);
            muAssay[i] = fit.muRaw != null ? fit.muRaw : fit.mu;
            hatAssay[i] = fit.hatDiagonals;
        }

        // useT: df <- rowSums(weights) - p (ifelse(df > 0, df, NA)); the vector
        // exists for objectNZ rows only, so excluded rows are NA
        double[] df = null;
        if (cfg.useT) {
            df = new double[numGenes];
            Arrays.fill(df, NA);
            for (int i = 0; i < numGenes; i++) {
                if (!nz[i]) {
                    continue;
                }
                double d;
                if (ow.useWeights) {
                    X87Sum sum = new X87Sum();
                    for (int s = 0; s < numSamples; s++) {
                        sum.add(ow.row[i][s]);
                    }
                    d = sum.sum() - p;
                } else {
                    d = numSamples - p;
                }
                df[i] = d > 0 ? d : NA;
            }
            out.tDegreesFreedom = df;
        }
        if (cfg.useT) {
            for (int i = 0; i < numGenes; i++) {
                if (!nz[i]) {
                    continue;
                }
                for (int j = 0; j < p; j++) {
                    wPval[i][j] = 2.0 * org.deseq2.math.RStudentT.pt(
                            Math.abs(wStat[i][j]), df[i], false, false);
                }
            }
        } else {
            for (int i = 0; i < numGenes; i++) {
                if (!nz[i]) {
                    continue;
                }
                for (int j = 0; j < p; j++) {
                    wPval[i][j] = WaldTest.twoSidedNormalP(wStat[i][j]);
                }
            }
        }

        out.finalGLMs = fits;
        out.betaMatrixLog2 = betaMat;
        out.betaSELog2 = betaSE;
        out.waldStatistic = wStat;
        out.waldPvalue = wPval;
        out.betaConv = betaConv;
        out.betaIter = betaIter;
        out.deviance = deviance;
        out.muAssay = muAssay;
        out.hatAssay = hatAssay;

        // ---- calculateCooksDistance + recordMaxCooks ----
        computeCooks(cfg, out, dds, design, nz, null);
    }

    // ------------------------------------------------------------------
    // nbinomLRT
    // ------------------------------------------------------------------

    private static void runLRT(Config cfg, Analysis out, DESeqDataSet dds,
                               RealMatrix design, boolean[] nz, ObservationWeights ow) {
        int numGenes = out.numGenes;
        int numSamples = out.numSamples;
        int p = out.p;
        RealMatrix reduced = new Array2DRowRealMatrix(cfg.reducedMatrix, false);
        int pRed = cfg.reducedMatrix[0].length;
        if (p - pRed < 1) {
            throw new IllegalArgumentException("less than one degree of freedom");
        }
        double[] dispersion = out.dispersion;
        double[] lambdaFull = new double[p];
        Arrays.fill(lambdaFull, 1e-6);
        double[] lambdaRed = new double[pRed];
        Arrays.fill(lambdaRed, 1e-6);
        double log2e = 1.0 / RMathLn2();

        NegativeBinomialGLM.GLMResult[] fits = new NegativeBinomialGLM.GLMResult[numGenes];
        double[][] betaMat = new double[numGenes][p];
        double[][] betaSE = new double[numGenes][p];
        boolean[] fullConv = new boolean[numGenes];
        boolean[] redConv = new boolean[numGenes];
        double[] betaIter = new double[numGenes];
        double[] deviance = new double[numGenes];
        double[] lrtStat = new double[numGenes];
        double[] lrtP = new double[numGenes];
        double[][] muAssay = new double[numGenes][];
        double[][] hatAssay = new double[numGenes][];
        double[] naRowStat = new double[p];
        double[] naRowP = new double[p];
        Arrays.fill(naRowStat, NA);
        Arrays.fill(naRowP, NA);

        for (int i = 0; i < numGenes; i++) {
            if (!nz[i]) {
                Arrays.fill(betaMat[i], NA);
                Arrays.fill(betaSE[i], NA);
                fullConv[i] = false;
                redConv[i] = false;
                betaIter[i] = NA;
                deviance[i] = NA;
                lrtStat[i] = NA;
                lrtP[i] = NA;
                muAssay[i] = naRow(numSamples);
                hatAssay[i] = naRow(numSamples);
                continue;
            }
            double[] nf = dds.nfRow(i);
            double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(cfg.counts[i], nf, design);
            NegativeBinomialGLM.GLMResult fit = NegativeBinomialGLM.fitGLM(
                    cfg.counts[i], design, nf, dispersion[i], betaInit, lambdaFull, 1e-8, true,
                    ow.useWeights ? ow.row[i] : null);
            fits[i] = fit;
            for (int j = 0; j < p; j++) {
                betaMat[i][j] = fit.betaLog2 != null ? fit.betaLog2[j] : fit.beta[j] * log2e;
                betaSE[i][j] = fit.betaSELog2 != null ? fit.betaSELog2[j]
                        : log2e * Math.max(fit.betaSE[j], 0.0);   // betaSE is already sqrt(var)
            }
            fullConv[i] = fit.converged;
            betaIter[i] = fit.iterations;
            deviance[i] = resultsDeviance(cfg.counts[i], fit, dispersion[i],
                    ow.useWeights ? ow.row[i] : null);
            muAssay[i] = fit.muRaw != null ? fit.muRaw : fit.mu;
            hatAssay[i] = fit.hatDiagonals;

            LRTTest.LRTResult lr = LRTTest.performLRT(fit, cfg.counts[i], nf, dispersion[i],
                    reduced, lambdaRed, p - pRed, ow.useWeights ? ow.row[i] : null);
            lrtStat[i] = lr.stat;
            lrtP[i] = lr.pvalue;
            redConv[i] = lr.converged;
        }

        out.finalGLMs = fits;
        out.betaMatrixLog2 = betaMat;
        out.betaSELog2 = betaSE;
        out.fullBetaConv = fullConv;
        out.reducedBetaConv = redConv;
        out.betaConv = fullConv;
        out.betaIter = betaIter;
        out.deviance = deviance;
        out.lrtStatistic = lrtStat;
        out.lrtPvalue = lrtP;
        out.muAssay = muAssay;
        out.hatAssay = hatAssay;
        out.waldStatistic = null;
        out.waldPvalue = null;

        computeCooks(cfg, out, dds, design, nz, out.muGeneEst);
    }

    // ------------------------------------------------------------------
    // Cook's distances
    // ------------------------------------------------------------------

    private static void computeCooks(Config cfg, Analysis out, DESeqDataSet dds,
                                     RealMatrix design, boolean[] nz, double[][] muForCooks) {
        int numGenes = out.numGenes;
        int numSamples = out.numSamples;
        int p = out.p;
        // robustMethodOfMomentsDisp on counts(normalized = TRUE) — unweighted
        double[][] norm = new double[numGenes][];
        for (int i = 0; i < numGenes; i++) {
            double[] nf = dds.nfRow(i);
            double[] row = new double[numSamples];
            for (int s = 0; s < numSamples; s++) {
                row[s] = cfg.counts[i][s] / nf[s];
            }
            norm[i] = row;
        }
        int[] cellOf = ReplaceOutliers.bigCells(design);
        int nCells = ReplaceOutliers.nBigCells(design);
        double[] dispRobust = CooksCore.robustMethodOfMomentsDisp(norm, cellOf, nCells);
        out.dispRobust = dispRobust;
        // nbinomLRT calculates the Cook's distances with the mu assay still
        // holding the GENE-EST mu (it stores its own fit mu only afterwards);
        // nbinomWaldTest uses its own fit's mu
        out.cooks = CooksCore.cooksDistance(cfg.counts,
                muForCooks != null ? muForCooks : out.muAssay, dispRobust,
                out.hatAssay, p);
        // recordMaxCooks: m > p and any big cell, else NA
        out.maxCooks = new double[numGenes];
        Arrays.fill(out.maxCooks, Double.NaN);
        if (numSamples > p && nCells > 0) {
            boolean[] samplesForCooks = ReplaceOutliers.replaceableFromDesign(design, 3);
            out.maxCooks = CooksCore.maxCooks(out.cooks, samplesForCooks);
        }
    }

    // ------------------------------------------------------------------
    // refitWithoutOutliers
    // ------------------------------------------------------------------

    private static void runRefit(Config cfg, Analysis out, DESeqDataSet dds,
                                 RealMatrix design, boolean[] nz, ObservationWeights ow) {
        int numGenes = out.numGenes;
        int numSamples = out.numSamples;
        int p = out.p;
        int minRep = cfg.minReplicatesForReplace;
        out.refitHappened = false;

        // replaceOutliers: only when m > p (core.R:2065)
        if (numSamples <= p) {
            return;
        }
        boolean[] replaceableAll = ReplaceOutliers.replaceableFromDesign(design, minRep);
        boolean sufficientReps = false;
        for (boolean b : replaceableAll) {
            sufficientReps |= b;
        }
        if (!sufficientReps) {
            return;
        }

        double cutoff = CooksCore.cutoff(p, numSamples);
        out.cooksCutoffUsed = cutoff;
        // trimBaseMean over the unweighted normalized counts, trim = 0.2
        double[][] norm = new double[numGenes][];
        for (int i = 0; i < numGenes; i++) {
            double[] nf = dds.nfRow(i);
            double[] row = new double[numSamples];
            for (int s = 0; s < numSamples; s++) {
                row[s] = cfg.counts[i][s] / nf[s];
            }
            norm[i] = row;
        }
        double[] trimBaseMean = new double[numGenes];
        for (int i = 0; i < numGenes; i++) {
            trimBaseMean[i] = CooksCore.trimmedMean(norm[i], 0.2);
        }
        out.trimBaseMean = trimBaseMean;

        // mu/hat 2D arrays for replace(): replaceOutliers consumes the STORED
        // cooks assay (core.R 2070-2072), which computeCooks derived from the
        // gene-est mu for an LRT (nbinomLRT computes the cooks before
        // overwriting the mu assay, core.R 1872) and from the fit's own mu
        // for a Wald test — so replace() must derive its internal cooks from
        // the same mu, or the replaced set diverges on LRT designs
        double[][] muCooks = cfg.lrt ? out.muGeneEst : out.muAssay;
        double[][] mu2D = new double[numGenes][];
        double[][] hat2D = new double[numGenes][];
        for (int i = 0; i < numGenes; i++) {
            mu2D[i] = muCooks[i];
            hat2D[i] = out.hatAssay[i];
        }
        // nOrMoreInCell cells for the robust dispersion (>= 3)
        int[] varianceCells = ReplaceOutliers.bigCells(design);
        int nVarCells = ReplaceOutliers.nBigCells(design);
        ReplaceOutliers.Result rep = ReplaceOutliers.replace(cfg.counts, mu2D, hat2D,
                out.dispRobust, out.normalizationFactors, out.sizeFactors,
                cellGrouping(varianceCells, nVarCells), nVarCells, p, minRep);
        out.replace = rep.replace;
        out.replaceable = rep.replaceable;
        out.newCounts = rep.newCounts;

        int nrefit = 0;
        for (boolean b : rep.replace) {
            if (b) {
                nrefit++;
            }
        }
        out.refitCountsWritten = nrefit > 0;
        if (nrefit == 0) {
            return;
        }

        // getBaseMeansAndVariances on the REPLACED counts (RAW weights) — for
        // ALL rows (refitWithoutOutliers recomputes the parent's baseMean,
        // baseVar and allZero on the replaced counts before the merge)
        double[] baseMean2 = new double[numGenes];
        double[] baseVar2 = new double[numGenes];
        boolean[] allZero2 = new boolean[numGenes];
        for (int i = 0; i < numGenes; i++) {
            double[] nf = dds.nfRow(i);
            double[] wrow = out.weightsRaw != null ? out.weightsRaw[i] : null;
            double[] wnorm = new double[numSamples];
            int zeroSum = 0;
            for (int s = 0; s < numSamples; s++) {
                double v = rep.newCounts[i][s] / nf[s];
                wnorm[s] = wrow != null ? wrow[s] * v : v;
                zeroSum += rep.newCounts[i][s];
            }
            baseMean2[i] = X87Sum.rRowMean(wnorm);
            baseVar2[i] = X87Sum.rRowVars(wnorm);
            allZero2[i] = zeroSum == 0;
        }
        out.baseMean = baseMean2;
        out.baseVar = baseVar2;
        out.allZero = allZero2;
        List<Integer> newAllZero = new ArrayList<>();
        List<Integer> refitReplace = new ArrayList<>();
        for (int i = 0; i < numGenes; i++) {
            if (!rep.replace[i]) {
                continue;
            }
            if (allZero2[i]) {
                newAllZero.add(i);
            } else {
                refitReplace.add(i);
            }
        }
        if (nrefit <= newAllZero.size()) {
            return;
        }

        int m = refitReplace.size();
        double minDisp = 1e-8;
        double maxDisp = Math.max(10.0, numSamples);
        double[] lambda1 = new double[p];
        Arrays.fill(lambda1, 1e-6);
        double log2e = 1.0 / RMathLn2();

        // subset arrays
        int[][] subCounts = new int[m][];
        double[] subBaseMean = new double[m];
        double[] subBaseVar = new double[m];
        double[][] subNf = new double[m][];
        for (int j = 0; j < m; j++) {
            int i = refitReplace.get(j);
            subCounts[j] = rep.newCounts[i];
            subBaseMean[j] = baseMean2[i];
            subBaseVar[j] = baseVar2[i];
            subNf[j] = dds.nfRow(i);
        }

        // ---- the subset dds: reuse the parent's size factors / nf (R keeps them) ----
        CountMatrix subCm = new CountMatrix(subCounts,
                refitNames(out.config, refitReplace), refitSampleNames(out.config));
        ColData subCol = new ColData(refitSampleNames(out.config));
        DESeqDataSet subDds = new DESeqDataSet(subCm, subCol, "~generalDesign");
        if (out.normalizationFactors != null) {
            double[][] subNormFactors = new double[m][];
            for (int j = 0; j < m; j++) {
                subNormFactors[j] = out.normalizationFactors[refitReplace.get(j)];
            }
            subDds.setNormalizationFactors(subNormFactors);
        } else {
            subDds.setSizeFactors(out.sizeFactors);
        }
        if (out.weightsRaw != null) {
            double[][] subW = new double[m][];
            for (int j = 0; j < m; j++) {
                subW[j] = out.weightsRaw[refitReplace.get(j)];
            }
            subDds.setObservationWeights(subW);
        }
        subDds.setBaseMeans(subBaseMean);
        subDds.setBaseVars(subBaseVar);
        subDds.setDesignMatrix(design);

        ObservationWeights subOw = ObservationWeights.of(subDds, design,
                DispersionEstimator.DEFAULT_WEIGHT_THRESHOLD);
        double[][] subWClamped = null;
        if (subOw.useWeights) {
            subWClamped = new double[m][];
            for (int j = 0; j < m; j++) {
                double[] row = new double[numSamples];
                for (int s = 0; s < numSamples; s++) {
                    row[s] = Math.max(subOw.row[j][s], 1e-6);
                }
                subWClamped[j] = row;
            }
        }
        boolean[] subNz = new boolean[m];
        Arrays.fill(subNz, true);

        // R's sub gene-est runs on objectSub whose rows are exactly the
        // refitReplace set: with an nf matrix the moments xim is the colMeans
        // over exactly these rows, so compute the sub alphaInit on subDds
        double[] subAlphaInit = DispersionInitializer.getInitialAlpha(subDds, design,
                minDisp, maxDisp, null);
        NegativeBinomialGLM.GLMResult[] subInit = new NegativeBinomialGLM.GLMResult[m];
        for (int j = 0; j < m; j++) {
            double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(subCounts[j], subNf[j], design);
            // fitNbinomGLMs re-reads the assay: the mu fit uses the UNCLAMPED
            // max-normalized weights (see the main gene-est stage)
            subInit[j] = NegativeBinomialGLM.fitGLM(subCounts[j], design, subNf[j],
                    subAlphaInit[j], betaInit, lambda1, 1e-8, true,
                    ow.useWeights ? ow.row[refitReplace.get(j)] : null);
        }

        DispersionEstimator.GeneEstStage subGe = DispersionEstimator.estimateDispersionsGeneEstWithGLM(
                subDds, design, subInit, subOw, DispersionEstimator.DEFAULT_WEIGHT_THRESHOLD, null);
        double[][] subMapMu = DispersionEstimator.mapInputMu(subDds, design, subInit, subOw.useWeights);

        // ---- dispFit: the ORIGINAL curve re-evaluated; MAP with the original
        //      dispPriorVar (refitWithoutOutliers semantics) ----
        DispersionMAP.MAPResult subMap = DispersionMAP.estimateDispersionsComplete(
                subDds, design, subMapMu, subBaseMean, subGe.dispGeneEst, cfg.fitType,
                minDisp, out.dispPriorVar, out.dispersionFunction,
                subOw, DispersionMAP.DEFAULT_WEIGHT_THRESHOLD, null);

        // ---- nbinomWaldTest / nbinomLRT on the subset ----
        int pRed = cfg.lrt ? cfg.reducedMatrix[0].length : 0;
        double[] lambdaRed = cfg.lrt ? new double[pRed] : null;
        if (cfg.lrt) {
            Arrays.fill(lambdaRed, 1e-6);
        }
        RealMatrix reduced = cfg.lrt ? new Array2DRowRealMatrix(cfg.reducedMatrix, false) : null;

        NegativeBinomialGLM.GLMResult[] subFits = new NegativeBinomialGLM.GLMResult[m];
        double[] subDisp = new double[m];
        double[] subDeviance = new double[m];
        double[] subLrtStat = new double[m];
        double[] subLrtP = new double[m];
        boolean[] subConv = new boolean[m];
        double[] subIter = new double[m];
        double[][] subMu = new double[m][];
        double[][] subHat = new double[m][];
        for (int j = 0; j < m; j++) {
            int i = refitReplace.get(j);
            subDisp[j] = subMap.dispersion[j];
            double[] nf = subNf[j];
            double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(subCounts[j], nf, design);
            double[] wRow = ow.useWeights ? ow.row[i] : null;
            NegativeBinomialGLM.GLMResult fit = NegativeBinomialGLM.fitGLM(
                    subCounts[j], design, nf, subDisp[j], betaInit, lambda1, 1e-8, true, wRow);
            subFits[j] = fit;
            subConv[j] = fit.converged;
            subIter[j] = fit.iterations;
            subDeviance[j] = resultsDeviance(subCounts[j], fit, subDisp[j], wRow);
            subMu[j] = fit.muRaw != null ? fit.muRaw : fit.mu;
            subHat[j] = fit.hatDiagonals;
            if (cfg.lrt) {
                LRTTest.LRTResult lr = LRTTest.performLRT(fit, subCounts[j], nf, subDisp[j],
                        reduced, lambdaRed, p - pRed, wRow);
                subLrtStat[j] = lr.stat;
                subLrtP[j] = lr.pvalue;
            }
        }

        // cooks for the subset
        double[][] subNorm = new double[m][];
        for (int j = 0; j < m; j++) {
            double[] nf = subNf[j];
            double[] row = new double[numSamples];
            for (int s = 0; s < numSamples; s++) {
                row[s] = subCounts[j][s] / nf[s];
            }
            subNorm[j] = row;
        }
        double[] subDispRobust = CooksCore.robustMethodOfMomentsDisp(subNorm, varianceCells, nVarCells);
        double[][] subCooks = CooksCore.cooksDistance(subCounts, subMu, subDispRobust, subHat, p);
        double[] subMaxCooks;
        if (numSamples > p && nVarCells > 0) {
            boolean[] sfc = ReplaceOutliers.replaceableFromDesign(design, 3);
            subMaxCooks = CooksCore.maxCooks(subCooks, sfc);
        } else {
            subMaxCooks = new double[m];
            Arrays.fill(subMaxCooks, Double.NaN);
        }

        // ---- merge back (R: mcols(object)[refitReplace, idx] <- mcols(objectSub)).
        //      ONLY mcols are merged: the mu and H assays and the cooks assay of
        //      the parent keep the FIRST fit's values (refitWithoutOutliers). ----
        for (int j = 0; j < m; j++) {
            int i = refitReplace.get(j);
            NegativeBinomialGLM.GLMResult fit = subFits[j];
            out.finalGLMs[i] = fit;
            out.baseMean[i] = subBaseMean[j];
            out.baseVar[i] = subBaseVar[j];
            out.dispGeneEst[i] = subGe.dispGeneEst[j];
            out.dispGeneIter[i] = subGe.dispIter[j];
            out.dispFit[i] = subMap.dispFit[j];
            out.dispMAP[i] = subMap.dispMAP[j];
            out.dispIterMAP[i] = subMap.dispIter[j];
            out.dispersion[i] = subMap.dispersion[j];
            out.dispOutlier[i] = subMap.dispOutlier[j];
            out.betaConv[i] = subConv[j];
            out.betaIter[i] = subIter[j];
            out.deviance[i] = subDeviance[j];
            out.maxCooks[i] = subMaxCooks[j];
            // betaMatrix / betaSE / Wald columns: stored by both
            // nbinomWaldTest and nbinomLRT (fullModel$betaMatrix)
            for (int k = 0; k < p; k++) {
                out.betaMatrixLog2[i][k] = fit.betaLog2 != null ? fit.betaLog2[k]
                        : fit.beta[k] * log2e;
                out.betaSELog2[i][k] = fit.betaSELog2 != null ? fit.betaSELog2[k]
                        : log2e * Math.max(fit.betaSE[k], 0.0);   // betaSE is already sqrt(var)
            }
            if (cfg.lrt) {
                out.lrtStatistic[i] = subLrtStat[j];
                out.lrtPvalue[i] = subLrtP[j];
            } else {
                for (int k = 0; k < p; k++) {
                    out.waldStatistic[i][k] = out.betaMatrixLog2[i][k] / out.betaSELog2[i][k];
                }
                // refitWithoutOutliers calls nbinomWaldTest WITHOUT useT: the
                // refit p-values are always normal-based and tDegreesFreedom
                // (a results-type column of the parent) is not merged
                for (int k = 0; k < p; k++) {
                    out.waldPvalue[i][k] = WaldTest.twoSidedNormalP(out.waldStatistic[i][k]);
                }
            }
        }
        // newAllZero genes: only the RESULTS-type mcols become NA
        // (mcols(object)[newAllZero, type == "results"] <- NA). The mu/H/cooks
        // assays and the intermediate dispersion columns keep the first
        // chain's values.
        for (int i : newAllZero) {
            Arrays.fill(out.betaMatrixLog2[i], NA);
            Arrays.fill(out.betaSELog2[i], NA);
            if (out.waldStatistic != null) {
                Arrays.fill(out.waldStatistic[i], NA);
                Arrays.fill(out.waldPvalue[i], NA);
            }
            out.betaConv[i] = false;
            out.betaIter[i] = NA;
            out.deviance[i] = NA;
            out.maxCooks[i] = Double.NaN;
            if (out.lrtStatistic != null) {
                out.lrtStatistic[i] = NA;
                out.lrtPvalue[i] = NA;
            }
            if (out.tDegreesFreedom != null) {
                out.tDegreesFreedom[i] = NA;
            }
        }

        // recordMaxCooks recomputed after the refit: first-fit cooks with the
        // replaceable samples zeroed, or all NA when every sample is replaceable
        // (refitWithoutOutliers: if (all(object$replaceable)) mcols$maxCooks <- NA,
        //  else recordMaxCooks over replaceCooks for ALL rows)
        boolean allReplaceable = true;
        for (boolean b : rep.replaceable) {
            allReplaceable &= b;
        }
        out.refitHappened = true;
        out.refitCooksForFilter = new double[numGenes][];
        if (allReplaceable) {
            java.util.Arrays.fill(out.maxCooks, Double.NaN);
            for (int i = 0; i < numGenes; i++) {
                out.refitCooksForFilter[i] = naRow(numSamples);
            }
        } else {
            boolean[] sfc = ReplaceOutliers.replaceableFromDesign(design, 3);
            out.maxCooks = CooksCore.maxCooks(rep.cooks, sfc);
            for (int i = 0; i < numGenes; i++) {
                double[] row = rep.cooks[i].clone();
                for (int s = 0; s < numSamples; s++) {
                    if (rep.replaceable[s]) {
                        row[s] = 0.0;
                    }
                }
                out.refitCooksForFilter[i] = row;
            }
        }
    }

    // ------------------------------------------------------------------
    // helpers
    // ------------------------------------------------------------------

    /**
     * mcols$deviance = -2 * logLike: IRLS rows recompute the rowSums of the
     * full density at the RAW mu (fitNbinomGLMs.R:180-183); optim and
     * intercept rows already carry -2 * logLike on the GLMResult.
     *
     * @param wRow the gene's max-normalized weight row, or null
     */
    static double resultsDeviance(int[] counts, NegativeBinomialGLM.GLMResult fit,
                                  double alpha, double[] wRow) {
        if (fit.betaLog2 != null) {
            // optim rows and the intercept bypass store -2 * logLike
            return fit.deviance;
        }
        double[] mu = fit.muRaw != null ? fit.muRaw : fit.mu;
        double size = 1.0 / alpha;
        X87Sum sum = new X87Sum();
        for (int s = 0; s < counts.length; s++) {
            double ll = RSpecial.dnbinomMu(counts[s], size, mu[s]);
            sum.add(wRow != null ? wRow[s] * ll : ll);
        }
        return -2.0 * sum.sum();
    }

    /** group ids collapsed from cell ids (contiguous renumbering for ReplaceOutliers). */
    private static int[] cellGrouping(int[] cellOf, int nCells) {
        int[] out = new int[cellOf.length];
        for (int s = 0; s < cellOf.length; s++) {
            out[s] = cellOf[s];
        }
        return out;
    }

    private static List<String> defaultNames(String prefix, int n) {
        List<String> names = new ArrayList<>(n);
        for (int i = 1; i <= n; i++) {
            names.add(prefix + i);
        }
        return names;
    }

    private static List<String> geneNameList(Config cfg) {
        return cfg.geneNames != null ? cfg.geneNames : defaultNames("g", cfg.counts.length);
    }

    private static List<String> refitNames(Config cfg, List<Integer> idx) {
        List<String> all = geneNameList(cfg);
        List<String> sub = new ArrayList<>(idx.size());
        for (int i : idx) {
            sub.add(all.get(i));
        }
        return sub;
    }

    private static List<String> refitSampleNames(Config cfg) {
        return cfg.sampleNames != null ? cfg.sampleNames : defaultNames("s", cfg.modelMatrix.length);
    }

    private static double[] naRow(int n) {
        double[] r = new double[n];
        Arrays.fill(r, Double.NaN);
        return r;
    }

    private static double RMathLn2() {
        return org.deseq2.math.RMath.glog(2.0);
    }
}
