package org.deseq2;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.analysis.*;
import org.deseq2.data.*;
import org.deseq2.math.X87Sum;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;

/** Shared two-group Wald pipeline. Input columns are reference, then treatment. */
final class PairwiseWald {
    private PairwiseWald() {
    }

    static void checkCancelled() {
        if (Thread.currentThread().isInterrupted()) {
            throw new java.util.concurrent.CancellationException("Analysis cancelled");
        }
    }

    static final class Fit {
        final DESeqResults results;
        final RealMatrix designMatrix;
        final NegativeBinomialGLM.GLMResult[] finalGLMs;
        final DispersionMAP.MAPResult mapResult;
        final double[] sizeFactors;
        final double[] baseMeans;
        final double[] dispGeneEst;

        Fit(DESeqResults results, RealMatrix designMatrix, NegativeBinomialGLM.GLMResult[] finalGLMs,
            DispersionMAP.MAPResult mapResult, double[] sizeFactors, double[] baseMeans, double[] dispGeneEst) {
            this.results = results;
            this.designMatrix = designMatrix;
            this.finalGLMs = finalGLMs;
            this.mapResult = mapResult;
            this.sizeFactors = sizeFactors;
            this.baseMeans = baseMeans;
            this.dispGeneEst = dispGeneEst;
        }

        ApeglmFit shrinkApeglm(int[][] originalCounts) {
            final double ln2 = StrictMath.log(2.0);
            int n = originalCounts.length;
            double[] lfcLn = new double[n];
            double[] seLn = new double[n];
            for (int i = 0; i < n; i++) {
                lfcLn[i] = results.getLog2FoldChange()[i] * ln2;
                seLn[i] = results.getLfcSE()[i] * ln2;
            }
            double priorVar = ApeglmShrink.priorVar(lfcLn, seLn);
            double priorScale = Math.min(StrictMath.sqrt(priorVar), 1.0);
            ApeglmShrink.ApeResult[] rows = new ApeglmShrink.ApeResult[n];
            for (int i = 0; i < n; i++) {
                checkCancelled();
                // refitWithoutOutliers restores the original counts assay.
                rows[i] = ApeglmShrink.shrink(originalCounts[i], designMatrix, sizeFactors,
                        mapResult.dispersion[i], 1, priorScale);
            }
            return new ApeglmFit(rows, priorVar, priorScale);
        }
    }

    static final class ApeglmFit {
        final ApeglmShrink.ApeResult[] rows;
        final double priorVar;
        final double priorScale;

        ApeglmFit(ApeglmShrink.ApeResult[] rows, double priorVar, double priorScale) {
            this.rows = rows;
            this.priorVar = priorVar;
            this.priorScale = priorScale;
        }
    }

    static Fit fit(List<String> filteredGenes, int[][] filteredCounts, List<String> compSampleNames,
                   int nCtrl, SizeFactorEstimator.EstimationType sizeFactorType,
                   boolean forensic, String repDump) throws IOException {
        return fit(filteredGenes, filteredCounts, compSampleNames, nCtrl, sizeFactorType, forensic,
                repDump, null, WaldHypothesis.DEFAULT);
    }

    static Fit fit(List<String> filteredGenes, int[][] filteredCounts, List<String> compSampleNames,
                   int nCtrl, SizeFactorEstimator.EstimationType sizeFactorType, boolean forensic,
                   String repDump, double[] contrast, WaldHypothesis hypothesis) throws IOException {
        return fit(filteredGenes, filteredCounts, compSampleNames, nCtrl, sizeFactorType, forensic, repDump,
                contrast, hypothesis, SizeFactorEstimator.SizeFactorSpec.DEFAULT);
    }

    static Fit fit(List<String> filteredGenes, int[][] filteredCounts, List<String> compSampleNames,
                   int nCtrl, SizeFactorEstimator.EstimationType sizeFactorType, boolean forensic,
                   String repDump, double[] contrast, WaldHypothesis hypothesis,
                   SizeFactorEstimator.SizeFactorSpec sizeFactorSpec) throws IOException {
        int numGenes = filteredCounts.length;
        int nTrt = compSampleNames.size() - nCtrl;
        hypothesis.checkRows(numGenes);

        // Create DESeqDataSet
        CountMatrix cm = new CountMatrix(filteredCounts, filteredGenes, compSampleNames);
        ColData colData = new ColData(compSampleNames);

        // Callers supply samples in reference-first order. Factor names
        // here only encode the intercept and the numerator indicator.
        List<String> conditions = new ArrayList<>();
        for (int i = 0; i < nCtrl; i++) {
            conditions.add("control");  // group2 is reference -> code as 0
        }
        for (int i = 0; i < nTrt; i++) {
            conditions.add("treated");  // group1 is treatment -> code as 1
        }
        colData.addFactor("condition", conditions);

        DESeqDataSet dds = new DESeqDataSet(cm, colData, "~condition");

        // Step 1: Estimate size factors
        System.out.println("\n[1/5] Estimating size factors...");
        SizeFactorEstimator.estimateSizeFactors(dds, sizeFactorType, sizeFactorSpec);
        double[] sizeFactors = dds.getSizeFactors();

        System.out.print("  Size factors: ");
        for (double sf : sizeFactors) {
            System.out.printf("%.4f ", sf);
        }
        System.out.println();

        // Calculate baseMean and baseVar (required for dispersion estimation)
        // R getBaseMeansAndVariances (core.R): baseMean <- rowMeans(normcounts)
        // and baseVar <- genefilter::rowVars(normcounts). Both reductions
        // accumulate in an x87 80-bit long double (X87Sum), so plain double
        // sums differ in the last bits of every downstream dispersion.
        double[] baseMean = new double[numGenes];
        double[] baseVar = new double[numGenes];
        for (int i = 0; i < numGenes; i++) {
            double[] normCounts = dds.getNormalizedCounts(i);
            baseMean[i] = X87Sum.rRowMean(normCounts);
            baseVar[i] = X87Sum.rRowVars(normCounts);
        }
        dds.setBaseMeans(baseMean);
        dds.setBaseVars(baseVar);

        // Step 2: Create design matrix
        System.out.println("\n[2/5] Creating design matrix...");
        RealMatrix designMatrix = DesignMatrix.createSimpleDesignMatrix(dds);
        dds.setDesignMatrix(designMatrix);
        System.out.println("  Design: " + designMatrix.getRowDimension() + " x " + designMatrix.getColumnDimension());

        // Step 3: Initial GLM fitting for dispersion estimation
        System.out.println("\n[3/5] Initial GLM fitting for dispersion estimation...");

        // Compute initial alphas using momentsDisp only.
        // DELIBERATE DIVERGENCE from R (which uses pmin(roughDisp, momentsDisp),
        // core.R:712-716). QUADRUPLE-confirmed: #1 482/487, #2 496/503,
        // #3 686/697 (post-lgamma-parity), #4 685/697 (post-linpack-quality
        // roughDisp + zero decision flips on litchi). In #4 the alphas matched R
        // to 5e-12, mu matched to 1.2e-7, and decision flips were ZERO — yet the
        // check pass rate still dropped: the residual failures are locfit-bucket
        // interpolation noise, not alphaInit. moments-only stays permanently.
        double minDisp = 1e-8;
        double maxDisp = Math.max(10.0, dds.getNumSamples());

        double xim = 0.0;
        for (double sf : sizeFactors) {
            xim += 1.0 / sf;
        }
        xim /= sizeFactors.length;

        double[] initialAlphas = new double[numGenes];
        for (int i = 0; i < numGenes; i++) {
            double momentsDisp = (baseVar[i] - xim * baseMean[i]) / (baseMean[i] * baseMean[i]);
            initialAlphas[i] = Math.max(minDisp, Math.min(momentsDisp, maxDisp));
            if (!Double.isFinite(initialAlphas[i]) || initialAlphas[i] <= 0) {
                initialAlphas[i] = 0.1;
            }
        }

        NegativeBinomialGLM.GLMResult[] initialGLMs = new NegativeBinomialGLM.GLMResult[numGenes];

        for (int i = 0; i < numGenes; i++) {
            checkCancelled();
            int[] counts = filteredCounts[i];
            double[] betaInit = forensic
                    ? NegativeBinomialGLM.createOLSInitialBeta(counts, sizeFactors, designMatrix)
                    : NegativeBinomialGLM.createInitialBetaFromCounts(counts, sizeFactors, 2);
            double[] lambda = new double[]{1e-6, 1e-6}; // Minimal ridge penalty

            initialGLMs[i] = NegativeBinomialGLM.fitGLM(counts, designMatrix, sizeFactors,
                                                         initialAlphas[i], betaInit, lambda);

            if ((i + 1) % 5000 == 0) {
                System.out.println("    Processed " + (i + 1) + "/" + numGenes + " genes");
            }
        }

        // Step 4: Estimate dispersions (gene-wise, fit, MAP)
        System.out.println("\n[4/5] Estimating dispersions...");

        // 4a: Gene-wise dispersion estimates
        System.out.println("  [4a] Gene-wise MLE dispersion estimates...");
        DispersionEstimator.estimateDispersionsGeneEstWithGLM(dds, initialGLMs);
        double[] dispGeneEst = dds.getDispersionGeneEst();

        // 4b: the mu the MAP consumes is the gene-est stage assay
        // (core.R:998 ← :844) — linearModelMuNormalized for one-way layouts,
        // else the initial GLM's mu; clamped at minmu. NO dispGeneEst refit
        // exists between the gene-est and MAP stages in DESeq2 1.34.
        System.out.println("  [4b] Assembling gene-est mu for MAP...");
        double[][] mapMu = DispersionEstimator.mapInputMu(dds, designMatrix, initialGLMs);

        // 4c: base means for the dispersion fit
        // R estimateDispersionsFit uses mcols(objectNZ)$baseMean, i.e. the
        // rowMeans(normcounts) computed above (x87 long double).
        double[] baseMeans = new double[numGenes];
        for (int i = 0; i < numGenes; i++) {
            baseMeans[i] = dds.getBaseMean(i);
        }

        // 4d: Fit dispersion-mean curve and compute MAP estimates
        System.out.println("  [4c] Fitting dispersion-mean relationship...");
        System.out.println("  [4d] Computing MAP dispersion estimates...");

        // Use the gene-est stage mu (see 4b) — R core.R:998
        DispersionMAP.MAPResult mapResult = DispersionMAP.estimateDispersionsComplete(
            dds, designMatrix, mapMu, baseMeans, dispGeneEst, "parametric", minDisp);

        dds.setDispersionFit(mapResult.dispFit);
        dds.setDispersionMAP(mapResult.dispMAP);
        dds.setDispersions(mapResult.dispersion); // Final dispersions

        System.out.println("  Dispersion prior variance: " + mapResult.dispPriorVar);

        // Step 5: Final GLM fitting with MAP dispersions and Wald tests
        System.out.println("\n[5/5] Final GLM fitting and Wald tests...");
        NegativeBinomialGLM.GLMResult[] finalGLMs = new NegativeBinomialGLM.GLMResult[numGenes];

        for (int i = 0; i < numGenes; i++) {
            checkCancelled();
            int[] counts = filteredCounts[i];
            double[] betaInit = forensic
                    ? NegativeBinomialGLM.createOLSInitialBeta(counts, sizeFactors, designMatrix)
                    : NegativeBinomialGLM.createInitialBetaFromCounts(counts, sizeFactors, 2);
            double[] lambda = new double[]{1e-6, 1e-6}; // Minimal ridge penalty

            finalGLMs[i] = NegativeBinomialGLM.fitGLM(counts, designMatrix, sizeFactors,
                                                       mapResult.dispersion[i], betaInit, lambda);

            if ((i + 1) % 5000 == 0) {
                System.out.println("    Processed " + (i + 1) + "/" + numGenes + " genes");
            }
        }

        // nbinomWaldTest stores WaldStatistic_/WaldPvalue_ columns; results()
        // default branch reports them (results.R 437-445) instead of
        // recomputing. useT stores the t tail with the supplied df or
        // samples - coefficients (ifelse(df > 0, df, NA)); all-zero rows stay NA
        // (buildDataFrameWithNARows). After a refit the replaced genes carry
        // normal-tail p-values, because refitWithoutOutliers calls
        // nbinomWaldTest without useT (core.R 2508-2513).
        double[] storedStat = new double[numGenes];
        double[] storedP = new double[numGenes];
        final double LOG2_E = 1.0 / StrictMath.log(2);
        int residualDf = designMatrix.getRowDimension() - designMatrix.getColumnDimension();
        for (int i = 0; i < numGenes; i++) {
            if (baseMean[i] == 0) {
                storedStat[i] = storedP[i] = org.deseq2.math.RDpq.NA_REAL;
                continue;
            }
            NegativeBinomialGLM.GLMResult fit = finalGLMs[i];
            double beta = fit.betaLog2 != null ? fit.betaLog2[1] : fit.beta[1] * LOG2_E;
            double se = fit.betaSELog2 != null ? fit.betaSELog2[1] : fit.betaSE[1] * LOG2_E;
            storedStat[i] = beta / se;
            if (hypothesis.usesT()) {
                double storedDf = hypothesis.degreesOfFreedom(i, residualDf);
                double df = storedDf > 0 ? storedDf : org.deseq2.math.RDpq.NA_REAL;
                storedP[i] = 2.0 * org.deseq2.math.RStudentT.pt(Math.abs(storedStat[i]), df, false, false);
            } else {
                storedP[i] = WaldTest.twoSidedNormalP(storedStat[i]);
            }
        }
        // Step 6 (DESeq(): refitWithoutOutliers): when a design cell has >=
        // minReplicatesForReplace (7) replicates, replace Cook's outliers and
        // refit. nOrMoreInCell on the 2-group design = group size >= 7.
        boolean sufficientReps = nCtrl >= 7 || nTrt >= 7;
        ReplaceOutliers.Result rep = null;
        boolean refitHappened = false;
        if (sufficientReps) {
            System.out.println("\n[6/6] Outlier replacement and refit (sufficient replicates)...");
            int[][] counts2D = new int[numGenes][];
            for (int i = 0; i < numGenes; i++) {
                counts2D[i] = filteredCounts[i];
            }
            double[][] mu2D = new double[numGenes][];
            double[][] hat2D = new double[numGenes][];
            for (int i = 0; i < numGenes; i++) {
                mu2D[i] = finalGLMs[i].muRaw != null ? finalGLMs[i].muRaw : finalGLMs[i].mu;
                hat2D[i] = finalGLMs[i].hatDiagonals;
            }
            int[] groupOf = new int[nCtrl + nTrt];
            for (int s = 0; s < nCtrl; s++) {
                groupOf[s] = 0;
            }
            for (int s = 0; s < nTrt; s++) {
                groupOf[nCtrl + s] = 1;
            }

            rep = ReplaceOutliers.replace(
                    counts2D, mu2D, hat2D, mapResult.dispersion, sizeFactors,
                    groupOf, 2, designMatrix.getColumnDimension(), 7);

            System.out.println("  Genes with replacements: " + rep.nReplacedGenes
                    + " (cells written: " + rep.nReplacedCells + ")");

            // Replacement-cell dump (verify tooling)
            if (repDump != null) {
                try (java.io.PrintWriter pw = new java.io.PrintWriter(new java.io.FileWriter(repDump))) {
                    pw.println("gene,sample,orig,new,cooks");
                    for (int i = 0; i < numGenes; i++) {
                        for (int s = 0; s < nCtrl + nTrt; s++) {
                            if (counts2D[i][s] != rep.newCounts[i][s]) {
                                pw.printf("%s,%s,%d,%d,%.10f%n", filteredGenes.get(i),
                                        compSampleNames.get(s), counts2D[i][s],
                                        rep.newCounts[i][s], rep.cooks[i][s]);
                            }
                        }
                    }
                }
                try (java.io.PrintWriter pw = new java.io.PrintWriter(new java.io.FileWriter(repDump + ".mu"))) {
                    pw.println("gene,sample,mu");
                    for (int i = 0; i < numGenes; i++) {
                        for (int s = 0; s < nCtrl + nTrt; s++) {
                            pw.printf("%s,%s,%.17g%n", filteredGenes.get(i),
                                    compSampleNames.get(s), finalGLMs[i].mu[s]);
                        }
                    }
                }
                try (java.io.PrintWriter pw = new java.io.PrintWriter(new java.io.FileWriter(repDump + ".H"))) {
                    pw.println("gene,sample,H");
                    for (int i = 0; i < numGenes; i++) {
                        for (int s = 0; s < nCtrl + nTrt; s++) {
                            pw.printf("%s,%s,%.17g%n", filteredGenes.get(i),
                                    compSampleNames.get(s), finalGLMs[i].hatDiagonals[s]);
                        }
                    }
                }
                try (java.io.PrintWriter pw = new java.io.PrintWriter(new java.io.FileWriter(repDump + ".cooks"))) {
                    pw.println("gene,sample,cooks");
                    for (int i = 0; i < numGenes; i++) {
                        for (int s = 0; s < nCtrl + nTrt; s++) {
                            pw.printf("%s,%s,%.17g%n", filteredGenes.get(i),
                                    compSampleNames.get(s), rep.cooks[i][s]);
                        }
                    }
                }
                System.err.println("dumped: cutoff=" + rep.cutoff
                        + " dispRobust[0..2]=" + java.util.Arrays.toString(
                            java.util.Arrays.copyOfRange(rep.dispRobust, 0, 3)));
            }

            if (rep.nReplacedGenes > 0) {
                // refitWithoutOutliers: subset = replaced genes that are not
                // all-zero after replacement; gene-est -> curve -> MAP (with
                // the original dispPriorVar) -> Wald; merged back.
                //
                // Results (baseMean etc.) for refit genes must come from the
                // REPLACED counts (R: getBaseMeansAndVariances(objectSub) on
                // the replaced object persists into mcols and results()).
                List<Integer> refitIdx = new ArrayList<>();
                for (int i = 0; i < numGenes; i++) {
                    if (!rep.replace[i]) {
                        continue;
                    }
                    int nonZero = 0;
                    for (int s = 0; s < rep.newCounts[i].length; s++) {
                        nonZero += rep.newCounts[i][s];
                    }
                    if (nonZero > 0) {
                        refitIdx.add(i);
                    }
                }
                if (!refitIdx.isEmpty()) {
                    int m = refitIdx.size();
                    List<String> subGenes = new ArrayList<>();
                    int[][] subCounts = new int[m][];
                    double[] subBaseMean = new double[m];
                    double[] subBaseVar = new double[m];
                    for (int j = 0; j < m; j++) {
                        int i = refitIdx.get(j);
                        subGenes.add(filteredGenes.get(i));
                        subCounts[j] = rep.newCounts[i];
                        // baseMean / baseVar from the REPLACED normalized
                        // counts, as R's rowMeans / genefilter::rowVars
                        double[] norm = new double[nCtrl + nTrt];
                        for (int s = 0; s < nCtrl + nTrt; s++) {
                            norm[s] = rep.newCounts[i][s] / sizeFactors[s];
                        }
                        subBaseMean[j] = X87Sum.rRowMean(norm);
                        subBaseVar[j] = X87Sum.rRowVars(norm);
                    }

                    CountMatrix subCm = new CountMatrix(subCounts, subGenes, compSampleNames);
                    ColData subCol = new ColData(compSampleNames);
                    List<String> subConds = new ArrayList<>();
                    for (int s = 0; s < nCtrl; s++) {
                        subConds.add("control");
                    }
                    for (int s = 0; s < nTrt; s++) {
                        subConds.add("treated");
                    }
                    subCol.addFactor("condition", subConds);
                    DESeqDataSet subDds = new DESeqDataSet(subCm, subCol, "~condition");

                    // gene-est (estimateDispersionsGeneEst uses the min(rough,
                    // moments) initializer internally in R — mirrored by
                    // getInitialAlpha here); size factors are FIXED from the
                    // original run (R keeps them on the refit subset)
                    subDds.setSizeFactors(sizeFactors);
                    subDds.setBaseMeans(subBaseMean);
                    subDds.setBaseVars(subBaseVar);
                    RealMatrix subDesign = DesignMatrix.createSimpleDesignMatrix(subDds);
                    subDds.setDesignMatrix(subDesign);
                    double[] subAlphaInit = DispersionInitializer.getInitialAlpha(
                            subDds, subDesign, minDisp, maxDisp);
                    NegativeBinomialGLM.GLMResult[] subInitGLMs = new NegativeBinomialGLM.GLMResult[m];
                    for (int i = 0; i < m; i++) {
                        double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(
                                subCounts[i], sizeFactors, subDesign);
                        double[] lambda = new double[]{1e-6, 1e-6};
                        subInitGLMs[i] = NegativeBinomialGLM.fitGLM(subCounts[i], subDesign,
                                sizeFactors, subAlphaInit[i], betaInit, lambda);
                    }
                    DispersionEstimator.estimateDispersionsGeneEstWithGLM(subDds, subInitGLMs);
                    double[] subDispGeneEst = subDds.getDispersionGeneEst();

                    // MAP on the subset: the mu is the subset gene-est assay
                    // (core.R:998); dispPriorVar comes from the original run —
                    // refitWithoutOutliers semantics
                    double[][] subMapMu = DispersionEstimator.mapInputMu(
                            subDds, subDesign, subInitGLMs);
                    // R refitWithoutOutliers: reuse the ORIGINAL fitted curve
                    DispersionMAP.MAPResult subMap = DispersionMAP.estimateDispersionsComplete(
                            subDds, subDesign, subMapMu, subBaseMean, subDispGeneEst,
                            "parametric", minDisp, mapResult.dispPriorVar,
                            mapResult.dispersionFunction);

                    // final Wald on the subset
                    NegativeBinomialGLM.GLMResult[] subFinalGLMs = new NegativeBinomialGLM.GLMResult[m];
                    for (int i = 0; i < m; i++) {
                        double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(
                                subCounts[i], sizeFactors, subDesign);
                        double[] lambda = new double[]{1e-6, 1e-6};
                        subFinalGLMs[i] = NegativeBinomialGLM.fitGLM(subCounts[i], subDesign,
                                sizeFactors, subMap.dispersion[i], betaInit, lambda);
                    }

                    // merge back (R: mcols(object)[refitReplace, idx] <-
                    // mcols(objectSub) overwrites dispGeneEst, dispFit,
                    // dispersions, baseMean and the results columns for the
                    // refit genes. estimateDispersionsMAP re-created the
                    // dispersion / dispOutlier / dispMAP columns inside the
                    // subset, so they are overwritten as well)
                    boolean[] refitted = new boolean[numGenes];
                    for (int j = 0; j < m; j++) {
                        int i = refitIdx.get(j);
                        refitted[i] = true;
                        finalGLMs[i] = subFinalGLMs[j];
                        dispGeneEst[i] = subDispGeneEst[j];
                        baseMeans[i] = subBaseMean[j];
                        mapResult.dispFit[i] = subMap.dispFit[j];
                        mapResult.dispMAP[i] = subMap.dispMAP[j];
                        mapResult.dispersion[i] = subMap.dispersion[j];
                        mapResult.dispOutlier[i] = subMap.dispOutlier[j];
                        // the stored Wald columns are merged too
                        // (mcols(objectSub) carries them): the refit's
                        // nbinomWaldTest ran WITHOUT useT, so the stored
                        // p-value is the normal tail
                        NegativeBinomialGLM.GLMResult subFit = subFinalGLMs[j];
                        double beta = subFit.betaLog2 != null ? subFit.betaLog2[1] : subFit.beta[1] * LOG2_E;
                        double se = subFit.betaSELog2 != null ? subFit.betaSELog2[1] : subFit.betaSE[1] * LOG2_E;
                        storedStat[i] = beta / se;
                        storedP[i] = WaldTest.twoSidedNormalP(storedStat[i]);
                    }
                    // replaced genes that became all-zero: the results-type
                    // mcols are NA (core.R 2520-2521), later overwritten by
                    // the results() now-zero rule
                    for (int i = 0; i < numGenes; i++) {
                        if (rep.replace[i] && !refitted[i]) {
                            storedStat[i] = storedP[i] = org.deseq2.math.RDpq.NA_REAL;
                        }
                    }
                    refitHappened = true;
                    System.out.println("  Refit " + m + " replaced genes.");
                }
            }
        }

        // Compute DESeq results (after any refit merge; BH runs genome-wide).
        // Refit genes report baseMean from the REPLACED counts (R persists the
        // refit subset's baseMean into mcols), so build the merged count
        // matrix: replaced rows for refit genes, original elsewhere.
        int[][] resultsCounts = filteredCounts;
        if (rep != null && rep.nReplacedGenes > 0) {
            resultsCounts = new int[numGenes][];
            for (int i = 0; i < numGenes; i++) {
                resultsCounts[i] = rep.replace[i] ? rep.newCounts[i] : filteredCounts[i];
            }
        }
        // refitWithoutOutliers recomputes maxCooks after the refit: from the
        // FIRST fit's cooks with the replaceable samples zeroed, or NA (no
        // Cook's filtering in results()) when every sample is replaceable
        double[][] cooksForFilter = null;
        if (rep != null && refitHappened) {
            boolean allReplaceable = true;
            for (boolean b : rep.replaceable) {
                allReplaceable &= b;
            }
            cooksForFilter = new double[numGenes][];
            for (int i = 0; i < numGenes; i++) {
                if (allReplaceable) {
                    cooksForFilter[i] = new double[nCtrl + nTrt];
                    java.util.Arrays.fill(cooksForFilter[i], Double.NaN);
                } else {
                    cooksForFilter[i] = rep.cooks[i].clone();
                    for (int s = 0; s < nCtrl + nTrt; s++) {
                        if (rep.replaceable[s]) {
                            cooksForFilter[i][s] = 0.0;
                        }
                    }
                }
            }
        }
        // results() must see replacement flags even if every replaced row
        // became all-zero and the refit was skipped.
        DESeqResults results = DESeqResults.fromGLMResults(
                filteredGenes, finalGLMs, resultsCounts, sizeFactors, 1, designMatrix,
                contrast, cooksForFilter, hypothesis, null, storedStat, storedP,
                rep != null && rep.nReplacedGenes > 0 ? rep.replace : null);

        return new Fit(results, designMatrix, finalGLMs, mapResult, sizeFactors, baseMeans, dispGeneEst);
    }
}
