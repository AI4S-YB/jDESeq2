package org.deseq2;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.analysis.*;
import org.deseq2.data.*;
import org.deseq2.math.X87Sum;

import java.io.*;
import java.util.*;

/**
 * Complete DESeq2 analysis pipeline for demodata.
 *
 * Runs the full DESeq2 workflow on gene_count_matrix.csv for all 4 comparisons:
 * - J15_vs_J21 (samples 0-2 vs 3-5)
 * - T15_vs_T21 (samples 6-8 vs 9-11)
 * - J15_vs_T15 (samples 0-2 vs 6-8)
 * - J21_vs_T21 (samples 3-5 vs 9-11)
 *
 * Pipeline steps:
 * 1. Load count matrix
 * 2. Subset and reorder samples; the corpus CLI keeps all genes
 * 3. Estimate size factors
 * 4. Create design matrix
 * 5. Estimate dispersions (gene-wise, fit, MAP)
 * 6. Fit GLMs and run Wald tests
 * 7. Adjust p-values (Benjamini-Hochberg)
 * 8. Save results
 */
public class DESeqAnalysis {

    /** R-faithful mode (glibc exp/log + augmented-QR solve + the
     *  fitNbinomGLMs OLS beta init) — the DEFAULT since the 2026-10-24 flip;
     *  -Ddeseq2.qrsolve=0 -Ddeseq2.glibcexp=0 restores the legacy config. */
    static final boolean FORENSIC =
            !"0".equals(System.getProperty("deseq2.qrsolve", "").trim())
                    && !"0".equals(System.getProperty("deseq2.glibcexp", "").trim());



    /**
     * Reads count matrix from CSV file.
     * Format: gene_id,sample1,sample2,...
     */
    public static Map<String, Object> readCountMatrix(String filename) throws IOException {
        List<String> geneNames = new ArrayList<>();
        List<String> sampleNames = new ArrayList<>();
        List<int[]> countRows = new ArrayList<>();

        try (BufferedReader br = new BufferedReader(new FileReader(filename))) {
            // Read header
            String headerLine = br.readLine();
            if (headerLine == null) {
                throw new IOException("Empty file");
            }

            String[] headers = headerLine.split(",");
            for (int i = 1; i < headers.length; i++) {
                sampleNames.add(headers[i].trim());
            }

            // Read data rows
            String line;
            while ((line = br.readLine()) != null) {
                String[] parts = line.split(",");
                if (parts.length != headers.length) {
                    // R's read.table errors on ragged rows (fill=FALSE);
                    // silently skipping them diverged (error-path audit)
                    throw new IOException(
                            "Malformed count matrix row (expected " + headers.length
                                    + " fields, got " + parts.length + "): " + line);
                }

                geneNames.add(parts[0].trim());

                int[] counts = new int[parts.length - 1];
                for (int i = 1; i < parts.length; i++) {
                    counts[i - 1] = Integer.parseInt(parts[i].trim());
                }
                countRows.add(counts);
            }
        }

        // Convert to 2D array (genes x samples)
        int[][] countMatrix = new int[geneNames.size()][];
        for (int i = 0; i < geneNames.size(); i++) {
            countMatrix[i] = countRows.get(i);
        }

        Map<String, Object> result = new HashMap<>();
        result.put("geneNames", geneNames);
        result.put("sampleNames", sampleNames);
        result.put("countMatrix", countMatrix);

        return result;
    }

    /**
     * Filters count matrix to include only specified sample indices.
     */
    public static int[][] subsetSamples(int[][] countMatrix, int[] sampleIndices) {
        int[][] subset = new int[countMatrix.length][sampleIndices.length];
        for (int i = 0; i < countMatrix.length; i++) {
            for (int j = 0; j < sampleIndices.length; j++) {
                subset[i][j] = countMatrix[i][sampleIndices[j]];
            }
        }
        return subset;
    }

    /**
     * Filters genes with total count >= minCount.
     * Returns map with filtered gene names, count matrix, and kept indices.
     */
    public static Map<String, Object> filterLowCountGenes(List<String> geneNames, int[][] countMatrix, int minCount) {
        List<String> filteredGenes = new ArrayList<>();
        List<int[]> filteredCounts = new ArrayList<>();
        List<Integer> keptIndices = new ArrayList<>();

        for (int i = 0; i < countMatrix.length; i++) {
            int totalCount = 0;
            for (int count : countMatrix[i]) {
                totalCount += count;
            }
            if (totalCount >= minCount) {
                filteredGenes.add(geneNames.get(i));
                filteredCounts.add(countMatrix[i]);
                keptIndices.add(i);
            }
        }

        int[][] filteredMatrix = filteredCounts.toArray(new int[0][]);

        Map<String, Object> result = new HashMap<>();
        result.put("geneNames", filteredGenes);
        result.put("countMatrix", filteredMatrix);
        result.put("keptIndices", keptIndices);

        return result;
    }

    /**
     * Runs complete DESeq2 analysis for one comparison.
     *
     * @param geneNames all gene names
     * @param countMatrix full count matrix (all samples)
     * @param sampleNames all sample names
     * @param group1Indices sample indices for group 1 (treatment)
     * @param group2Indices sample indices for group 2 (control/reference)
     * @param comparisonName name of comparison (e.g., "J15_vs_J21")
     * @param outputPrefix output file prefix
     */
    public static void runComparison(List<String> geneNames, int[][] countMatrix, List<String> sampleNames,
                                      int[] group1Indices, int[] group2Indices,
                                      String comparisonName, String outputPrefix) throws IOException {

        new DESeqAnalysis().analyzeComparison(geneNames, countMatrix, sampleNames,
                group1Indices, group2Indices, comparisonName, outputPrefix);
    }

    // A package-local observer can verify the exact arrays before CSV formatting.
    void observeShrink(String prefix, String method, List<String> genes, double[] lfc, double[] se)
            throws IOException { }

    private void writeShrink(String prefix, String method, List<String> genes, double[] lfc,
                             double[] se, double[] stat, double[] pvalue) throws IOException {
        observeShrink(prefix, method, genes, lfc, se);
        try (BufferedWriter out = java.nio.file.Files.newBufferedWriter(java.nio.file.Path.of(prefix + "_shrink.csv"))) {
            out.write("gene,lfcShrink,lfcSEShrink");
            if (stat != null) out.write(",statShrink,pvalueShrink");
            out.write('\n');
            for (int i = 0; i < genes.size(); i++) {
                out.write(RCompatWriter.textCell(genes.get(i)));
                out.write(',' + RCompatWriter.numericCell(lfc[i]) + ',' + RCompatWriter.numericCell(se[i]));
                if (stat != null) out.write(',' + RCompatWriter.numericCell(stat[i]) + ',' + RCompatWriter.numericCell(pvalue[i]));
                out.write('\n');
            }
        }
        System.out.println("  Shrink: wrote " + genes.size() + " genes to " + prefix + "_shrink.csv");
    }

    private void analyzeComparison(List<String> geneNames, int[][] countMatrix, List<String> sampleNames,
                                   int[] group1Indices, int[] group2Indices,
                                   String comparisonName, String outputPrefix) throws IOException {
        System.out.println("\n========================================");
        System.out.println("Running: " + comparisonName);
        System.out.println("========================================");

        // CRITICAL: Sample order must match R's order for identical results!
        // R orders samples as: group2 (control/reference) first, then group1 (treatment)
        // This ensures the design matrix matches R's factor level encoding
        int[] allIndices = new int[group1Indices.length + group2Indices.length];
        System.arraycopy(group2Indices, 0, allIndices, 0, group2Indices.length);
        System.arraycopy(group1Indices, 0, allIndices, group2Indices.length, group1Indices.length);

        // Subset samples
        int[][] subsetCounts = subsetSamples(countMatrix, allIndices);

        // DO NOT filter low-count genes - R's DESeq2 doesn't do this
        // It only filters all-zero genes internally during dispersion estimation
        // Using the full dataset matches R's behavior exactly
        List<String> filteredGenes = geneNames;
        int[][] filteredCounts = subsetCounts;

        int numGenes = filteredCounts.length;
        int numSamples = filteredCounts[0].length;

        System.out.println("Genes: " + geneNames.size() + " (no pre-filtering)");
        System.out.println("Samples: " + numSamples + " (" + group2Indices.length + " control + " + group1Indices.length + " treated)");

        // Create sample names for this comparison
        List<String> compSampleNames = new ArrayList<>();
        for (int idx : allIndices) {
            compSampleNames.add(sampleNames.get(idx));
        }

        SizeFactorEstimator.EstimationType sizeFactorType;
        switch (System.getProperty("deseq2.sizeFactors", "ratio")) {
            case "ratio": sizeFactorType = SizeFactorEstimator.EstimationType.RATIO; break;
            case "poscounts": sizeFactorType = SizeFactorEstimator.EstimationType.POSCOUNTS; break;
            case "poscounts-dds": sizeFactorType = SizeFactorEstimator.EstimationType.POSCOUNTS_DDS; break;
            case "iterate": sizeFactorType = SizeFactorEstimator.EstimationType.ITERATE; break;
            default: throw new IllegalArgumentException(
                    "Expected sizeFactors=ratio, poscounts, poscounts-dds or iterate");
        }
        SizeFactorEstimator.SizeFactorSpec sizeFactorSpec = sizeFactorSpec(geneNames);
        WaldHypothesis hypothesis = WaldHypothesis.fromProperties();
        String shrinkType = System.getProperty("deseq2.shrink");
        if (shrinkType != null && !Set.of("normal", "apeglm", "ashr").contains(shrinkType)) {
            throw new IllegalArgumentException("Unknown shrinkage method: " + shrinkType);
        }
        if (!hypothesis.isDefault() && (shrinkType != null || System.getProperty("deseq2.lrt.reduced") != null)) {
            throw new IllegalArgumentException("Wald threshold and useT options require an unshrunk Wald run");
        }
        String vector = System.getProperty("deseq2.contrast");
        double[] contrast = null;
        if (vector != null) {
            contrast = Arrays.stream(vector.split(",", -1)).mapToDouble(Double::parseDouble).toArray();
            if (contrast.length != 2) throw new IllegalArgumentException("Pairwise contrasts require two coefficients");
            if (System.getProperty("deseq2.shrink") != null || System.getProperty("deseq2.lrt.reduced") != null) {
                throw new IllegalArgumentException("This numeric contrast entry point supports unshrunk Wald tests only");
            }
        }
        PairwiseWald.Fit fit = PairwiseWald.fit(filteredGenes, filteredCounts, compSampleNames,
                group2Indices.length, sizeFactorType, FORENSIC, System.getProperty("deseq2.dump.replacements"),
                contrast, hypothesis, sizeFactorSpec);
        DESeqResults results = fit.results;
        RealMatrix designMatrix = fit.designMatrix;
        NegativeBinomialGLM.GLMResult[] finalGLMs = fit.finalGLMs;
        DispersionMAP.MAPResult mapResult = fit.mapResult;
        double[] sizeFactors = fit.sizeFactors;
        double[] baseMeans = fit.baseMeans;
        double[] dispGeneEst = fit.dispGeneEst;

        // Optional LRT mode: -Ddeseq2.lrt.reduced=1 -> reduced = ~1 (intercept
        // only), df = ncol(full) - 1. Writes <comparison>_lrt.csv with the
        // chi-squared deviance statistic and p-value per gene.
        String lrtReduced = System.getProperty("deseq2.lrt.reduced");
        if (lrtReduced != null) {
            // value = number of columns of the reduced model: 1 -> ~1
            // (intercept only); k>1 keeps the first k columns of the full
            // design (nested-prefix reduced models, e.g. ~batch for a
            // ~batch+condition full design)
            int reducedCoef = Integer.parseInt(lrtReduced);
            RealMatrix reducedDesign;
            if (reducedCoef <= 1) {
                reducedDesign = DesignMatrix.createInterceptOnlyDesignMatrix(numSamples);
            } else {
                reducedDesign = designMatrix.getSubMatrix(
                        0, numSamples - 1, 0, Math.min(reducedCoef, designMatrix.getColumnDimension()) - 1);
            }
            int dfLRT = designMatrix.getColumnDimension() - reducedDesign.getColumnDimension();
            double[] ridgeReduced = new double[reducedDesign.getColumnDimension()];
            java.util.Arrays.fill(ridgeReduced, 1e-6);
            java.io.PrintWriter lrtOut = new java.io.PrintWriter(
                    new java.io.FileWriter(outputPrefix + "_lrt.csv"));
            lrtOut.println("gene,lrStat,pvalue,logLikeFull,logLikeReduced");
            int nLrt = 0;
            for (int i = 0; i < filteredGenes.size(); i++) {
                // R nbinomLRT fits counts(dds); after replaceOutliers refit the
                // object's counts are restored to the ORIGINAL matrix
                // (refitWithoutOutliers: counts(object) <- originalCounts).
                int[] cts = filteredCounts[i];
                LRTTest.LRTResult lr = LRTTest.performLRT(
                        finalGLMs[i], cts, sizeFactors,
                        mapResult.dispersion[i], reducedDesign, ridgeReduced, dfLRT);
                lrtOut.printf("%s,%.17g,%.17g,%.17g,%.17g%n", filteredGenes.get(i),
                        lr.stat, lr.pvalue, lr.logLikeFull, lr.logLikeReduced);
                nLrt++;
            }
            lrtOut.close();
            System.out.println("  LRT: wrote " + nLrt + " genes (df=" + dfLRT + ")");
        }

        // Optional coef shrinkage always has one output row per input gene.
        if ("apeglm".equals(shrinkType)) {
            PairwiseWald.ApeglmFit shrink = fit.shrinkApeglm(filteredCounts);
            System.out.printf("  Shrink %s (apeglm): priorVar=%.6g priorScale=%.6g%n",
                    comparisonName, shrink.priorVar, shrink.priorScale);
            double[] lfc = new double[numGenes];
            double[] se = new double[numGenes];
            for (int i = 0; i < numGenes; i++) {
                lfc[i] = shrink.rows[i].lfc;
                se[i] = shrink.rows[i].lfcSE;
            }
            writeShrink(outputPrefix, shrinkType, filteredGenes, lfc, se, null, null);
        } else if ("ashr".equals(shrinkType)) {
            // Exclusions apply only to mixture fitting, not posterior output.
            AshrShrink.AshResult ash = AshrShrink.shrink(results.getLog2FoldChange(), results.getLfcSE());
            writeShrink(outputPrefix, shrinkType, filteredGenes, ash.posteriorMean, ash.posteriorSD, null, null);
        } else if ("normal".equals(shrinkType)) {
            int nGenesShr = filteredGenes.size();
            double[] mleLfc = results.getLog2FoldChange();
            double[] bmv = results.getBaseMean();
            double[] dfit = mapResult.dispFit;
            int nNZ = 0, single = -1, nFitted = 0;
            for (int i = 0; i < nGenesShr; i++) {
                if (bmv[i] > 0) {
                    nFitted++;
                    single = i;
                    if (Math.abs(mleLfc[i]) < 10) nNZ++;
                }
            }
            double[] bx = new double[nNZ];
            double[] bw = new double[nNZ];
            int p2 = 0;
            for (int i = 0; i < nGenesShr; i++) {
                if (bmv[i] > 0 && !Double.isNaN(mleLfc[i]) && Math.abs(mleLfc[i]) < 10) {
                    bx[p2] = mleLfc[i];
                    bw[p2] = 1.0 / (1.0 / bmv[i] + dfit[i]);
                    p2++;
                }
            }
            // estimateBetaPriorVar: a single fitted row uses beta^2. For multiple
            // rows the wide prior applies only if none pass the |beta| < 10 test.
            double betaPriorVar = nFitted == 1 ? mleLfc[single] * mleLfc[single]
                    : nNZ == 0 ? 1e6 : LFCShrink.weightedPriorVariance(bx, bw);
            System.out.printf("  Shrink %s: betaPriorVar=%.6g%n", comparisonName, betaPriorVar);
            if (System.getProperty("deseq2.debug.shrinkdump") != null) {
                try {
                    java.io.PrintWriter dOut = new java.io.PrintWriter(
                            new java.io.FileWriter(outputPrefix + "_shrink_inputs.csv"));
                    dOut.println("gene,lfc,weight");
                    int p3 = 0;
                    for (int i = 0; i < nGenesShr; i++) {
                        if (bmv[i] > 0 && !Double.isNaN(mleLfc[i]) && Math.abs(mleLfc[i]) < 10) {
                            dOut.printf("%s,%.17g,%.17g%n", filteredGenes.get(i), bx[p3], bw[p3]);
                            p3++;
                        }
                    }
                    dOut.close();
                } catch (Exception ex) {
                    System.err.println("shrink dump failed: " + ex.getMessage());
                }
            }
            double[] lfc = new double[nGenesShr];
            double[] se = new double[nGenesShr];
            double[] stat = new double[nGenesShr];
            double[] pvalue = new double[nGenesShr];
            for (int i = 0; i < nGenesShr; i++) {
                // R lfcShrink refits on counts(dds) = ORIGINAL counts after
                // refit (refitWithoutOutliers restores originalCounts); the
                // low refit alpha against outlier-bearing counts is what
                // keeps R's shrunk lfc far from zero on refit genes.
                LFCShrink.ShrinkResult sr = LFCShrink.shrinkNormal(
                        finalGLMs[i], filteredCounts[i], sizeFactors,
                        mapResult.dispersion[i], designMatrix, betaPriorVar);
                lfc[i] = sr.lfc;
                se[i] = sr.lfcSE;
                stat[i] = sr.stat;
                pvalue[i] = sr.pvalue;
            }
            writeShrink(outputPrefix, shrinkType, filteredGenes, lfc, se, stat, pvalue);
        }

        // Optional VST. -Ddeseq2.vst=1: varianceStabilizingTransformation(dds,
        // blind=FALSE) with the fitted dispersion function. -Ddeseq2.vst=fast:
        // R's vst(), which re-estimates the dispersion trend on nsub genes;
        // deseq2.vst.nsub (default 1000), deseq2.vst.blind (default true) and
        // deseq2.vst.fitType (default parametric) are its arguments, and
        // blind=false uses this run's design. Writes <comparison>_vst.csv.
        String vstMode = System.getProperty("deseq2.vst");
        if (vstMode != null) {
            double[][] vsd;
            String note;
            if ("fast".equals(vstMode)) {
                int nsub = Integer.parseInt(System.getProperty("deseq2.vst.nsub", "1000"));
                boolean blind = Boolean.parseBoolean(System.getProperty("deseq2.vst.blind", "true"));
                String fitType = System.getProperty("deseq2.vst.fitType", "parametric");
                VST.VstResult fast = VST.vst(filteredCounts, sizeFactors, blind, nsub, fitType,
                        blind ? null : designMatrix.getData());
                vsd = fast.vsd;
                note = "fitType=" + fast.dispersionFunction.fitType + ", nsub=" + nsub + ", blind=" + blind;
            } else {
                double[][] norm = new double[numGenes][numSamples];
                for (int i = 0; i < numGenes; i++) {
                    for (int j = 0; j < numSamples; j++) {
                        norm[i][j] = filteredCounts[i][j] / sizeFactors[j];
                    }
                }
                vsd = VST.transformMatrix(mapResult.dispersionFunction, norm, sizeFactors);
                note = "fitType=" + mapResult.dispersionFunction.fitType;
            }
            RCompatWriter.writeMatrix(outputPrefix + "_vst.csv", filteredGenes, compSampleNames, vsd);
            System.out.println("  VST: wrote " + numGenes + " genes for " + comparisonName + " (" + note + ")");
        }

        // Optional normTransform/fpm data export: -Ddeseq2.norm=1
        if (System.getProperty("deseq2.norm") != null) {
            RCompatWriter.writeMatrix(outputPrefix + "_normTransform.csv", filteredGenes, compSampleNames,
                    CountsUtils.normTransform(filteredCounts, sizeFactors, 1.0));
            RCompatWriter.writeMatrix(outputPrefix + "_fpm.csv", filteredGenes, compSampleNames,
                    CountsUtils.fpm(filteredCounts, sizeFactors));
            System.out.println("  Norm: wrote normTransform/fpm for " + comparisonName);
        }

        // Optional rlog. -Ddeseq2.rlog=1: blind=TRUE flow, ~1-design blind
        // dispersions (geneEst + fit), then per-sample ridge GLMs at
        // alpha = dispFit with betaTol=1e-4; output = log2 posterior means.
        // -Ddeseq2.rlog=false: R's rlog(dds, blind=FALSE), which reuses this
        // run's dispFit and baseMean; -Ddeseq2.rlog.intercept=FILE and
        // -Ddeseq2.rlog.betaPriorVar=V are the frozen rlog contracts.
        // Writes <comparison>_rlog.csv.
        String rlogMode = System.getProperty("deseq2.rlog");
        if ("false".equals(rlogMode)) {
            RLOG.RlogResult rld = RLOG.rlog(filteredCounts, mapResult.dispFit, results.getBaseMean(),
                    sizeFactors, rlogIntercept(filteredGenes), rlogBetaPriorVar());
            RCompatWriter.writeMatrix(outputPrefix + "_rlog.csv", filteredGenes, compSampleNames, rld.normalizedData);
            System.out.printf("  RLOG: wrote %d genes for %s (blind=FALSE, betaPriorVar=%.6g)%n",
                    numGenes, comparisonName, rld.betaPriorVar);
        } else if (rlogMode != null) {
            RealMatrix blindDesign = DesignMatrix.createInterceptOnlyDesignMatrix(numSamples);
            CountMatrix blindCm = new CountMatrix(filteredCounts, filteredGenes, compSampleNames);
            DESeqDataSet blindDds = new DESeqDataSet(blindCm, new ColData(compSampleNames), "~1");
            blindDds.setSizeFactors(sizeFactors);
            blindDds.setDesignMatrix(blindDesign);
            double[] blindBaseVar = new double[numGenes];
            for (int i = 0; i < numGenes; i++) {
                // genefilter::rowVars of the normalized counts (x87 reductions)
                double[] norm = new double[numSamples];
                for (int j = 0; j < numSamples; j++) {
                    norm[j] = filteredCounts[i][j] / sizeFactors[j];
                }
                blindBaseVar[i] = X87Sum.rRowVars(norm);
            }
            blindDds.setBaseMeans(results.getBaseMean());
            blindDds.setBaseVars(blindBaseVar);
            DispersionEstimator.estimateDispersionsGeneEstWithGLM(blindDds,
                    new NegativeBinomialGLM.GLMResult[numGenes]);
            double[] blindDGE = blindDds.getDispersionGeneEst();
            DispersionFit.DispersionFunction blindFn;
            try {
                blindFn = DispersionFit.fitParametric(results.getBaseMean(), blindDGE, 1e-8);
            } catch (RuntimeException ex) {
                blindFn = DispersionFit.fitLocalTrend(results.getBaseMean(), blindDGE, 1e-8);
            }
            double[] blindDispFit = new double[numGenes];
            for (int i = 0; i < numGenes; i++) {
                blindDispFit[i] = blindFn.fittedValues[i];
            }
            if (System.getProperty("deseq2.debug.blinddump") != null) {
                try {
                    java.io.PrintWriter bOut = new java.io.PrintWriter(
                            new java.io.FileWriter(outputPrefix + "_blind_chain.csv"));
                    bOut.println("gene,blindDGE,blindDispFit");
                    for (int i = 0; i < numGenes; i++) {
                        bOut.printf("%s,%.17g,%.17g%n", filteredGenes.get(i),
                                blindDGE[i], blindDispFit[i]);
                    }
                    bOut.close();
                } catch (Exception ex) {
                    System.err.println("blind dump failed: " + ex.getMessage());
                }
            }
            boolean[] allZero = new boolean[numGenes];
            double[][] norm = new double[numGenes][numSamples];
            for (int i = 0; i < numGenes; i++) {
                allZero[i] = results.getBaseMean()[i] <= 0;
                for (int j = 0; j < numSamples; j++) {
                    norm[i][j] = filteredCounts[i][j] / sizeFactors[j];
                }
            }
            RLOG.RlogResult rld = RLOG.rlog(norm, filteredCounts, blindDispFit,
                    allZero, sizeFactors);
            RCompatWriter.writeMatrix(outputPrefix + "_rlog.csv", filteredGenes, compSampleNames, rld.normalizedData);
            System.out.printf("  RLOG: wrote %d genes for %s (betaPriorVar=%.6g)%n",
                    numGenes, comparisonName, rld.betaPriorVar);
        }

        // Save results
        System.out.println("\nSaving results...");
        saveResults(outputPrefix, filteredGenes, baseMeans,
                   dispGeneEst, mapResult.dispFit, mapResult.dispMAP, mapResult.dispOutlier,
                   results, sizeFactors, compSampleNames);

        // Optional plot-data export: -Ddeseq2.plots=1 — the exact data
        // layers of R's plotMA and plotDispEsts for external rendering
        // (the pure-Java pipeline exports data; graphics rendering stays
        // with the GUI/R/matplotlib).
        if (System.getProperty("deseq2.plots") != null) {
            Plots.writePlotMA(outputPrefix + "_plotMA.csv",
                    filteredGenes, results, 0.1);
            Plots.writePlotDispEsts(outputPrefix + "_plotDispEsts.csv",
                    filteredGenes, baseMeans, dispGeneEst,
                    mapResult.dispFit, mapResult.dispMAP, mapResult.dispOutlier);
            System.out.println("  Plots: wrote plotMA/plotDispEsts data for " + comparisonName);
        }

        // Print summary
        results.printSummary(0.05);
    }

    /**
     * Saves all output files (results, dispersions, size factors) using the
     * R-compatible writer (17-sig-digit formatC + vector-level space padding
     * + LF-only line endings).
     */
    public static void saveResults(String prefix, List<String> geneNames, double[] baseMeans,
                                   double[] dispGeneEst, double[] dispFit, double[] dispMAP, boolean[] dispOutlier,
                                   DESeqResults results, double[] sizeFactors, List<String> sampleNames)
            throws IOException {

        // Save results.csv
        {
            List<String[]> rows = new ArrayList<>();
            for (int i = 0; i < geneNames.size(); i++) {
                rows.add(new String[]{
                    geneNames.get(i),
                    org.deseq2.analysis.RCompatWriter.formatG17(results.getBaseMean()[i]),
                    org.deseq2.analysis.RCompatWriter.formatG17(results.getLog2FoldChange()[i]),
                    org.deseq2.analysis.RCompatWriter.formatG17(results.getLfcSE()[i]),
                    org.deseq2.analysis.RCompatWriter.formatG17(results.getWaldStatistic()[i]),
                    org.deseq2.analysis.RCompatWriter.formatG17(results.getPvalue()[i]),
                    org.deseq2.analysis.RCompatWriter.formatG17(results.getPadj()[i])
                });
            }
            org.deseq2.analysis.RCompatWriter.writeCsv(prefix + "_results.csv",
                    "gene,baseMean,log2FoldChange,lfcSE,stat,pvalue,padj", rows);
        }
        System.out.println("  Saved: " + prefix + "_results.csv");

        // Save dispersions.csv
        {
            List<String[]> rows = new ArrayList<>();
            for (int i = 0; i < geneNames.size(); i++) {
                rows.add(new String[]{
                    geneNames.get(i),
                    org.deseq2.analysis.RCompatWriter.formatG17(dispGeneEst[i]),
                    org.deseq2.analysis.RCompatWriter.formatG17(dispFit[i]),
                    org.deseq2.analysis.RCompatWriter.formatG17(dispMAP[i]),
                    org.deseq2.analysis.RCompatWriter.formatDispersionOutlier(
                            dispOutlier[i], Double.isNaN(dispGeneEst[i]))
                });
            }
            org.deseq2.analysis.RCompatWriter.writeCsv(prefix + "_dispersions.csv",
                    "gene,dispGeneEst,dispFit,dispMAP,dispOutlier", rows);
        }
        System.out.println("  Saved: " + prefix + "_dispersions.csv");

        // Save size_factors.csv
        {
            List<String[]> rows = new ArrayList<>();
            for (int i = 0; i < sampleNames.size(); i++) {
                rows.add(new String[]{
                    sampleNames.get(i),
                    org.deseq2.analysis.RCompatWriter.formatG17(sizeFactors[i])
                });
            }
            org.deseq2.analysis.RCompatWriter.writeCsv(prefix + "_size_factors.csv",
                    "sample,sizeFactors", rows);
        }
        System.out.println("  Saved: " + prefix + "_size_factors.csv");
    }

    /**
     * The optional size-factor arguments: -Ddeseq2.locfunc=median|mean (R's
     * default is median), -Ddeseq2.geoMeans=FILE (one value per gene in
     * counts order) and -Ddeseq2.controlGenes=FILE (one gene identifier per
     * line; duplicates are kept, as R keeps them). They are not read for
     * sizeFactors=iterate, as in R.
     */
    static SizeFactorEstimator.SizeFactorSpec sizeFactorSpec(List<String> geneNames) throws IOException {
        String locfunc = System.getProperty("deseq2.locfunc");
        SizeFactorEstimator.LocFunc parsed = locfunc == null ? null : SizeFactorEstimator.LocFunc.parse(locfunc);
        double[] geoMeans = null;
        String geoFile = System.getProperty("deseq2.geoMeans");
        if (geoFile != null) {
            List<String> lines = optionLines(geoFile);
            if (lines.size() != geneNames.size()) {
                throw new IllegalArgumentException("geoMeans must have one entry per gene: " + lines.size()
                        + " entries for " + geneNames.size() + " genes");
            }
            geoMeans = new double[lines.size()];
            for (int i = 0; i < geoMeans.length; i++) geoMeans[i] = parseRDouble(lines.get(i), "geoMeans");
        }
        int[] controlGenes = null;
        String controlFile = System.getProperty("deseq2.controlGenes");
        if (controlFile != null) {
            Map<String, Integer> indexOf = new HashMap<>();
            for (int i = 0; i < geneNames.size(); i++) indexOf.putIfAbsent(geneNames.get(i), i);
            List<String> lines = optionLines(controlFile);
            controlGenes = new int[lines.size()];
            for (int i = 0; i < controlGenes.length; i++) {
                Integer index = indexOf.get(lines.get(i));
                if (index == null) {
                    throw new IllegalArgumentException("controlGenes names an unknown gene: " + lines.get(i));
                }
                controlGenes[i] = index;
            }
        }
        return new SizeFactorEstimator.SizeFactorSpec(parsed, geoMeans, controlGenes);
    }

    /** The non-empty, trimmed lines of an option file. */
    private static List<String> optionLines(String file) throws IOException {
        List<String> lines = new ArrayList<>();
        for (String line : java.nio.file.Files.readAllLines(new File(file).toPath(),
                java.nio.charset.StandardCharsets.UTF_8)) {
            if (!line.trim().isEmpty()) lines.add(line.trim());
        }
        if (lines.isEmpty()) throw new IllegalArgumentException("Option file names no entry: " + file);
        return lines;
    }

    /** A number as R prints it (NA, Inf and -Inf included). */
    private static double parseRDouble(String token, String option) {
        switch (token) {
            case "NA": return org.deseq2.math.RDpq.NA_REAL;
            case "Inf": return Double.POSITIVE_INFINITY;
            case "-Inf": return Double.NEGATIVE_INFINITY;
            default: break;
        }
        double value;
        try {
            value = Double.parseDouble(token);
        } catch (NumberFormatException ex) {
            throw new IllegalArgumentException(option + ": not a number: " + token);
        }
        if (Double.isNaN(value)) throw new IllegalArgumentException(option + ": not a number: " + token);
        return value;
    }

    /** The optional rlog arguments: -Ddeseq2.rlog.intercept=FILE (one value
     *  per gene; -Inf marks the rows that were all zero in the earlier
     *  dataset) and -Ddeseq2.rlog.betaPriorVar=V. */
    private static Double rlogBetaPriorVar() {
        String value = System.getProperty("deseq2.rlog.betaPriorVar");
        return value == null ? null : parseRDouble(value, "deseq2.rlog.betaPriorVar");
    }

    private static double[] rlogIntercept(List<String> geneNames) throws IOException {
        String file = System.getProperty("deseq2.rlog.intercept");
        if (file == null) return null;
        List<String> lines = optionLines(file);
        if (lines.size() != geneNames.size()) {
            throw new IllegalArgumentException("rlog intercept must have one entry per gene: " + lines.size()
                    + " entries for " + geneNames.size() + " genes");
        }
        double[] intercept = new double[lines.size()];
        for (int i = 0; i < intercept.length; i++) intercept[i] = parseRDouble(lines.get(i), "rlog intercept");
        return intercept;
    }

    /**
     * Main entry point.
     *
     * Usage: DESeqAnalysis [counts.csv] [outputDir]
     *   counts.csv  count matrix, 12 samples in litchi layout (default demodata/gene_count_matrix.csv)
     *   outputDir   directory for result files (default demodata; files named Java_&lt;comp&gt;_*.csv,
     *               in a custom dir they are named &lt;comp&gt;_*.csv)
     */
    public static void main(String[] args) throws IOException {
        new DESeqAnalysis().run(args);
    }

    /** The factorial LRT reads none of the pairwise, shrinkage and transform
     *  options; ratio factors and the default Wald test stay allowed when
     *  they are only restated. */
    static void checkFactorialOptions() {
        List<String> foreign = CliOptions.present("deseq2.contrast", "deseq2.shrink", "deseq2.locfunc",
                "deseq2.geoMeans", "deseq2.controlGenes", "deseq2.dump.replacements", "deseq2.norm",
                "deseq2.plots", "deseq2.rlog", "deseq2.rlog.betaPriorVar", "deseq2.rlog.intercept",
                "deseq2.vst", "deseq2.vst.blind", "deseq2.vst.fitType", "deseq2.vst.nsub",
                "deseq2.debug.shrinkdump", "deseq2.debug.blinddump");
        if (!WaldHypothesis.fromProperties().isDefault() || !foreign.isEmpty()
                || !"ratio".equals(System.getProperty("deseq2.sizeFactors", "ratio"))) {
            throw new IllegalArgumentException("The factorial LRT requires ratio factors and no Wald or "
                    + "shrinkage options" + (foreign.isEmpty() ? "" : ": " + String.join(", ", foreign)));
        }
    }

    void run(String[] args) throws IOException {
        CliOptions.check("DESeqAnalysis", "deseq2.csv.profile", "deseq2.contrast", "deseq2.controlGenes",
                "deseq2.dump.replacements", "deseq2.factorial.reference", "deseq2.geoMeans", "deseq2.locfunc",
                "deseq2.lrt.reduced", "deseq2.norm", "deseq2.plots", "deseq2.rlog", "deseq2.rlog.betaPriorVar",
                "deseq2.rlog.intercept", "deseq2.shrink", "deseq2.sizeFactors", "deseq2.vst", "deseq2.vst.blind",
                "deseq2.vst.fitType", "deseq2.vst.nsub", "deseq2.altHypothesis", "deseq2.lfcThreshold",
                "deseq2.useT", "deseq2.useT.df", "deseq2.debug.shrinkdump", "deseq2.debug.blinddump");
        String countFile;
        String outputDir;
        if (args.length > 0) {
            countFile = args[0];
        } else {
            countFile = "demodata/gene_count_matrix.csv";
        }
        if (args.length > 1) {
            outputDir = args[1];
            File dir = new File(outputDir);
            if (!dir.exists() && !dir.mkdirs()) {
                throw new IOException("Cannot create output directory: " + outputDir);
            }
        } else {
            outputDir = null;
        }

        System.out.println("========================================");
        System.out.println("DESeq2 Java Analysis Pipeline");
        System.out.println("========================================");
        System.out.println("Input: " + countFile);

        // Load data
        System.out.println("\nLoading count matrix...");
        Map<String, Object> data = readCountMatrix(countFile);
        List<String> geneNames = (List<String>) data.get("geneNames");
        List<String> sampleNames = (List<String>) data.get("sampleNames");
        int[][] countMatrix = (int[][]) data.get("countMatrix");

        System.out.println("Loaded: " + geneNames.size() + " genes x " + sampleNames.size() + " samples");
        System.out.println("Samples: " + sampleNames);

        // Group definitions. Two modes:
        //  - default: the 12-sample litchi layout (4 groups x 3, hardcoded)
        //  - args[2] = sampleInfo.csv (sample,group) for a single pair, first
        //    group in count-column order is the reference. A sibling annotation
        //    file selects the fixed three-test factorial LRT instead.
        int[] j15, j21, t15, t21;
        if (args.length > 2) {
            String sampleInfoFile = args[2];
            // Factorial LRT mode: a sample_info.csv sibling annotation.csv
            // (sample,stage,genotype) switches to the top-level multi-factor
            // pipeline — ALL samples, two dispersion chains (additive +
            // interaction designs), three LRT tests (genotype/stage/
            // interaction). Mirrors gen_reference_apple_lrt.R.
            File annFile = new File(new File(sampleInfoFile).getParentFile(), "annotation.csv");
            if (annFile.exists()) {
                checkFactorialOptions();
                java.util.function.UnaryOperator<String> prefixF =
                    comp -> outputDir != null ? outputDir + "/" + comp : "demodata/Java_" + comp;
                System.out.println("\nFactorial LRT mode (annotation.csv found): "
                        + annFile.getPath());
                if (Boolean.getBoolean("deseq2.factorial.reference")) {
                    FactorialLRT.runReferenceFiles(annFile.getPath(), geneNames, countMatrix,
                            sampleNames, Objects.requireNonNull(outputDir, "Factorial reference output directory"));
                } else {
                    FactorialLRT.runWithSamples(annFile.getPath(), geneNames, countMatrix,
                            sampleNames, prefixF.apply("factorial"));
                }
                System.out.println("\n========================================");
                System.out.println("Analysis completed!");
                System.out.println("========================================");
                return;
            }
            Map<String, String> groupOf = new LinkedHashMap<>();
            try (BufferedReader br = new BufferedReader(new FileReader(sampleInfoFile))) {
                String line;
                while ((line = br.readLine()) != null) {
                    if (line.trim().isEmpty() || line.startsWith("sample")) {
                        continue;
                    }
                    String[] p = line.split(",");
                    groupOf.put(p[0].trim(), p[1].trim());
                }
            }
            List<Integer> gIdxA = new ArrayList<>();
            List<Integer> gIdxB = new ArrayList<>();
            List<Integer> gIdxC = new ArrayList<>();
            List<Integer> gIdxD = new ArrayList<>();
            Map<String, List<Integer>> byGroup = new LinkedHashMap<>();
            for (int i = 0; i < sampleNames.size(); i++) {
                String g = groupOf.get(sampleNames.get(i).trim());
                if (g == null) {
                    throw new IOException("sample not in sampleInfo: " + sampleNames.get(i));
                }
                byGroup.computeIfAbsent(g, k -> new ArrayList<>()).add(i);
            }
            List<String> groupNames = new ArrayList<>(byGroup.keySet());
            if (groupNames.size() < 2) {
                throw new IOException("need at least 2 groups in " + sampleInfoFile);
            }
            // group1 = first group (control/reference), group2 = second (treated)
            String g1 = groupNames.get(0);
            String g2 = groupNames.get(1);
            int[] ctrl = byGroup.get(g1).stream().mapToInt(Integer::intValue).toArray();
            int[] trt = byGroup.get(g2).stream().mapToInt(Integer::intValue).toArray();
            System.out.println("Groups (sampleInfo): " + groupNames
                    + " -> single comparison " + g2 + "_vs_" + g1);

            java.util.function.UnaryOperator<String> prefixS =
                comp -> outputDir != null ? outputDir + "/" + comp : "demodata/Java_" + comp;
            analyzeComparison(geneNames, countMatrix, sampleNames,
                    trt, ctrl, g2 + "_vs_" + g1, prefixS.apply(g2 + "_vs_" + g1));

            System.out.println("\n========================================");
            System.out.println("Analysis completed!");
            System.out.println("========================================");
            return;
        }
        // Define sample groups
        // Samples: J15J90_1, J15J90_2, J15J90_3, J21J26_1, J21J26_2, J21J26_3,
        //          T15J90_1, T15J90_2, T15J90_3, T21J26_1, T21J26_2, T21J26_3
        j15 = new int[]{0, 1, 2};    // J15J90_1, J15J90_2, J15J90_3
        j21 = new int[]{3, 4, 5};    // J21J26_1, J21J26_2, J21J26_3
        t15 = new int[]{6, 7, 8};    // T15J90_1, T15J90_2, T15J90_3
        t21 = new int[]{9, 10, 11};  // T21J26_1, T21J26_2, T21J26_3

        // Run all 4 comparisons (litchi layout)
        // "X_vs_Y" means log2FC = Y/X (Y = numerator/treatment)

        java.util.function.UnaryOperator<String> prefix =
            comp -> outputDir != null ? outputDir + "/" + comp : "demodata/Java_" + comp;

        // Note: "X_vs_Y" means log2FC = Y/X, so first param is Y (numerator/treatment)
        analyzeComparison(geneNames, countMatrix, sampleNames,
                     j21, j15, "J15_vs_J21", prefix.apply("J15_vs_J21"));

        analyzeComparison(geneNames, countMatrix, sampleNames,
                     t21, t15, "T15_vs_T21", prefix.apply("T15_vs_T21"));

        analyzeComparison(geneNames, countMatrix, sampleNames,
                     t15, j15, "J15_vs_T15", prefix.apply("J15_vs_T15"));

        analyzeComparison(geneNames, countMatrix, sampleNames,
                     t21, j21, "J21_vs_T21", prefix.apply("J21_vs_T21"));

        System.out.println("\n========================================");
        System.out.println("All analyses completed!");
        System.out.println("========================================");
    }
}
