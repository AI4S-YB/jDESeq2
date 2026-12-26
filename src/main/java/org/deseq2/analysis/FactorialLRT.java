package org.deseq2.analysis;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.data.ColData;
import org.deseq2.data.CountMatrix;
import org.deseq2.data.DESeqDataSet;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Factorial LRT on the full multi-factor sample set (DESeq(test="LRT",
 * reduced=...) semantics, top-level mode — mirrors gen_reference_apple_lrt.R):
 *
 *   T1 genotype:    full ~stage+genotype                 vs reduced ~stage      (df = nGenoD)
 *   T2 stage:       full ~stage+genotype                 vs reduced ~genotype   (df = nStageD)
 *   T3 interaction: full ~stage+genotype+stage:genotype  vs reduced ~stage+genotype
 *                                                                            (df = nStageD*nGenoD)
 *
 * R runs T1/T2 on one dispersion chain (additive design) and T3 on a second
 * chain (interaction design re-estimates dispersions), each with the FINAL
 * MAP dispersions feeding nbinomLRT. The stat is the full dnbinom
 * log-likelihood difference (nbinomLogLike), not the fitBeta deviance.
 *
 * The reference trims all annotation columns before factor(), so numeric-looking
 * stage names are character levels (107, 128, 145, 85), not sorted integers.
 */
public final class FactorialLRT {

    public static void runWithSamples(String annotationCsv,
                                      java.util.List<String> geneNames,
                                      int[][] counts,
                                      java.util.List<String> sampleNames,
                                      String outputPrefix) throws java.io.IOException {
        run(annotationCsv, geneNames, counts, sampleNames, outputPrefix + "_lrt_", outputPrefix);
    }

    /** Only the R driver's three named results; no diagnostic CSVs in the output directory. */
    public static void runReferenceFiles(String annotationCsv, List<String> geneNames, int[][] counts,
                                          List<String> sampleNames, String directory) throws java.io.IOException {
        run(annotationCsv, geneNames, counts, sampleNames, java.nio.file.Path.of(directory, "lrt_").toString(), null);
    }

    private static void run(String annotationCsv, List<String> geneNames, int[][] counts,
                            List<String> sampleNames, String resultPrefix, String diagnosticPrefix)
            throws java.io.IOException {
        int numGenes = counts.length;

        // annotation.csv: sample,stage,genotype (trimws — CRLF-safe)
        java.io.BufferedReader annR = new java.io.BufferedReader(
                new java.io.FileReader(annotationCsv));
        String header = annR.readLine();
        if (header != null) {
            header = header.trim();
        }
        if (header == null || !header.startsWith("sample")) {
            throw new IllegalStateException("annotation.csv must start with a header row: sample,stage,genotype");
        }
        java.util.Map<String, String[]> annMap = new java.util.LinkedHashMap<>();
        String al;
        while ((al = annR.readLine()) != null) {
            String line = al.trim();
            if (line.isEmpty()) {
                continue;
            }
            String[] ap = line.split(",");
            annMap.put(ap[0].trim(), new String[]{ap[1].trim(), ap[2].trim()});
        }
        annR.close();

        // R: counts <- counts[, ann$sample] — samples in annotation.csv order
        List<String> ordNames = new ArrayList<>();
        List<Integer> ordIdx = new ArrayList<>();
        String[][] ann = new String[annMap.size()][2];
        int nS = 0;
        for (java.util.Map.Entry<String, String[]> e : annMap.entrySet()) {
            int idx = sampleNames.indexOf(e.getKey());
            if (idx < 0) {
                throw new IllegalStateException("annotation sample not in counts: " + e.getKey());
            }
            ordNames.add(e.getKey());
            ordIdx.add(idx);
            ann[nS++] = e.getValue();
        }
        int numSamples = nS;
        int[][] ordCounts = new int[numGenes][];
        for (int i = 0; i < numGenes; i++) {
            ordCounts[i] = new int[numSamples];
            for (int s = 0; s < numSamples; s++) {
                ordCounts[i][s] = counts[i][ordIdx.get(s)];
            }
        }

        // The R reference applies trimws to every annotation column before
        // factor(), so numeric-looking stages are character levels too.
        // Preserve that treatment-coding reference level (107 before 85).
        java.util.TreeSet<String> stageSet = new java.util.TreeSet<>();
        java.util.TreeSet<String> genoSet = new java.util.TreeSet<>();
        for (int s = 0; s < numSamples; s++) {
            stageSet.add(ann[s][0]);
            genoSet.add(ann[s][1]);
        }
        String[] stageLv = sortedLevels(stageSet);
        String[] genoLv = sortedLevels(genoSet);
        int nStageD = stageLv.length - 1;
        int nGenoD = genoLv.length - 1;
        int pAdd = 1 + nStageD + nGenoD;
        int pInt = pAdd + nStageD * nGenoD;
        System.out.println("  Factorial levels: stage=" + Arrays.toString(stageLv)
                + " genotype=" + Arrays.toString(genoLv));

        // Additive (~stage+genotype) and interaction (~stage*genotype) designs,
        // treatment coding, reference = first level
        RealMatrix addDesign = new Array2DRowRealMatrix(numSamples, pAdd);
        RealMatrix intDesign = new Array2DRowRealMatrix(numSamples, pInt);
        for (int s = 0; s < numSamples; s++) {
            addDesign.setEntry(s, 0, 1.0);
            intDesign.setEntry(s, 0, 1.0);
            for (int li = 1; li < stageLv.length; li++) {
                double v = ann[s][0].equals(stageLv[li]) ? 1 : 0;
                addDesign.setEntry(s, li, v);
                intDesign.setEntry(s, li, v);
            }
            for (int li = 1; li < genoLv.length; li++) {
                double v = ann[s][1].equals(genoLv[li]) ? 1 : 0;
                int col = nStageD + li;
                addDesign.setEntry(s, col, v);
                intDesign.setEntry(s, col, v);
            }
            int k = pAdd;
            for (int st = 0; st < nStageD; st++) {
                for (int gt = 0; gt < nGenoD; gt++) {
                    intDesign.setEntry(s, k,
                            addDesign.getEntry(s, 1 + st) * addDesign.getEntry(s, 1 + nStageD + gt));
                    k++;
                }
            }
        }

        // ---- dispersion chain, shared by both designs ----
        // (runComparison main-chain semantics: median-of-ratios size factors,
        //  moments-only initial alphas, gene-est -> MLE GLM refit -> curve fit
        //  -> MAP)
        CountMatrix cm = new CountMatrix(ordCounts, geneNames, ordNames);
        ColData colData = new ColData(ordNames);
        List<String> stageVals = new ArrayList<>();
        List<String> genoVals = new ArrayList<>();
        for (int s = 0; s < numSamples; s++) {
            stageVals.add(ann[s][0]);
            genoVals.add(ann[s][1]);
        }
        colData.addFactor("stage", stageVals);
        colData.addFactor("genotype", genoVals);
        DESeqDataSet dds = new DESeqDataSet(cm, colData, "~stage+genotype");
        SizeFactorEstimator.estimateSizeFactors(dds);
        double[] sizeFactors = dds.getSizeFactors();

        System.out.print("  Size factors: ");
        for (double sf : sizeFactors) {
            System.out.printf("%.4f ", sf);
        }
        System.out.println();

        System.out.println("  Chain additive (~stage+genotype)...");
        DispersionMAP.MAPResult mapAdd = dispersionChain(dds, ordCounts, addDesign,
                sizeFactors, geneNames);
        // The interaction chain overwrites gene-est on the shared dds.
        if (diagnosticPrefix != null) {
            dumpChainDiagnostics(diagnosticPrefix + "_disp_add.csv", geneNames, dds.getDispersionGeneEst(), mapAdd);
        }
        System.out.println("  Chain interaction (~stage*genotype)...");
        DispersionMAP.MAPResult mapInt = dispersionChain(dds, ordCounts, intDesign,
                sizeFactors, geneNames);
        if (diagnosticPrefix != null) {
            dumpChainDiagnostics(diagnosticPrefix + "_disp_int.csv", geneNames, dds.getDispersionGeneEst(), mapInt);
        }

        // ---- three LRT tests (nbinomLRT: full dnbinom log-lik difference at
        //      the FINAL MAP dispersions) ----
        // T1 reduced ~stage: drop the genotype column (index 1+nStageD)
        Integer[] genoCols = new Integer[nGenoD];
        for (int li = 0; li < nGenoD; li++) {
            genoCols[li] = 1 + nStageD + li;
        }
        RealMatrix redGeno = dropCol(addDesign, genoCols);
        // T2 reduced ~genotype: drop all stage dummies (columns 1..nStageD)
        Integer[] stageCols = new Integer[nStageD];
        for (int li = 0; li < nStageD; li++) {
            stageCols[li] = 1 + li;
        }
        RealMatrix redStage = dropCol(addDesign, stageCols);
        // T3 reduced = the additive design
        RealMatrix redInt = addDesign;

        int[][] colIdx = new int[3][];
        RealMatrix[] fullD = {addDesign, addDesign, intDesign};
        RealMatrix[] redD = {redGeno, redStage, redInt};
        int[] testDfs = {nGenoD, nStageD, nStageD * nGenoD};
        // R gen_reference_apple_lrt.R: each LRT test creates its OWN
        // DESeqDataSet and runs its own DESeq() — dds1/dds2 both use
        // ~stage+genotype (the 5-col additive design) for the dispersion
        // chain, dds3 uses ~stage+genotype+stage:genotype (8 cols). The
        // alphas therefore match this per-test design split.
        DispersionMAP.MAPResult[] alphas = {mapAdd, mapAdd, mapInt};
        String[] testNames = {"genotype", "stage", "interaction"};

        for (int ti = 0; ti < 3; ti++) {
            double[] ridgeF = new double[fullD[ti].getColumnDimension()];
            Arrays.fill(ridgeF, 1e-6);
            double[] ridgeR = new double[redD[ti].getColumnDimension()];
            Arrays.fill(ridgeR, 1e-6);
            List<String[]> outputRows = new ArrayList<>();
            int nWrote = 0;
            for (int i = 0; i < numGenes; i++) {
                double alpha = alphas[ti].dispersion[i];
                // nbinomLRT stores NA for genes without a usable dispersion
                double stat = org.deseq2.math.RDpq.NA_REAL;
                double p = org.deseq2.math.RDpq.NA_REAL;
                if (Double.isFinite(alpha) && alpha > 0) {
                    // R fitNbinomGLMs: full-rank designs start IRLS from the
                    // OLS solution of log(norm + 0.1) (fitNbinomGLMs.R:101-107);
                    // the from-counts init is only for rank-deficient designs.
                    double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(
                            ordCounts[i], sizeFactors, fullD[ti]);
                    NegativeBinomialGLM.GLMResult fFull = NegativeBinomialGLM.fitGLM(
                            ordCounts[i], fullD[ti], sizeFactors, alpha, betaInit, ridgeF);
                    if (System.getProperty("deseq2.debug.gene") != null
                            && geneNames.get(i).equals(System.getProperty("deseq2.debug.gene"))) {
                        StringBuilder bs = new StringBuilder("BETA ti=" + ti + " alpha=" + alpha + " beta=");
                        for (double b : fFull.beta) {
                            bs.append(String.format("%.10g,", b));
                        }
                        bs.append(" mu=");
                        for (double m : fFull.mu) {
                            bs.append(String.format("%.8g,", m));
                        }
                        System.err.println(bs);
                    }
                    LRTTest.LRTResult lr = LRTTest.performLRT(
                            fFull, ordCounts[i], sizeFactors, alpha, redD[ti], ridgeR, testDfs[ti]);
                    stat = lr.stat;
                    p = lr.pvalue;
                }
                outputRows.add(RCompatWriter.fmtRow(geneNames.get(i), stat, p));
                nWrote++;
            }
            RCompatWriter.writeCsv(resultPrefix + testNames[ti] + ".csv",
                    "gene,lrStat,pvalue", outputRows, true);
            System.out.println("  Factorial LRT " + testNames[ti] + ": wrote "
                    + nWrote + " genes (df=" + testDfs[ti] + ")");
        }
    }

    /**
     * Full dispersion chain on an explicit design matrix (moments-only
     * initial alphas — the documented deliberate divergence from R's
     * pmin(roughDisp, momentsDisp), corpus-validated — gene-est, MLE GLM
     * refit, trend fit, MAP). Returns the MAP result.
     */
    private static DispersionMAP.MAPResult dispersionChain(DESeqDataSet dds,
                                                           int[][] counts,
                                                           RealMatrix design,
                                                           double[] sizeFactors,
                                                           java.util.List<String> geneNames) {
        int numGenes = counts.length;
        int numSamples = sizeFactors.length;
        double minDisp = 1e-8;
        // R core.R DESeq(): maxDisp <- max(10, ncol(object)) — sample count.
        double maxDisp = Math.max(10.0, numSamples);

        double[] baseMean = new double[numGenes];
        double[] baseVar = new double[numGenes];
        for (int i = 0; i < numGenes; i++) {
            double[] normalized = new double[numSamples];
            for (int s = 0; s < numSamples; s++) {
                normalized[s] = counts[i][s] / sizeFactors[s];
            }
            baseMean[i] = org.deseq2.math.X87Sum.rRowMean(normalized);
            baseVar[i] = org.deseq2.math.X87Sum.rRowVars(normalized);
        }
        dds.setBaseMeans(baseMean);
        dds.setBaseVars(baseVar);
        dds.setDesignMatrix(design);

        // R uses pmin(roughDisp, momentsDisp) and feeds alpha_hat INTO the
        // gene-est GLM fit (fitNbinomGLMs(alpha_hat=...)) — so unlike the
        // linearMu path (alpha-independent OLS mu, where the moments-only
        // divergence was corpus-validated), the GLM path mu depends on
        // alphaInit and the full initializer is required.
        double[] initialAlphas = DispersionInitializer.getInitialAlpha(
                dds, design, minDisp, maxDisp);
        String dbgGene = System.getProperty("deseq2.debug.gene");
        if (dbgGene != null) {
            int gi = geneNames.indexOf(dbgGene);
            System.err.printf("DBG %s: alphaInit=%s baseMean=%s%n",
                    dbgGene, gi >= 0 ? initialAlphas[gi] : "NA",
                    gi >= 0 ? baseMean[gi] : "NA");
        }

        int p = design.getColumnDimension();
        NegativeBinomialGLM.GLMResult[] initialGLMs = new NegativeBinomialGLM.GLMResult[numGenes];
        for (int i = 0; i < numGenes; i++) {
            // R fitNbinomGLMs full-rank init: OLS of log(norm + 0.1)
            double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(
                    counts[i], sizeFactors, design);
            double[] lambda = new double[p];
            java.util.Arrays.fill(lambda, 1e-6);
            initialGLMs[i] = NegativeBinomialGLM.fitGLM(counts[i], design, sizeFactors,
                    initialAlphas[i], betaInit, lambda);
        }

        DispersionEstimator.estimateDispersionsGeneEstWithGLM(dds, initialGLMs);
        double[] dispGeneEst = dds.getDispersionGeneEst();

        double[][] mapMu = DispersionEstimator.mapInputMu(dds, design, initialGLMs);

        return DispersionMAP.estimateDispersionsComplete(
                dds, design, mapMu, baseMean, dispGeneEst, "parametric", minDisp);
    }

    /** Chain diagnostics dump: gene,dispGeneEst,dispFit,dispMAP. */
    private static void dumpChainDiagnostics(String path, java.util.List<String> geneNames,
                                             double[] dispGeneEst,
                                             DispersionMAP.MAPResult map) throws java.io.IOException {
        try (java.io.PrintWriter pw = new java.io.PrintWriter(new java.io.FileWriter(path))) {
            pw.println("gene,dispGeneEst,dispFit,dispMAP");
            for (int i = 0; i < geneNames.size(); i++) {
                pw.printf("%s,%.17g,%.17g,%.17g%n", geneNames.get(i),
                        dispGeneEst[i], map.dispFit[i], map.dispMAP[i]);
            }
        }
    }

    /** Character factor levels after trimws, matching the reference annotation reader. */
    static String[] sortedLevels(java.util.TreeSet<String> lexLevels) {
        return lexLevels.toArray(new String[0]);
    }

    static RealMatrix dropCol(RealMatrix m, Integer... colsToDrop) {
        java.util.Set<Integer> drop = new java.util.HashSet<>();
        for (int c : colsToDrop) {
            drop.add(c);
        }
        int keep = m.getColumnDimension() - drop.size();
        double[][] data = new double[m.getRowDimension()][keep];
        int k = 0;
        for (int j = 0; j < m.getColumnDimension(); j++) {
            if (drop.contains(j)) {
                continue;
            }
            for (int i = 0; i < m.getRowDimension(); i++) {
                data[i][k] = m.getEntry(i, j);
            }
            k++;
        }
        return new Array2DRowRealMatrix(data);
    }
}
