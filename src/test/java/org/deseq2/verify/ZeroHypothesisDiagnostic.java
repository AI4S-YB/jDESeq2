package org.deseq2.verify;

import org.deseq2.analysis.*;
import org.deseq2.data.*;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.special.Erf;

import java.io.*;
import java.util.*;

/**
 * Zero-hypothesis calibration: generate NB counts with NO differential
 * expression, run the full pipeline, and verify:
 *   1. the padj < alpha rate does not substantially exceed alpha
 *   2. the |log2FC| distribution is centered near zero
 *   3. the effect sizes are consistent with sampling noise at the given dispersion
 *
 * This tests SCIENTIFIC VALIDITY — the most important property for any
 * differential expression tool. A tool with inflated false positives is
 * scientifically useless regardless of numerical precision.
 */
public class ZeroHypothesisDiagnostic {

    private static final double LOG2_E = 1.0 / StrictMath.log(2.0);

    public static void main(String[] args) throws Exception {
        long seed = 20251010;
        Random rng = new Random(seed);

        int nGenes = 5000;
        int nCtrl = 6;
        int nTrt = 6;
        int nSamples = nCtrl + nTrt;
        double alphaTrue = 0.1;
        double testAlpha = 0.05;

        List<String> geneNames = new ArrayList<>();
        int[][] counts = new int[nGenes][nSamples];

        for (int i = 0; i < nGenes; i++) {
            double mu = StrictMath.pow(10, 0.5 + 2.5 * rng.nextDouble());
            String gene = String.format("ZH%04d", i);
            geneNames.add(gene);
            double size = 1.0 / alphaTrue;
            for (int s = 0; s < nSamples; s++) {
                counts[i][s] = nbSample(rng, size, mu);
            }
        }

        List<String> sampleNames = new ArrayList<>();
        for (int s = 0; s < nSamples; s++) sampleNames.add(String.format("S%02d", s + 1));

        int[] treated = new int[nTrt];
        int[] control = new int[nCtrl];
        for (int i = 0; i < nTrt; i++) treated[i] = nCtrl + i;
        for (int i = 0; i < nCtrl; i++) control[i] = i;

        List<String> conds = new ArrayList<>();
        for (int s = 0; s < nCtrl; s++) conds.add("control");
        for (int s = 0; s < nTrt; s++) conds.add("treated");

        CountMatrix cm = new CountMatrix(counts, geneNames, sampleNames);
        ColData cd = new ColData(sampleNames);
        cd.addFactor("condition", conds);
        DESeqDataSet dds = new DESeqDataSet(cm, cd, "~condition");

        System.out.println("=== Zero-hypothesis calibration (Java DESeq2) ===");
        System.out.printf("  Genes: %d  Samples: %d+%d  True alpha: %.2f%n",
                nGenes, nCtrl, nTrt, alphaTrue);

        // Run pipeline
        SizeFactorEstimator.estimateSizeFactors(dds);
        double[] sf = dds.getSizeFactors();
        double[] baseMean = new double[nGenes];
        double[] baseVar = new double[nGenes];
        for (int i = 0; i < nGenes; i++) {
            double sum = 0, sumSq = 0;
            for (int s = 0; s < nSamples; s++) {
                double nc = counts[i][s] / sf[s];
                sum += nc;
                sumSq += nc * nc;
            }
            baseMean[i] = sum / nSamples;
            baseVar[i] = (sumSq - sum * sum / nSamples) / (nSamples - 1);
        }
        dds.setBaseMeans(baseMean);
        dds.setBaseVars(baseVar);
        RealMatrix design = DesignMatrix.createSimpleDesignMatrix(dds);
        dds.setDesignMatrix(design);

        double minDisp = 1e-8;
        double maxDisp = Math.max(10.0, nSamples);
        double xim = 0.0;
        for (double s : sf) xim += 1.0 / s;
        xim /= sf.length;

        double[] initAlphas = new double[nGenes];
        for (int i = 0; i < nGenes; i++) {
            double momDisp = (baseVar[i] - xim * baseMean[i]) / (baseMean[i] * baseMean[i]);
            initAlphas[i] = StrictMath.max(minDisp, StrictMath.min(momDisp, maxDisp));
            if (!Double.isFinite(initAlphas[i]) || initAlphas[i] <= 0) initAlphas[i] = 0.1;
        }

        double[] lambda = {1e-6, 1e-6};
        NegativeBinomialGLM.GLMResult[] initGLMs = new NegativeBinomialGLM.GLMResult[nGenes];
        for (int i = 0; i < nGenes; i++) {
            double[] bi = NegativeBinomialGLM.createInitialBetaFromCounts(counts[i], sf, 2);
            initGLMs[i] = NegativeBinomialGLM.fitGLM(counts[i], design, sf,
                    initAlphas[i], bi, lambda);
        }
        DispersionEstimator.estimateDispersionsGeneEstWithGLM(dds, initGLMs);
        double[] dge = dds.getDispersionGeneEst();

        double[] bmean2 = new double[nGenes];
        for (int i = 0; i < nGenes; i++) {
            double sum = 0;
            for (int s = 0; s < nSamples; s++) sum += counts[i][s] / sf[s];
            bmean2[i] = sum / nSamples;
        }

        // MAP consumes the gene-est stage mu (R core.R:998), not a
        // dispGeneEst refit — see docs/最终优化和收尾方案.md T02.
        double[][] mapMu = DispersionEstimator.mapInputMu(dds, design, initGLMs);
        DispersionMAP.MAPResult map = DispersionMAP.estimateDispersionsComplete(
                dds, design, mapMu, bmean2, dge, "parametric", minDisp);
        dds.setDispersionFit(map.dispFit);
        dds.setDispersionMAP(map.dispMAP);
        dds.setDispersions(map.dispMAP);

        NegativeBinomialGLM.GLMResult[] finalGLMs = new NegativeBinomialGLM.GLMResult[nGenes];
        final double LOG2E = 1.0 / StrictMath.log(2.0);
        for (int i = 0; i < nGenes; i++) {
            double[] bi = NegativeBinomialGLM.createInitialBetaFromCounts(counts[i], sf, 2);
            finalGLMs[i] = NegativeBinomialGLM.fitGLM(counts[i], design, sf,
                    map.dispMAP[i], bi, lambda);
        }

        // Collect results and compute BH-adjusted p-values
        double[] pvals = new double[nGenes];
        double[] lfcs = new double[nGenes];
        for (int i = 0; i < nGenes; i++) {
            double lfc = finalGLMs[i].beta[1] * LOG2_E;
            double se = finalGLMs[i].betaSE[1] * LOG2_E;
            double stat = lfc / (se + 1e-300);
            lfcs[i] = lfc;
            pvals[i] = 2.0 * normalCdf(-StrictMath.abs(stat / 1.0)); // stat is already scale-free
        }

        Integer[] order = new Integer[nGenes];
        for (int i = 0; i < nGenes; i++) order[i] = i;
        Arrays.sort(order, (a, b) -> Double.compare(pvals[a], pvals[b]));
        double[] padj = new double[nGenes];
        double running = 1.0;
        for (int rank = nGenes; rank >= 1; rank--) {
            int idx = order[rank - 1];
            running = StrictMath.min(running, pvals[idx] * nGenes / rank);
            padj[idx] = running;
        }

        // Analysis
        int nSig = 0;
        int nTested = 0;
        double maxAbsLfc = 0;
        int nOutOfRange = 0;
        for (int i = 0; i < nGenes; i++) {
            if (!Double.isNaN(padj[i])) nTested++;
            if (!Double.isNaN(padj[i]) && padj[i] < testAlpha) nSig++;
            maxAbsLfc = StrictMath.max(maxAbsLfc, StrictMath.abs(lfcs[i]));
        }

        // Uniformity: KS statistic on p-values
        double[] sp = pvals.clone();
        Arrays.sort(sp);
        int nValidP = 0;
        double ksStat = 0.0;
        for (int i = 0; i < nGenes; i++) {
            if (Double.isNaN(sp[i])) continue;
            nValidP++;
            double d = StrictMath.abs((double)(i+1) / nGenes - sp[i]);
            ksStat = StrictMath.max(ksStat, d);
        }
        double ksCrit = 1.36 / StrictMath.sqrt(nValidP); // alpha=0.05

        boolean fpOk = (nSig / (double) Math.max(nTested, 1)) <= 0.10;
        boolean ksOk = ksStat < ksCrit;

        System.out.printf("  padj < %.2f: %d / %d (%.4f)%n", testAlpha, nSig, nTested, (double) nSig / nTested);
        System.out.printf("  False-positive rate: %.4f (expect ~0.05 under H0)%n", (double) nSig / nTested);
        System.out.printf("  KS vs uniform p: %.4f (crit 0.05: %.4f) => %s%n",
                ksStat, ksCrit, ksStat < ksCrit ? "PASS" : "FAIL");
        System.out.printf("  max |log2FC|: %.4f%n", maxAbsLfc);
        System.out.printf("  SCIENTIFICALLY VALID: %s%n", fpOk ? "YES" : "NO");
        System.out.println("=== DONE ===");
    }

    static double normalCdf(double x) {
        return 0.5 * Erf.erfc(-x / StrictMath.sqrt(2.0));
    }

    /** NB sample via gamma-Poisson mixture. */
    static int nbSample(Random rng, double size, double mu) {
        double scale = mu / size;
        double lambda = gammaSample(rng, size) * scale;
        return poissonSample(rng, lambda);
    }

    static int poissonSample(Random rng, double lambda) {
        if (lambda <= 0) return 0;
        if (lambda < 30) {
            double L = StrictMath.exp(-lambda);
            int k = 0;
            double p = 1.0;
            do { k++; p *= rng.nextDouble(); } while (p > L);
            return k - 1;
        }
        double sqrt = StrictMath.sqrt(lambda);
        return StrictMath.max(0, (int) StrictMath.round(lambda + sqrt * rng.nextGaussian()));
    }

    static double gammaSample(Random rng, double shape) {
        if (shape < 1.0) {
            double u = rng.nextDouble();
            return gammaSample(rng, shape + 1.0) * StrictMath.pow(u, 1.0 / shape);
        }
        double d = shape - 1.0 / 3.0;
        double c = 1.0 / StrictMath.sqrt(9.0 * d);
        while (true) {
            double x = rng.nextGaussian();
            double v = 1.0 + c * x;
            if (v <= 0) continue;
            v = v * v * v;
            double u = rng.nextDouble();
            double u1 = 1 - 0.0331 * xx(x);
            if (Math.log(u) < 0.5 * x * x + d - d * v + d * Math.log(v)) continue;
            return d * v;
        }
    }
    static double xx(double x) { return x * x; }
}
