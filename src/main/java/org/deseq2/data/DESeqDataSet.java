package org.deseq2.data;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.analysis.NegativeBinomialGLM;
import java.util.*;

/**
 * Main data container for DESeq2 analysis.
 * Stores count matrix, column metadata, size factors, dispersions,
 * and analysis results.
 */
public class DESeqDataSet {
    private final CountMatrix counts;
    private final ColData colData;
    private final String designFormula;

    // Analysis results
    private double[] sizeFactors;
    private double[] dispersions;
    private double[] dispersionGeneEst;
    private double[] dispersionFit;
    private double[] dispersionMAP;
    private double[] baseMean;  // Mean of normalized counts
    private double[] baseVar;   // Variance of normalized counts
    private RealMatrix coefficients;  // Beta coefficients from GLM
    private RealMatrix standardErrors; // Standard errors of coefficients
    private RealMatrix designMatrix;
    private NegativeBinomialGLM.GLMResult[] finalGLMs;  // Final GLM results

    // R assays(dds)[["normalizationFactors"]]: genes x samples, all > 0, or null.
    private double[][] normalizationFactors;
    // R assays(dds)[["weights"]]: the RAW user weights (genes x samples), all >= 0, or null.
    private double[][] obsWeights;
    // R mcols(dds)$weightsFail (set once, together with the weightsOK attribute).
    private boolean[] weightsFail;
    // R attr(object, "weightsOK"): the once-per-object rank check in getAndCheckWeights.
    private boolean weightsChecked;

    /**
     * Constructs a DESeqDataSet.
     *
     * @param counts count matrix
     * @param colData column metadata
     * @param designFormula design formula (e.g., "~condition")
     */
    public DESeqDataSet(CountMatrix counts, ColData colData, String designFormula) {
        if (counts.getNumSamples() != colData.getNumSamples()) {
            throw new IllegalArgumentException(
                "Number of samples in counts must match colData");
        }

        this.counts = counts;
        this.colData = colData;
        this.designFormula = designFormula;

        // Initialize arrays
        int numGenes = counts.getNumGenes();
        this.sizeFactors = new double[counts.getNumSamples()];
        this.dispersions = new double[numGenes];
        this.dispersionGeneEst = new double[numGenes];
        this.dispersionFit = new double[numGenes];
        this.dispersionMAP = new double[numGenes];
        this.baseMean = new double[numGenes];
        this.baseVar = new double[numGenes];

        // Initialize with NaN
        Arrays.fill(sizeFactors, Double.NaN);
        Arrays.fill(dispersions, Double.NaN);
        Arrays.fill(dispersionGeneEst, Double.NaN);
        Arrays.fill(dispersionFit, Double.NaN);
        Arrays.fill(dispersionMAP, Double.NaN);
        Arrays.fill(baseMean, Double.NaN);
        Arrays.fill(baseVar, Double.NaN);
    }

    // Getters
    public CountMatrix getCounts() {
        return counts;
    }

    public ColData getColData() {
        return colData;
    }

    public String getDesignFormula() {
        return designFormula;
    }

    public double[] getSizeFactors() {
        return sizeFactors.clone();
    }

    public void setSizeFactors(double[] sizeFactors) {
        if (sizeFactors.length != counts.getNumSamples()) {
            throw new IllegalArgumentException(
                "Size factors length must match number of samples");
        }
        this.sizeFactors = sizeFactors.clone();
    }

    /**
     * R {@code getSizeOrNormFactors(object)} for one gene: the row of the
     * normalization-factor matrix when {@code assays(dds)[["normalizationFactors"]]}
     * is present, otherwise the size factors (a {@code matrix(rep(sizeFactors,
     * each=nrow), ncol=ncol)} has the size factors as every row).
     */
    public double[] nfRow(int gene) {
        if (normalizationFactors != null) {
            return normalizationFactors[gene];
        }
        return sizeFactors;
    }

    /** True when a normalization-factor matrix is stored (R: not is.null(nf)). */
    public boolean hasNormalizationFactors() {
        return normalizationFactors != null;
    }

    /** The stored genes x samples normalization-factor matrix (defensive copy), or null. */
    public double[][] getNormalizationFactors() {
        return normalizationFactors == null ? null : normalizationFactors.clone();
    }

    /**
     * R {@code normalizationFactors(dds) <- mat}: requires no NA, only finite
     * values, and all entries strictly positive.
     */
    public void setNormalizationFactors(double[][] nf) {
        if (nf.length != counts.getNumGenes()) {
            throw new IllegalArgumentException(
                "normalizationFactors rows must match number of genes");
        }
        for (double[] row : nf) {
            if (row.length != counts.getNumSamples()) {
                throw new IllegalArgumentException(
                    "normalizationFactors columns must match number of samples");
            }
            for (double v : row) {
                if (Double.isNaN(v) || !Double.isFinite(v)) {
                    throw new IllegalArgumentException(
                        "normalizationFactors cannot contain NA or non-finite values");
                }
                if (v <= 0) {
                    throw new IllegalArgumentException(
                        "normalizationFactors must be strictly positive");
                }
            }
        }
        // deep copy so later caller mutation cannot affect the data set
        double[][] copy = new double[nf.length][];
        for (int i = 0; i < nf.length; i++) {
            copy[i] = nf[i].clone();
        }
        this.normalizationFactors = copy;
    }

    /** True when a weights assay is stored (R: "weights" %in% assayNames(object)). */
    public boolean hasObservationWeights() {
        return obsWeights != null;
    }

    /** The stored RAW user weights (genes x samples; NOT max-normalized), or null. */
    public double[][] getObservationWeights() {
        return obsWeights == null ? null : obsWeights.clone();
    }

    /**
     * R {@code assays(dds)[["weights"]] <- w}: requires nonnegative entries
     * (the {@code stopifnot(all(weights >= 0))} of getAndCheckWeights).
     */
    public void setObservationWeights(double[][] w) {
        if (w.length != counts.getNumGenes()) {
            throw new IllegalArgumentException(
                "weights rows must match number of genes");
        }
        for (double[] row : w) {
            if (row.length != counts.getNumSamples()) {
                throw new IllegalArgumentException(
                    "weights columns must match number of samples");
            }
            for (double v : row) {
                if (Double.isNaN(v) || v < 0) {
                    throw new IllegalArgumentException(
                        "weights must be nonnegative (R: stopifnot(all(weights >= 0)))");
                }
            }
        }
        double[][] copy = new double[w.length][];
        for (int i = 0; i < w.length; i++) {
            copy[i] = w[i].clone();
        }
        this.obsWeights = copy;
    }

    /** R mcols(dds)$weightsFail, or null when no weights / not yet checked. */
    public boolean[] getWeightsFail() {
        return weightsFail == null ? null : weightsFail.clone();
    }

    public void setWeightsFail(boolean[] weightsFail) {
        if (weightsFail.length != counts.getNumGenes()) {
            throw new IllegalArgumentException(
                "weightsFail length must match number of genes");
        }
        this.weightsFail = weightsFail.clone();
    }

    /** R attr(object, "weightsOK"): has the once-only rank check already run? */
    public boolean isWeightsChecked() {
        return weightsChecked;
    }

    public void markWeightsChecked() {
        this.weightsChecked = true;
    }

    public double[] getDispersions() {
        return dispersions.clone();
    }

    public void setDispersions(double[] dispersions) {
        if (dispersions.length != counts.getNumGenes()) {
            throw new IllegalArgumentException(
                "Dispersions length must match number of genes");
        }
        this.dispersions = dispersions.clone();
    }

    public double[] getDispersionGeneEst() {
        return dispersionGeneEst.clone();
    }

    public void setDispersionGeneEst(double[] dispersionGeneEst) {
        if (dispersionGeneEst.length != counts.getNumGenes()) {
            throw new IllegalArgumentException(
                "Dispersion gene estimates length must match number of genes");
        }
        this.dispersionGeneEst = dispersionGeneEst.clone();
    }

    public double[] getDispersionFit() {
        return dispersionFit.clone();
    }

    public void setDispersionFit(double[] dispersionFit) {
        if (dispersionFit.length != counts.getNumGenes()) {
            throw new IllegalArgumentException(
                "Dispersion fit length must match number of genes");
        }
        this.dispersionFit = dispersionFit.clone();
    }

    public double[] getDispersionMAP() {
        return dispersionMAP.clone();
    }

    public void setDispersionMAP(double[] dispersionMAP) {
        if (dispersionMAP.length != counts.getNumGenes()) {
            throw new IllegalArgumentException(
                "Dispersion MAP length must match number of genes");
        }
        this.dispersionMAP = dispersionMAP.clone();
    }

    public RealMatrix getCoefficients() {
        return coefficients;
    }

    public void setCoefficients(RealMatrix coefficients) {
        this.coefficients = coefficients;
    }

    public RealMatrix getStandardErrors() {
        return standardErrors;
    }

    public void setStandardErrors(RealMatrix standardErrors) {
        this.standardErrors = standardErrors;
    }

    public RealMatrix getDesignMatrix() {
        return designMatrix;
    }

    public void setDesignMatrix(RealMatrix designMatrix) {
        this.designMatrix = designMatrix;
    }

    public double getBaseMean(int geneIndex) {
        return baseMean[geneIndex];
    }

    public double[] getBaseMeans() {
        return baseMean.clone();
    }

    public void setBaseMeans(double[] baseMean) {
        if (baseMean.length != counts.getNumGenes()) {
            throw new IllegalArgumentException(
                "baseMean length must match number of genes");
        }
        this.baseMean = baseMean.clone();
    }

    public double getBaseVar(int geneIndex) {
        return baseVar[geneIndex];
    }

    public double[] getBaseVars() {
        return baseVar.clone();
    }

    public void setBaseVars(double[] baseVar) {
        if (baseVar.length != counts.getNumGenes()) {
            throw new IllegalArgumentException(
                "baseVar length must match number of genes");
        }
        this.baseVar = baseVar.clone();
    }

    public int getNumGenes() {
        return counts.getNumGenes();
    }

    public int getNumSamples() {
        return counts.getNumSamples();
    }

    /**
     * Gets normalized counts for a gene: {@code counts(nfRow, normalized=TRUE)}.
     * Divides by the normalization-factor row when the matrix is stored,
     * else by the size factors — identical behaviour when no matrix is present.
     *
     * @param geneIndex gene index
     * @return normalized counts
     */
    public double[] getNormalizedCounts(int geneIndex) {
        int[] rawCounts = counts.getGeneCounts(geneIndex);
        double[] row = nfRow(geneIndex);
        double[] normalized = new double[rawCounts.length];

        for (int i = 0; i < rawCounts.length; i++) {
            if (!Double.isNaN(row[i]) && row[i] > 0) {
                normalized[i] = rawCounts[i] / row[i];
            } else {
                normalized[i] = Double.NaN;
            }
        }

        return normalized;
    }

    public NegativeBinomialGLM.GLMResult[] getFinalGLMs() {
        return finalGLMs;
    }

    public void setFinalGLMs(NegativeBinomialGLM.GLMResult[] finalGLMs) {
        this.finalGLMs = finalGLMs;
    }

    @Override
    public String toString() {
        return String.format("DESeqDataSet[%d genes x %d samples, design: %s]",
            getNumGenes(), getNumSamples(), designFormula);
    }
}
