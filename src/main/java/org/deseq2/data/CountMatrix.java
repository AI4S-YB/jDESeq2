package org.deseq2.data;

import java.util.*;

/**
 * Count matrix for RNA-seq or similar count data.
 * Rows represent genes/features, columns represent samples.
 */
public class CountMatrix {
    private final int[][] counts;
    private final List<String> geneNames;
    private final List<String> sampleNames;

    /**
     * Constructs a CountMatrix.
     *
     * @param counts 2D array of counts (genes x samples)
     * @param geneNames list of gene names
     * @param sampleNames list of sample names
     */
    public CountMatrix(int[][] counts, List<String> geneNames, List<String> sampleNames) {
        if (counts.length != geneNames.size()) {
            throw new IllegalArgumentException(
                "Number of rows must match number of gene names");
        }
        if (counts.length > 0 && counts[0].length != sampleNames.size()) {
            throw new IllegalArgumentException(
                "Number of columns must match number of sample names");
        }

        // Validate non-negative counts
        for (int i = 0; i < counts.length; i++) {
            for (int j = 0; j < counts[i].length; j++) {
                if (counts[i][j] < 0) {
                    throw new IllegalArgumentException(
                        "Counts must be non-negative at row " + i + ", col " + j);
                }
            }
        }

        this.counts = deepCopy(counts);
        this.geneNames = new ArrayList<>(geneNames);
        this.sampleNames = new ArrayList<>(sampleNames);
    }

    /**
     * Gets count value at specified position.
     *
     * @param geneIndex gene/row index
     * @param sampleIndex sample/column index
     * @return count value
     */
    public int getCount(int geneIndex, int sampleIndex) {
        return counts[geneIndex][sampleIndex];
    }

    /**
     * Gets counts for a specific gene across all samples.
     *
     * @param geneIndex gene index
     * @return array of counts
     */
    public int[] getGeneCounts(int geneIndex) {
        return counts[geneIndex].clone();
    }

    /**
     * Gets counts for a specific sample across all genes.
     *
     * @param sampleIndex sample index
     * @return array of counts
     */
    public int[] getSampleCounts(int sampleIndex) {
        int[] sampleCounts = new int[counts.length];
        for (int i = 0; i < counts.length; i++) {
            sampleCounts[i] = counts[i][sampleIndex];
        }
        return sampleCounts;
    }

    /**
     * Gets the full count matrix as 2D array.
     *
     * @return copy of count matrix
     */
    public int[][] getCounts() {
        return deepCopy(counts);
    }

    /**
     * Gets number of genes (rows).
     *
     * @return number of genes
     */
    public int getNumGenes() {
        return counts.length;
    }

    /**
     * Gets number of samples (columns).
     *
     * @return number of samples
     */
    public int getNumSamples() {
        return counts.length > 0 ? counts[0].length : 0;
    }

    /**
     * Gets gene names.
     *
     * @return list of gene names
     */
    public List<String> getGeneNames() {
        return new ArrayList<>(geneNames);
    }

    /**
     * Gets sample names.
     *
     * @return list of sample names
     */
    public List<String> getSampleNames() {
        return new ArrayList<>(sampleNames);
    }

    /**
     * Gets index of a gene by name.
     *
     * @param geneName gene name
     * @return gene index, or -1 if not found
     */
    public int getGeneIndex(String geneName) {
        return geneNames.indexOf(geneName);
    }

    /**
     * Gets index of a sample by name.
     *
     * @param sampleName sample name
     * @return sample index, or -1 if not found
     */
    public int getSampleIndex(String sampleName) {
        return sampleNames.indexOf(sampleName);
    }

    /**
     * Converts count matrix to double matrix.
     *
     * @return double matrix
     */
    public double[][] toDoubleMatrix() {
        double[][] result = new double[counts.length][];
        for (int i = 0; i < counts.length; i++) {
            result[i] = new double[counts[i].length];
            for (int j = 0; j < counts[i].length; j++) {
                result[i][j] = (double) counts[i][j];
            }
        }
        return result;
    }

    /**
     * Deep copy of 2D int array.
     */
    private static int[][] deepCopy(int[][] array) {
        int[][] copy = new int[array.length][];
        for (int i = 0; i < array.length; i++) {
            copy[i] = array[i].clone();
        }
        return copy;
    }

    @Override
    public String toString() {
        return String.format("CountMatrix[%d genes x %d samples]",
            getNumGenes(), getNumSamples());
    }
}
