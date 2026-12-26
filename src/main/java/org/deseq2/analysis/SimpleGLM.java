package org.deseq2.analysis;

import org.deseq2.data.DESeqDataSet;
import java.util.*;

/**
 * Simple GLM mean estimation for dispersion fitting.
 * Uses group means as initial estimates.
 */
public class SimpleGLM {

    /**
     * Estimates means using group averages based on design.
     * For design ~condition with two levels, computes mean for each group.
     * Returns mu in original count scale (normalized mean * size factor).
     *
     * @param dds DESeqDataSet
     * @return matrix of mean estimates (genes x samples) in count scale
     */
    public static double[][] estimateMeansGrouped(DESeqDataSet dds) {
        int numGenes = dds.getNumGenes();
        int numSamples = dds.getNumSamples();

        // Get condition factor
        List<String> conditions = dds.getColData().getFactor("condition");
        if (conditions == null) {
            throw new IllegalArgumentException("Design must include 'condition' factor");
        }

        // Get size factors
        double[] sizeFactors = dds.getSizeFactors();

        // Identify unique groups
        Set<String> uniqueConditions = new LinkedHashSet<>(conditions);
        List<String> groups = new ArrayList<>(uniqueConditions);

        // Map samples to groups
        Map<String, List<Integer>> groupIndices = new HashMap<>();
        for (String group : groups) {
            groupIndices.put(group, new ArrayList<>());
        }

        for (int j = 0; j < numSamples; j++) {
            String group = conditions.get(j);
            groupIndices.get(group).add(j);
        }

        // Estimate means for each gene
        double[][] muMatrix = new double[numGenes][numSamples];

        for (int i = 0; i < numGenes; i++) {
            double[] normalizedCounts = dds.getNormalizedCounts(i);

            // For each group, compute mean normalized count
            Map<String, Double> groupNormalizedMeans = new HashMap<>();
            for (String group : groups) {
                List<Integer> indices = groupIndices.get(group);
                double sum = 0.0;
                int count = 0;

                for (int j : indices) {
                    if (Double.isFinite(normalizedCounts[j]) && normalizedCounts[j] >= 0) {
                        sum += normalizedCounts[j];
                        count++;
                    }
                }

                // Group mean (add small value to avoid zeros)
                groupNormalizedMeans.put(group, count > 0 ? Math.max(sum / count, 0.5) : 0.5);
            }

            // Convert to count scale: mu = normalized_mean * size_factor
            for (int j = 0; j < numSamples; j++) {
                String group = conditions.get(j);
                double normalizedMean = groupNormalizedMeans.get(group);
                muMatrix[i][j] = normalizedMean * sizeFactors[j];
            }
        }

        return muMatrix;
    }

    /**
     * Estimates means using overall gene average.
     * Simple fallback when no grouping is available.
     *
     * @param dds DESeqDataSet
     * @return matrix of mean estimates (genes x samples)
     */
    public static double[][] estimateMeansOverall(DESeqDataSet dds) {
        int numGenes = dds.getNumGenes();
        int numSamples = dds.getNumSamples();

        double[][] muMatrix = new double[numGenes][numSamples];

        for (int i = 0; i < numGenes; i++) {
            double[] normalizedCounts = dds.getNormalizedCounts(i);

            // Compute overall mean
            double sum = 0.0;
            int count = 0;
            for (double nc : normalizedCounts) {
                if (Double.isFinite(nc) && nc >= 0) {
                    sum += nc;
                    count++;
                }
            }

            double mean = count > 0 ? Math.max(sum / count, 0.5) : 0.5;

            // Assign same mean to all samples
            Arrays.fill(muMatrix[i], mean);
        }

        return muMatrix;
    }
}
