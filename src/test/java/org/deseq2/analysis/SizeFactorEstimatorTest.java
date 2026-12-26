package org.deseq2.analysis;

import org.deseq2.data.*;
import org.junit.Test;
import org.junit.Before;
import static org.junit.Assert.*;

import java.util.Arrays;
import java.util.List;

/**
 * Unit tests for SizeFactorEstimator.
 */
public class SizeFactorEstimatorTest {

    private static final double EPSILON = 1e-6;

    @Test
    public void testBasicSizeFactorEstimation() {
        // Create a simple test case where we know the expected result
        // Sample 1 has 2x the counts of sample 2
        int[][] counts = {
            {100, 50},   // gene1
            {200, 100},  // gene2
            {50, 25}     // gene3
        };

        List<String> geneNames = Arrays.asList("gene1", "gene2", "gene3");
        List<String> sampleNames = Arrays.asList("sample1", "sample2");

        CountMatrix countMatrix = new CountMatrix(counts, geneNames, sampleNames);
        ColData colData = new ColData(sampleNames);
        colData.addFactor("condition", Arrays.asList("A", "B"));

        DESeqDataSet dds = new DESeqDataSet(countMatrix, colData, "~condition");

        // Estimate size factors
        SizeFactorEstimator.estimateSizeFactors(dds);

        double[] sizeFactors = dds.getSizeFactors();

        // Expected: sample1 should have size factor ~2, sample2 should have ~1
        // (normalized so geometric mean = 1)
        // Geometric mean of (2, 1) = sqrt(2) ≈ 1.414
        // So normalized: (2/1.414, 1/1.414) ≈ (1.414, 0.707)

        // Verify geometric mean is 1
        double geoMean = Math.sqrt(sizeFactors[0] * sizeFactors[1]);
        assertEquals(1.0, geoMean, EPSILON);

        // Verify ratio is 2:1
        double ratio = sizeFactors[0] / sizeFactors[1];
        assertEquals(2.0, ratio, EPSILON);
    }

    @Test
    public void testSizeFactorsWithDifferentLibrarySizes() {
        // Simulate samples with different library sizes
        // Sample 1: total = 1000, Sample 2: total = 2000, Sample 3: total = 500
        int[][] counts = {
            {100, 200, 50},   // gene1
            {300, 600, 150},  // gene2
            {200, 400, 100},  // gene3
            {400, 800, 200}   // gene4
        };

        List<String> geneNames = Arrays.asList("gene1", "gene2", "gene3", "gene4");
        List<String> sampleNames = Arrays.asList("sample1", "sample2", "sample3");

        CountMatrix countMatrix = new CountMatrix(counts, geneNames, sampleNames);
        ColData colData = new ColData(sampleNames);

        DESeqDataSet dds = new DESeqDataSet(countMatrix, colData, "~1");

        SizeFactorEstimator.estimateSizeFactors(dds);

        double[] sizeFactors = dds.getSizeFactors();

        // Sample 2 should have 2x the size factor of sample 1
        // Sample 3 should have 0.5x the size factor of sample 1
        double ratio21 = sizeFactors[1] / sizeFactors[0];
        double ratio31 = sizeFactors[2] / sizeFactors[0];

        assertEquals(2.0, ratio21, 0.01);
        assertEquals(0.5, ratio31, 0.01);
    }

    @Test
    public void testPosCountsMethod() {
        // Test POSCOUNTS method with some zeros
        int[][] counts = {
            {0, 50, 100},    // gene1 has a zero
            {100, 100, 100}, // gene2 all same
            {50, 100, 200}   // gene3 increasing
        };

        List<String> geneNames = Arrays.asList("gene1", "gene2", "gene3");
        List<String> sampleNames = Arrays.asList("sample1", "sample2", "sample3");

        CountMatrix countMatrix = new CountMatrix(counts, geneNames, sampleNames);
        ColData colData = new ColData(sampleNames);

        DESeqDataSet dds = new DESeqDataSet(countMatrix, colData, "~1");

        // Should not throw even with zeros
        SizeFactorEstimator.estimateSizeFactors(dds, SizeFactorEstimator.EstimationType.POSCOUNTS);

        double[] sizeFactors = dds.getSizeFactors();

        // All size factors should be positive and finite
        for (double sf : sizeFactors) {
            assertTrue(sf > 0);
            assertTrue(Double.isFinite(sf));
        }
    }

    @Test(expected = IllegalStateException.class)
    public void testAllZerosThrowsException() {
        // Test that all genes with zeros throws exception with RATIO method
        int[][] counts = {
            {0, 100, 200},
            {100, 0, 200},
            {100, 200, 0}
        };

        List<String> geneNames = Arrays.asList("gene1", "gene2", "gene3");
        List<String> sampleNames = Arrays.asList("sample1", "sample2", "sample3");

        CountMatrix countMatrix = new CountMatrix(counts, geneNames, sampleNames);
        ColData colData = new ColData(sampleNames);

        DESeqDataSet dds = new DESeqDataSet(countMatrix, colData, "~1");

        // This should throw because every gene has at least one zero
        SizeFactorEstimator.estimateSizeFactors(dds, SizeFactorEstimator.EstimationType.RATIO);
    }

    @Test
    public void testNormalizedCounts() {
        int[][] counts = {
            {100, 200},
            {50, 100}
        };

        List<String> geneNames = Arrays.asList("gene1", "gene2");
        List<String> sampleNames = Arrays.asList("sample1", "sample2");

        CountMatrix countMatrix = new CountMatrix(counts, geneNames, sampleNames);
        ColData colData = new ColData(sampleNames);

        DESeqDataSet dds = new DESeqDataSet(countMatrix, colData, "~1");
        SizeFactorEstimator.estimateSizeFactors(dds);

        double[] normalized = dds.getNormalizedCounts(0);

        // Normalized counts for gene1 should be proportional
        // After normalization, both samples should have similar normalized counts
        double ratio = normalized[0] / normalized[1];
        assertEquals(1.0, ratio, 0.01);
    }
}
