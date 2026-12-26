package org.deseq2.data;

import org.junit.Test;
import org.junit.Before;
import static org.junit.Assert.*;

import java.util.Arrays;
import java.util.List;

/**
 * Unit tests for DESeq2 data structures.
 */
public class DESeqDataSetTest {

    private CountMatrix countMatrix;
    private ColData colData;
    private DESeqDataSet dds;

    @Before
    public void setUp() {
        // Create simple test data: 3 genes x 4 samples
        int[][] counts = {
            {10, 20, 5, 15},  // gene1
            {100, 150, 80, 120},  // gene2
            {5, 8, 3, 6}   // gene3
        };

        List<String> geneNames = Arrays.asList("gene1", "gene2", "gene3");
        List<String> sampleNames = Arrays.asList("sample1", "sample2", "sample3", "sample4");

        countMatrix = new CountMatrix(counts, geneNames, sampleNames);

        // Create column data
        colData = new ColData(sampleNames);
        colData.addFactor("condition", Arrays.asList("A", "A", "B", "B"));
        colData.addFactor("replicate", Arrays.asList("1", "2", "1", "2"));

        // Create DESeqDataSet
        dds = new DESeqDataSet(countMatrix, colData, "~condition");
    }

    @Test
    public void testCountMatrix() {
        assertEquals(3, countMatrix.getNumGenes());
        assertEquals(4, countMatrix.getNumSamples());
        assertEquals(10, countMatrix.getCount(0, 0));
        assertEquals(150, countMatrix.getCount(1, 1));
    }

    @Test
    public void testCountMatrixGeneAccess() {
        int[] gene1Counts = countMatrix.getGeneCounts(0);
        assertArrayEquals(new int[]{10, 20, 5, 15}, gene1Counts);
    }

    @Test
    public void testCountMatrixSampleAccess() {
        int[] sample1Counts = countMatrix.getSampleCounts(0);
        assertArrayEquals(new int[]{10, 100, 5}, sample1Counts);
    }

    @Test
    public void testColData() {
        assertEquals(4, colData.getNumSamples());
        assertTrue(colData.hasFactor("condition"));
        assertTrue(colData.hasFactor("replicate"));

        List<String> conditions = colData.getFactor("condition");
        assertEquals("A", conditions.get(0));
        assertEquals("B", conditions.get(2));
    }

    @Test
    public void testColDataFactorLevels() {
        List<String> levels = colData.getFactorLevels("condition");
        assertEquals(2, levels.size());
        assertTrue(levels.contains("A"));
        assertTrue(levels.contains("B"));
    }

    @Test
    public void testDESeqDataSet() {
        assertEquals(3, dds.getNumGenes());
        assertEquals(4, dds.getNumSamples());
        assertEquals("~condition", dds.getDesignFormula());
    }

    @Test
    public void testSizeFactors() {
        double[] sizeFactors = {1.0, 1.2, 0.9, 1.1};
        dds.setSizeFactors(sizeFactors);

        double[] retrieved = dds.getSizeFactors();
        assertArrayEquals(sizeFactors, retrieved, 1e-10);
    }

    @Test
    public void testNormalizedCounts() {
        double[] sizeFactors = {1.0, 2.0, 1.0, 2.0};
        dds.setSizeFactors(sizeFactors);

        double[] normalized = dds.getNormalizedCounts(0);
        assertEquals(10.0, normalized[0], 1e-10);
        assertEquals(10.0, normalized[1], 1e-10);  // 20 / 2.0
        assertEquals(5.0, normalized[2], 1e-10);
        assertEquals(7.5, normalized[3], 1e-10);   // 15 / 2.0
    }

    @Test(expected = IllegalArgumentException.class)
    public void testInvalidCountsNegative() {
        int[][] invalidCounts = {{-1, 2}, {3, 4}};
        new CountMatrix(invalidCounts,
            Arrays.asList("g1", "g2"),
            Arrays.asList("s1", "s2"));
    }

    @Test(expected = IllegalArgumentException.class)
    public void testMismatchedDimensions() {
        int[][] counts = {{1, 2}, {3, 4}};
        CountMatrix cm = new CountMatrix(counts,
            Arrays.asList("g1", "g2"),
            Arrays.asList("s1", "s2"));

        ColData cd = new ColData(Arrays.asList("s1", "s2", "s3")); // wrong size

        new DESeqDataSet(cm, cd, "~condition");
    }
}
