package org.deseq2.gui.models;

import java.util.*;

/**
 * Data model for count matrix
 * Stores gene IDs, sample IDs, and count values
 */
public class CountMatrixData {

    private String filePath;
    private List<String> geneIds;
    private List<String> sampleIds;
    private int[][] counts;  // counts[geneIndex][sampleIndex]

    /**
     * Constructor
     */
    public CountMatrixData(String filePath, List<String> geneIds, List<String> sampleIds, int[][] counts) {
        this.filePath = filePath;
        this.geneIds = geneIds;
        this.sampleIds = sampleIds;
        this.counts = counts;
    }

    public String getFilePath() {
        return filePath;
    }

    public List<String> getGeneIds() {
        return geneIds;
    }

    public List<String> getSampleIds() {
        return sampleIds;
    }

    public int[][] getCounts() {
        return counts;
    }

    /**
     * Get count for specific gene and sample
     */
    public int getCount(int geneIndex, int sampleIndex) {
        return counts[geneIndex][sampleIndex];
    }

    /**
     * Get counts for a specific gene (all samples)
     */
    public int[] getGeneCounts(int geneIndex) {
        return counts[geneIndex];
    }

    /**
     * Get counts for a specific sample (all genes)
     */
    public int[] getSampleCounts(int sampleIndex) {
        int[] sampleCounts = new int[geneIds.size()];
        for (int i = 0; i < geneIds.size(); i++) {
            sampleCounts[i] = counts[i][sampleIndex];
        }
        return sampleCounts;
    }

    /**
     * Get sample index by ID
     */
    public int getSampleIndex(String sampleId) {
        return sampleIds.indexOf(sampleId);
    }

    /**
     * Get gene index by ID
     */
    public int getGeneIndex(String geneId) {
        return geneIds.indexOf(geneId);
    }
}
