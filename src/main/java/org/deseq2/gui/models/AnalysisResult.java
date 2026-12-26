package org.deseq2.gui.models;

import java.io.File;
import java.util.*;

/**
 * Represents the result of a differential expression analysis
 */
public class AnalysisResult {

    private String comparisonName;
    private File allResultsFile;
    private File filteredResultsFile;
    private File maPlotFile;
    private int totalGenes;
    private int significantGenes;
    private int upregulatedGenes;
    private int downregulatedGenes;
    private Date timestamp;

    /**
     * Constructor
     */
    public AnalysisResult(String comparisonName) {
        this.comparisonName = comparisonName;
        this.timestamp = new Date();
    }

    public String getComparisonName() {
        return comparisonName;
    }

    public File getAllResultsFile() {
        return allResultsFile;
    }

    public void setAllResultsFile(File allResultsFile) {
        this.allResultsFile = allResultsFile;
    }

    public File getFilteredResultsFile() {
        return filteredResultsFile;
    }

    public void setFilteredResultsFile(File filteredResultsFile) {
        this.filteredResultsFile = filteredResultsFile;
    }

    public File getMaPlotFile() {
        return maPlotFile;
    }

    public void setMaPlotFile(File maPlotFile) {
        this.maPlotFile = maPlotFile;
    }

    public int getTotalGenes() {
        return totalGenes;
    }

    public void setTotalGenes(int totalGenes) {
        this.totalGenes = totalGenes;
    }

    public int getSignificantGenes() {
        return significantGenes;
    }

    public void setSignificantGenes(int significantGenes) {
        this.significantGenes = significantGenes;
    }

    public int getUpregulatedGenes() {
        return upregulatedGenes;
    }

    public void setUpregulatedGenes(int upregulatedGenes) {
        this.upregulatedGenes = upregulatedGenes;
    }

    public int getDownregulatedGenes() {
        return downregulatedGenes;
    }

    public void setDownregulatedGenes(int downregulatedGenes) {
        this.downregulatedGenes = downregulatedGenes;
    }

    public Date getTimestamp() {
        return timestamp;
    }

    /**
     * Get summary statistics as a formatted string
     */
    public String getSummary() {
        return String.format(
            "Total genes: %d\n" +
            "Significant genes: %d (%.2f%%)\n" +
            "  Upregulated: %d\n" +
            "  Downregulated: %d\n" +
            "Analysis date: %s",
            totalGenes,
            significantGenes,
            (totalGenes > 0 ? (100.0 * significantGenes / totalGenes) : 0.0),
            upregulatedGenes,
            downregulatedGenes,
            timestamp.toString()
        );
    }

    @Override
    public String toString() {
        return comparisonName + " (" + significantGenes + " significant genes)";
    }
}
