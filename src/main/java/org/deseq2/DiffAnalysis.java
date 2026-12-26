package org.deseq2;

import org.deseq2.analysis.ApeglmShrink;
import org.deseq2.analysis.DESeqResults;
import org.deseq2.analysis.RMaPdf;
import org.deseq2.analysis.RWriteTable;
import org.deseq2.analysis.SizeFactorEstimator;
import org.deseq2.data.CountMatrixInput;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/**
 * Differential Expression Analysis
 *
 * Three-file workflow corresponding to DiffAnalysis.r
 * Accepts 3 input files:
 * 1. counts matrix (CSV format)
 * 2. sample.info (tab-delimited: sample_id, type, condition)
 * 3. comp.info (tab-delimited: condition1, condition2 for each comparison)
 */
public class DiffAnalysis {

    public static final class Thresholds {
        public static final Thresholds DEFAULT = new Thresholds(10, 0.01, 1.0);

        private final int minRowSum;
        private final double maxPadj;
        private final double minAbsLfc;

        public Thresholds(int minRowSum, double maxPadj, double minAbsLfc) {
            if (minRowSum < 0 || !(maxPadj >= 0 && maxPadj <= 1)
                    || !Double.isFinite(minAbsLfc) || minAbsLfc < 0) {
                throw new IllegalArgumentException("Invalid analysis thresholds");
            }
            this.minRowSum = minRowSum;
            this.maxPadj = maxPadj;
            this.minAbsLfc = minAbsLfc;
        }

        public String filteredResultSuffix() {
            return maxPadj == DEFAULT.maxPadj && minAbsLfc == DEFAULT.minAbsLfc
                    ? "_results.padj01.logFC2.xls" : "_results.filtered.xls";
        }
    }

    /**
     * Main entry point
     *
     * Usage: java DiffAnalysis <countMatrix.csv> <sample.info> <comp.info> [separator] [refAtFirst]
     *
     * @param args command line arguments
     */
    public static void main(String[] args) throws Exception {
        if (args.length == 1 && "--help".equals(args[0])) {
            System.out.println("Usage: java -jar deseq2-pure-java.jar counts.csv sample.info comp.info [auto|true|false] [true|false]");
            System.out.println("Separator: auto-detect, true for comma or false for tab. Reference first: default false.");
            System.out.println("Writes two tabular .xls files and an MA plot PDF per comparison to the current directory.");
            System.out.println("The only -Ddeseq2.* option read here is deseq2.pdf.epoch=UTC_SECONDS (PDF timestamp); any other is refused.");
            return;
        }
        if (args.length < 3 || args.length > 5) {
            System.err.println("Usage: java DiffAnalysis <countMatrix.csv> <sample.info> <comp.info> [separator] [refAtFirst]");
            System.err.println("  countMatrix.csv - gene count matrix (CSV format)");
            System.err.println("  sample.info     - sample metadata (tab-delimited)");
            System.err.println("  comp.info       - comparison pairs (tab-delimited)");
            System.err.println("  separator       - 'true' for comma, 'false' for tab (default: auto)");
            System.err.println("  refAtFirst      - 'true' to put reference at first, 'false' for second (default: false)");
            System.exit(1);
        }

        String countCSV = args[0];
        String sampleInfo = args[1];
        String compInfo = args[2];
        String separator = args.length > 3 ? args[3] : "auto";
        String refAtFirst = args.length > 4 ? args[4] : "false";

        if (!refAtFirst.equals("true") && !refAtFirst.equals("false")) {
            throw new IllegalArgumentException("refAtFirst must be true or false");
        }
        String sep;
        if (separator.equals("auto")) {
            sep = "auto"; // Will be auto-detected in readCountMatrix
        } else if (separator.equals("true") || separator.equals(",")) {
            sep = ",";
        } else if (separator.equals("false") || separator.equals("\t")) {
            sep = "\t";
        } else {
            throw new IllegalArgumentException("separator must be auto, true (comma), or false (tab)");
        }
        // This entry keeps the original script's fixed test: it reads no Wald,
        // shrinkage or normalization option, so none of them may be set.
        CliOptions.check("DiffAnalysis", "deseq2.pdf.epoch");

        System.out.println("===========================================");
        System.out.println("  DESeq2 Differential Expression Analysis");
        System.out.println("===========================================");
        System.out.println("Count Matrix: " + countCSV);
        System.out.println("Sample Info:  " + sampleInfo);
        System.out.println("Comp Info:    " + compInfo);
        System.out.println("Separator:    " + (sep.equals("auto") ? "auto" : sep.equals(",") ? "comma" : "tab"));
        System.out.println("Ref at first: " + refAtFirst);
        System.out.println("===========================================\n");

        // Run analysis
        DiffAnalysis analysis = new DiffAnalysis();
        analysis.runAnalysis(countCSV, sampleInfo, compInfo, sep, refAtFirst.equals("true"));
    }

    /**
     * Run the full differential expression analysis
     */
    public void runAnalysis(String countCSV, String sampleInfoFile, String compInfoFile,
                           String separator, boolean refAtFirst) throws Exception {
        runAnalysis(countCSV, sampleInfoFile, compInfoFile, separator, refAtFirst, null);
    }

    /**
     * Run the full differential expression analysis with output directory
     */
    public void runAnalysis(String countCSV, String sampleInfoFile, String compInfoFile,
                           String separator, boolean refAtFirst, String outputDir) throws Exception {
        runAnalysis(countCSV, sampleInfoFile, compInfoFile, separator, refAtFirst, outputDir, Thresholds.DEFAULT);
    }

    public void runAnalysis(String countCSV, String sampleInfoFile, String compInfoFile,
                           String separator, boolean refAtFirst, String outputDir,
                           Thresholds thresholds) throws Exception {
        Objects.requireNonNull(thresholds, "thresholds");

        // 1. Read count matrix
        System.out.println("Reading count matrix...");
        CountMatrixInput countData = CountMatrixInput.read(Path.of(countCSV), separator, 0);
        System.out.println("  Genes: " + countData.genes.size());
        System.out.println("  Samples: " + countData.samples.size());

        // 2. Read sample info
        System.out.println("\nReading sample info...");
        Map<String, String> sampleMetadata = readSampleInfo(sampleInfoFile);
        System.out.println("  Samples: " + sampleMetadata.size());

        // 3. Read comparison pairs
        System.out.println("\nReading comparison pairs...");
        List<ComparisonPair> comparisons = readCompInfo(compInfoFile);
        System.out.println("  Comparisons: " + comparisons.size());

        // 4. Run each comparison
        for (int i = 0; i < comparisons.size(); i++) {
            ComparisonPair pair = comparisons.get(i);
            String cond1 = pair.condition1;
            String cond2 = pair.condition2;

            System.out.println("\n===========================================");
            System.out.println("Comparison " + (i + 1) + "/" + comparisons.size() + ": " + cond1 + " vs " + cond2);
            System.out.println("===========================================");

            runComparison(countData.genes, countData.samples, countData.counts, sampleMetadata,
                    cond1, cond2, refAtFirst, outputDir == null ? Path.of("") : Path.of(outputDir), thresholds);
        }

        System.out.println("\n===========================================");
        System.out.println("All comparisons completed!");
        System.out.println("===========================================");
    }

    /** Shared CLI/API path. The metadata map must iterate in sample.info order. */
    public void runComparison(List<String> geneIds, List<String> sampleIds, int[][] counts,
                              Map<String, String> sampleMetadata, String cond1, String cond2,
                              boolean refAtFirst, Path outputDir, Thresholds thresholds) throws IOException {
        Objects.requireNonNull(thresholds, "thresholds");
        String outputPrefix = comparisonPrefix(cond1, cond2);
        if (counts.length != geneIds.size() || new HashSet<>(geneIds).size() != geneIds.size()) {
            throw new IllegalArgumentException("Inconsistent or duplicate gene identifiers");
        }
        String firstCond = refAtFirst ? cond1 : cond2;
        String secondCond = refAtFirst ? cond2 : cond1;
        if (firstCond.equals(secondCond)) {
            throw new IllegalArgumentException("Comparison requires two distinct conditions: " + firstCond);
        }

        // R rbind() keeps the sample.info order within each condition.
        Map<String, Integer> countColumns = new HashMap<>();
        for (int i = 0; i < sampleIds.size(); i++) {
            if (sampleIds.get(i).isBlank() || countColumns.putIfAbsent(sampleIds.get(i), i) != null) {
                throw new IllegalArgumentException("Blank or duplicate sample name: " + sampleIds.get(i));
            }
        }
        List<String> selectedSamples = new ArrayList<>();
        List<Integer> selectedColumns = new ArrayList<>();
        int nCtrl = selectCondition(sampleMetadata, firstCond, countColumns, selectedSamples, selectedColumns);
        selectCondition(sampleMetadata, secondCond, countColumns, selectedSamples, selectedColumns);
        System.out.println("Selected samples: " + selectedSamples);
        System.out.println("Condition levels: " + firstCond + ", " + secondCond);

        // Filter by the sum of ceiling-rounded counts in the selected columns.
        List<String> filteredGeneIds = new ArrayList<>();
        List<int[]> filteredCountsList = new ArrayList<>();
        for (int i = 0; i < counts.length; i++) {
            if (counts[i].length != sampleIds.size() || geneIds.get(i).isBlank()) {
                throw new IllegalArgumentException("Malformed count row at gene index " + i);
            }
            int[] row = new int[selectedColumns.size()];
            long rowSum = 0;
            for (int j = 0; j < row.length; j++) {
                row[j] = counts[i][selectedColumns.get(j)];
                if (row[j] < 0) throw new IllegalArgumentException("Negative count for " + geneIds.get(i));
                rowSum += row[j];
            }
            if (rowSum > thresholds.minRowSum) {
                filteredGeneIds.add(geneIds.get(i));
                filteredCountsList.add(row);
            }
        }
        if (filteredGeneIds.isEmpty()) {
            throw new IllegalArgumentException("No genes remain after row-sum filtering");
        }
        int[][] finalCounts = filteredCountsList.toArray(new int[0][]);
        System.out.println("Genes after filtering (rowSum > " + thresholds.minRowSum + "): " + filteredGeneIds.size() +
                          " (removed " + (geneIds.size() - filteredGeneIds.size()) + ")");

        PairwiseWald.Fit fit = PairwiseWald.fit(filteredGeneIds, finalCounts, selectedSamples,
                nCtrl, SizeFactorEstimator.EstimationType.RATIO, true, null);
        DESeqResults results = fit.results;

        // lfcShrink(type="apeglm", coef=2) replaces LFC/SE and drops stat.
        PairwiseWald.ApeglmFit shrink = fit.shrinkApeglm(finalCounts);

        // The name follows comp.info, not the coefficient direction. R plots
        // the unsorted result, then writes both tables in stable padj order.
        PairwiseWald.checkCancelled();
        Path directory = Files.createDirectories(outputDir);
        double[] effects = new double[shrink.rows.length];
        for (int i = 0; i < effects.length; i++) effects[i] = shrink.rows[i].lfc;
        Path plot = directory.resolve(outputPrefix + "_MAplot.pdf");
        RMaPdf.write(plot, outputPrefix, results.getBaseMean(), effects, results.getPadj());
        List<ResultRow> sortedResults = sortResultsByPadj(results, shrink.rows, filteredGeneIds);
        printSummary(sortedResults, thresholds);
        saveResults(sortedResults, outputPrefix, directory, thresholds);
        System.out.println("  MA plot: " + plot);
        System.out.println("  Results: " + directory.resolve(outputPrefix + "_results.all.xls"));
        System.out.println("  Filtered: " + directory.resolve(outputPrefix + thresholds.filteredResultSuffix()));
    }

    public static String comparisonPrefix(String first, String second) {
        for (String name : List.of(first, second)) {
            if (name.isBlank() || name.indexOf('/') >= 0 || name.indexOf('\\') >= 0
                    || name.indexOf(':') >= 0 || name.chars().anyMatch(Character::isISOControl)) {
                throw new IllegalArgumentException("Invalid comparison name: " + name);
            }
        }
        return first + "_vs_" + second;
    }

    private static int selectCondition(Map<String, String> metadata, String condition,
                                       Map<String, Integer> countColumns, List<String> samples,
                                       List<Integer> columns) {
        int start = columns.size();
        for (Map.Entry<String, String> sample : metadata.entrySet()) {
            if (condition.equals(sample.getValue())) {
                Integer column = countColumns.get(sample.getKey());
                if (column == null) {
                    throw new IllegalArgumentException("Sample not in count matrix: " + sample.getKey());
                }
                samples.add(sample.getKey());
                columns.add(column);
            }
        }
        if (columns.size() == start) {
            throw new IllegalArgumentException("No samples for condition: " + condition);
        }
        return columns.size() - start;
    }

    /**
     * Sort results by padj
     */
    private List<ResultRow> sortResultsByPadj(DESeqResults results, ApeglmShrink.ApeResult[] shrink,
                                              List<String> geneIds) {
        List<ResultRow> rows = new ArrayList<>();

        for (int i = 0; i < geneIds.size(); i++) {
            ResultRow row = new ResultRow();
            row.gene = geneIds.get(i);
            row.baseMean = results.getBaseMean()[i];
            row.log2FoldChange = shrink[i].lfc;
            row.lfcSE = shrink[i].lfcSE;
            row.pvalue = results.getPvalue()[i];
            row.padj = results.getPadj()[i];
            rows.add(row);
        }

        // Sort by padj (NaN values last)
        rows.sort((a, b) -> {
            if (Double.isNaN(a.padj) && Double.isNaN(b.padj)) return 0;
            if (Double.isNaN(a.padj)) return 1;
            if (Double.isNaN(b.padj)) return -1;
            return a.padj == b.padj ? 0 : Double.compare(a.padj, b.padj);
        });

        return rows;
    }

    /**
     * Print summary statistics
     */
    private void printSummary(List<ResultRow> results, Thresholds thresholds) {
        int sigCount = 0;
        for (ResultRow row : results) {
            if (isSignificant(row, thresholds)) {
                sigCount++;
            }
        }

        System.out.println("\nSummary:");
        System.out.println("  Total genes: " + results.size());
        System.out.println("  Significant genes (padj <= " + thresholds.maxPadj + " & |log2FC| >= "
                + thresholds.minAbsLfc + "): " + sigCount);
    }

    private static boolean isSignificant(ResultRow row, Thresholds thresholds) {
        return row.padj <= thresholds.maxPadj && Math.abs(row.log2FoldChange) >= thresholds.minAbsLfc;
    }

    private void saveResults(List<ResultRow> results, String outputPrefix, Path directory,
                             Thresholds thresholds) throws IOException {
        writeTable(directory.resolve(outputPrefix + "_results.all.xls"), results);
        List<ResultRow> significant = new ArrayList<>();
        for (ResultRow row : results) {
            if (isSignificant(row, thresholds)) {
                significant.add(row);
            }
        }
        writeTable(directory.resolve(outputPrefix + thresholds.filteredResultSuffix()), significant);
    }

    // Package-local output adapter: the verification probe can observe these
    // rows before write.table rounds any numeric fields to text.
    void writeTable(Path file, List<ResultRow> results) throws IOException {
        int n = results.size();
        String[] gene = new String[n];
        double[] baseMean = new double[n];
        double[] lfc = new double[n];
        double[] se = new double[n];
        double[] pvalue = new double[n];
        double[] padj = new double[n];
        for (int i = 0; i < n; i++) {
            ResultRow row = results.get(i);
            gene[i] = row.gene;
            baseMean[i] = row.baseMean;
            lfc[i] = row.log2FoldChange;
            se[i] = row.lfcSE;
            pvalue[i] = row.pvalue;
            padj[i] = row.padj;
        }
        RWriteTable.write(file, RWriteTable.strings("gene", gene), RWriteTable.doubles("baseMean", baseMean),
                RWriteTable.doubles("log2FoldChange", lfc), RWriteTable.doubles("lfcSE", se),
                RWriteTable.doubles("pvalue", pvalue), RWriteTable.doubles("padj", padj));
    }

    // ==================== File Reading Methods ====================

    /**
     * Read sample info from tab-delimited file
     * Format: sample_id \t type \t condition
     */
    private Map<String, String> readSampleInfo(String filename) throws IOException {
        Map<String, String> metadata = new LinkedHashMap<>();

        try (BufferedReader br = Files.newBufferedReader(Path.of(filename))) {
            String line;
            while ((line = br.readLine()) != null) {
                if (line.trim().isEmpty()) continue;

                String[] parts = line.strip().split("\\s+");
                if (parts.length != 3) throw new IOException("Expected three sample metadata columns");
                String sample = parts[0].trim(), condition = parts[2].trim();
                if (sample.isEmpty() || condition.isEmpty() || metadata.putIfAbsent(sample, condition) != null) {
                    throw new IOException("Blank or duplicate sample metadata: " + sample);
                }
            }
        }

        return metadata;
    }

    /**
     * Read comparison pairs from tab-delimited file
     * Format: condition1 \t condition2
     */
    private List<ComparisonPair> readCompInfo(String filename) throws IOException {
        List<ComparisonPair> comparisons = new ArrayList<>();
        Set<String> outputs = new HashSet<>();

        try (BufferedReader br = Files.newBufferedReader(Path.of(filename))) {
            String line;
            while ((line = br.readLine()) != null) {
                if (line.trim().isEmpty()) continue;

                String[] parts = line.strip().split("\\s+");
                if (parts.length != 2) throw new IOException("Expected two columns in comp.info");
                ComparisonPair pair = new ComparisonPair();
                pair.condition1 = parts[0].trim();
                pair.condition2 = parts[1].trim();
                String prefix = comparisonPrefix(pair.condition1, pair.condition2);
                if (!outputs.add(prefix)) throw new IOException("Repeated comparison: " + prefix);
                comparisons.add(pair);
            }
        }

        if (comparisons.isEmpty()) throw new IOException("No comparisons in comp.info");
        return comparisons;
    }

    // ==================== Inner Classes ====================

    private static class ComparisonPair {
        String condition1;
        String condition2;
    }

    static final class ResultRow {
        String gene;
        double baseMean;
        double log2FoldChange;
        double lfcSE;
        double pvalue;
        double padj;
    }
}
