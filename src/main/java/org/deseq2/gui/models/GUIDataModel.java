package org.deseq2.gui.models;

import org.deseq2.data.CountMatrixInput;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.*;

/**
 * Central data model for GUI application
 * Maintains all state including count matrix, sample groups, and comparisons
 */
public class GUIDataModel {

    // Count matrix data
    private CountMatrixData countMatrix;

    // Rows kept for the import preview of the matrix currently loaded
    private CountMatrixInput lastImport;

    // Rows shown in the import preview of a wizard matrix
    public static final int PREVIEW_ROWS = 10;

    // Sample groups
    private List<SampleGroup> sampleGroups;

    // Comparison pairs
    private List<ComparisonPair> comparisons;

    // Analysis results
    private Map<String, AnalysisResult> results;

    // Listeners for data changes
    private List<DataModelListener> listeners;

    /**
     * Constructor
     */
    public GUIDataModel() {
        this.sampleGroups = new ArrayList<>();
        this.comparisons = new ArrayList<>();
        this.results = new HashMap<>();
        this.listeners = new ArrayList<>();
    }

    // ==================== Count Matrix Methods ====================

    public void setCountMatrix(CountMatrixData countMatrix) {
        this.countMatrix = countMatrix;
        notifyListeners();
    }

    public CountMatrixData getCountMatrix() {
        return countMatrix;
    }

    public CountMatrixInput getImport() {
        return lastImport;
    }

    /**
     * Read a count matrix through the same reader as the three-file CLI.
     *
     * <p>Results of earlier analyses are always dropped. Groups and comparisons survive only if
     * every grouped sample still exists in the new matrix, so a different matrix can never be
     * analysed with groups that were made for another one.
     */
    public CountMatrixInput importCountMatrix(File file) throws IOException {
        CountMatrixInput input = CountMatrixInput.read(file.toPath(), "auto", PREVIEW_ROWS);
        Set<String> samples = new HashSet<>(input.samples);
        boolean keepGroups = sampleGroups.stream().allMatch(group -> samples.containsAll(group.getSamples()));
        countMatrix = new CountMatrixData(file.getAbsolutePath(), input.genes, input.samples, input.counts);
        lastImport = input;
        results.clear();
        if (!keepGroups) {
            sampleGroups.clear();
            comparisons.clear();
        }
        notifyListeners();
        return input;
    }

    public boolean hasCountMatrix() {
        return countMatrix != null;
    }

    public int getGeneCount() {
        return countMatrix != null ? countMatrix.getGeneIds().size() : 0;
    }

    public int getSampleCount() {
        return countMatrix != null ? countMatrix.getSampleIds().size() : 0;
    }

    public List<String> getSampleIds() {
        return countMatrix != null ? countMatrix.getSampleIds() : Collections.emptyList();
    }

    // ==================== Sample Group Methods ====================

    public void addSampleGroup(SampleGroup group) {
        sampleGroups.add(group);
        notifyListeners();
    }

    public void removeSampleGroup(SampleGroup group) {
        sampleGroups.remove(group);
        // Also remove comparisons involving this group
        comparisons.removeIf(comp ->
            comp.getControl().equals(group.getName()) ||
            comp.getTreatment().equals(group.getName())
        );
        notifyListeners();
    }

    public List<SampleGroup> getSampleGroups() {
        return new ArrayList<>(sampleGroups);
    }

    public int getGroupCount() {
        return sampleGroups.size();
    }

    public void clearAllGroups() {
        sampleGroups.clear();
        comparisons.clear();
        notifyListeners();
    }

    public SampleGroup getGroupByName(String name) {
        return sampleGroups.stream()
            .filter(g -> g.getName().equals(name))
            .findFirst()
            .orElse(null);
    }

    /**
     * Check if a sample is assigned to any group
     */
    public boolean isSampleAssigned(String sampleId) {
        return sampleGroups.stream()
            .anyMatch(g -> g.getSamples().contains(sampleId));
    }

    /**
     * Get unassigned samples
     */
    public List<String> getUnassignedSamples() {
        if (countMatrix == null) {
            return Collections.emptyList();
        }

        List<String> unassigned = new ArrayList<>(countMatrix.getSampleIds());
        for (SampleGroup group : sampleGroups) {
            unassigned.removeAll(group.getSamples());
        }
        return unassigned;
    }

    // ==================== Comparison Methods ====================

    public void addComparison(ComparisonPair comparison) {
        comparisons.add(comparison);
        notifyListeners();
    }

    public void removeComparison(ComparisonPair comparison) {
        comparisons.remove(comparison);
        notifyListeners();
    }

    public List<ComparisonPair> getComparisons() {
        return new ArrayList<>(comparisons);
    }

    public int getComparisonCount() {
        return comparisons.size();
    }

    public void clearAllComparisons() {
        comparisons.clear();
        notifyListeners();
    }

    // ==================== Results Methods ====================

    public void addResult(String comparisonName, AnalysisResult result) {
        results.put(comparisonName, result);
        notifyListeners();
    }

    public AnalysisResult getResult(String comparisonName) {
        return results.get(comparisonName);
    }

    public Set<String> getResultNames() {
        return results.keySet();
    }

    public boolean hasResults() {
        return !results.isEmpty();
    }

    // ==================== Configuration Save/Load ====================

    /**
     * Write the matrix path, groups and comparisons as UTF-8 JSON. The text is staged beside
     * the target and moved into place, so a failed save never leaves a partial file behind.
     */
    public void saveConfiguration(File file) throws IOException {
        if (countMatrix == null) throw new IOException("No count matrix is loaded");
        StringBuilder json = new StringBuilder();
        json.append("{\n");
        json.append("  \"version\": \"1.0\",\n");
        json.append("  \"countMatrixPath\": \"").append(escapeJson(countMatrix.getFilePath())).append("\",\n");

        // Save groups
        json.append("  \"groups\": [");
        for (int i = 0; i < sampleGroups.size(); i++) {
            SampleGroup group = sampleGroups.get(i);
            json.append(i == 0 ? "\n" : ",\n");
            json.append("    {\n");
            json.append("      \"name\": \"").append(escapeJson(group.getName())).append("\",\n");
            json.append("      \"samples\": [");
            List<String> samples = group.getSamples();
            for (int j = 0; j < samples.size(); j++) {
                json.append(j == 0 ? "\n" : ",\n");
                json.append("        \"").append(escapeJson(samples.get(j))).append("\"");
            }
            json.append(samples.isEmpty() ? "]\n" : "\n      ]\n");
            json.append("    }");
        }
        json.append(sampleGroups.isEmpty() ? "],\n" : "\n  ],\n");

        // Save comparisons
        json.append("  \"comparisons\": [");
        for (int i = 0; i < comparisons.size(); i++) {
            ComparisonPair comp = comparisons.get(i);
            json.append(i == 0 ? "\n" : ",\n");
            json.append("    {\n");
            json.append("      \"control\": \"").append(escapeJson(comp.getControl())).append("\",\n");
            json.append("      \"treatment\": \"").append(escapeJson(comp.getTreatment())).append("\"\n");
            json.append("    }");
        }
        json.append(comparisons.isEmpty() ? "]\n" : "\n  ]\n");
        json.append("}\n");

        Path target = file.toPath();
        Path staged = target.resolveSibling(target.getFileName() + ".tmp");
        Files.write(staged, json.toString().getBytes(StandardCharsets.UTF_8));
        try {
            Files.move(staged, target, StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE);
        } catch (AtomicMoveNotSupportedException e) {
            Files.move(staged, target, StandardCopyOption.REPLACE_EXISTING);
        } catch (IOException e) {
            Files.deleteIfExists(staged);
            throw e;
        }
    }

    /**
     * Load the file written by {@link #saveConfiguration(File)}.
     *
     * <p>The count matrix is read again from "countMatrixPath"; a relative path is resolved
     * against the configuration file. Groups and comparisons must be consistent with that
     * matrix, and nothing in this model changes unless the whole file validates.
     */
    public void loadConfiguration(File file) throws IOException {
        Map<String, Object> config = ConfigJson.readObject(file.toPath());
        if (!"1.0".equals(config.get("version"))) {
            throw new IOException("Unsupported configuration version: " + config.get("version"));
        }
        Path matrix;
        try {
            Object saved = config.get("countMatrixPath");
            if (!(saved instanceof String) || ((String) saved).isEmpty()) {
                throw new IOException("Missing countMatrixPath");
            }
            matrix = Path.of((String) saved);
            if (!matrix.isAbsolute()) {
                matrix = file.getAbsoluteFile().toPath().getParent().resolve(matrix).normalize();
            }
        } catch (java.nio.file.InvalidPathException e) {
            throw new IOException("Invalid count matrix path in the configuration");
        }
        CountMatrixInput input;
        try {
            input = CountMatrixInput.read(matrix, "auto", PREVIEW_ROWS);
        } catch (IOException e) {
            throw new IOException("Cannot read the configured count matrix " + matrix + ": " + e.getMessage());
        }

        List<SampleGroup> loadedGroups = new ArrayList<>();
        Map<String, SampleGroup> byName = new LinkedHashMap<>();
        Set<String> assigned = new HashSet<>();
        for (Object item : array(config, "groups")) {
            Map<String, Object> member = object(item, "groups");
            Object name = member.get("name");
            if (!(name instanceof String) || ((String) name).isBlank()) {
                throw new IOException("Invalid group name in the configuration");
            }
            if (byName.containsKey(name)) throw new IOException("Group " + name + " is listed twice");
            SampleGroup group = new SampleGroup((String) name);
            for (Object entry : array(member, "samples")) {
                if (!(entry instanceof String)) throw new IOException("Invalid sample in group " + name);
                String sample = (String) entry;
                if (!input.samples.contains(sample)) {
                    throw new IOException("Sample " + sample + " in group " + name + " is not in the count matrix");
                }
                if (!assigned.add(sample)) {
                    throw new IOException("Sample " + sample + " is listed in two groups");
                }
                group.addSample(sample);
            }
            byName.put(group.getName(), group);
            loadedGroups.add(group);
        }

        List<ComparisonPair> loadedComparisons = new ArrayList<>();
        for (Object item : array(config, "comparisons")) {
            Map<String, Object> member = object(item, "comparisons");
            Object control = member.get("control"), treatment = member.get("treatment");
            if (!(control instanceof String) || !(treatment instanceof String)) {
                throw new IOException("Invalid comparison in the configuration");
            }
            SampleGroup reference = byName.get(control), test = byName.get(treatment);
            if (reference == null || test == null) {
                throw new IOException("Comparison " + treatment + "_vs_" + control + " refers to an unknown group");
            }
            if (reference == test) {
                throw new IOException("Comparison " + treatment + "_vs_" + control
                        + " uses the same group on both sides");
            }
            if (reference.getSampleCount() == 0 || test.getSampleCount() == 0) {
                throw new IOException("Comparison " + treatment + "_vs_" + control
                        + " refers to a group without samples");
            }
            ComparisonPair pair = new ComparisonPair((String) control, (String) treatment);
            if (loadedComparisons.contains(pair)) {
                throw new IOException("Comparison " + treatment + "_vs_" + control + " is listed twice");
            }
            loadedComparisons.add(pair);
        }

        countMatrix = new CountMatrixData(matrix.toString(), input.genes, input.samples, input.counts);
        lastImport = input;
        sampleGroups = loadedGroups;
        comparisons = loadedComparisons;
        results.clear();
        notifyListeners();
    }

    private static List<?> array(Map<String, Object> parent, String key) throws IOException {
        Object value = parent.get(key);
        if (!(value instanceof List)) throw new IOException("Missing or invalid \"" + key + "\" array");
        return (List<?>) value;
    }

    private static Map<String, Object> object(Object value, String section) throws IOException {
        if (!(value instanceof Map)) throw new IOException("Invalid entry in \"" + section + "\"");
        @SuppressWarnings("unchecked")
        Map<String, Object> member = (Map<String, Object>) value;
        return member;
    }

    private String escapeJson(String str) {
        if (str == null) return "";
        return str.replace("\\", "\\\\")
                  .replace("\"", "\\\"")
                  .replace("\n", "\\n")
                  .replace("\r", "\\r")
                  .replace("\t", "\\t");
    }

    // ==================== Listener Methods ====================

    public void addListener(DataModelListener listener) {
        listeners.add(listener);
    }

    public void removeListener(DataModelListener listener) {
        listeners.remove(listener);
    }

    private void notifyListeners() {
        for (DataModelListener listener : listeners) {
            listener.dataChanged();
        }
    }

    // ==================== Clear All Data ====================

    /**
     * Clear all data from the model
     * Resets the model to initial state
     */
    public void clearAll() {
        this.countMatrix = null;
        this.lastImport = null;
        this.sampleGroups.clear();
        this.comparisons.clear();
        this.results.clear();
        notifyListeners();
    }

    /**
     * Interface for listening to data model changes
     */
    public interface DataModelListener {
        void dataChanged();
    }
}
