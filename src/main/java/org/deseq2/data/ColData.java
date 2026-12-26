package org.deseq2.data;

import java.util.*;

/**
 * Column (sample) metadata for DESeq2 analysis.
 * Stores information about samples/columns including experimental conditions and factors.
 */
public class ColData {
    private final List<String> sampleNames;
    private final Map<String, List<String>> factors;
    private final Map<String, List<Double>> numericData;

    /**
     * Constructs ColData with sample names.
     *
     * @param sampleNames list of sample names
     */
    public ColData(List<String> sampleNames) {
        this.sampleNames = new ArrayList<>(sampleNames);
        this.factors = new LinkedHashMap<>();
        this.numericData = new LinkedHashMap<>();
    }

    /**
     * Adds a factor (categorical variable) to the metadata.
     *
     * @param name factor name
     * @param values factor values for each sample
     */
    public void addFactor(String name, List<String> values) {
        if (values.size() != sampleNames.size()) {
            throw new IllegalArgumentException(
                "Factor values length must match number of samples");
        }
        factors.put(name, new ArrayList<>(values));
    }

    /**
     * Adds numeric data to the metadata.
     *
     * @param name variable name
     * @param values numeric values for each sample
     */
    public void addNumericData(String name, List<Double> values) {
        if (values.size() != sampleNames.size()) {
            throw new IllegalArgumentException(
                "Numeric values length must match number of samples");
        }
        numericData.put(name, new ArrayList<>(values));
    }

    /**
     * Gets factor values by name.
     *
     * @param name factor name
     * @return list of factor values
     */
    public List<String> getFactor(String name) {
        return factors.get(name);
    }

    /**
     * Gets numeric data by name.
     *
     * @param name variable name
     * @return list of numeric values
     */
    public List<Double> getNumericData(String name) {
        return numericData.get(name);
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
     * Gets number of samples.
     *
     * @return number of samples
     */
    public int getNumSamples() {
        return sampleNames.size();
    }

    /**
     * Gets all factor names.
     *
     * @return set of factor names
     */
    public Set<String> getFactorNames() {
        return factors.keySet();
    }

    /**
     * Gets all numeric data names.
     *
     * @return set of numeric data names
     */
    public Set<String> getNumericDataNames() {
        return numericData.keySet();
    }

    /**
     * Checks if a factor exists.
     *
     * @param name factor name
     * @return true if factor exists
     */
    public boolean hasFactor(String name) {
        return factors.containsKey(name);
    }

    /**
     * Gets unique levels of a factor.
     *
     * @param name factor name
     * @return sorted list of unique levels
     */
    public List<String> getFactorLevels(String name) {
        if (!hasFactor(name)) {
            throw new IllegalArgumentException("Factor not found: " + name);
        }
        Set<String> uniqueLevels = new LinkedHashSet<>(factors.get(name));
        return new ArrayList<>(uniqueLevels);
    }
}
