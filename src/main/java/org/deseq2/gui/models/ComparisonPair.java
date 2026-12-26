package org.deseq2.gui.models;

import java.util.Objects;

/**
 * Represents a pairwise comparison between two sample groups
 */
public class ComparisonPair {

    private String control;    // Control/reference group name
    private String treatment;  // Treatment/experimental group name

    /**
     * Constructor
     */
    public ComparisonPair(String control, String treatment) {
        this.control = control;
        this.treatment = treatment;
    }

    public String getControl() {
        return control;
    }

    public void setControl(String control) {
        this.control = control;
    }

    public String getTreatment() {
        return treatment;
    }

    public void setTreatment(String treatment) {
        this.treatment = treatment;
    }

    /**
     * Get comparison name in format "Treatment_vs_Control"
     */
    public String getComparisonName() {
        return treatment + "_vs_" + control;
    }

    @Override
    public String toString() {
        return getComparisonName();
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        ComparisonPair that = (ComparisonPair) o;
        return Objects.equals(control, that.control) &&
               Objects.equals(treatment, that.treatment);
    }

    @Override
    public int hashCode() {
        return Objects.hash(control, treatment);
    }
}
