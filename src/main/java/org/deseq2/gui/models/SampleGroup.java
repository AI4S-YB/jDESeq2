package org.deseq2.gui.models;

import java.awt.Color;
import java.util.*;

/**
 * Represents a group of samples with the same condition
 */
public class SampleGroup {

    private String name;
    private List<String> samples;
    private Color color;

    /**
     * Constructor
     */
    public SampleGroup(String name) {
        this.name = name;
        this.samples = new ArrayList<>();
        this.color = generateColor();
    }

    /**
     * Constructor with color
     */
    public SampleGroup(String name, Color color) {
        this.name = name;
        this.samples = new ArrayList<>();
        this.color = color;
    }

    public String getName() {
        return name;
    }

    public void setName(String name) {
        this.name = name;
    }

    public List<String> getSamples() {
        return new ArrayList<>(samples);
    }

    public void addSample(String sampleId) {
        if (!samples.contains(sampleId)) {
            samples.add(sampleId);
        }
    }

    public void removeSample(String sampleId) {
        samples.remove(sampleId);
    }

    public boolean containsSample(String sampleId) {
        return samples.contains(sampleId);
    }

    public int getSampleCount() {
        return samples.size();
    }

    public Color getColor() {
        return color;
    }

    public void setColor(Color color) {
        this.color = color;
    }

    /**
     * Generate a random color for this group
     */
    private Color generateColor() {
        Random rand = new Random();
        float hue = rand.nextFloat();
        float saturation = 0.6f + rand.nextFloat() * 0.2f; // 0.6-0.8
        float brightness = 0.8f + rand.nextFloat() * 0.2f; // 0.8-1.0
        return Color.getHSBColor(hue, saturation, brightness);
    }

    @Override
    public String toString() {
        return name + " (" + samples.size() + " samples)";
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        SampleGroup that = (SampleGroup) o;
        return Objects.equals(name, that.name);
    }

    @Override
    public int hashCode() {
        return Objects.hash(name);
    }
}
