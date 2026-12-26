package org.deseq2.data;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;

/** Three-file CLI and Swing importer. The integer-only corpus CLI has a different contract. */
public final class CountMatrixInput {
    public final List<String> genes;
    public final List<String> samples;
    public final int[][] counts;
    public final int roundedValues;
    public final Object[][] preview;

    private CountMatrixInput(List<String> genes, List<String> samples, List<int[]> rows,
                             int roundedValues, List<String[]> preview) {
        this.genes = genes;
        this.samples = samples;
        this.counts = rows.toArray(new int[0][]);
        this.roundedValues = roundedValues;
        this.preview = preview.toArray(new Object[0][]);
    }

    public static CountMatrixInput read(Path path, String separator, int previewRows) throws IOException {
        List<String> genes = new ArrayList<>(), samples = new ArrayList<>();
        List<int[]> rows = new ArrayList<>();
        List<String[]> preview = new ArrayList<>();
        Set<String> seen = new HashSet<>();
        int roundedValues = 0;
        try (BufferedReader in = Files.newBufferedReader(path)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Empty count matrix");
            if (header.startsWith("\ufeff")) header = header.substring(1);
            if ("auto".equals(separator)) {
                long commas = header.chars().filter(c -> c == ',').count();
                long tabs = header.chars().filter(c -> c == '\t').count();
                separator = tabs > commas ? "\t" : ",";
            }
            if (!",".equals(separator) && !"\t".equals(separator)) {
                throw new IllegalArgumentException("Expected comma or tab separator");
            }
            Pattern delimiter = Pattern.compile(Pattern.quote(separator));
            String[] names = fields(header, separator.charAt(0), delimiter);
            if (names.length < 2) throw new IOException("No count columns");
            for (int i = 1; i < names.length; i++) {
                String name = names[i].trim();
                if (name.isEmpty() || !seen.add(name)) throw new IOException("Blank or duplicate sample: " + name);
                samples.add(name);
            }
            seen.clear();
            int number = 1;
            for (String line; (line = in.readLine()) != null;) {
                number++;
                if (line.isBlank()) continue;
                String[] parts = fields(line, separator.charAt(0), delimiter);
                String gene = parts[0].trim();
                if (parts.length != names.length) throw new IOException("Malformed count row at line " + number);
                if (gene.isEmpty() || !seen.add(gene)) throw new IOException("Blank or duplicate gene: " + gene);
                int[] row = new int[samples.size()];
                for (int i = 0; i < row.length; i++) {
                    String token = parts[i + 1].trim();
                    double value;
                    try {
                        value = Double.parseDouble(token);
                    } catch (NumberFormatException e) {
                        throw invalid(number, gene, samples.get(i), token);
                    }
                    double rounded = Math.ceil(value);
                    if (!Double.isFinite(rounded) || rounded < 0 || rounded > Integer.MAX_VALUE) {
                        throw invalid(number, gene, samples.get(i), token);
                    }
                    if (rounded != value) roundedValues++;
                    row[i] = (int) rounded;
                }
                if (preview.size() < previewRows) preview.add(parts);
                genes.add(gene);
                rows.add(row);
            }
        }
        if (rows.isEmpty()) throw new IOException("Count matrix has no data rows");
        return new CountMatrixInput(genes, samples, rows, roundedValues, preview);
    }

    private static IOException invalid(int line, String gene, String sample, String token) {
        return new IOException("Invalid count at line " + line + ", gene " + gene + ", sample " + sample + ": " + token);
    }

    // The workflow accepts single-line fields; reject unmatched quotes instead
    // of splitting a quoted gene identifier into bogus numeric columns.
    private static String[] fields(String line, char delimiter, Pattern pattern) throws IOException {
        if (line.indexOf('"') < 0) return pattern.split(line, -1);
        List<String> fields = new ArrayList<>();
        StringBuilder value = new StringBuilder();
        boolean quoted = false, closed = false;
        for (int i = 0; i < line.length(); i++) {
            char c = line.charAt(i);
            if (!quoted && c == delimiter) {
                fields.add(value.toString());
                value.setLength(0);
                closed = false;
            } else if (c == '"') {
                if (quoted && i + 1 < line.length() && line.charAt(i + 1) == '"') {
                    value.append('"');
                    i++;
                } else if (quoted) {
                    closed = true;
                    quoted = false;
                } else if (value.length() == 0 && !closed) {
                    quoted = true;
                } else throw new IOException("Unexpected quote in count matrix");
            } else if (closed) {
                throw new IOException("Unexpected character after quoted count field");
            } else value.append(c);
        }
        if (quoted) throw new IOException("Unclosed quoted count field");
        fields.add(value.toString());
        return fields.toArray(new String[0]);
    }
}
