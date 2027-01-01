package org.deseq2;

import org.deseq2.analysis.DESeqResults;
import org.deseq2.analysis.GeneralDesignAnalysis;
import org.deseq2.analysis.ModelFormula;
import org.deseq2.analysis.RCompatWriter;
import org.deseq2.analysis.WaldHypothesis;
import org.deseq2.math.RDecimal;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * DESeq2 1.34.0 {@code DESeq()} and {@code results()} for any design the
 * formula grammar of {@link ModelFormula} covers, with an optional
 * gene-by-sample normalization-factor matrix and observation weights.
 *
 * Usage: java -cp deseq2-pure-java.jar org.deseq2.GeneralDesignCLI
 *          COUNTS.csv SAMPLE_INFO.csv FORMULA OUTPUT_DIR
 * <pre>
 *   COUNTS.csv      genes x samples, first column the gene identifier
 *   SAMPLE_INFO.csv one row per sample (first column), one column per variable;
 *                   a column of numbers only is a covariate, anything else a factor
 *   FORMULA         R formula over the sample variables, e.g. "~batch+condition"
 * </pre>
 * Options (-D): deseq2.normMatrix=FILE (genes x samples, same names as the
 * counts), deseq2.weights=FILE (genes x samples, non-negative),
 * deseq2.sizeFactors=FILE ("sample,value" per line), deseq2.sfType=ratio|poscounts,
 * deseq2.fitType=parametric|local|mean, deseq2.coef=RESULTS_NAME (default: the
 * last coefficient, or last level against first one without an intercept),
 * deseq2.contrast=v1,v2,... (one number per coefficient, R's units),
 * factor,numerator,denominator (results(contrast = c("factor", "a", "b")))
 * or list:coef+coef~coef (results(contrast = list(...)), with
 * deseq2.listValues=v1,v2, default 1,-1),
 * deseq2.lrt.reduced=FORMULA, deseq2.useT, deseq2.useT.df, deseq2.lfcThreshold,
 * deseq2.altHypothesis, deseq2.cooksCutoff, deseq2.independentFiltering,
 * deseq2.alpha, deseq2.minReplicatesForReplace.
 *
 * Writes general_results.csv, general_dispersions.csv and (without a
 * normalization matrix) general_size_factors.csv into OUTPUT_DIR.
 */
public final class GeneralDesignCLI {

    private GeneralDesignCLI() {
    }

    public static void main(String[] args) throws IOException {
        new GeneralDesignCLI().run(args);
    }

    void run(String[] args) throws IOException {
        if (args.length != 4) {
            throw new IllegalArgumentException(
                    "Usage: GeneralDesignCLI COUNTS.csv SAMPLE_INFO.csv FORMULA OUTPUT_DIR");
        }
        CliOptions.check("GeneralDesignCLI", "deseq2.alpha", "deseq2.altHypothesis", "deseq2.coef",
                "deseq2.contrast", "deseq2.cooksCutoff", "deseq2.csv.profile", "deseq2.fitType",
                "deseq2.independentFiltering", "deseq2.lfcThreshold", "deseq2.listValues", "deseq2.lrt.reduced",
                "deseq2.minReplicatesForReplace", "deseq2.normMatrix", "deseq2.sfType", "deseq2.sizeFactors",
                "deseq2.useT", "deseq2.useT.df", "deseq2.weights");
        Map<String, Object> data = DESeqAnalysis.readCountMatrix(args[0]);
        @SuppressWarnings("unchecked") List<String> geneNames = (List<String>) data.get("geneNames");
        @SuppressWarnings("unchecked") List<String> sampleNames = (List<String>) data.get("sampleNames");
        int[][] counts = (int[][]) data.get("countMatrix");
        ModelFormula.Table table = tableFor(args[1], sampleNames);
        String formula = args[2].trim();
        ModelFormula.Design full = ModelFormula.compile(formula, table);
        int m = sampleNames.size();
        int p = full.names.length;
        if (p == 0) {
            throw new IllegalArgumentException("The design must have at least one column");
        }
        checkFullRank(full.matrix);
        System.out.println("Design: " + formula + " -> " + p + " coefficients: " + String.join(", ", full.resultsNames));

        GeneralDesignAnalysis.Config cfg = new GeneralDesignAnalysis.Config();
        cfg.counts = counts;
        cfg.modelMatrix = full.matrix;
        cfg.modelMatrixNames = full.resultsNames;
        cfg.geneNames = geneNames;
        cfg.sampleNames = sampleNames;
        cfg.normalizationFactors = System.getProperty("deseq2.normMatrix") == null ? null
                : matrix(System.getProperty("deseq2.normMatrix"), geneNames, sampleNames, "normMatrix", false);
        if (cfg.normalizationFactors == null && System.getProperty("deseq2.sizeFactors") != null) {
            cfg.sizeFactors = vector(System.getProperty("deseq2.sizeFactors"), sampleNames);
        }
        cfg.sfType = System.getProperty("deseq2.sfType", "ratio");
        if (!cfg.sfType.equals("ratio") && !cfg.sfType.equals("poscounts")) {
            throw new IllegalArgumentException("Expected sfType=ratio or poscounts");
        }
        cfg.weights = System.getProperty("deseq2.weights") == null ? null
                : matrix(System.getProperty("deseq2.weights"), geneNames, sampleNames, "weights", true);
        cfg.fitType = System.getProperty("deseq2.fitType", "parametric");
        WaldHypothesis.fromProperties();          // validates the three properties
        cfg.useT = Boolean.parseBoolean(System.getProperty("deseq2.useT", "false"));
        cfg.lfcThreshold = Double.parseDouble(System.getProperty("deseq2.lfcThreshold", "0"));
        cfg.altHypothesis = System.getProperty("deseq2.altHypothesis", "greaterAbs");
        cfg.alpha = Double.parseDouble(System.getProperty("deseq2.alpha", "0.1"));
        cfg.independentFiltering = !"false".equals(System.getProperty("deseq2.independentFiltering"));
        String cutoff = System.getProperty("deseq2.cooksCutoff");
        if (cutoff != null && !cutoff.isEmpty()) {
            cfg.cooksCutoff = "false".equalsIgnoreCase(cutoff) || cutoff.equals("Inf")
                    ? Double.POSITIVE_INFINITY : Double.parseDouble(cutoff);
        }
        cfg.minReplicatesForReplace = Integer.parseInt(System.getProperty("deseq2.minReplicatesForReplace", "7"));
        // results() applies its low-count-outlier heuristic only to a formula
        // with a single two-level factor
        List<ModelFormula.Variable> allVars = variablesInOrder(formula, table);
        cfg.twoLevelHeuristic = allVars.size() == 1 && !allVars.get(0).numeric
                && allVars.get(0).levels.length == 2;

        String coef = System.getProperty("deseq2.coef");
        String contrast = System.getProperty("deseq2.contrast");
        String reduced = System.getProperty("deseq2.lrt.reduced");
        if (coef != null && contrast != null) {
            throw new IllegalArgumentException("Give either deseq2.coef or deseq2.contrast, not both");
        }
        if (reduced != null && cfg.useT) {
            throw new IllegalArgumentException("An LRT takes no t distribution");
        }
        if (reduced != null && (cfg.lfcThreshold != 0 || !cfg.altHypothesis.equals("greaterAbs"))) {
            throw new IllegalArgumentException("tests of log fold change above or below a theshold must be Wald tests.");
        }
        if (contrast != null && contrast.startsWith("list:")) {
            listContrast(cfg, full, contrast.substring(5).trim(), System.getProperty("deseq2.listValues"));
        } else if (contrast != null) {
            String[] tokens = Arrays.stream(contrast.split(",", -1)).map(String::trim).toArray(String[]::new);
            cfg.contrast = numericOrNull(tokens);
            if (cfg.contrast == null) {
                characterContrast(cfg, full, table, allVars, tokens);
            } else if (cfg.contrast.length != p) {
                throw new IllegalArgumentException(
                        "numeric contrast vector should have one element for every element of 'resultsNames(object)'");
            } else if (Arrays.stream(cfg.contrast).allMatch(v -> v == 0)) {
                throw new IllegalArgumentException("numeric contrast vector cannot have all elements equal to 0");
            }
        } else if (coef != null) {
            cfg.coefIndex = Arrays.asList(full.resultsNames).indexOf(coef);
            if (cfg.coefIndex < 0) throw new IllegalArgumentException("Unknown coefficient: " + coef);
        } else if (reduced == null && !full.intercept && allTermsSimple(formula)) {
            // results(): without an intercept (and no interactions) the default
            // table is the last level against the first one of the last variable
            ModelFormula.Variable last = allVars.get(allVars.size() - 1);
            if (!last.numeric) {
                characterContrast(cfg, full, table, allVars,
                        new String[]{last.name, last.levels[last.levels.length - 1], last.levels[0]});
            }
        }
        if (reduced != null) {
            ModelFormula.Design small = ModelFormula.compile(reduced.trim(), table);
            if (small.names.length >= p) {
                throw new IllegalArgumentException(
                        "the number of columns of 'full' should be more than the number of columns of 'reduced'");
            }
            checkFullRank(small.matrix);
            cfg.lrt = true;
            cfg.reducedMatrix = small.matrix;
        }

        GeneralDesignAnalysis.Analysis analysis = GeneralDesignAnalysis.run(cfg);
        analysis.results = GeneralDesignAnalysis.results(analysis, cfg);
        writeResults(new File(args[3]), geneNames, sampleNames, analysis);
        System.out.println("Done: " + analysis.numGenes + " genes, " + m + " samples, "
                + (cfg.lrt ? "LRT" : "Wald") + " test"
                + (analysis.refitHappened ? ", outliers replaced" : ""));
    }

    /** DESeq2 checkFullRank: qr()$rank is LINPACK dqrdc2 with tolerance 1e-7. */
    static void checkFullRank(double[][] matrix) {
        int m = matrix.length;
        int p = matrix[0].length;
        double[][] a = new double[m][p];
        for (int s = 0; s < m; s++) System.arraycopy(matrix[s], 0, a[s], 0, p);
        int rank = org.deseq2.math.LinpackRef.dqrdc2(a, m, p, 1e-7, new double[p], new int[p], new double[p][2]);
        if (rank >= p) return;
        boolean zeroColumn = false;
        for (int j = 0; j < p && !zeroColumn; j++) {
            zeroColumn = true;
            for (int s = 0; s < m; s++) zeroColumn &= matrix[s][j] == 0.0;
        }
        throw new IllegalStateException("the model matrix is not full rank, so the model cannot be fit as specified.\n  "
                + (zeroColumn
                ? "Levels or combinations of levels without any samples have resulted in\n  column(s) of zeros in the model matrix.\n\n  Please read the vignette section 'Model matrix not full rank':\n\n  vignette('DESeq2')"
                : "One or more variables or interaction terms in the design formula are linear\n  combinations of the others and must be removed.\n\n  Please read the vignette section 'Model matrix not full rank':\n\n  vignette('DESeq2')"));
    }

    /** The sample table in the column order of the counts. */
    static ModelFormula.Table tableFor(String file, List<String> sampleNames) throws IOException {
        List<String[]> rows = readDelimited(file);
        if (rows.size() - 1 != sampleNames.size()) {
            throw new IllegalArgumentException("sample info must have exactly one row per count column");
        }
        Map<String, String[]> bySample = new LinkedHashMap<>();
        for (int r = 1; r < rows.size(); r++) {
            if (rows.get(r).length == 0 || bySample.put(rows.get(r)[0].trim(), rows.get(r)) != null) {
                throw new IllegalArgumentException("empty or duplicate sample in " + file);
            }
        }
        List<String[]> ordered = new ArrayList<>();
        ordered.add(rows.get(0));
        for (String sample : sampleNames) {
            String[] row = bySample.get(sample);
            if (row == null) throw new IllegalArgumentException("sample info lacks the count column " + sample);
            ordered.add(row);
            bySample.remove(sample);
        }
        if (!bySample.isEmpty()) throw new IllegalArgumentException("sample info has rows outside the count columns");
        return ModelFormula.parseTable(ordered);
    }

    /** Comma or tab separated rows; the separator is a tab when the header has one. */
    static List<String[]> readDelimited(String file) throws IOException {
        List<String[]> rows = new ArrayList<>();
        try (BufferedReader br = new BufferedReader(new FileReader(file))) {
            String line;
            boolean tab = false;
            while ((line = br.readLine()) != null) {
                if (line.isEmpty()) continue;
                if (rows.isEmpty()) tab = line.indexOf('\t') >= 0;
                rows.add(line.split(tab ? "\t" : ",", -1));
            }
        }
        if (rows.isEmpty()) throw new IllegalArgumentException("Empty file: " + file);
        return rows;
    }

    /** A genes x samples file in the row and column order of the counts. */
    static double[][] matrix(String file, List<String> geneNames, List<String> sampleNames,
                             String option, boolean nonNegative) throws IOException {
        List<String[]> rows = readDelimited(file);
        Map<Integer, Integer> columnOf = new LinkedHashMap<>();
        for (int c = 1; c < rows.get(0).length; c++) {
            int index = sampleNames.indexOf(rows.get(0)[c].trim());
            if (index < 0 || columnOf.put(index, c) != null) {
                throw new IllegalArgumentException(option + " columns must be the count columns: " + file);
            }
        }
        if (columnOf.size() != sampleNames.size()) {
            throw new IllegalArgumentException(option + " must have every count column: " + file);
        }
        Map<String, String[]> byGene = new LinkedHashMap<>();
        for (int r = 1; r < rows.size(); r++) {
            String[] row = rows.get(r);
            if (row.length != rows.get(0).length || byGene.put(row[0].trim(), row) != null) {
                throw new IllegalArgumentException("ragged or duplicate row in " + file);
            }
        }
        double[][] out = new double[geneNames.size()][sampleNames.size()];
        for (int g = 0; g < geneNames.size(); g++) {
            String[] row = byGene.remove(geneNames.get(g));
            if (row == null) throw new IllegalArgumentException(option + " lacks the gene " + geneNames.get(g));
            for (int s = 0; s < sampleNames.size(); s++) {
                double value = RDecimal.parse(row[columnOf.get(s)].trim());
                if (!Double.isFinite(value) || value < 0 || (!nonNegative && value == 0)) {
                    throw new IllegalArgumentException(option
                            + (nonNegative ? " entries must be finite and non-negative: "
                                           : " entries must be finite and positive: ") + file);
                }
                out[g][s] = value;
            }
        }
        if (!byGene.isEmpty()) throw new IllegalArgumentException(option + " has genes outside the counts: " + file);
        return out;
    }

    /** "sample,value" per line. */
    static double[] vector(String file, List<String> sampleNames) throws IOException {
        Map<String, Double> bySample = new LinkedHashMap<>();
        for (String[] row : readDelimited(file)) {
            if (row.length != 2 || bySample.put(row[0].trim(), Double.parseDouble(row[1].trim())) != null) {
                throw new IllegalArgumentException("size factors need one 'sample,value' per line: " + file);
            }
        }
        double[] out = new double[sampleNames.size()];
        for (int s = 0; s < out.length; s++) {
            Double value = bySample.remove(sampleNames.get(s));
            if (value == null) throw new IllegalArgumentException("size factors lack the sample " + sampleNames.get(s));
            out[s] = value;
        }
        if (!bySample.isEmpty()) throw new IllegalArgumentException("size factors have samples outside the counts: " + file);
        return out;
    }

    private static void writeResults(File dir, List<String> geneNames, List<String> sampleNames,
                                     GeneralDesignAnalysis.Analysis a) throws IOException {
        if (!dir.exists() && !dir.mkdirs()) throw new IOException("Cannot create output directory: " + dir);
        String prefix = new File(dir, "general").getPath();
        DESeqResults r = a.results;
        List<String[]> rows = new ArrayList<>();
        for (int i = 0; i < geneNames.size(); i++) {
            rows.add(new String[]{geneNames.get(i), RCompatWriter.formatG17(r.getBaseMean()[i]),
                    RCompatWriter.formatG17(r.getLog2FoldChange()[i]), RCompatWriter.formatG17(r.getLfcSE()[i]),
                    RCompatWriter.formatG17(r.getWaldStatistic()[i]), RCompatWriter.formatG17(r.getPvalue()[i]),
                    RCompatWriter.formatG17(r.getPadj()[i])});
        }
        RCompatWriter.writeCsv(prefix + "_results.csv", "gene,baseMean,log2FoldChange,lfcSE,stat,pvalue,padj", rows);
        rows = new ArrayList<>();
        for (int i = 0; i < geneNames.size(); i++) {
            rows.add(new String[]{geneNames.get(i), RCompatWriter.formatG17(a.dispGeneEst[i]),
                    RCompatWriter.formatG17(a.dispFit[i]), RCompatWriter.formatG17(a.dispMAP[i]),
                    RCompatWriter.formatDispersionOutlier(a.dispOutlier[i], Double.isNaN(a.dispGeneEst[i]))});
        }
        RCompatWriter.writeCsv(prefix + "_dispersions.csv", "gene,dispGeneEst,dispFit,dispMAP,dispOutlier", rows);
        if (a.normalizationFactors == null) {
            rows = new ArrayList<>();
            for (int s = 0; s < sampleNames.size(); s++) {
                rows.add(new String[]{sampleNames.get(s), RCompatWriter.formatG17(a.sizeFactors[s])});
            }
            RCompatWriter.writeCsv(prefix + "_size_factors.csv", "sample,sizeFactors", rows);
        }
    }

    /** The variables in all.vars() order: first appearance in the formula. */
    static List<ModelFormula.Variable> variablesInOrder(String formula, ModelFormula.Table table) {
        List<ModelFormula.Variable> out = new ArrayList<>();
        for (String token : formula.split("[^A-Za-z0-9._]+")) {
            if (token.isEmpty() || token.equals("0") || token.equals("1")) continue;
            ModelFormula.Variable v = table.variable(token);
            if (v != null && !out.contains(v)) out.add(v);
        }
        return out;
    }

    /**
     * results(contrast = list(numerator, denominator), listValues): a numeric
     * contrast that puts listValues[1] on the named numerator coefficients
     * and listValues[2] on the named denominator ones. Names are joined with
     * '+' and the two sides with '~'; the denominator may be omitted.
     */
    static void listContrast(GeneralDesignAnalysis.Config cfg, ModelFormula.Design full, String spec,
                             String values) {
        double[] listValues = {1.0, -1.0};
        if (values != null) {
            String[] parts = values.split(",", -1);
            listValues = parts.length == 2 ? numericOrNull(Arrays.stream(parts).map(String::trim).toArray(String[]::new)) : null;
            if (listValues == null) {
                throw new IllegalArgumentException("length(listValues) == 2 & is.numeric(listValues) is not TRUE");
            }
            if (!(listValues[0] > 0 && listValues[1] < 0)) {
                throw new IllegalArgumentException("listValues[1] > 0 & listValues[2] < 0 is not TRUE");
            }
        }
        String[] sides = spec.split("~", -1);
        if (sides.length > 2) {
            throw new IllegalArgumentException("'contrast', as a list, should have length 2, or, if length 1,\n"
                    + "an empty vector will be added for the second element.\n"
                    + "see the manual page of ?results for more information");
        }
        List<String> numerator = sideNames(sides[0]);
        List<String> denominator = sides.length > 1 ? sideNames(sides[1]) : new ArrayList<>();
        List<String> names = Arrays.asList(full.resultsNames);
        if (!names.containsAll(numerator) || !names.containsAll(denominator)) {
            throw new IllegalArgumentException(
                    "all elements of the contrast as a list of length 2 should be elements of 'resultsNames(object)'");
        }
        for (String name : numerator) {
            if (denominator.contains(name)) {
                throw new IllegalArgumentException("elements in the contrast list should only appear in the numerator"
                        + " (first element of contrast list)\nor the denominator (second element of contrast list),"
                        + " but not both");
            }
        }
        if (numerator.isEmpty() && denominator.isEmpty()) {
            throw new IllegalArgumentException(
                    "one of the two elements in the list should be a character vector of non-zero length");
        }
        // R assigns the numerator first, then the denominator (they cannot overlap)
        double[] numeric = new double[full.names.length];
        for (int j = 0; j < numeric.length; j++) {
            if (numerator.contains(names.get(j))) numeric[j] = listValues[0];
            if (denominator.contains(names.get(j))) numeric[j] = listValues[1];
        }
        cfg.contrast = numeric;
    }

    private static List<String> sideNames(String side) {
        List<String> out = new ArrayList<>();
        for (String token : side.split("\\+", -1)) {
            if (!token.trim().isEmpty()) out.add(token.trim());
        }
        return out;
    }

    /** No interaction term: every '*' and ':' operator is absent. */
    static boolean allTermsSimple(String formula) {
        return formula.indexOf(':') < 0 && formula.indexOf('*') < 0;
    }

    /** The tokens as doubles when every one is a plain number, else null. */
    static double[] numericOrNull(String[] tokens) {
        for (String token : tokens) {
            if (!token.matches("[+-]?(\\d+\\.?\\d*|\\.\\d+)([eE][+-]?\\d+)?")) return null;
        }
        return Arrays.stream(tokens).mapToDouble(Double::parseDouble).toArray();
    }

    /**
     * Indices of the samples whose level is one of the two compared levels
     * (contrastAllZeroCharacter's {@code cts[, f %in% c(num, denom)]}): both
     * level names are validated by the caller's resultsNames checks.
     */
    private static int[] samplesInLevels(ModelFormula.Variable factor, String num, String denom) {
        int codeNum = -1, codeDen = -1;
        for (int k = 0; k < factor.levels.length; k++) {
            if (factor.levels[k].equals(num)) codeNum = k;
            if (factor.levels[k].equals(denom)) codeDen = k;
        }
        if (codeNum < 0 || codeDen < 0) {
            throw new IllegalArgumentException(num + " and " + denom + " should be levels of " + factor.name);
        }
        List<Integer> picked = new ArrayList<>();
        for (int s = 0; s < factor.codes.length; s++) {
            if (factor.codes[s] == codeNum || factor.codes[s] == codeDen) {
                picked.add(s);
            }
        }
        int[] out = new int[picked.size()];
        for (int i = 0; i < out.length; i++) {
            out[i] = picked.get(i);
        }
        return out;
    }

    /**
     * results(contrast = c("factor", "numerator", "denominator")) as
     * cleanContrast resolves it: a stored coefficient whenever the numerator
     * or the denominator is the reference level — with an intercept, or
     * without one when the factor is not the first variable of the design
     * (noInterceptPullCoef) — at -1 times it when the numerator is the
     * reference level; otherwise a +1/-1 numeric contrast.
     */
    static void characterContrast(GeneralDesignAnalysis.Config cfg, ModelFormula.Design full,
                                  ModelFormula.Table table, List<ModelFormula.Variable> allVars,
                                  String[] tokens) {
        if (tokens.length != 3) {
            throw new IllegalArgumentException("'contrast', as a character vector of length 3, should have the form:\n"
                    + "contrast = c('factorName','numeratorLevel','denominatorLevel'),\n"
                    + "see the manual page of ?results for more information");
        }
        if (tokens[1].equals(tokens[2])) {
            throw new IllegalArgumentException(tokens[1] + " and " + tokens[2] + " should be different level names");
        }
        ModelFormula.Variable factor = table.variable(tokens[0]);
        if (factor == null) {
            throw new IllegalArgumentException(tokens[0] + " should be the name of a factor in the colData of the DESeqDataSet");
        }
        if (factor.numeric) throw new IllegalArgumentException(tokens[0] + " is not a factor, see ?results");
        String num = tokens[1], denom = tokens[2], base = factor.levels[0];
        boolean pullCoef = !full.intercept && !allVars.isEmpty() && factor != allVars.get(0)
                && (base.equals(num) || base.equals(denom));
        if (full.intercept || pullCoef) {
            boolean swapped = num.equals(base);
            if (swapped || denom.equals(base)) {
                String other = swapped ? denom : num;
                String name = ModelFormula.makeNames(pullCoef ? factor.name + other
                        : factor.name + "_" + other + "_vs_" + base);
                int index = Arrays.asList(full.resultsNames).indexOf(name);
                if (index < 0) {
                    throw new IllegalArgumentException("as " + (swapped ? num : denom) + " is the reference level, was expecting "
                            + name + " to be present in 'resultsNames(object)'");
                }
                cfg.coefIndex = index;
                cfg.coefSign = swapped ? -1.0 : 1.0;
                // cleanContrast keeps the character all-zero rule for the pull
                // cases (results.R 902-905): the counts of BOTH compared levels
                // decide which genes report the zero row
                cfg.characterContrastSamples = samplesInLevels(factor, num, denom);
                return;
            }
        }
        // a +1/-1 contrast: on the renamed columns when the reference level
        // has its own comparison, else on the factorLevel ones
        String numColumn = ModelFormula.makeNames(full.intercept || pullCoef
                ? factor.name + "_" + num + "_vs_" + base : factor.name + num);
        String denomColumn = ModelFormula.makeNames(full.intercept || pullCoef
                ? factor.name + "_" + denom + "_vs_" + base : factor.name + denom);
        List<String> names = Arrays.asList(full.resultsNames);
        if (!names.contains(numColumn) || !names.contains(denomColumn)) {
            throw new IllegalArgumentException(full.intercept || pullCoef
                    ? num + " and " + denom + " should be levels of " + factor.name + " such that "
                      + numColumn + " and " + denomColumn + " are contained in 'resultsNames(object)'"
                    : factor.name + num + " and " + factor.name + denom + " are expected to be in resultsNames(object)'");
        }
        double[] numeric = new double[full.names.length];
        for (int j = 0; j < numeric.length; j++) {
            // R assigns the numerator first, so a column named by both ends at -1
            if (names.get(j).equals(numColumn)) numeric[j] = 1.0;
            if (names.get(j).equals(denomColumn)) numeric[j] = -1.0;
        }
        cfg.contrast = numeric;
    }
}
