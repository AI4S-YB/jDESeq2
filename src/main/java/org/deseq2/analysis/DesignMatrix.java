package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.data.DESeqDataSet;
import org.deseq2.math.MatrixUtils;

import java.util.*;

/**
 * Design matrix construction for DESeq2 analysis.
 * Handles formula parsing and matrix creation.
 */
public class DesignMatrix {

    /**
     * Creates design matrix for simple two-group comparison (~condition).
     *
     * @param dds DESeqDataSet
     * @return design matrix (samples x coefficients)
     */
    public static RealMatrix createSimpleDesignMatrix(DESeqDataSet dds) {
        // For design ~condition with two levels:
        // Intercept + treatment effect

        List<String> conditions = dds.getColData().getFactor("condition");
        if (conditions == null) {
            throw new IllegalArgumentException("Design must include 'condition' factor");
        }

        // Get unique levels (sorted)
        List<String> levels = new ArrayList<>(new LinkedHashSet<>(conditions));

        if (levels.size() != 2) {
            throw new IllegalArgumentException(
                "Simple design matrix currently supports only two-level factors");
        }

        int numSamples = conditions.size();
        double[][] design = new double[numSamples][2];

        // Column 0: Intercept (all 1s)
        // Column 1: Treatment indicator (0 for control, 1 for treated)
        String controlLevel = levels.get(0); // First level is reference

        for (int i = 0; i < numSamples; i++) {
            design[i][0] = 1.0; // Intercept
            design[i][1] = conditions.get(i).equals(controlLevel) ? 0.0 : 1.0;
        }

        return MatrixUtils.createMatrix(design);
    }

    /**
     * Gets column names for design matrix.
     *
     * @param dds DESeqDataSet
     * @return array of column names
     */
    public static String[] getDesignMatrixColumnNames(DESeqDataSet dds) {
        List<String> conditions = dds.getColData().getFactor("condition");
        List<String> levels = new ArrayList<>(new LinkedHashSet<>(conditions));

        String[] names = new String[2];
        names[0] = "Intercept";
        names[1] = "condition_" + levels.get(1) + "_vs_" + levels.get(0);

        return names;
    }

    /**
     * Creates design matrix for intercept-only model (~1).
     *
     * @param numSamples number of samples
     * @return design matrix with single column of 1s
     */
    public static RealMatrix createInterceptOnlyDesignMatrix(int numSamples) {
        double[][] design = new double[numSamples][1];
        for (int i = 0; i < numSamples; i++) {
            design[i][0] = 1.0;
        }
        return MatrixUtils.createMatrix(design);
    }

    /**
     * R model.matrix semantics for an additive formula (~f1 + f2 + ...):
     * intercept column, then for each factor (in formula order) one
     * treatment-coded indicator per NON-reference level. R orders factor
     * levels alphabetically; the FIRST level is the reference.
     *
     * @param annotation per-sample factor values; annotation[s][k] is sample
     *                   s's level of factor k
     * @param nFactors   number of factors to include (prefix of annotation)
     * @return the design matrix (m x (1 + sum(levels_k - 1)))
     */
    public static org.apache.commons.math3.linear.RealMatrix createFormulaDesignMatrix(
            String[][] annotation, int nFactors) {
        int m = annotation.length;
        java.util.List<double[]> cols = new java.util.ArrayList<>();
        java.util.List<String> colNames = new java.util.ArrayList<>();
        cols.add(new double[m]);
        for (int s = 0; s < m; s++) {
            cols.get(0)[s] = 1.0;
        }
        colNames.add("Intercept");
        for (int k = 0; k < nFactors; k++) {
            // alphabetical unique levels (R's factor() ordering)
            java.util.TreeSet<String> levels = new java.util.TreeSet<>();
            for (String[] aSample : annotation) {
                levels.add(aSample[k]);
            }
            java.util.List<String> lv = new java.util.ArrayList<>(levels);
            for (int li = 1; li < lv.size(); li++) {
                double[] col = new double[m];
                for (int s = 0; s < m; s++) {
                    col[s] = annotation[s][k].equals(lv.get(li)) ? 1.0 : 0.0;
                }
                cols.add(col);
                colNames.add("factor" + k + "_" + lv.get(li));
            }
        }
        double[][] design = new double[m][cols.size()];
        for (int s = 0; s < m; s++) {
            for (int j = 0; j < cols.size(); j++) {
                design[s][j] = cols.get(j)[s];
            }
        }
        lastColumnNames = colNames.toArray(new String[0]);
        return MatrixUtils.createMatrix(design);
    }

    /** Column names of the last createFormulaDesignMatrix call. */
    public static String[] lastFormulaColumnNames() {
        return lastColumnNames;
    }

    /**
     * R model.matrix(~stage + genotype + stage:genotype) for a 2-factor
     * design: intercept, additive treatment-coded columns per factor, then
     * interaction columns (product of the corresponding non-reference
     * indicators). Column order matches R's model.matrix for default
     * contrasts. levels per factor sorted alphabetically; first = reference.
     *
     * @param annotation per-sample factor values [sample][factor]
     */
    public static org.apache.commons.math3.linear.RealMatrix createInteractionDesignMatrix(
            String[][] annotation) {
        int m = annotation.length;
        int nF = annotation[0].length;
        // per factor: sorted levels, non-reference indicator columns
        java.util.List<String[]> factorLevels = new java.util.ArrayList<>();
        for (int k = 0; k < nF; k++) {
            java.util.TreeSet<String> lv = new java.util.TreeSet<>();
            for (String[] row : annotation) lv.add(row[k]);
            factorLevels.add(lv.toArray(new String[0]));
        }
        // additive columns: (levels_k - 1) per factor
        java.util.List<double[]> cols = new java.util.ArrayList<>();
        java.util.List<String> names = new java.util.ArrayList<>();
        cols.add(new double[m]);
        for (int s = 0; s < m; s++) cols.get(0)[s] = 1.0;
        names.add("Intercept");
        for (int k = 0; k < nF; k++) {
            String[] lv = factorLevels.get(k);
            for (int li = 1; li < lv.length; li++) {
                double[] col = new double[m];
                for (int s = 0; s < m; s++) col[s] = annotation[s][k].equals(lv[li]) ? 1 : 0;
                cols.add(col);
                names.add("f" + k + "_" + lv[li]);
            }
        }
        // interaction columns: for the LAST two factors, product of each
        // non-reference indicator pair (R: stage:genotype terms)
        int fA = nF - 2, fB = nF - 1;
        String[] lvA = factorLevels.get(fA), lvB = factorLevels.get(fB);
        int addA = lvA.length - 1, addB = lvB.length - 1;
        int baseA = 1; // column offset of factor A's first non-ref indicator
        for (int ia = 0; ia < addA; ia++) {
            for (int ib = 0; ib < addB; ib++) {
                int colA = baseA + ia;          // absolute column of fA indicator
                int colB = baseA + addA + ib;   // absolute column of fB indicator
                double[] col = new double[m];
                for (int s = 0; s < m; s++) {
                    col[s] = cols.get(colA)[s] * cols.get(colB)[s];
                }
                cols.add(col);
                names.add(names.get(colA) + ":" + names.get(colB));
            }
        }
        double[][] design = new double[m][cols.size()];
        for (int s = 0; s < m; s++) {
            for (int j = 0; j < cols.size(); j++) design[s][j] = cols.get(j)[s];
        }
        lastColumnNames = names.toArray(new String[0]);
        return MatrixUtils.createMatrix(design);
    }

    private static String[] lastColumnNames = new String[0];
}
