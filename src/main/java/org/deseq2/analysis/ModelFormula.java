package org.deseq2.analysis;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/**
 * R model.matrix for the formula grammar DESeq2 designs use: {@code ~} with
 * {@code +}, {@code -}, {@code 0}/{@code 1}, factor and numeric columns and
 * the {@code :} and {@code *} operators (default contrasts, factors with
 * levels in {@code factor()} order). Also names the columns the way
 * {@code resultsNames(dds)} does (DESeq2 core.R nbinomWaldTest and
 * fitNbinomGLMs).
 *
 * Rules, each observed on R 4.1.2:
 * <ul>
 *   <li>terms are ordered by degree, main effects first, each degree in the
 *       order of first appearance; {@code a*b} expands to every non-empty
 *       union of its {@code *}-separated groups;</li>
 *   <li>within a term the first variable varies fastest and the column name
 *       joins the components with {@code :} in the written order;</li>
 *   <li>a factor gets contrast columns (all levels but the first) exactly
 *       when every other variable of the term occurs in an earlier term, and
 *       either the model has an intercept or the term is not the first one
 *       with a factor; otherwise it gets one column per level.</li>
 * </ul>
 */
public final class ModelFormula {

    private ModelFormula() {
    }

    /** A column of the sample table. */
    public static final class Variable {
        public final String name;
        public final boolean numeric;
        /** factor only: levels in factor() order (code points ascending) */
        public final String[] levels;
        /** factor only: 0-based level of every sample */
        public final int[] codes;
        /** numeric only: the value of every sample */
        public final double[] values;

        Variable(String name, String[] levels, int[] codes) {
            this.name = name;
            this.numeric = false;
            this.levels = levels;
            this.codes = codes;
            this.values = null;
        }

        Variable(String name, double[] values) {
            this.name = name;
            this.numeric = true;
            this.levels = null;
            this.codes = null;
            this.values = values;
        }
    }

    /** The parsed sample table: variables in column order, samples in row order. */
    public static final class Table {
        public final String[] samples;
        public final List<Variable> variables;

        Table(String[] samples, List<Variable> variables) {
            this.samples = samples;
            this.variables = variables;
        }

        public Variable variable(String name) {
            for (Variable v : variables) {
                if (v.name.equals(name)) return v;
            }
            return null;
        }
    }

    /** A compiled design. */
    public static final class Design {
        /** samples x p, as R's model.matrix */
        public final double[][] matrix;
        /** colnames(model.matrix) */
        public final String[] names;
        /** the same columns as resultsNames(dds) spells them */
        public final String[] resultsNames;
        /** attr(terms(formula), "intercept") == 1 */
        public final boolean intercept;

        Design(double[][] matrix, String[] names, String[] resultsNames, boolean intercept) {
            this.matrix = matrix;
            this.names = names;
            this.resultsNames = resultsNames;
            this.intercept = intercept;
        }
    }

    private static final class Column {
        final String name;
        final double[] values;

        Column(String name, double[] values) {
            this.name = name;
            this.values = values;
        }
    }

    private static final class Model {
        final List<Variable> vars = new ArrayList<>();
        final List<int[]> terms = new ArrayList<>();
        boolean intercept = true;
    }

    // ---------------------------------------------------------------- table --

    /**
     * Parses a sample table (first row the header, first column the sample
     * identifier). A column is numeric when every entry is a number, as
     * read.csv decides it; anything else, TRUE/FALSE included, is a factor.
     */
    public static Table parseTable(List<String[]> rows) {
        if (rows.size() < 2) throw new IllegalArgumentException("sample info needs a header and at least one sample");
        int width = rows.get(0).length;
        for (String[] row : rows) {
            if (row.length != width) throw new IllegalArgumentException("ragged sample info row");
        }
        String[] header = new String[width - 1];
        System.arraycopy(rows.get(0), 1, header, 0, width - 1);
        String[] samples = new String[rows.size() - 1];
        Set<String> seen = new LinkedHashSet<>();
        for (int s = 0; s < samples.length; s++) {
            samples[s] = rows.get(s + 1)[0].trim();
            if (samples[s].isEmpty() || !seen.add(samples[s])) {
                throw new IllegalArgumentException("empty or duplicate sample: " + samples[s]);
            }
        }
        List<Variable> variables = new ArrayList<>();
        for (int k = 0; k < header.length; k++) {
            String name = header[k].trim();
            if (name.isEmpty()) throw new IllegalArgumentException("empty variable name in sample info");
            String[] column = new String[samples.length];
            boolean numeric = true;
            for (int s = 0; s < samples.length; s++) {
                column[s] = rows.get(s + 1)[k + 1].trim();
                if (!isNumber(column[s])) numeric = false;
            }
            if (numeric) {
                double[] values = new double[samples.length];
                for (int s = 0; s < samples.length; s++) values[s] = Double.parseDouble(column[s]);
                variables.add(new Variable(name, values));
            } else {
                // factor(): the unique values in C.UTF-8 collation, i.e. by code point
                Set<String> unique = new TreeSet<>(ModelFormula::compareCodePoints);
                unique.addAll(Arrays.asList(column));
                List<String> levels = new ArrayList<>(unique);
                String[] lv = levels.toArray(new String[0]);
                int[] codes = new int[samples.length];
                for (int s = 0; s < samples.length; s++) codes[s] = levels.indexOf(column[s]);
                variables.add(new Variable(name, lv, codes));
            }
        }
        return new Table(samples, variables);
    }

    static int compareCodePoints(String a, String b) {
        int i = 0, j = 0;
        while (i < a.length() && j < b.length()) {
            int ca = a.codePointAt(i), cb = b.codePointAt(j);
            if (ca != cb) return Integer.compare(ca, cb);
            i += Character.charCount(ca);
            j += Character.charCount(cb);
        }
        return Integer.compare(a.length() - i, b.length() - j);
    }

    private static boolean isNumber(String token) {
        return token.length() > 0 && token.matches("[+-]?(\\d+\\.?\\d*|\\.\\d+)([eE][+-]?\\d+)?");
    }

    // --------------------------------------------------------------- design --

    /** model.matrix(formula, table) and DESeq2's names for its columns. */
    public static Design compile(String formula, Table table) {
        Model model = parse(formula, table);
        int m = table.samples.length;
        List<Column> columns = new ArrayList<>();
        if (model.intercept) {
            double[] ones = new double[m];
            Arrays.fill(ones, 1.0);
            columns.add(new Column("(Intercept)", ones));
        }
        int firstFactorTerm = -1;
        for (int t = 0; t < model.terms.size() && firstFactorTerm < 0; t++) {
            for (int v : model.terms.get(t)) {
                if (!model.vars.get(v).numeric) {
                    firstFactorTerm = t;
                    break;
                }
            }
        }
        for (int t = 0; t < model.terms.size(); t++) {
            int[] term = model.terms.get(t);
            double[] ones = new double[m];
            Arrays.fill(ones, 1.0);
            build(table, model, t, term, term.length - 1, "", ones, columns, firstFactorTerm);
        }
        double[][] matrix = new double[m][columns.size()];
        for (int c = 0; c < columns.size(); c++) {
            if (columns.get(c).values.length != m) throw new IllegalStateException("bad column");
            for (int s = 0; s < m; s++) matrix[s][c] = columns.get(c).values[s];
        }
        String[] names = new String[columns.size()];
        for (int c = 0; c < names.length; c++) names[c] = columns.get(c).name;
        return new Design(matrix, names, resultsNames(names, formula, table, model.intercept), model.intercept);
    }

    /**
     * The columns of one term. Variables after position {@code j} are already
     * multiplied into {@code base} and spelled in {@code suffix}; variable
     * {@code j} is added, so the first variable of the term varies fastest.
     */
    private static void build(Table table, Model model, int t, int[] term, int j, String suffix,
                              double[] base, List<Column> out, int firstFactorTerm) {
        if (j < 0) {
            out.add(new Column(suffix, base));
            return;
        }
        int m = base.length;
        Variable v = model.vars.get(term[j]);
        boolean contrast = !v.numeric && represented(model.terms, t, term, j)
                && (model.intercept || t != firstFactorTerm);
        int n = v.numeric ? 1 : (contrast ? v.levels.length - 1 : v.levels.length);
        for (int c = 0; c < n; c++) {
            double[] next = new double[m];
            String name;
            if (v.numeric) {
                for (int s = 0; s < m; s++) next[s] = base[s] * v.values[s];
                name = v.name;
            } else {
                int level = contrast ? c + 1 : c;
                for (int s = 0; s < m; s++) next[s] = base[s] * (v.codes[s] == level ? 1.0 : 0.0);
                name = v.name + v.levels[level];
            }
            build(table, model, t, term, j - 1, suffix.isEmpty() ? name : name + ":" + suffix, next, out,
                    firstFactorTerm);
        }
    }

    /** Whether every other variable of term {@code t} occurs in an earlier term. */
    private static boolean represented(List<int[]> terms, int t, int[] term, int j) {
        for (int k = 0; k < term.length; k++) {
            if (k == j) continue;
            boolean seen = false;
            for (int u = 0; u < t && !seen; u++) {
                for (int v : terms.get(u)) seen |= v == term[k];
            }
            if (!seen) return false;
        }
        return true;
    }

    private static Set<Integer> key(int[] term) {
        Set<Integer> set = new TreeSet<>();
        for (int v : term) set.add(v);
        return set;
    }

    // ---------------------------------------------------------------- parse --

    private static final class Lexer {
        final String s;
        int i = 0;

        Lexer(String s) {
            this.s = s;
        }

        void skip() {
            while (i < s.length() && Character.isWhitespace(s.charAt(i))) i++;
        }

        /** The next token, or null at the end. */
        String next() {
            skip();
            if (i >= s.length()) return null;
            char c = s.charAt(i);
            if (c == '~' || c == '+' || c == '-' || c == '*' || c == ':') {
                i++;
                return String.valueOf(c);
            }
            int start = i;
            while (i < s.length() && (Character.isLetterOrDigit(s.charAt(i)) || s.charAt(i) == '.' || s.charAt(i) == '_')) i++;
            if (i == start) throw new IllegalArgumentException("Unexpected character '" + c + "' in formula");
            return s.substring(start, i);
        }

        String peek() {
            int save = i;
            String token = next();
            i = save;
            return token;
        }
    }

    private static boolean isOperator(String token) {
        return token != null && (token.equals("+") || token.equals("-") || token.equals("*") || token.equals(":"));
    }

    /** The formula's variables, terms (by degree, then appearance) and intercept flag. */
    private static Model parse(String formula, Table table) {
        Lexer lx = new Lexer(formula);
        if (!"~".equals(lx.next())) throw new IllegalArgumentException("Formula must start with '~': " + formula);
        Model model = new Model();
        Map<Set<Integer>, int[]> ordered = new LinkedHashMap<>();
        boolean first = true;
        while (true) {
            String token = lx.next();
            if (token == null) break;
            boolean add = true;
            if (!first || token.equals("+") || token.equals("-")) {
                if (first || !(token.equals("+") || token.equals("-"))) {
                    throw new IllegalArgumentException("Expected + or - in formula, got '" + token + "'");
                }
                add = token.equals("+");
                token = lx.next();
                if (token == null) throw new IllegalArgumentException("Formula ends after an operator");
            }
            first = false;
            if (token.equals("0") || token.equals("1")) {
                String after = lx.peek();
                if ("*".equals(after) || ":".equals(after)) {
                    throw new IllegalArgumentException("0 and 1 cannot take * or :");
                }
                // +1 / -1 set and clear the intercept; -0 leaves it alone
                if (token.equals("1")) model.intercept = add;
                else if (add) model.intercept = false;
                continue;
            }
            // '*' groups, each a ':' chain, in written order
            List<List<Integer>> groups = new ArrayList<>();
            List<Integer> chain = new ArrayList<>();
            String separator = null;
            while (true) {
                if (isOperator(token)) {
                    if (token.equals("+") || token.equals("-")) throw new IllegalArgumentException("Malformed formula term");
                    if (chain.isEmpty() || separator != null) {
                        throw new IllegalArgumentException("Malformed formula term in " + formula);
                    }
                    separator = token;
                } else {
                    Variable v = table.variable(token);
                    if (v == null) throw new IllegalArgumentException("Unknown variable in formula: " + token);
                    int index = model.vars.indexOf(v);
                    if (index < 0) {
                        index = model.vars.size();
                        model.vars.add(v);
                    }
                    if (!chain.isEmpty() && "*".equals(separator)) {
                        groups.add(chain);
                        chain = new ArrayList<>();
                    }
                    chain.add(index);
                    separator = null;
                }
                token = lx.peek();
                if (token == null || token.equals("+") || token.equals("-")) break;
                token = lx.next();
            }
            groups.add(chain);
            // a*b is every non-empty union of the '*' groups, each union in written order
            int g = groups.size();
            for (int mask = 1; mask < (1 << g); mask++) {
                Set<Integer> set = new LinkedHashSet<>();
                for (int b = 0; b < g; b++) {
                    if ((mask & (1 << b)) != 0) set.addAll(groups.get(b));
                }
                int[] term = new int[set.size()];
                int at = 0;
                for (int x : set) term[at++] = x;
                if (add) ordered.putIfAbsent(key(term), term);
                else ordered.remove(key(term));
            }
        }
        model.terms.addAll(ordered.values());
        // List.sort is stable: each degree keeps its order of first appearance
        model.terms.sort((a, b) -> Integer.compare(a.length, b.length));
        return model;
    }

    // ----------------------------------------------------------------- names --

    /** The factor variables in all.vars(design) order. */
    private static List<Variable> factorVariablesInOrder(String formula, Table table) {
        List<Variable> out = new ArrayList<>();
        Set<String> seen = new LinkedHashSet<>();
        for (String token : formula.split("[^A-Za-z0-9._]+")) {
            if (token.isEmpty() || token.equals("0") || token.equals("1")) continue;
            Variable v = table.variable(token);
            if (v != null && !v.numeric && seen.add(v.name)) out.add(v);
        }
        return out;
    }

    /** colnames(modelMatrix) as resultsNames(dds) spells them (fitNbinomGLMs):
     *  the intercept loses its parentheses, make.names is applied, and —
     *  only when the design has an intercept ({@code renameCols <- hasIntercept}
     *  in nbinomWaldTest) — every factor column {@code varLevel} becomes
     *  {@code var_Level_vs_reference}. */
    static String[] resultsNames(String[] names, String formula, Table table, boolean intercept) {
        String[] out = new String[names.length];
        for (int i = 0; i < names.length; i++) {
            out[i] = names[i].equals("(Intercept)") ? "Intercept" : makeNames(names[i]);
        }
        if (!intercept) return out;
        for (Variable v : factorVariablesInOrder(formula, table)) {
            for (int l = 1; l < v.levels.length; l++) {
                String from = makeNames(v.name + v.levels[l]);
                String to = makeNames(v.name + "_" + v.levels[l] + "_vs_" + v.levels[0]);
                for (int i = 0; i < out.length; i++) {
                    if (out[i].equals(from)) out[i] = to;
                }
            }
        }
        return out;
    }

    /** make.names for the names model.matrix produces. */
    public static String makeNames(String name) {
        StringBuilder b = new StringBuilder(name.length());
        for (int i = 0; i < name.length(); i++) {
            char c = name.charAt(i);
            b.append(Character.isLetterOrDigit(c) || c == '.' || c == '_' ? c : '.');
        }
        String s = b.toString();
        if (s.isEmpty() || Character.isDigit(s.charAt(0))
                || (s.charAt(0) == '.' && s.length() > 1 && Character.isDigit(s.charAt(1)))) {
            s = "X" + s;
        }
        return s;
    }
}
