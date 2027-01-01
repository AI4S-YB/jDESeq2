package org.deseq2.analysis;

import org.deseq2.math.RDpq;
import org.deseq2.math.RPnorm;
import org.deseq2.math.RStudentT;

/** Threshold and sampling distribution for results() on an unweighted Wald fit. */
public final class WaldHypothesis {
    public enum Alternative { greaterAbs, lessAbs, greater, less }
    public static final WaldHypothesis DEFAULT = new WaldHypothesis(0, Alternative.greaterAbs, false);

    private final double threshold;
    private final Alternative alternative;
    private final boolean useT;
    private final double[] df;

    /** df may be omitted (samples minus coefficients), a scalar or one value per input row. */
    public WaldHypothesis(double threshold, Alternative alternative, boolean useT, double... df) {
        if (!Double.isFinite(threshold) || threshold < 0 || alternative == null) {
            throw new IllegalArgumentException("Expected a nonnegative finite threshold and an alternative");
        }
        if (threshold == 0 && alternative == Alternative.lessAbs) {
            throw new IllegalArgumentException("lessAbs requires a positive lfcThreshold");
        }
        if (df == null || (!useT && df.length != 0)) {
            throw new IllegalArgumentException("Only useT accepts degrees of freedom");
        }
        this.threshold = threshold;
        this.alternative = alternative;
        this.useT = useT;
        this.df = df.clone();
    }

    public static WaldHypothesis fromProperties() {
        String mode = System.getProperty("deseq2.useT", "false");
        boolean useT = mode.equalsIgnoreCase("true") || mode.equals("1") || mode.isEmpty();
        if (!useT && !mode.equalsIgnoreCase("false") && !mode.equals("0")) {
            throw new IllegalArgumentException("deseq2.useT must be true or false");
        }
        String df = System.getProperty("deseq2.useT.df");
        return new WaldHypothesis(Double.parseDouble(System.getProperty("deseq2.lfcThreshold", "0")),
                Alternative.valueOf(System.getProperty("deseq2.altHypothesis", "greaterAbs")), useT,
                df == null ? new double[0] : new double[]{Double.parseDouble(df)});
    }

    /** LRTs cannot be given a Wald threshold or t degrees of freedom. */
    public boolean isDefault() {
        return !useT && threshold == 0 && alternative == Alternative.greaterAbs;
    }

    /**
     * results() reports the stored WaldStatistic_/WaldPvalue_ columns whenever
     * no lfcThreshold test forces a recomputation (results.R 437-445 pulls
     * stat/pvalue from mcols and only the block at 461-479 overwrites them);
     * this holds regardless of useT, because the stored columns already carry
     * the distribution nbinomWaldTest used.
     */
    public boolean reportsStoredColumns() {
        return threshold == 0 && alternative == Alternative.greaterAbs;
    }

    /** nbinomWaldTest's degrees of freedom for a row: the df argument, else
     *  samples minus coefficients (results.R recomputes with the same rule). */
    public double degreesOfFreedom(int row, int residualDf) {
        return df.length == 0 ? residualDf : df[df.length == 1 ? 0 : row];
    }

    /** Whether nbinomWaldTest stored t-tail probabilities (DESeq(useT=TRUE)). */
    public boolean usesT() {
        return useT;
    }

    /** Validate the df vector before looking up degrees of freedom by gene. */
    public void checkRows(int rows) {
        if (df.length > 1 && df.length != rows) throw new IllegalArgumentException("df must be scalar or one per gene");
    }

    private double upper(double q, double degrees) {
        if (RDpq.isNA(q)) return RDpq.NA_REAL;
        if (useT) return RStudentT.pt(q, degrees > 0 ? degrees : RDpq.NA_REAL, false, false);
        return RPnorm.pnorm5(q, 0, 1, false, false);
    }

    // R pmax/pmin keep the first operand on a tie (including signed zero).
    private static double positive(double q) { return q < 0 ? 0 : q; }
    private static double negative(double q) { return q > 0 ? 0 : q; }

    void test(int row, int residualDf, double lfc, double se, boolean contrastZero,
              double[] stat, double[] p) {
        double degrees = df.length == 0 ? residualDf : df[df.length == 1 ? 0 : row];
        if (threshold == 0 && alternative == Alternative.greaterAbs) {
            if (RDpq.isNA(lfc) || RDpq.isNA(se)) {
                stat[row] = p[row] = RDpq.NA_REAL;
            } else if (contrastZero) {
                stat[row] = 0;
                p[row] = 1;
            } else {
                stat[row] = lfc / se;
                p[row] = useT ? 2 * upper(Math.abs(stat[row]), degrees) : WaldTest.twoSidedNormalP(stat[row]);
            }
            return;
        }
        if (RDpq.isNA(lfc) || RDpq.isNA(se)) {
            stat[row] = RDpq.QUIET_NA_REAL;
            p[row] = alternative == Alternative.greaterAbs ? RDpq.QUIET_NA_REAL : RDpq.NA_REAL;
            return;
        }
        switch (alternative) {
            case greaterAbs:
                double q = (Math.abs(lfc) - threshold) / se;
                stat[row] = (lfc == 0 ? 0 : Math.signum(lfc)) * positive(q);
                p[row] = Math.min(1, 2 * upper(q, degrees));
                break;
            case lessAbs:
                double above = (threshold - lfc) / se;
                double below = (lfc + threshold) / se;
                stat[row] = Math.min(positive(above), positive(below));
                p[row] = Math.max(upper(above, degrees), upper(below, degrees));
                break;
            case greater:
                double high = (lfc - threshold) / se;
                stat[row] = positive(high);
                p[row] = upper(high, degrees);
                break;
            case less:
                stat[row] = negative((lfc + threshold) / se);
                p[row] = upper((-threshold - lfc) / se, degrees);
                break;
        }
    }
}
