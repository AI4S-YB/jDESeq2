import org.deseq2.math.RChiSquare;
import org.deseq2.math.RDpq;
import org.deseq2.math.RMath;
import org.deseq2.math.RPgamma;
import org.deseq2.math.RPnorm;
import org.deseq2.math.RSpecial;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.List;
import java.util.Set;

/**
 * First distribution gate only: R 4.1.2 scale-1 pchisq grid (all four tail/log
 * combinations) and implemented auxiliary functions. The v1 fixture stores
 * each section column-major: all inputs for one column, then the next column.
 * qf and its not-yet-implemented auxiliary functions are explicitly deferred.
 * All compared results, including signed zeros and NA/NaN, use raw bits.
 *
 * Usage: java -Ddeseq2.rdist.coverage=true RDistBitsCheck /path/to/rdist.bits
 */
public final class RDistBitsCheck {
    private RDistBitsCheck() {}

    private static final int MAGIC = 0x52444953;
    private static final int VERSION = 1;
    private static final int HEADER = 20;
    private static final int N_CHI = 181332;
    private static final int N_QF = 447732;
    private static final int N_AUX = 181565;
    private static final int AUX_START = HEADER + (6 * N_CHI + 7 * N_QF) * Double.BYTES;
    private static final int FILE_SIZE = AUX_START + 6 * N_AUX * Double.BYTES;
    private static final int MAX_REPORT = Integer.getInteger("deseq2.rdist.maxreport", 20);
    private static final long R_NA = 0x7ff00000000007a2L;

    private static final String[] CHI_CATEGORY = {"", "log_spaced", "switch_points", "integer_x",
            "local_grid", "special", "random"};
    private static final int[] CHI_COUNTS = {0, 82560, 20340, 13760, 41280, 2752, 20640};
    private static final String[] FN = {"", "expm1", "log1p", "exp", "log", "pow", "sqrt", "lgammafn",
            "gammafn", "dpois_raw", "", "pgamma", "pbeta_raw", "qbeta", "qchisq", "lbeta", "",
            "pnorm", "dnorm", "qnorm", "dgamma", "qgamma"};
    private static final int[] AUX_COUNTS = {0, 6021, 6021, 6021, 3206, 3206, 3206, 3628, 1505, 6804,
            0, 16140, 18032, 18000, 18000, 3043, 0, 13788, 6894, 18040, 6010, 24000};
    private static final Set<Integer> DEFERRED_FN = Set.of(12, 13, 14, 15, 20, 21);

    // Require each main pgamma_raw dispatch path, including the series
    // variants, boundaries and log-space retry. Other counters are diagnostics
    // for the sampled grid, not claims of coverage of the C domain.
    private static final Set<String> REQUIRED_BRANCHES = Set.of(
            "RPgamma.pgamma_raw.x<=0", "RPgamma.pgamma_raw.x=Inf",
            "RPgamma.pgamma_raw.smallx", "RPgamma.pgamma_raw.upper_series",
            "RPgamma.pgamma_raw.lower_cf.R_D__1", "RPgamma.pgamma_raw.lower_cf",
            "RPgamma.pgamma_raw.lower_series", "RPgamma.pgamma_raw.ppois_asymp",
            "RPgamma.pgamma_raw.recompute_log");

    private static IllegalArgumentException invalid(String message) {
        return new IllegalArgumentException("Invalid distribution oracle: " + message);
    }

    private static int offset(int start, int rows, int col, int i) {
        return start + (rows * col + i) * Double.BYTES;
    }

    private static int code(ByteBuffer buf, int pos, int min, int max) {
        double v = buf.getDouble(pos);
        int iv = (int) v;
        if (v != iv || iv < min || iv > max) {
            throw invalid("unexpected field " + v + " at byte " + pos);
        }
        return iv;
    }

    /** R's dpois math2_1 wrapper intercepts missing values before dpois_raw. */
    private static double poisson(double x, double lambda, boolean log) {
        if ((Double.isNaN(x) && (int) Double.doubleToRawLongBits(x) == 1954)
                || (Double.isNaN(lambda) && (int) Double.doubleToRawLongBits(lambda) == 1954)) {
            return Double.longBitsToDouble(R_NA);
        }
        // Non-missing fixture inputs are already in the raw kernel's domain.
        if (!Double.isFinite(x) || x < 0 || x != Math.rint(x) || !(lambda >= 0)) {
            throw invalid("unexpected dpois grid input x=" + x + " lambda=" + lambda);
        }
        return RPgamma.dpoisRaw(x, lambda, log);
    }

    private static double aux(int fn, double a1, double a2, int code) {
        boolean flag = (code & 1) != 0; // lower.tail for CDF/quantile, give_log for density
        boolean logP = (code & 2) != 0;
        switch (fn) {
            case 1: return RMath.gexpm1(a1);
            case 2: return RMath.glog1p(a1);
            case 3: return RMath.gexp(a1);
            case 4: return RMath.glog(a1);
            case 5: return RMath.gpow(a1, a2);
            case 6: return StrictMath.sqrt(a1);
            case 7: return RSpecial.lgammafn(a1);
            case 8: return RSpecial.gammafn(a1);
            case 9: return poisson(a1, a2, flag);
            case 11: return RPgamma.pgamma(a1, a2, 1.0, flag, logP);
            case 17: return RPnorm.pnorm5(a1, 0.0, 1.0, flag, logP);
            case 18: return RPnorm.dnorm4(a1, 0.0, 1.0, flag);
            case 19: return RPnorm.qnorm5(a1, 0.0, 1.0, flag, logP);
            default: throw invalid("auxiliary function has no checker: " + fn);
        }
    }

    public static void main(String[] args) throws IOException {
        if (args.length != 1) {
            throw new IllegalArgumentException("Expected one argument: the scale-1 rdist.bits path");
        }
        if (!Boolean.getBoolean("deseq2.rdist.coverage") || !RMath.GLIBC_EXP) {
            throw new IllegalArgumentException("Gate requires -Ddeseq2.rdist.coverage=true and the default glibc math");
        }
        Path path = Paths.get(args[0]);
        if (Files.size(path) != FILE_SIZE) {
            throw invalid("wrong file size (expected " + FILE_SIZE + " bytes): " + path);
        }
        byte[] bytes = Files.readAllBytes(path);
        if (bytes.length != FILE_SIZE) {
            throw invalid("file changed while reading");
        }
        ByteBuffer b = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
        if (b.getInt() != MAGIC || b.getInt() != VERSION || b.getInt() != N_CHI
                || b.getInt() != N_QF || b.getInt() != N_AUX) {
            throw invalid("wrong magic/version or grid counts");
        }

        int[] chi = new int[CHI_COUNTS.length];
        int[] chiBad = new int[chi.length];
        int mismatches = 0;
        for (int i = 0; i < N_CHI; i++) {
            double x = b.getDouble(offset(HEADER, N_CHI, 0, i));
            double df = b.getDouble(offset(HEADER, N_CHI, 1, i));
            int lower = code(b, offset(HEADER, N_CHI, 2, i), 0, 1);
            int logP = code(b, offset(HEADER, N_CHI, 3, i), 0, 1);
            int category = code(b, offset(HEADER, N_CHI, 4, i), 1, chi.length - 1);
            long expected = b.getLong(offset(HEADER, N_CHI, 5, i));
            long got = Double.doubleToRawLongBits(RChiSquare.pchisq(x, df, lower == 1, logP == 1));
            chi[category]++;
            if (got != expected) {
                chiBad[category]++;
                if (++mismatches <= MAX_REPORT) {
                    System.out.printf("MISMATCH i=%d PCHISQ x=%a df=%a lower=%d log=%d category=%s expected=%016x got=%016x%n",
                            i, x, df, lower, logP, CHI_CATEGORY[category], expected, got);
                }
            }
        }

        // Don't call qf or inspect its expected results, even if present.
        int[] total = new int[AUX_COUNTS.length];
        int[] bad = new int[total.length];
        int deferredAux = 0;
        for (int i = 0; i < N_AUX; i++) {
            int fn = code(b, offset(AUX_START, N_AUX, 0, i), 1, total.length - 1);
            if (FN[fn].isEmpty()) {
                throw invalid("unknown auxiliary function " + fn + " at row " + i);
            }
            int maxCode = fn == 9 || fn == 18 || fn == 20 ? 1 : fn < 9 || fn == 15 ? 0 : 3;
            int flags = code(b, offset(AUX_START, N_AUX, 4, i), 0, maxCode);
            total[fn]++;
            if (DEFERRED_FN.contains(fn)) {
                deferredAux++;
                continue;
            }
            double a1 = b.getDouble(offset(AUX_START, N_AUX, 1, i));
            double a2 = b.getDouble(offset(AUX_START, N_AUX, 2, i));
            long expected = b.getLong(offset(AUX_START, N_AUX, 5, i));
            long got = Double.doubleToRawLongBits(aux(fn, a1, a2, flags));
            if (got != expected) {
                bad[fn]++;
                if (++mismatches <= MAX_REPORT) {
                    System.out.printf("MISMATCH i=%d AUX %s a1=%a a2=%a code=%d expected=%016x got=%016x%n",
                            i, FN[fn], a1, a2, flags, expected, got);
                }
            }
        }

        for (int c = 1; c < chi.length; c++) {
            if (chi[c] != CHI_COUNTS[c]) {
                throw invalid("wrong pchisq row count for " + CHI_CATEGORY[c] + ": " + chi[c]);
            }
            System.out.printf("PCHISQ_CATEGORY %s total=%d mismatches=%d%n", CHI_CATEGORY[c], chi[c], chiBad[c]);
        }
        for (int f = 1; f < total.length; f++) {
            if (total[f] != AUX_COUNTS[f]) {
                throw invalid("wrong auxiliary row count for " + FN[f] + ": " + total[f]);
            }
            if (total[f] != 0) {
                if (DEFERRED_FN.contains(f)) {
                    System.out.printf("AUX_DEFERRED %s total=%d%n", FN[f], total[f]);
                } else {
                    System.out.printf("AUX_FN %s total=%d mismatches=%d%n", FN[f], total[f], bad[f]);
                }
            }
        }
        System.out.print(RDpq.coverageReport());
        List<String> zero = RDpq.coverageZeroHits();
        System.out.println("COVERAGE_ZERO_HIT " + zero);
        Set<String> missingRequired = new java.util.TreeSet<>(REQUIRED_BRANCHES);
        missingRequired.retainAll(zero);
        int checked = N_CHI + N_AUX - deferredAux;
        System.out.printf("PGAMMA_RAWBITS pchisq=%d aux_checked=%d bits_equal=%d mismatches=%d qf_deferred=%d aux_deferred=%d%n",
                N_CHI, N_AUX - deferredAux, checked - mismatches, mismatches, N_QF, deferredAux);
        if (mismatches != 0) {
            throw new AssertionError("PGAMMA_FAIL raw-bit mismatches: " + mismatches);
        }
        if (!missingRequired.isEmpty()) {
            throw new AssertionError("PGAMMA_FAIL missing required path coverage: " + missingRequired);
        }
        System.out.println("PGAMMA_PASS all in-scope grid bits identical; qf not executed");
    }
}
