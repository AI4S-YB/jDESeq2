import org.deseq2.math.RChiSquare;
import org.apache.commons.math3.special.Gamma;

import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.Paths;

/** Raw-bit oracle check; no numerical tolerance or NaN canonicalizing compare. */
public final class RChiSquareBitsCheck {
    private static final String[] CATEGORIES = {"unused", "special", "boundary", "smallx",
            "ordinary", "tails", "log_grid", "raw_bits", "subnormals", "factorial_genotype",
            "factorial_stage", "factorial_interaction"};

    public static void main(String[] args) throws Exception {
        if (args.length != 1) {
            throw new IllegalArgumentException("Expected absolute oracle binary path");
        }
        ByteBuffer buf;
        try (FileChannel ch = FileChannel.open(Paths.get(args[0]))) {
            buf = ch.map(FileChannel.MapMode.READ_ONLY, 0, ch.size()).order(ByteOrder.LITTLE_ENDIAN);
        }
        int magic = buf.getInt();
        int n = buf.getInt();
        if (magic != 4121340 || n <= 0 || 8L + 32L * n != buf.capacity()) {
            throw new IllegalArgumentException("Invalid chi-square oracle fixture");
        }
        int[] total = new int[4];
        int[] synthetic = new int[4];
        int[] nontrivial = new int[4];
        int[] subnormalTail = new int[4];
        int[] categories = new int[CATEGORIES.length];
        int[] badCategories = new int[CATEGORIES.length];
        long bad = 0;
        long gammaQBad = 0;
        long gammaQCompared = 0;
        for (int i = 0; i < n; i++) {
            double x = buf.getDouble(8 + 8 * i);
            double df = buf.getDouble(8 + 8 * (n + i));
            int category = (int) buf.getDouble(8 + 8 * (2 * n + i));
            double expected = buf.getDouble(8 + 8 * (3 * n + i));
            if (!RChiSquare.supportsDegreesOfFreedom(df) || category <= 0
                    || category >= CATEGORIES.length) {
                throw new AssertionError("Invalid fixture df/category at " + i);
            }
            int degrees = (int) df;
            total[degrees]++;
            categories[category]++;
            if (category <= 8) synthetic[degrees]++;
            if (expected > 0 && expected < 1) nontrivial[degrees]++;
            if (expected > 0 && expected < Double.MIN_NORMAL) subnormalTail[degrees]++;
            double got = RChiSquare.upperTail(x, df);
            if (Double.doubleToRawLongBits(got) != Double.doubleToRawLongBits(expected)) {
                bad++;
                badCategories[category]++;
                if (bad <= 20) {
                    System.out.printf("MISMATCH i=%d category=%s df=%.0f stat=%a expected=%016x got=%016x%n",
                            i, CATEGORIES[category], df, x,
                            Double.doubleToRawLongBits(expected), Double.doubleToRawLongBits(got));
                }
            }
            // A separate algorithmic control confirms this corpus distinguishes
            // the old Apache GammaQ path; avoid its invalid/infinite-input cases.
            if (x > 0 && x < 1550) {
                double old = Gamma.regularizedGammaQ(df / 2.0, x / 2.0);
                gammaQCompared++;
                if (Double.doubleToRawLongBits(old) != Double.doubleToRawLongBits(expected)) {
                    gammaQBad++;
                }
            }
        }
        for (int df : new int[]{1, 3}) {
            System.out.printf("DF%d total=%d synthetic=%d nontrivial=%d subnormal_tails=%d%n",
                    df, total[df], synthetic[df], nontrivial[df], subnormalTail[df]);
            if (synthetic[df] < 100000 || nontrivial[df] < 10000 || subnormalTail[df] < 100) {
                throw new AssertionError("Insufficient coverage for df=" + df);
            }
        }
        for (int c = 1; c < CATEGORIES.length; c++) {
            System.out.printf("CATEGORY %s total=%d mismatches=%d%n", CATEGORIES[c], categories[c], badCategories[c]);
            if (categories[c] == 0) throw new AssertionError("Missing category " + CATEGORIES[c]);
        }
        for (double df : new double[]{-1, -0.0, 0, 0.5, 2, 4, 5, 100,
                Double.MIN_VALUE, Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
            if (RChiSquare.supportsDegreesOfFreedom(df)) {
                throw new AssertionError("Unsupported df accepted: " + df);
            }
            try {
                RChiSquare.upperTail(2.0, df);
                throw new AssertionError("Unsupported df did not throw: " + df);
            } catch (UnsupportedOperationException expected) {
                // Intentional contract: callers explicitly retain a fallback.
            }
        }
        System.out.printf("APACHE_GAMMAQ_CONTROL compared=%d mismatches=%d%n", gammaQCompared, gammaQBad);
        System.out.printf("RCHISQ_RAWBITS total=%d mismatches=%d%n", n, bad);
        if (bad != 0) throw new AssertionError("RChiSquare oracle mismatches: " + bad);
        if (gammaQBad == 0) throw new AssertionError("Corpus failed to distinguish Apache GammaQ");
        System.out.println("RCHISQ_PASS all raw bits identical; unsupported-df contract checked");
    }
}
