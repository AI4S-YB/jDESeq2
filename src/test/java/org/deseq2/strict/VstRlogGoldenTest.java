package org.deseq2.strict;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;
import org.deseq2.analysis.RLOG;
import org.deseq2.analysis.VST;
import org.junit.BeforeClass;
import org.junit.Test;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

/**
 * Golden vectors from DESeq2 1.34.0 on R 4.1.2 / Linux x86_64
 * (verify/oracle/vst_rlog_oracle.R), raw little-endian binary64 compared with
 * {@code Double.doubleToRawLongBits}:
 *
 * - the fast {@code vst(object, blind, nsub, fitType)} for several nsub
 *   values, blind TRUE/FALSE, fitType parametric/local/mean, error cases;
 * - the frozen rlog contracts: blind=FALSE reuse of a stored dispFit, a user
 *   {@code intercept} (frozen ~0+samples model matrix), and a user
 *   {@code betaPriorVar}.
 *
 * The goldens live at {@code verify/golden/transforms/} in the repo (or pass
 * {@code -Ddeseq2.golden.dir=<dir>} while staging them elsewhere). Scenario
 * parameters (blind flag, nsub, fitType, variant) are carried inside the
 * golden files, so this test is hermetic: no R installation needed.
 */
public class VstRlogGoldenTest {

    private static final int MAGIC = 0x56535447;

    /** One golden section: 1=doubles, 2=int32s, 3=string, 4=matrix (flat). */
    private static final class Sec {
        final int type;
        final int[] ints;
        final double[] doubles;
        final String string;
        final int rows;
        final int cols;

        Sec(int type, int[] ints, double[] doubles, String string, int rows, int cols) {
            this.type = type;
            this.ints = ints;
            this.doubles = doubles;
            this.string = string;
            this.rows = rows;
            this.cols = cols;
        }
    }

    private static final class Inputs {
        int genes;
        int samples;
        int[][] counts;
        double[] sizeFactors;
        double[][] design;
        double[] dispFit;
        double[] baseMean;
        double[] intercept;
    }

    private static Inputs inputs;
    private static List<String> scenarioNames;

    @BeforeClass
    public static void loadInputs() throws IOException {
        Path dir = goldenDir();
        Sec[] secs = readGolden(dir.resolve("inputs.bin"));
        assertEquals(7, secs.length);
        Inputs in = new Inputs();
        assertEquals(2, secs[0].type);
        in.genes = secs[0].ints[0];
        in.samples = secs[0].ints[1];
        assertEquals(2, secs[1].type);
        int m = in.samples;
        int[] flat = secs[1].ints;
        assertEquals(in.genes * m, flat.length);
        in.counts = new int[in.genes][m];
        for (int i = 0; i < in.genes; i++) {
            System.arraycopy(flat, i * m, in.counts[i], 0, m);
        }
        in.sizeFactors = secs[2].doubles;
        in.design = new double[secs[3].rows][secs[3].cols];
        for (int j = 0; j < secs[3].cols; j++) {
            for (int i = 0; i < secs[3].rows; i++) {
                in.design[i][j] = secs[3].doubles[j * secs[3].rows + i];
            }
        }
        in.dispFit = secs[4].doubles;
        in.baseMean = secs[5].doubles;
        in.intercept = secs[6].doubles;
        inputs = in;

        scenarioNames = new ArrayList<>();
        try (var stream = Files.list(dir)) {
            stream.map(p -> p.getFileName().toString())
                    .filter(n -> n.endsWith(".bin") && !n.equals("inputs.bin"))
                    .sorted()
                    .forEach(scenarioNames::add);
        }
        assertTrue("no goldens found in " + dir, scenarioNames.size() >= 15);
    }

    /** Future repo location verify/golden/transforms/, else -Ddeseq2.golden.dir. */
    private static Path goldenDir() {
        String prop = System.getProperty("deseq2.golden.dir");
        if (prop != null && !prop.isEmpty()) {
            Path p = Paths.get(prop);
            assertTrue("golden dir missing: " + p, Files.isDirectory(p));
            return p;
        }
        Path cwd = Paths.get("").toAbsolutePath();
        for (Path p = cwd; p != null; p = p.getParent()) {
            Path cand = p.resolve("verify").resolve("golden").resolve("transforms");
            if (Files.isDirectory(cand)) {
                return cand;
            }
        }
        throw new IllegalStateException(
                "verify/golden/transforms not found from " + cwd
                + "; pass -Ddeseq2.golden.dir=<dir>");
    }

    // ------------------------------------------------------------ runner ----

    /** Java-side reproduction of one scenario's golden section list. */
    private static List<Sec> expectedSections(String name) {
        Sec[] golden = readGolden(goldenDir().resolve(name));
        if (name.startsWith("vst_")) {
            assertEquals(3, golden[0].type);
            boolean error = "ERROR".equals(golden[0].string);
            boolean blind = golden[1].ints[0] == 1;
            int nsub = golden[1].ints[1];
            String fitType = golden[2].string;
            List<Sec> out = new ArrayList<>();
            VST.VstResult res;
            try {
                double[][] design = blind ? null : inputs.design;
                res = VST.vst(inputs.counts, inputs.sizeFactors, blind, nsub,
                        fitType, design);
            } catch (RuntimeException ex) {
                assertTrue("unexpected Java error for " + name + ": " + ex,
                        error);
                out.add(new Sec(3, null, null, "ERROR", 0, 0));
                out.add(new Sec(2, golden[1].ints.clone(), null, null, 0, 0));
                out.add(new Sec(3, null, null, fitType, 0, 0));
                out.add(new Sec(3, null, null, ex.getMessage(), 0, 0));
                return out;
            }
            assertFalseMsg(error, "Java succeeded where R errored: " + name);
            out.add(new Sec(3, null, null, "OK", 0, 0));
            out.add(new Sec(2, golden[1].ints.clone(), null, null, 0, 0));
            out.add(new Sec(3, null, null, fitType, 0, 0));
            out.add(matrixSec(res.vsd));
            double[] coefs = "parametric".equals(res.dispersionFunction.fitType)
                    ? res.dispersionFunction.coefficients : new double[0];
            double[] meanAttr = "mean".equals(res.dispersionFunction.fitType)
                    ? res.dispersionFunction.coefficients : new double[0];
            out.add(new Sec(1, null, coefs, null, 0, 0));
            out.add(new Sec(1, null, meanAttr, null, 0, 0));
            out.add(new Sec(3, null, null, res.dispersionFunction.fitType, 0, 0));
            out.add(new Sec(1, null, res.orderOneBased, null, 0, 0));
            out.add(new Sec(1, null, res.idxSelectedOneBased, null, 0, 0));
            out.add(new Sec(1, null, res.idxOut, null, 0, 0));
            out.add(new Sec(1, null, res.eligibleBaseMean, null, 0, 0));
            out.add(new Sec(1, null, res.subsetDispGeneEst, null, 0, 0));
            return out;
        }
        // rlog scenarios
        assertEquals(3, golden[0].type);
        boolean error = "ERROR".equals(golden[0].string);
        int variant = golden[1].ints[0];
        List<Sec> out = new ArrayList<>();
        try {
            RLOG.RlogResult res;
            switch (variant) {
                case 1:
                case 2:
                    res = RLOG.rlog(inputs.counts, inputs.dispFit,
                            inputs.baseMean, inputs.sizeFactors, null, null);
                    break;
                case 3:
                    res = RLOG.rlog(inputs.counts, inputs.dispFit,
                            inputs.baseMean, inputs.sizeFactors,
                            inputs.intercept, null);
                    break;
                case 4:
                    res = RLOG.rlog(inputs.counts, inputs.dispFit,
                            inputs.baseMean, inputs.sizeFactors,
                            inputs.intercept, 0.5);
                    break;
                case 5:
                    res = RLOG.rlog(inputs.counts, inputs.dispFit,
                            inputs.baseMean, inputs.sizeFactors, null, 0.25);
                    break;
                case 6:
                    double[] wrongLength = new double[inputs.genes - 1];
                    System.arraycopy(inputs.intercept, 0, wrongLength, 0,
                            inputs.genes - 1);
                    res = RLOG.rlog(inputs.counts, inputs.dispFit,
                            inputs.baseMean, inputs.sizeFactors, wrongLength,
                            null);
                    break;
                default:
                    throw new IllegalStateException("variant " + variant);
            }
            assertFalseMsg(error, "Java succeeded where R errored: " + name);
            out.add(new Sec(3, null, null, "OK", 0, 0));
            out.add(new Sec(2, golden[1].ints.clone(), null, null, 0, 0));
            out.add(matrixSec(res.normalizedData));
            out.add(new Sec(1, null, new double[]{res.betaPriorVar}, null, 0, 0));
            out.add(new Sec(1, null,
                    res.interceptAttr == null ? new double[0] : res.interceptAttr,
                    null, 0, 0));
        } catch (RuntimeException ex) {
            assertTrue("unexpected Java error for " + name + ": " + ex, error);
            out.add(new Sec(3, null, null, "ERROR", 0, 0));
            out.add(new Sec(2, golden[1].ints.clone(), null, null, 0, 0));
            out.add(new Sec(3, null, null, ex.getMessage(), 0, 0));
        }
        return out;
    }

    private static void assertFalseMsg(boolean cond, String msg) {
        if (cond) {
            fail(msg);
        }
    }

    private static Sec matrixSec(double[][] mat) {
        int rows = mat.length;
        int cols = mat[0].length;
        double[] flat = new double[rows * cols];
        for (int j = 0; j < cols; j++) {
            for (int i = 0; i < rows; i++) {
                flat[j * rows + i] = mat[i][j];   // column-major, R order
            }
        }
        return new Sec(4, null, flat, null, rows, cols);
    }

    private static void checkScenario(String name) {
        Sec[] golden = readGolden(goldenDir().resolve(name));
        List<Sec> expected = expectedSections(name);
        assertEquals(name + ": section count", golden.length, expected.size());
        for (int k = 0; k < golden.length; k++) {
            Sec a = golden[k];
            Sec e = expected.get(k);
            assertEquals(name + ": section " + k + " type", a.type, e.type);
            if (a.type == 1) {
                assertEquals(name + ": section " + k + " length",
                        a.doubles.length, e.doubles.length);
                assertBits(name + ": section " + k, a.doubles, e.doubles);
            } else if (a.type == 2) {
                assertArrayEquals(name + ": section " + k, a.ints, e.ints);
            } else if (a.type == 3) {
                assertEquals(name + ": section " + k + " string",
                        a.string, e.string);
            } else if (a.type == 4) {
                assertEquals(name + ": section " + k + " rows", a.rows, e.rows);
                assertEquals(name + ": section " + k + " cols", a.cols, e.cols);
                assertBits(name + ": section " + k, a.doubles, e.doubles);
            } else {
                throw new IllegalStateException("type " + a.type);
            }
        }
    }

    /** Raw-bit comparison; first mismatches are reported with context. */
    private static void assertBits(String label, double[] a, double[] e) {
        assertEquals(label + " length", a.length, e.length);
        int bad = 0;
        int first = -1;
        for (int i = 0; i < a.length; i++) {
            if (Double.doubleToRawLongBits(a[i]) != Double.doubleToRawLongBits(e[i])) {
                bad++;
                if (first < 0) {
                    first = i;
                }
            }
        }
        if (bad != 0) {
            String detail = label + ": " + bad + "/" + a.length + " raw-bit mismatches"
                    + ", first at [" + first + "]"
                    + " R=" + Double.doubleToRawLongBits(a[first]) + " ("
                    + a[first] + ")"
                    + " Java=" + Double.doubleToRawLongBits(e[first]) + " ("
                    + e[first] + ")";
            fail(detail);
        }
    }

    private static Sec[] readGolden(Path p) {
        try (DataInputStream in = new DataInputStream(
                new BufferedInputStream(Files.newInputStream(p)))) {
            if (Integer.reverseBytes(in.readInt()) != MAGIC) {
                throw new IOException("bad magic in " + p);
            }
            List<Sec> secs = new ArrayList<>();
            while (true) {
                int type;
                try {
                    type = Integer.reverseBytes(in.readInt());
                } catch (EOFException eof) {
                    return secs.toArray(new Sec[0]);
                }
                if (type == 4) {
                    // matrix section: type, rows, cols, rows*cols doubles
                    int rows = Integer.reverseBytes(in.readInt());
                    int cols = Integer.reverseBytes(in.readInt());
                    double[] d = new double[rows * cols];
                    for (int i = 0; i < d.length; i++) {
                        d[i] = Double.longBitsToDouble(
                                Long.reverseBytes(in.readLong()));
                    }
                    secs.add(new Sec(4, null, d, null, rows, cols));
                    continue;
                }
                int n = Integer.reverseBytes(in.readInt());
                if (type == 1) {
                    double[] d = new double[n];
                    for (int i = 0; i < n; i++) {
                        d[i] = Double.longBitsToDouble(
                                Long.reverseBytes(in.readLong()));
                    }
                    secs.add(new Sec(1, null, d, null, 0, 0));
                } else if (type == 2) {
                    int[] v = new int[n];
                    for (int i = 0; i < n; i++) {
                        v[i] = Integer.reverseBytes(in.readInt());
                    }
                    secs.add(new Sec(2, v, null, null, 0, 0));
                } else if (type == 3) {
                    byte[] b = new byte[n];
                    in.readFully(b);
                    secs.add(new Sec(3, null, null,
                            new String(b, StandardCharsets.UTF_8), 0, 0));
                } else {
                    throw new IOException(
                            "bad section type " + type + " in " + p);
                }
            }
        } catch (IOException ex) {
            throw new RuntimeException(ex);
        }
    }

    // -------------------------------------------------------------- tests ----

    /** The one-paragraph summary line used by the offline check as well. */
    public static int[] runAll(PrintStreamLike out) {
        int checked = 0;
        int failed = 0;
        for (String name : scenarioNames) {
            Sec[] golden = readGolden(goldenDir().resolve(name));
            List<Sec> expected = expectedSections(name);
            // a missing or extra section is a difference of its own
            if (golden.length != expected.size()) {
                failed++;
            }
            for (int k = 0; k < golden.length && k < expected.size(); k++) {
                Sec a = golden[k];
                Sec e = expected.get(k);
                if (a.type != e.type) {
                    failed++;
                    continue;
                }
                if (a.type == 1 || a.type == 4) {
                    checked += a.doubles.length;
                    if (a.doubles.length != e.doubles.length) {
                        failed++;
                        continue;
                    }
                    for (int i = 0; i < a.doubles.length; i++) {
                        if (Double.doubleToRawLongBits(a.doubles[i])
                                != Double.doubleToRawLongBits(e.doubles[i])) {
                            failed++;
                            break;
                        }
                    }
                } else if (a.type == 2) {
                    checked += a.ints.length;
                    if (a.ints.length != e.ints.length || !java.util.Arrays.equals(a.ints, e.ints)) {
                        failed++;
                    }
                } else {
                    checked++;
                    if (!a.string.equals(e.string)) {
                        failed++;
                    }
                }
            }
            if (out != null) {
                out.println(name + ": " + (failed == 0 ? "OK" : "FAILED"));
            }
        }
        return new int[]{checked, failed};
    }

    /** Minimal println contract so the check does not need System.out. */
    public interface PrintStreamLike {
        void println(String s);
    }

    /** Offline check: java ... VstRlogGoldenTest --check <goldenDir>. */
    public static void main(String[] args) throws Exception {
        if (args.length == 2 && "--check".equals(args[0])) {
            System.setProperty("deseq2.golden.dir", args[1]);
        }
        loadInputs();
        int[] r = runAll(System.out::println);
        System.out.println("VST/RLOG GOLDEN checked=" + r[0]
                + " failedSections=" + r[1] + " scenarios=" + scenarioNames.size());
        if (r[1] != 0) {
            System.exit(1);
        }
    }

    @Test
    public void vstParametricNsub100() {
        checkScenario("vst_b1_p_n100.bin");
    }

    @Test
    public void vstParametricNsub333() {
        checkScenario("vst_b1_p_n333.bin");
    }

    @Test
    public void vstParametricNsub1000() {
        checkScenario("vst_b1_p_n1000.bin");
    }

    @Test
    public void vstParametricNsub1234() {
        checkScenario("vst_b1_p_n1234.bin");
    }

    @Test
    public void vstBlindFalseTwoGroupDesign() {
        checkScenario("vst_b0_p_n1000.bin");
    }

    @Test
    public void vstLocalFit() {
        checkScenario("vst_b1_l_n1000.bin");
    }

    @Test
    public void vstMeanFit() {
        checkScenario("vst_b1_m_n1000.bin");
    }

    @Test
    public void vstErrorFewerEligibleRowsThanNsub() {
        checkScenario("vst_err_eligible.bin");
    }

    @Test
    public void vstErrorNrowBelowNsub() {
        checkScenario("vst_err_rows.bin");
    }

    @Test
    public void rlogBlindDefault() {
        checkScenario("rlog_blind_default.bin");
    }

    @Test
    public void rlogBlindFalseReuseDispFit() {
        checkScenario("rlog_reuse_default.bin");
    }

    @Test
    public void rlogFrozenIntercept() {
        checkScenario("rlog_frozen_icpt.bin");
    }

    @Test
    public void rlogFrozenInterceptWithPriorVar() {
        checkScenario("rlog_frozen_icpt_pv.bin");
    }

    @Test
    public void rlogDefaultWithUserPriorVar() {
        checkScenario("rlog_default_pv025.bin");
    }

    @Test
    public void rlogErrorWrongInterceptLength() {
        checkScenario("rlog_err_length.bin");
    }
}
