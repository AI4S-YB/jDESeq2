package org.deseq2;

import org.junit.Assert;
import org.junit.Test;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

/**
 * CC01 golden: the character-contrast all-zero rule (results.R 902-905 and
 * 969-974 via cleanContrast). Genes whose counts are zero in BOTH compared
 * levels (and that are not all-zero) report log2FoldChange 0, stat 0 and
 * pvalue 1 — lfcSE untouched, padj running genome-wide. The rule holds for the
 * pull case (contrast = c("grp", reference, other) reports a stored
 * coefficient) as well as for the cross-level case (contrast converted to a
 * numeric vector). Contrast = c("grp", "G1", "G3") with base level G1 zeroes
 * 28 genes; the 21 genes with counts only in G1's complement (zero1) must NOT
 * be zeroed.
 *
 * The fixture lives at verify/golden/charcontrast_zero/ (counts and R results
 * from verify/oracle/charcontrast_zero_oracle.R, DESeq2 1.34.0, R 4.1.2, WSL;
 * walked up from the working directory, -Ddeseq2.golden.dir overrides).
 * Comparison rule: raw IEEE-754 bit equality, any NaN equal to any other NaN,
 * signed zeros distinct.
 */
public class CharContrastZeroGoldenTest {

    private static Path goldenDir() {
        String override = System.getProperty("deseq2.golden.dir");
        Path cwd = new File("").toPath().toAbsolutePath();
        if (override != null && !override.isEmpty()) {
            Path p = new File(override).toPath();
            if (!Files.isDirectory(p)) {
                throw new IllegalStateException("golden dir override missing: " + override);
            }
            return p;
        }
        Path p = cwd;
        while (p != null) {
            Path candidate = p.resolve("verify/golden/charcontrast_zero");
            if (Files.isDirectory(candidate)) {
                return candidate;
            }
            p = p.getParent();
        }
        throw new IllegalStateException("verify/golden/charcontrast_zero not found from " + cwd);
    }

    /** The 17-digit CSV round-trips binary64 exactly; NA maps to NaN. */
    private static double parse(String token) {
        token = token.trim();
        return token.isEmpty() || token.equals("NA") ? Double.NaN : Double.parseDouble(token);
    }

    private static void checkVariant(Path golden, String name, String contrastProperty) throws IOException {
        Path work = Files.createTempDirectory("cc01-" + name);
        List<String> contrastOld = null;
        try {
            contrastOld = System.getProperty("deseq2.contrast") == null ? null
                    : List.of(System.getProperty("deseq2.contrast"));
            System.setProperty("deseq2.contrast", contrastProperty);
            GeneralDesignCLI.main(new String[]{
                    golden.resolve("counts.csv").toString(),
                    golden.resolve("sample_info.csv").toString(),
                    "~grp", work.resolve("out").toString()});
        } finally {
            if (contrastOld == null) {
                System.clearProperty("deseq2.contrast");
            } else {
                System.setProperty("deseq2.contrast", contrastOld.get(0));
            }
        }

        List<String> keys = Files.readAllLines(golden.resolve(name + ".rows"), StandardCharsets.UTF_8);
        List<String> cols = Files.readAllLines(golden.resolve(name + ".cols"), StandardCharsets.UTF_8);
        byte[] bits = Files.readAllBytes(golden.resolve(name + ".bits"));
        java.nio.ByteBuffer in = java.nio.ByteBuffer.wrap(bits).order(java.nio.ByteOrder.BIG_ENDIAN);

        List<String> lines = Files.readAllLines(work.resolve("out").resolve("general_results.csv"),
                StandardCharsets.UTF_8);
        String[] header = lines.get(0).split(",", -1);
        Assert.assertEquals(name + " header", "[gene, " + String.join(", ", cols) + "]",
                java.util.Arrays.toString(header));
        Assert.assertEquals(name + " row count", keys.size(), lines.size() - 1);

        int mismatches = 0;
        StringBuilder first = new StringBuilder();
        for (int i = 0; i < keys.size(); i++) {
            String[] cells = lines.get(i + 1).split(",", -1);
            Assert.assertEquals("row key " + i, keys.get(i), cells[0]);
            for (int j = 0; j < cols.size(); j++) {
                double want = in.getDouble();
                double got = parse(cells[j + 1]);
                boolean same = (Double.isNaN(want) && Double.isNaN(got))
                        || (!Double.isNaN(want) && !Double.isNaN(got)
                            && Double.doubleToRawLongBits(want) == Double.doubleToRawLongBits(got));
                if (!same) {
                    mismatches++;
                    if (first.length() < 900) {
                        first.append(String.format("  %s.%s ref=%.17g got=%s%n",
                                keys.get(i), cols.get(j), want, cells[j + 1].trim()));
                    }
                }
            }
        }
        Assert.assertFalse(in.hasRemaining());
        Assert.assertEquals(name + ": " + keys.size() + " genes x 6 columns, "
                + mismatches + " bit mismatches:" + System.lineSeparator() + first, 0, mismatches);
    }

    @Test
    public void pullCaseZeroesGenesWithBothLevelsAllZero() throws IOException {
        checkVariant(goldenDir(), "pull-base-num", "grp,G1,G3");
    }

    @Test
    public void crossLevelContrastZeroesThemToo() throws IOException {
        checkVariant(goldenDir(), "cross-level", "grp,G2,G3");
    }
}
