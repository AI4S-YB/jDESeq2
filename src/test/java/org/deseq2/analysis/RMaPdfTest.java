package org.deseq2.analysis;

import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.time.Instant;
import java.util.Arrays;
import java.util.Locale;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;
import static org.junit.Assert.*;

/** SHA-256 of complete, unmodified PDFs from verify/oracle/ma_plot_oracle.R. */
public class RMaPdfTest {
    @Rule public TemporaryFolder tmp = new TemporaryFolder();
    private static final Instant EPOCH = Instant.ofEpochSecond(946684800L);

    private void check(String expected, String comparison, double[] mean, double[] lfc, double[] padj) throws Exception {
        Path path = tmp.newFile().toPath();
        RMaPdf.write(path, comparison, mean, lfc, padj, EPOCH);
        byte[] sha = MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(path));
        assertEquals(expected, String.format(Locale.ROOT, "%064x", new BigInteger(1, sha)));
    }

    @Test public void mixedSignificanceAndExcludedZeroMean() throws Exception {
        check("a85bccd0c7fa9766bd6cdb2acbe652f23873aba93f0f83c14b00e6b3332a170e", "A_vs_B",
                new double[]{0,2,5,7,120,2500}, new double[]{1,-2,0,.5,1,2},
                new double[]{Double.NaN,.1,.099,Double.NaN,.9,0});
    }

    @Test public void constantMeanAndAllZeroEffects() throws Exception {
        check("bdbb2abb19e9e1b0f9543b853a0d303391bf0871e0bac778dc3577fbcc611ed3", "C_vs_T",
                new double[]{10,10,10,10}, new double[4], new double[]{.1,.09,Double.NaN,.8});
    }

    @Test public void logAxisRoundTripChangesTheTitlePosition() throws Exception {
        check("179395826303008c90377e751d2c868c24c69db1bfac45499dff453f514827cf", "J15_vs_T15",
                new double[]{0x1.fc959d25b4841p+1,5,7,20,0x1.6c0d36fb88dfcp+5},
                new double[]{-1e-6,0,1e-8,2e-6,3e-6}, new double[]{1,1,1,1,1});
    }

    @Test public void narrowAxisUsesLinearTickValues() throws Exception {
        check("cd95350570a37ad81d818f6eb025dc5d4ca39c30c8353ab0f1dd314f8f8ed90a", "J21_vs_T21",
                new double[]{8011,8222,8344,8477}, new double[]{-3,-1,0,2.5}, new double[]{0,1,0,1});
    }

    @Test public void trianglesAndKernedParentheses() throws Exception {
        double[] mean = new double[250], lfc = new double[250], padj = new double[250];
        for (int i = 0; i < 250; i++) {
            mean[i] = i + 1;
            lfc[i] = (i < 2 ? 30 : 1) * (i % 2 == 0 ? -1 : 1);
            padj[i] = i % 2 == 0 ? .01 : Double.NaN;
        }
        check("0a65656077c355cdb7b69e3d75017efd5ae560a9fa842da30faaada91232de70", "T(1)_vs_AV",
                mean, lfc, padj);
    }

    @Test public void missingEffectsPreserveHorizontalLimits() throws Exception {
        check("6ec8e8d9078822b4f10811c74b7b6170b6d0bb92c9cae885daa0e73b61716fa2", "Case_vs_Control",
                new double[]{.05,.1,1,6,8,10,52}, new double[]{.1,Double.NaN,-.1,0,-1,1,Double.NaN},
                new double[]{0,.9,1,.1,0,Double.NaN,Double.NaN});
    }

    @Test public void latin1DeviceUsesDotsPerUnrepresentableByte() throws Exception {
        check("565a65f7cafa966e6ef7ae0e0480c1415126b91e8760fcb4bdbda2ed1b118fb5", "苹果_vs_KID",
                new double[]{1,2,3,4,5,6,7}, new double[]{0,-2,2,-1,1,-.2,.2},
                new double[]{0,.1,.2,.3,.4,.5,.6});
    }

    @Test public void epochChangeIsNotNormalizedAway() throws Exception {
        Path path = tmp.newFile().toPath();
        double[] x = {3,4}, y = {-.25,.25}, p = {.2,.8};
        RMaPdf.write(path, "A_vs_B", x, y, p, EPOCH);
        byte[] before = Files.readAllBytes(path);
        RMaPdf.write(path, "A_vs_B", x, y, p, EPOCH.plusSeconds(1));
        byte[] after = Files.readAllBytes(path);
        assertFalse(Arrays.equals(before, after));
        assertEquals(before.length, after.length);
        int differences = 0;
        for (int i = 0; i < before.length; i++) if (before[i] != after[i]) differences++;
        assertEquals(2, differences);
    }
}
