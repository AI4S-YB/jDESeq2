package org.deseq2.strict;

import org.deseq2.math.ArmaLapack;
import org.junit.Test;

/**
 * Golden vectors from the armadillo of the reference DESeq2 binary + reference
 * LAPACK 3.10 / BLAS: the Cox-Reid matrix chain of DESeq2.cpp, bit for bit.
 *
 * The p >= 4 vectors come from verify/oracle/CrLapackOracle.cpp (compiled with
 * the installed RcppArmadillo 0.10.8.1; for those sizes 10.7.3 and 10.8.1
 * route op_inv identically). The p = 3 vector is re-taken from Armadillo
 * 10.7.3, the version the Ubuntu DESeq2 1.34.0 binary was compiled against:
 * 10.7.3 applies guess_sympd_anysize before the LU fallback, so this matrix,
 * whose tiny analytic inverse fails the check_val test, takes the Cholesky
 * route. (10.8.1 only guesses for sizes >= 4 and gave the LU values.)
 */
public class ArmaLapackGoldenTest {

    /** p=1, armadillo route: tiny */
    @Test
    public void chain00_p1_tiny() {
        long[] bm = new long[] {
            0x3FBE1E9199F02BCBL
        };
        long[] invm = new long[] {
            0x4020FFBED195DDFCL
        };
        long[] dbm = new long[] {
            0xBEB381BBB05EEBDAL
        };
        double[][] b = StrictHex.M(bm, 1, 1);
        org.junit.Assert.assertEquals("route", "tiny", ArmaLapack.armaInvRoute(1, b));
        StrictHex.assertBits("det", 0x3FBE1E9199F02BCBL, ArmaLapack.armaDet(1, b));
        StrictHex.assertBits("log(det)", 0xC0011EBC5592F468L, org.deseq2.math.RMath.glog(StrictHex.D(0x3FBE1E9199F02BCBL)));
        double[][] inv = ArmaLapack.armaInv(1, b);
        org.junit.Assert.assertNotNull(inv);
        for (int j = 0; j < 1; j++) {
            for (int i = 0; i < 1; i++) {
                StrictHex.assertBits("inv(" + i + "," + j + ")", invm[j * 1 + i], inv[i][j]);
            }
        }
        double[][] db = StrictHex.M(dbm, 1, 1);
        StrictHex.assertBits("trace(inv*db)", 0xBEE4B987F3C3FD87L, ArmaLapack.armaTraceProd(inv, db));
        StrictHex.assertBits("trace(inv*db*inv*db)", 0x3DDAD83B3DD23E25L, ArmaLapack.armaTraceProd4(inv, db, inv, db));
    }

    /** p=3, armadillo 10.7.3 route: sympd (tiny rejected by check_val) */
    @Test
    public void chain01_p3_sympd() {
        long[] bm = new long[] {
            0x4092B9FD54531903L, 0x40C74BD3A85A6B46L, 0x40B15CC80FD0AA5DL, 0x40C74BD3A85A6B46L,
            0x41016D6B5F79F297L, 0x40C168A769B0F7E1L, 0x40B15CC80FD0AA5DL, 0x40C168A769B0F7E1L,
            0x40F0AF4C847FFB6DL
        };
        long[] invm = new long[] {
            0x40C3D77436ABC69BL, 0xC0897103D5B47B46L, 0xC081544DDF75B0FAL, 0xC0897103D5B47B46L,
            0x40504F95630E93A8L, 0x40463859C1E259A3L, 0xC081544DDF75B0FAL, 0x40463859C1E259A3L,
            0x403E452E609F8226L
        };
        long[] dbm = new long[] {
            0xC0FF717664B84911L, 0xC06E19BF6FD03E89L, 0xC0FF6269850060F2L, 0xC06E19BF6FD03E89L,
            0xC06E19BF6FD03E89L, 0x8000000000000000L, 0xC0FF6269850060F2L, 0x8000000000000000L,
            0xC0FF6269850060F2L
        };
        double[][] b = StrictHex.M(bm, 3, 3);
        org.junit.Assert.assertEquals("route", "sympd", ArmaLapack.armaInvRoute(3, b));
        StrictHex.assertBits("det", 0x412D1217F5800000L, ArmaLapack.armaDet(3, b));
        StrictHex.assertBits("log(det)", 0x402B88AC1088F075L, org.deseq2.math.RMath.glog(StrictHex.D(0x412D1217F5800000L)));
        double[][] inv = ArmaLapack.armaInv(3, b);
        org.junit.Assert.assertNotNull(inv);
        for (int j = 0; j < 3; j++) {
            for (int i = 0; i < 3; i++) {
                StrictHex.assertBits("inv(" + i + "," + j + ")", invm[j * 3 + i], inv[i][j]);
            }
        }
        double[][] db = StrictHex.M(dbm, 3, 3);
        StrictHex.assertBits("trace(inv*db)", 0xC1D16C9C771C9ACDL, ArmaLapack.armaTraceProd(inv, db));
        StrictHex.assertBits("trace(inv*db*inv*db)", 0x43B2F9ADC35E1D82L, ArmaLapack.armaTraceProd4(inv, db, inv, db));
    }

    /** p=4, armadillo route: sympd */
    @Test
    public void chain02_p4_sympd() {
        long[] bm = new long[] {
            0x411562A956FAC9C6L, 0x40F562A956FAC9C6L, 0x40F562A956FAC9C6L, 0x40F562A956FAC9C6L,
            0x40F562A956FAC9C6L, 0x40F562A956FAC9C6L, 0x0000000000000000L, 0x0000000000000000L,
            0x40F562A956FAC9C6L, 0x0000000000000000L, 0x40F562A956FAC9C6L, 0x0000000000000000L,
            0x40F562A956FAC9C6L, 0x0000000000000000L, 0x0000000000000000L, 0x40F562A956FAC9C6L
        };
        long[] invm = new long[] {
            0x3EE7F10AD671AAD8L, 0xBEE7F10AD671AAD7L, 0xBEE7F10AD671AAD6L, 0xBEE7F10AD671AAD5L,
            0xBEE7F10AD671AAD7L, 0x3EF7F10AD671AADAL, 0x3EE7F10AD671AAD5L, 0x3EE7F10AD671AAD5L,
            0xBEE7F10AD671AAD6L, 0x3EE7F10AD671AAD5L, 0x3EF7F10AD671AAD8L, 0x3EE7F10AD671AAD4L,
            0xBEE7F10AD671AAD5L, 0x3EE7F10AD671AAD5L, 0x3EE7F10AD671AAD4L, 0x3EF7F10AD671AAD7L
        };
        long[] dbm = new long[] {
            0xC006B583708E7BF9L, 0xC006B5820330F546L, 0xC006B583708E7BF9L, 0xC006B5820330F546L,
            0xC006B5820330F546L, 0xC006B5820330F546L, 0xC006B5820330F546L, 0xC006B5820330F546L,
            0xC006B583708E7BF9L, 0xC006B5820330F546L, 0xC0B43C6CE68FA303L, 0xC006B5820330F546L,
            0xC006B5820330F546L, 0xC006B5820330F546L, 0xC006B5820330F546L, 0xC007C04450045C9BL
        };
        double[][] b = StrictHex.M(bm, 4, 4);
        org.junit.Assert.assertEquals("route", "sympd", ArmaLapack.armaInvRoute(4, b));
        StrictHex.assertBits("det", 0x4409881BBC3234B4L, ArmaLapack.armaDet(4, b));
        StrictHex.assertBits("log(det)", 0x4046C2CD8BE8D4CCL, org.deseq2.math.RMath.glog(StrictHex.D(0x4409881BBC3234B4L)));
        double[][] inv = ArmaLapack.armaInv(4, b);
        org.junit.Assert.assertNotNull(inv);
        for (int j = 0; j < 4; j++) {
            for (int i = 0; i < 4; i++) {
                StrictHex.assertBits("inv(" + i + "," + j + ")", invm[j * 4 + i], inv[i][j]);
            }
        }
        double[][] db = StrictHex.M(dbm, 4, 4);
        StrictHex.assertBits("trace(inv*db)", 0xBFBE5288C06E571DL, ArmaLapack.armaTraceProd(inv, db));
        StrictHex.assertBits("trace(inv*db*inv*db)", 0x3F8CB1437FBAE656L, ArmaLapack.armaTraceProd4(inv, db, inv, db));
    }

    /** p=4, armadillo route: sympd-failed->lu */
    @Test
    public void chain03_p4_sympd_failed__lu() {
        long[] bm = new long[] {
            0x40D7BA955D7C6DB0L, 0x3F67C12C03AE8EAFL, 0x40D53FB8FFD3FC79L, 0x40D7BA952DFA15A9L,
            0x3F67C12C03AE8EAFL, 0x3F67C12C03AE8EAFL, 0x0000000000000000L, 0x0000000000000000L,
            0x40D53FB8FFD3FC79L, 0x0000000000000000L, 0x40D53FB8FFD3FC79L, 0x40D53FB8FFD3FC79L,
            0x40D7BA952DFA15A9L, 0x0000000000000000L, 0x40D53FB8FFD3FC79L, 0x40D7BA952DFA15A9L
        };
        long[] invm = new long[] {
            0xC270811844375452L, 0x4270811844375452L, 0x3F594B2F00F79D68L, 0x427081184437544CL,
            0x4270811844375451L, 0xC27081184421C690L, 0xBF594B2F00F79D67L, 0xC27081184437544CL,
            0x3F594B2F00F79D67L, 0xBF594B2F00F79D67L, 0x3F3CD1B5C1B71BFEL, 0xBF5FBED92C952571L,
            0x427081184437544CL, 0xC27081184437544CL, 0xBF5FBED92C952571L, 0xC270811844375445L
        };
        long[] dbm = new long[] {
            0xBF2C581FE51C550AL, 0x8000000000000000L, 0x8000000000000000L, 0x8000000000000000L,
            0x8000000000000000L, 0xBFE1138985712D9EL, 0xBFD03C49961EF5BFL, 0x8000000000000000L,
            0x8000000000000000L, 0xBFD03C49961EF5BFL, 0xC00439E578F253F2L, 0x8000000000000000L,
            0x8000000000000000L, 0x8000000000000000L, 0x8000000000000000L, 0x8000000000000000L
        };
        double[][] b = StrictHex.M(bm, 4, 4);
        org.junit.Assert.assertEquals("route", "sympd-failed->lu", ArmaLapack.armaInvRoute(4, b));
        StrictHex.assertBits("det", 0xBE82F610CE13DF96L, ArmaLapack.armaDet(4, b));
        StrictHex.assertBits("log(det)", 0xFFF8000000000000L, org.deseq2.math.RMath.glog(StrictHex.D(0xBE82F610CE13DF96L)));
        double[][] inv = ArmaLapack.armaInv(4, b);
        org.junit.Assert.assertNotNull(inv);
        for (int j = 0; j < 4; j++) {
            for (int i = 0; i < 4; i++) {
                StrictHex.assertBits("inv(" + i + "," + j + ")", invm[j * 4 + i], inv[i][j]);
            }
        }
        double[][] db = StrictHex.M(dbm, 4, 4);
        StrictHex.assertBits("trace(inv*db)", 0x42619F24BD509FB2L, ArmaLapack.armaTraceProd(inv, db));
        StrictHex.assertBits("trace(inv*db*inv*db)", 0x44D3685CFCD257BEL, ArmaLapack.armaTraceProd4(inv, db, inv, db));
    }

    /** p=5, armadillo route: sympd */
    @Test
    public void chain04_p5_sympd() {
        long[] bm = new long[] {
            0x40D4F75B8A75E7BAL, 0x40B0C5E2D52B1FC8L, 0x40B0C5E2D52B1FC8L, 0x40B0C5E2D52B1FC8L,
            0x40B0C5E2D52B1FC8L, 0x40B0C5E2D52B1FC8L, 0x40B0C5E2D52B1FC8L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x40B0C5E2D52B1FC8L, 0x0000000000000000L,
            0x40B0C5E2D52B1FC8L, 0x0000000000000000L, 0x0000000000000000L, 0x40B0C5E2D52B1FC8L,
            0x0000000000000000L, 0x0000000000000000L, 0x40B0C5E2D52B1FC8L, 0x0000000000000000L,
            0x40B0C5E2D52B1FC8L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x40B0C5E2D52B1FC8L
        };
        long[] invm = new long[] {
            0x3F2E86779D36672BL, 0xBF2E86779D36672AL, 0xBF2E86779D36672BL, 0xBF2E86779D36672CL,
            0xBF2E86779D36672CL, 0xBF2E86779D36672AL, 0x3F3E86779D366729L, 0x3F2E86779D36672AL,
            0x3F2E86779D36672BL, 0x3F2E86779D36672BL, 0xBF2E86779D36672BL, 0x3F2E86779D36672AL,
            0x3F3E86779D36672AL, 0x3F2E86779D36672DL, 0x3F2E86779D36672CL, 0xBF2E86779D36672CL,
            0x3F2E86779D36672BL, 0x3F2E86779D36672DL, 0x3F3E86779D36672CL, 0x3F2E86779D36672DL,
            0xBF2E86779D36672CL, 0x3F2E86779D36672BL, 0x3F2E86779D36672CL, 0x3F2E86779D36672DL,
            0x3F3E86779D36672BL
        };
        long[] dbm = new long[] {
            0xC10B6B7443A02DCFL, 0xC089B3CA82A0E86FL, 0xC10B51C0791D8CE7L, 0xC02F141A6262B72FL,
            0xC089B3CA82A0E86FL, 0xC089B3CA82A0E86FL, 0xC089B3CA82A0E86FL, 0x0000000000000000L,
            0xC02F141A6262B72FL, 0xC089B3CA82A0E86FL, 0xC10B51C0791D8CE7L, 0x0000000000000000L,
            0xC10BB902FF03B26FL, 0x0000000000000000L, 0xC0A9D0A1798961E5L, 0xC02F141A6262B72FL,
            0xC02F141A6262B72FL, 0x0000000000000000L, 0xC17CAA9CD8E51C67L, 0xC02F141A6262B72FL,
            0xC089B3CA82A0E86FL, 0xC089B3CA82A0E86FL, 0xC0A9D0A1798961E5L, 0xC02F141A6262B72FL,
            0xC0B01ECA0D18CE00L
        };
        double[][] b = StrictHex.M(bm, 5, 5);
        org.junit.Assert.assertEquals("route", "sympd", ArmaLapack.armaInvRoute(5, b));
        StrictHex.assertBits("det", 0x43B441C3B6DE97A0L, ArmaLapack.armaDet(5, b));
        StrictHex.assertBits("log(det)", 0x4044E990FD44401AL, org.deseq2.math.RMath.glog(StrictHex.D(0x43B441C3B6DE97A0L)));
        double[][] inv = ArmaLapack.armaInv(5, b);
        org.junit.Assert.assertNotNull(inv);
        for (int j = 0; j < 5; j++) {
            for (int i = 0; i < 5; i++) {
                StrictHex.assertBits("inv(" + i + "," + j + ")", invm[j * 5 + i], inv[i][j]);
            }
        }
        double[][] db = StrictHex.M(dbm, 5, 5);
        StrictHex.assertBits("trace(inv*db)", 0xC0CB751190D2444AL, ArmaLapack.armaTraceProd(inv, db));
        StrictHex.assertBits("trace(inv*db*inv*db)", 0x41A75FA2195B16D8L, ArmaLapack.armaTraceProd4(inv, db, inv, db));
    }

    /** p=6, armadillo route: sympd */
    @Test
    public void chain05_p6_sympd() {
        long[] bm = new long[] {
            0x409ECB3EF33A4372L, 0x4074877F4CD1824CL, 0x4074877F4CD1824CL, 0x4074877F4CD1824CL,
            0x4074877F4CD1824CL, 0x4074877F4CD1824CL, 0x4074877F4CD1824CL, 0x4074877F4CD1824CL,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x4074877F4CD1824CL, 0x0000000000000000L, 0x4074877F4CD1824CL, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x4074877F4CD1824CL, 0x0000000000000000L,
            0x0000000000000000L, 0x4074877F4CD1824CL, 0x0000000000000000L, 0x0000000000000000L,
            0x4074877F4CD1824CL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x4074877F4CD1824CL, 0x0000000000000000L, 0x4074877F4CD1824CL, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x4074877F4CD1824CL
        };
        long[] invm = new long[] {
            0x3F68F0A292065719L, 0xBF68F0A29206571AL, 0xBF68F0A292065718L, 0xBF68F0A292065719L,
            0xBF68F0A292065718L, 0xBF68F0A292065719L, 0xBF68F0A29206571AL, 0x3F78F0A292065718L,
            0x3F68F0A29206571BL, 0x3F68F0A29206571CL, 0x3F68F0A29206571AL, 0x3F68F0A29206571BL,
            0xBF68F0A292065718L, 0x3F68F0A29206571BL, 0x3F78F0A292065713L, 0x3F68F0A292065719L,
            0x3F68F0A292065718L, 0x3F68F0A292065719L, 0xBF68F0A292065719L, 0x3F68F0A29206571CL,
            0x3F68F0A292065719L, 0x3F78F0A292065716L, 0x3F68F0A29206571AL, 0x3F68F0A29206571AL,
            0xBF68F0A292065718L, 0x3F68F0A29206571AL, 0x3F68F0A292065718L, 0x3F68F0A29206571AL,
            0x3F78F0A292065714L, 0x3F68F0A292065718L, 0xBF68F0A292065719L, 0x3F68F0A29206571BL,
            0x3F68F0A292065719L, 0x3F68F0A29206571AL, 0x3F68F0A292065718L, 0x3F78F0A292065715L
        };
        long[] dbm = new long[] {
            0xC0F6EF4C735CC50AL, 0xC0F6EF3246363E38L, 0xC0F6EF47AE794B5CL, 0xC0F02765CFBBF239L,
            0xC0F6EF4C735CC50AL, 0xC0F027610AD8788CL, 0xC0F6EF3246363E38L, 0xC0F6EF3246365E06L,
            0xC0F6EF2D8152E45AL, 0xC0F0274BA2958B35L, 0xC0F6EF3246365E06L, 0xC0F02746DDB1F1BAL,
            0xC0F6EF47AE794B5CL, 0xC0F6EF2D8152E45AL, 0xC0F6EF47B7873AF7L, 0xC0F027610AD8985BL,
            0xC0F6EF47AE796B2CL, 0xC0F0276113E64857L, 0xC0F02765CFBBF239L, 0xC0F0274BA2958B35L,
            0xC0F027610AD8985BL, 0xC0F02765CFBC1207L, 0xC0F02765CFBC1207L, 0xC0F027610AD8788CL,
            0xC0F6EF4C735CC50AL, 0xC0F6EF3246365E06L, 0xC0F6EF47AE796B2CL, 0xC0F02765CFBC1207L,
            0xC0F6EF4C735CE4D8L, 0xC0F027610AD8788CL, 0xC0F027610AD8788CL, 0xC0F02746DDB1F1BAL,
            0xC0F0276113E64857L, 0xC0F027610AD8788CL, 0xC0F027610AD8788CL, 0xC0F0276113E64857L
        };
        double[][] b = StrictHex.M(bm, 6, 6);
        org.junit.Assert.assertEquals("route", "sympd", ArmaLapack.armaInvRoute(6, b));
        StrictHex.assertBits("det", 0x4311D905615DE21BL, ArmaLapack.armaDet(6, b));
        StrictHex.assertBits("log(det)", 0x404162217E04E72FL, org.deseq2.math.RMath.glog(StrictHex.D(0x4311D905615DE21BL)));
        double[][] inv = ArmaLapack.armaInv(6, b);
        org.junit.Assert.assertNotNull(inv);
        for (int j = 0; j < 6; j++) {
            for (int i = 0; i < 6; i++) {
                StrictHex.assertBits("inv(" + i + "," + j + ")", invm[j * 6 + i], inv[i][j]);
            }
        }
        double[][] db = StrictHex.M(dbm, 6, 6);
        StrictHex.assertBits("trace(inv*db)", 0xC0B2D610FCB157ABL, ArmaLapack.armaTraceProd(inv, db));
        StrictHex.assertBits("trace(inv*db*inv*db)", 0x41755495E810464AL, ArmaLapack.armaTraceProd4(inv, db, inv, db));
    }

    /** p=7, armadillo route: sympd */
    @Test
    public void chain06_p7_sympd() {
        long[] bm = new long[] {
            0x40C61CE4626F8A1BL, 0x409945974BED301EL, 0x409945974BED301EL, 0x409945974BED301EL,
            0x409945974BED301EL, 0x409945974BED301EL, 0x409945974BED301EL, 0x409945974BED301EL,
            0x409945974BED301EL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x409945974BED301EL, 0x0000000000000000L,
            0x409945974BED301EL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x409945974BED301EL, 0x0000000000000000L, 0x0000000000000000L,
            0x409945974BED301EL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x409945974BED301EL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x409945974BED301EL, 0x0000000000000000L, 0x0000000000000000L, 0x409945974BED301EL,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x409945974BED301EL, 0x0000000000000000L, 0x409945974BED301EL, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x409945974BED301EL
        };
        long[] invm = new long[] {
            0x3F44427BF974A13EL, 0xBF44427BF974A13EL, 0xBF44427BF974A13EL, 0xBF44427BF974A13EL,
            0xBF44427BF974A141L, 0xBF44427BF974A13EL, 0xBF44427BF974A140L, 0xBF44427BF974A13EL,
            0x3F54427BF974A13EL, 0x3F44427BF974A13EL, 0x3F44427BF974A13EL, 0x3F44427BF974A140L,
            0x3F44427BF974A13EL, 0x3F44427BF974A13FL, 0xBF44427BF974A13EL, 0x3F44427BF974A13EL,
            0x3F54427BF974A13EL, 0x3F44427BF974A13FL, 0x3F44427BF974A141L, 0x3F44427BF974A13EL,
            0x3F44427BF974A140L, 0xBF44427BF974A13EL, 0x3F44427BF974A13EL, 0x3F44427BF974A13FL,
            0x3F54427BF974A13EL, 0x3F44427BF974A141L, 0x3F44427BF974A13EL, 0x3F44427BF974A140L,
            0xBF44427BF974A141L, 0x3F44427BF974A140L, 0x3F44427BF974A141L, 0x3F44427BF974A141L,
            0x3F54427BF974A141L, 0x3F44427BF974A141L, 0x3F44427BF974A143L, 0xBF44427BF974A13EL,
            0x3F44427BF974A13EL, 0x3F44427BF974A13EL, 0x3F44427BF974A13EL, 0x3F44427BF974A141L,
            0x3F54427BF974A13EL, 0x3F44427BF974A140L, 0xBF44427BF974A140L, 0x3F44427BF974A13FL,
            0x3F44427BF974A140L, 0x3F44427BF974A140L, 0x3F44427BF974A143L, 0x3F44427BF974A140L,
            0x3F54427BF974A140L
        };
        long[] dbm = new long[] {
            0xC0DC4417250A9AFEL, 0xC0DC441725004C34L, 0xBEC49D94743E49B2L, 0xC0DC4417250A9AFEL,
            0xBEC49D94743E49B2L, 0xBFFE3E5E8952A0D6L, 0xC0DC417AC4070151L, 0xC0DC441725004C34L,
            0xC0DC441725004C34L, 0x0000000000000000L, 0xC0DC441725004C34L, 0x0000000000000000L,
            0xBFFE3E5E8952A0D6L, 0xC0DC417AC4070151L, 0xBEC49D94743E49B2L, 0x0000000000000000L,
            0xC033FB192F1A2815L, 0xC033FB192EEF6AF5L, 0xC033FB192EEF6AF5L, 0xC033FB1905B4420DL,
            0xC033FB1905B4420DL, 0xC0DC4417250A9AFEL, 0xC0DC441725004C34L, 0xC033FB192EEF6AF5L,
            0xC0DC560EB9C135E3L, 0xC051F794C0E9AF68L, 0xC052708E30C02FB1L, 0xC0DC46798A486E61L,
            0xBEC49D94743E49B2L, 0x0000000000000000L, 0xC033FB192EEF6AF5L, 0xC051F794C0E9AF68L,
            0xC051F794C0E9AF68L, 0xC051F794B69AE52EL, 0xC033FB1905B4420DL, 0xBFFE3E5E8952A0D6L,
            0xBFFE3E5E8952A0D6L, 0xC033FB1905B4420DL, 0xC052708E30C02FB1L, 0xC051F794B69AE52EL,
            0xC052708E30C02FB1L, 0xC035DEFEEE496C1AL, 0xC0DC417AC4070151L, 0xC0DC417AC4070151L,
            0xC033FB1905B4420DL, 0xC0DC46798A486E61L, 0xC033FB1905B4420DL, 0xC035DEFEEE496C1AL,
            0xC0DC46798A486E61L
        };
        double[][] b = StrictHex.M(bm, 7, 7);
        org.junit.Assert.assertEquals("route", "sympd", ArmaLapack.armaInvRoute(7, b));
        StrictHex.assertBits("det", 0x44988688314DAC06L, ArmaLapack.armaDet(7, b));
        StrictHex.assertBits("log(det)", 0x4049DC298197859FL, org.deseq2.math.RMath.glog(StrictHex.D(0x44988688314DAC06L)));
        double[][] inv = ArmaLapack.armaInv(7, b);
        org.junit.Assert.assertNotNull(inv);
        for (int j = 0; j < 7; j++) {
            for (int i = 0; i < 7; i++) {
                StrictHex.assertBits("inv(" + i + "," + j + ")", invm[j * 7 + i], inv[i][j]);
            }
        }
        double[][] db = StrictHex.M(dbm, 7, 7);
        StrictHex.assertBits("trace(inv*db)", 0xC05F8065E63055BEL, ArmaLapack.armaTraceProd(inv, db));
        StrictHex.assertBits("trace(inv*db*inv*db)", 0x40CEDF4D4912E2EEL, ArmaLapack.armaTraceProd4(inv, db, inv, db));
    }

    /** p=8, armadillo route: sympd */
    @Test
    public void chain07_p8_sympd() {
        long[] bm = new long[] {
            0x404631F91C4762DFL, 0x401631F91C4762DFL, 0x401631F91C4762DFL, 0x401631F91C4762DFL,
            0x401631F91C4762DFL, 0x401631F91C4762DFL, 0x401631F91C4762DFL, 0x401631F91C4762DFL,
            0x401631F91C4762DFL, 0x401631F91C4762DFL, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x401631F91C4762DFL, 0x0000000000000000L, 0x401631F91C4762DFL, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x401631F91C4762DFL, 0x0000000000000000L, 0x0000000000000000L, 0x401631F91C4762DFL,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x401631F91C4762DFL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x401631F91C4762DFL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x401631F91C4762DFL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x401631F91C4762DFL, 0x0000000000000000L, 0x0000000000000000L,
            0x401631F91C4762DFL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x401631F91C4762DFL, 0x0000000000000000L,
            0x401631F91C4762DFL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x401631F91C4762DFL
        };
        long[] invm = new long[] {
            0x3FC7116B458BC74AL, 0xBFC7116B458BC749L, 0xBFC7116B458BC74CL, 0xBFC7116B458BC74DL,
            0xBFC7116B458BC74BL, 0xBFC7116B458BC74CL, 0xBFC7116B458BC74CL, 0xBFC7116B458BC74BL,
            0xBFC7116B458BC749L, 0x3FD7116B458BC74CL, 0x3FC7116B458BC74CL, 0x3FC7116B458BC74CL,
            0x3FC7116B458BC74AL, 0x3FC7116B458BC74AL, 0x3FC7116B458BC74BL, 0x3FC7116B458BC74AL,
            0xBFC7116B458BC74CL, 0x3FC7116B458BC74CL, 0x3FD7116B458BC750L, 0x3FC7116B458BC74FL,
            0x3FC7116B458BC74EL, 0x3FC7116B458BC74FL, 0x3FC7116B458BC74FL, 0x3FC7116B458BC74FL,
            0xBFC7116B458BC74DL, 0x3FC7116B458BC74CL, 0x3FC7116B458BC74FL, 0x3FD7116B458BC74FL,
            0x3FC7116B458BC74CL, 0x3FC7116B458BC74EL, 0x3FC7116B458BC74EL, 0x3FC7116B458BC74CL,
            0xBFC7116B458BC74BL, 0x3FC7116B458BC74AL, 0x3FC7116B458BC74EL, 0x3FC7116B458BC74CL,
            0x3FD7116B458BC74DL, 0x3FC7116B458BC74CL, 0x3FC7116B458BC74CL, 0x3FC7116B458BC74BL,
            0xBFC7116B458BC74CL, 0x3FC7116B458BC74AL, 0x3FC7116B458BC74FL, 0x3FC7116B458BC74EL,
            0x3FC7116B458BC74CL, 0x3FD7116B458BC74FL, 0x3FC7116B458BC74EL, 0x3FC7116B458BC74CL,
            0xBFC7116B458BC74CL, 0x3FC7116B458BC74BL, 0x3FC7116B458BC74FL, 0x3FC7116B458BC74EL,
            0x3FC7116B458BC74CL, 0x3FC7116B458BC74EL, 0x3FD7116B458BC74FL, 0x3FC7116B458BC74CL,
            0xBFC7116B458BC74BL, 0x3FC7116B458BC74AL, 0x3FC7116B458BC74FL, 0x3FC7116B458BC74CL,
            0x3FC7116B458BC74BL, 0x3FC7116B458BC74CL, 0x3FC7116B458BC74CL, 0x3FD7116B458BC74EL
        };
        long[] dbm = new long[] {
            0xC11FF8C7F1B883B1L, 0xC0FB7D235BC7281AL, 0xC11FF8BEB6170C32L, 0xC0912F30E66236DDL,
            0xC0027742EEFE05E4L, 0xC1192AA5100BA462L, 0xC1192A9BD46ABF4FL, 0xC0FB388B86B37D3BL,
            0xC0FB7D235BC7281AL, 0xC1B2ACC300D2020EL, 0xC0FB7D235BC7281AL, 0xC09125F5457D23BBL,
            0xC1B2AB0B2E9C459BL, 0xC0915833015A75CCL, 0xC0915833015A75CCL, 0xC1B2ACBEB754B0AEL,
            0xC11FF8BEB6170C32L, 0xC0FB7D235BC7281AL, 0xC1200E67B93E800AL, 0xC0AA9B58D5B88352L,
            0xC0A2085E32F9F175L, 0xC1192A9BD46ABF4FL, 0xC1192A9BD46ABF4FL, 0xC0FBC8CE78490317L,
            0xC0912F30E66236DDL, 0xC09125F5457D23BBL, 0xC0AA9B58D5B88352L, 0xC0AA9FF6A62B0CE4L,
            0xC0A20CFC036C7B06L, 0xC0912F30E66236DDL, 0xC09125F5457D23BBL, 0xC0A2085E32F9F175L,
            0xC0027742EEFE05E4L, 0xC1B2AB0B2E9C459BL, 0xC0A2085E32F9F175L, 0xC0A20CFC036C7B06L,
            0xC1B2AB14351A4776L, 0xC02DBCAE613299DAL, 0xC0291EDDEEA908AFL, 0xC1B2AB1432CB5F3DL,
            0xC1192AA5100BA462L, 0xC0915833015A75CCL, 0xC1192A9BD46ABF4FL, 0xC0912F30E66236DDL,
            0xC02DBCAE613299DAL, 0xC1192AD74DC781B4L, 0xC1192ACE12269CA1L, 0xC0291EDDEEA908AFL,
            0xC1192A9BD46ABF4FL, 0xC0915833015A75CCL, 0xC1192A9BD46ABF4FL, 0xC09125F5457D23BBL,
            0xC0291EDDEEA908AFL, 0xC1192ACE12269CA1L, 0xC1192ACE12269CA1L, 0xC0291EDDEEA908AFL,
            0xC0FB388B86B37D3BL, 0xC1B2ACBEB754B0AEL, 0xC0FBC8CE78490317L, 0xC0A2085E32F9F175L,
            0xC1B2AB1432CB5F3DL, 0xC0291EDDEEA908AFL, 0xC0291EDDEEA908AFL, 0xC1B2ACC7BB83CA50L
        };
        double[][] b = StrictHex.M(bm, 8, 8);
        org.junit.Assert.assertEquals("route", "sympd", ArmaLapack.armaInvRoute(8, b));
        StrictHex.assertBits("det", 0x412B6CC1066D4114L, ArmaLapack.armaDet(8, b));
        StrictHex.assertBits("log(det)", 0x402B6AD4FB0A0D31L, org.deseq2.math.RMath.glog(StrictHex.D(0x412B6CC1066D4114L)));
        double[][] inv = ArmaLapack.armaInv(8, b);
        org.junit.Assert.assertNotNull(inv);
        for (int j = 0; j < 8; j++) {
            for (int i = 0; i < 8; i++) {
                StrictHex.assertBits("inv(" + i + "," + j + ")", invm[j * 8 + i], inv[i][j]);
            }
        }
        double[][] db = StrictHex.M(dbm, 8, 8);
        StrictHex.assertBits("trace(inv*db)", 0xC1C434C6A2A25878L, ArmaLapack.armaTraceProd(inv, db));
        StrictHex.assertBits("trace(inv*db*inv*db)", 0x43997E3615F85516L, ArmaLapack.armaTraceProd4(inv, db, inv, db));
    }

    /** p=5, armadillo route: diag */
    @Test
    public void chain08_p5_diag() {
        long[] bm = new long[] {
            0x403F712315E3B94FL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x40377F6413730993L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x4033C7CD56D62CE6L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x3FF5C33537EFDF98L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x402190478E761EDBL
        };
        long[] invm = new long[] {
            0x3FA048B305587E1DL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x3FA5CA18BE9BA5BEL, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x3FA9E254E4DD4982L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x3FE786D4347AE1C1L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x3FBD26B5DDFC89B6L
        };
        long[] dbm = new long[] {
            0xC089CBD30C63C16EL, 0xC089CBD30C63C16EL, 0xBFE593D5374F4730L, 0xC089C66E1715ED9CL,
            0xC089CBD30C63C16EL, 0xC089CBD30C63C16EL, 0xC09CA84BEF416E7FL, 0xC08F8A29C76CEF62L,
            0xC089C66E1715ED9CL, 0xC089CBD30C63C16EL, 0xBFE593D5374F4730L, 0xC08F8A29C76CEF62L,
            0xC0BA0A445B45B4ABL, 0xC0B618FF225816BFL, 0xC0B619ABC101D139L, 0xC089C66E1715ED9CL,
            0xC089C66E1715ED9CL, 0xC0B618FF225816BFL, 0xC0B951CCE53AD472L, 0xC0B951CCE53AD472L,
            0xC089CBD30C63C16EL, 0xC089CBD30C63C16EL, 0xC0B619ABC101D139L, 0xC0B951CCE53AD472L,
            0xC0B9527983E48EEDL
        };
        double[][] b = StrictHex.M(bm, 5, 5);
        org.junit.Assert.assertEquals("route", "diag", ArmaLapack.armaInvRoute(5, b));
        StrictHex.assertBits("det", 0x41054EF9AB5C00B8L, ArmaLapack.armaDet(5, b));
        StrictHex.assertBits("log(det)", 0x402823D990C26D42L, org.deseq2.math.RMath.glog(StrictHex.D(0x41054EF9AB5C00B8L)));
        double[][] inv = ArmaLapack.armaInv(5, b);
        org.junit.Assert.assertNotNull(inv);
        for (int j = 0; j < 5; j++) {
            for (int i = 0; i < 5; i++) {
                StrictHex.assertBits("inv(" + i + "," + j + ")", invm[j * 5 + i], inv[i][j]);
            }
        }
        double[][] db = StrictHex.M(dbm, 5, 5);
        StrictHex.assertBits("trace(inv*db)", 0xC0B738F7A7C1A73DL, ArmaLapack.armaTraceProd(inv, db));
        StrictHex.assertBits("trace(inv*db*inv*db)", 0x417FB5848C1DDCE0L, ArmaLapack.armaTraceProd4(inv, db, inv, db));
    }

    /** b = x.t() * (x.each_col() % w), n=2 p=2 */
    @Test
    public void xtWx_n2_p2() {
        long[] xm = new long[] {
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x0000000000000000L
        };
        double[][] cols = new double[2][2];
        for (int j = 0; j < 2; j++) {
            for (int i = 0; i < 2; i++) {
                cols[j][i] = StrictHex.D(xm[j * 2 + i]);
            }
        }
        double[] w = StrictHex.D(new long[] {
            0x3F8092FDDBFCA9F5L, 0x3F8092FDDBFCA9F5L
        });
        long[] bm = new long[] {
            0x3F9092FDDBFCA9F5L, 0x3F8092FDDBFCA9F5L, 0x3F8092FDDBFCA9F5L, 0x3F8092FDDBFCA9F5L
        };
        double[][] b = ArmaLapack.xtWx(cols, 2, 2, w);
        for (int j = 0; j < 2; j++) {
            for (int i = 0; i < 2; i++) {
                StrictHex.assertBits("b(" + i + "," + j + ")", bm[j * 2 + i], b[i][j]);
            }
        }
    }

    /** b = x.t() * (x.each_col() % w), n=3 p=2 */
    @Test
    public void xtWx_n3_p2() {
        long[] xm = new long[] {
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x0000000000000000L
        };
        double[][] cols = new double[2][3];
        for (int j = 0; j < 2; j++) {
            for (int i = 0; i < 3; i++) {
                cols[j][i] = StrictHex.D(xm[j * 3 + i]);
            }
        }
        double[] w = StrictHex.D(new long[] {
            0x3F595FC4D48A2115L, 0x3F595FC4D48A2115L, 0x3F595FC4D48A2115L
        });
        long[] bm = new long[] {
            0x3F7307D39F6798D0L, 0x3F695FC4D48A2115L, 0x3F695FC4D48A2115L, 0x3F695FC4D48A2115L
        };
        double[][] b = ArmaLapack.xtWx(cols, 3, 2, w);
        for (int j = 0; j < 2; j++) {
            for (int i = 0; i < 2; i++) {
                StrictHex.assertBits("b(" + i + "," + j + ")", bm[j * 2 + i], b[i][j]);
            }
        }
    }

    /** b = x.t() * (x.each_col() % w), n=4 p=4 */
    @Test
    public void xtWx_n4_p4() {
        long[] xm = new long[] {
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x3FF0000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x3FF0000000000000L, 0x0000000000000000L
        };
        double[][] cols = new double[4][4];
        for (int j = 0; j < 4; j++) {
            for (int i = 0; i < 4; i++) {
                cols[j][i] = StrictHex.D(xm[j * 4 + i]);
            }
        }
        double[] w = StrictHex.D(new long[] {
            0x40F562A956FAC9C6L, 0x40F562A956FAC9C6L, 0x40F562A956FAC9C6L, 0x40F562A956FAC9C6L
        });
        long[] bm = new long[] {
            0x411562A956FAC9C6L, 0x40F562A956FAC9C6L, 0x40F562A956FAC9C6L, 0x40F562A956FAC9C6L,
            0x40F562A956FAC9C6L, 0x40F562A956FAC9C6L, 0x0000000000000000L, 0x0000000000000000L,
            0x40F562A956FAC9C6L, 0x0000000000000000L, 0x40F562A956FAC9C6L, 0x0000000000000000L,
            0x40F562A956FAC9C6L, 0x0000000000000000L, 0x0000000000000000L, 0x40F562A956FAC9C6L
        };
        double[][] b = ArmaLapack.xtWx(cols, 4, 4, w);
        for (int j = 0; j < 4; j++) {
            for (int i = 0; i < 4; i++) {
                StrictHex.assertBits("b(" + i + "," + j + ")", bm[j * 4 + i], b[i][j]);
            }
        }
    }

    /** b = x.t() * (x.each_col() % w), n=5 p=1 */
    @Test
    public void xtWx_n5_p1() {
        long[] xm = new long[] {
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L
        };
        double[][] cols = new double[1][5];
        for (int j = 0; j < 1; j++) {
            for (int i = 0; i < 5; i++) {
                cols[j][i] = StrictHex.D(xm[j * 5 + i]);
            }
        }
        double[] w = StrictHex.D(new long[] {
            0x4011B602C2F63A83L, 0x4011B602C2F63A83L, 0x4011B602C2F63A83L, 0x4011B602C2F63A83L,
            0x4011B602C2F63A83L
        });
        long[] bm = new long[] {
            0x4036238373B3C924L
        };
        double[][] b = ArmaLapack.xtWx(cols, 5, 1, w);
        for (int j = 0; j < 1; j++) {
            for (int i = 0; i < 1; i++) {
                StrictHex.assertBits("b(" + i + "," + j + ")", bm[j * 1 + i], b[i][j]);
            }
        }
    }

    /** b = x.t() * (x.each_col() % w), n=6 p=2 */
    @Test
    public void xtWx_n6_p2() {
        long[] xm = new long[] {
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x0000000000000000L
        };
        double[][] cols = new double[2][6];
        for (int j = 0; j < 2; j++) {
            for (int i = 0; i < 6; i++) {
                cols[j][i] = StrictHex.D(xm[j * 6 + i]);
            }
        }
        double[] w = StrictHex.D(new long[] {
            0x406779FF16322DB1L, 0x406779FF16322DB1L, 0x406779FF16322DB1L, 0x406779FF16322DB1L,
            0x406779FF16322DB1L, 0x406779FF16322DB1L
        });
        long[] bm = new long[] {
            0x40919B7F50A5A245L, 0x408D587EDBBEB91DL, 0x408D587EDBBEB91DL, 0x408D587EDBBEB91DL
        };
        double[][] b = ArmaLapack.xtWx(cols, 6, 2, w);
        for (int j = 0; j < 2; j++) {
            for (int i = 0; i < 2; i++) {
                StrictHex.assertBits("b(" + i + "," + j + ")", bm[j * 2 + i], b[i][j]);
            }
        }
    }

    /** b = x.t() * (x.each_col() % w), n=9 p=6 */
    @Test
    public void xtWx_n9_p6() {
        long[] xm = new long[] {
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x3FF0000000000000L, 0x0000000000000000L
        };
        double[][] cols = new double[6][9];
        for (int j = 0; j < 6; j++) {
            for (int i = 0; i < 9; i++) {
                cols[j][i] = StrictHex.D(xm[j * 9 + i]);
            }
        }
        double[] w = StrictHex.D(new long[] {
            0x4016B4EC20D993E2L, 0x4016B4EC20D993E2L, 0x4016B4EC20D993E2L, 0x4016B4EC20D993E2L,
            0x4016B4EC20D993E2L, 0x4016B4EC20D993E2L, 0x4016B4EC20D993E2L, 0x4016B4EC20D993E2L,
            0x4016B4EC20D993E2L
        });
        long[] bm = new long[] {
            0x40498B89A4F4C65DL, 0x4016B4EC20D993E2L, 0x4026B4EC20D993E2L, 0x4026B4EC20D993E2L,
            0x4026B4EC20D993E2L, 0x4016B4EC20D993E2L, 0x4016B4EC20D993E2L, 0x4016B4EC20D993E2L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x4026B4EC20D993E2L, 0x0000000000000000L, 0x4026B4EC20D993E2L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x4026B4EC20D993E2L, 0x0000000000000000L,
            0x0000000000000000L, 0x4026B4EC20D993E2L, 0x0000000000000000L, 0x0000000000000000L,
            0x4026B4EC20D993E2L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x4026B4EC20D993E2L, 0x0000000000000000L, 0x4016B4EC20D993E2L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x4016B4EC20D993E2L
        };
        double[][] b = ArmaLapack.xtWx(cols, 9, 6, w);
        for (int j = 0; j < 6; j++) {
            for (int i = 0; i < 6; i++) {
                StrictHex.assertBits("b(" + i + "," + j + ")", bm[j * 6 + i], b[i][j]);
            }
        }
    }

    /** b = x.t() * (x.each_col() % w), n=12 p=3 */
    @Test
    public void xtWx_n12_p3() {
        long[] xm = new long[] {
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x0000000000000000L
        };
        double[][] cols = new double[3][12];
        for (int j = 0; j < 3; j++) {
            for (int i = 0; i < 12; i++) {
                cols[j][i] = StrictHex.D(xm[j * 12 + i]);
            }
        }
        double[] w = StrictHex.D(new long[] {
            0x402B9AFFB541ECF9L, 0x402B9AFFB541ECF9L, 0x402B9AFFB541ECF9L, 0x402B9AFFB541ECF9L,
            0x402B9AFFB541ECF9L, 0x402B9AFFB541ECF9L, 0x402B9AFFB541ECF9L, 0x402B9AFFB541ECF9L,
            0x402B9AFFB541ECF9L, 0x402B9AFFB541ECF9L, 0x402B9AFFB541ECF9L, 0x402B9AFFB541ECF9L
        });
        long[] bm = new long[] {
            0x4064B43FC7F171BCL, 0x405140DFD149341CL, 0x4054B43FC7F171BBL, 0x405140DFD149341CL,
            0x405140DFD149341CL, 0x0000000000000000L, 0x4054B43FC7F171BBL, 0x0000000000000000L,
            0x4054B43FC7F171BBL
        };
        double[][] b = ArmaLapack.xtWx(cols, 12, 3, w);
        for (int j = 0; j < 3; j++) {
            for (int i = 0; i < 3; i++) {
                StrictHex.assertBits("b(" + i + "," + j + ")", bm[j * 3 + i], b[i][j]);
            }
        }
    }

    /** b = x.t() * (x.each_col() % w), n=24 p=8 */
    @Test
    public void xtWx_n24_p8() {
        long[] xm = new long[] {
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x3FF0000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3FF0000000000000L, 0x0000000000000000L
        };
        double[][] cols = new double[8][24];
        for (int j = 0; j < 8; j++) {
            for (int i = 0; i < 24; i++) {
                cols[j][i] = StrictHex.D(xm[j * 24 + i]);
            }
        }
        double[] w = StrictHex.D(new long[] {
            0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L,
            0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L,
            0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L,
            0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L,
            0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L,
            0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L, 0x3F20D06A9B89C272L
        });
        long[] bm = new long[] {
            0x3F69389FE94EA3A9L, 0x3F39389FE94EA3ABL, 0x3F39389FE94EA3ABL, 0x3F40D06A9B89C272L,
            0x3F39389FE94EA3ABL, 0x3F40D06A9B89C272L, 0x3F39389FE94EA3ABL, 0x3F39389FE94EA3ABL,
            0x3F39389FE94EA3ABL, 0x3F39389FE94EA3ABL, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x3F39389FE94EA3ABL, 0x0000000000000000L, 0x3F39389FE94EA3ABL, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x3F40D06A9B89C272L, 0x0000000000000000L, 0x0000000000000000L, 0x3F40D06A9B89C272L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x3F39389FE94EA3ABL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x3F39389FE94EA3ABL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x3F40D06A9B89C272L, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x3F40D06A9B89C272L, 0x0000000000000000L, 0x0000000000000000L,
            0x3F39389FE94EA3ABL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x3F39389FE94EA3ABL, 0x0000000000000000L,
            0x3F39389FE94EA3ABL, 0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L,
            0x0000000000000000L, 0x0000000000000000L, 0x0000000000000000L, 0x3F39389FE94EA3ABL
        };
        double[][] b = ArmaLapack.xtWx(cols, 24, 8, w);
        for (int j = 0; j < 8; j++) {
            for (int i = 0; i < 8; i++) {
                StrictHex.assertBits("b(" + i + "," + j + ")", bm[j * 8 + i], b[i][j]);
            }
        }
    }

}
