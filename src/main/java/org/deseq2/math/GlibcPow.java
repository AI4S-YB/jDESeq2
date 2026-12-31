package org.deseq2.math;

/** glibc 2.35 __ieee754_pow_fma (sysdeps/ieee754/dbl-64/e_pow.c), the x86-64
 *  ifunc variant selected on FMA-capable CPUs (the reference machine); it is
 *  built -mfma -mavx2, so GCC's -ffp-contract=fast fuses every single-use
 *  a*b+c into one rounding (across statements too). Math.fma is the IEEE
 *  fused multiply-add. The one contraction that is NOT left-to-right in the
 *  source is easy to get wrong: tmp = fma(r2*r2, P2, fma(r2, P1, tail + r))
 *  (see expInline) — fusing the other term first differs by 1 ulp on ~1e-7
 *  of the inputs. Bit-validated against the Ubuntu glibc 2.35 sources
 *  compiled with the same flags and against the system libm: 8,000,000 /
 *  8,000,000 identical (verify/oracle/libm_sweep.py). Generated — do not
 *  hand-edit the tables. */
public final class GlibcPow {
    private GlibcPow() {}

    private static final int POW_LOG_TABLE_BITS = 7;
    private static final int EXP_TABLE_BITS = 7;
    private static final int N_LOG = 1 << POW_LOG_TABLE_BITS;
    private static final int N_EXP = 1 << EXP_TABLE_BITS;
    private static final long OFF = 0x3fe6955500000000L;
    private static final double LN2HI = Double.longBitsToDouble(0x3fe62e42fefa3800L);
    private static final double LN2LO = Double.longBitsToDouble(0x3d2ef35793c76730L);

    /** A[0] = -0.5; A[1..6] per e_pow_log_data .poly (scales applied). */
    private static final double[] APOLY = new double[] {
            Double.longBitsToDouble(0xbfe0000000000000L),
            Double.longBitsToDouble(0xbfe5555555555560L),
            Double.longBitsToDouble(0x3fe0000000000006L),
            Double.longBitsToDouble(0x3fe999999959554eL),
            Double.longBitsToDouble(0xbfe555555529a47aL),
            Double.longBitsToDouble(0xbff2495b9b4845e9L),
            Double.longBitsToDouble(0x3ff0002b8b263fc3L),
    };

    private static final double[] TAB_INVC = new double[128];
    private static final double[] TAB_LOGC = new double[128];
    private static final double[] TAB_LOGCTAIL = new double[128];
    /** Interleaved exp table (256 entries): T[2k]=tail double, T[2k+1]=sbits. */
    private static final double[] EXP_TAIL = new double[256];
    private static final long[] EXP_SBITS = new long[256];
    private static final double INVLN2N = Double.longBitsToDouble(0x40671547652b82feL);
    private static final double NEGLN2HIN = Double.longBitsToDouble(0xbf762e42fefa0000L);
    private static final double NEGLN2LON = Double.longBitsToDouble(0xbd0cf79abc9e3b3aL);
    private static final double SHIFT = Double.longBitsToDouble(0x4338000000000000L);
    /** C2..C5 = e_exp_data.poly[0..3] (tmp poly in e_pow.c:243). */
    private static final double C2 = Double.longBitsToDouble(0x3fdffffffffffdbdL);
    private static final double C3 = Double.longBitsToDouble(0x3fc555555555543cL);
    private static final double C4 = Double.longBitsToDouble(0x3fa55555cf172b91L);
    private static final double C5 = Double.longBitsToDouble(0x3f81111167a4d017L);

    private static final int SIGN_BIAS = 0x800 << EXP_TABLE_BITS;

    static {
        TAB_INVC[0] = Double.longBitsToDouble(0x3ff6a00000000000L); TAB_LOGC[0] = Double.longBitsToDouble(0xbfd62c82f2b9c800L); TAB_LOGCTAIL[0] = Double.longBitsToDouble(0x3cfab42428375680L);
        TAB_INVC[1] = Double.longBitsToDouble(0x3ff6800000000000L); TAB_LOGC[1] = Double.longBitsToDouble(0xbfd5d1bdbf580800L); TAB_LOGCTAIL[1] = Double.longBitsToDouble(0xbd1ca508d8e0f720L);
        TAB_INVC[2] = Double.longBitsToDouble(0x3ff6600000000000L); TAB_LOGC[2] = Double.longBitsToDouble(0xbfd5767717455800L); TAB_LOGCTAIL[2] = Double.longBitsToDouble(0xbd2362a4d5b6506dL);
        TAB_INVC[3] = Double.longBitsToDouble(0x3ff6400000000000L); TAB_LOGC[3] = Double.longBitsToDouble(0xbfd51aad872df800L); TAB_LOGCTAIL[3] = Double.longBitsToDouble(0xbce684e49eb067d5L);
        TAB_INVC[4] = Double.longBitsToDouble(0x3ff6200000000000L); TAB_LOGC[4] = Double.longBitsToDouble(0xbfd4be5f95777800L); TAB_LOGCTAIL[4] = Double.longBitsToDouble(0xbd041b6993293ee0L);
        TAB_INVC[5] = Double.longBitsToDouble(0x3ff6000000000000L); TAB_LOGC[5] = Double.longBitsToDouble(0xbfd4618bc21c6000L); TAB_LOGCTAIL[5] = Double.longBitsToDouble(0x3d13d82f484c84ccL);
        TAB_INVC[6] = Double.longBitsToDouble(0x3ff5e00000000000L); TAB_LOGC[6] = Double.longBitsToDouble(0xbfd404308686a800L); TAB_LOGCTAIL[6] = Double.longBitsToDouble(0x3cdc42f3ed820b3aL);
        TAB_INVC[7] = Double.longBitsToDouble(0x3ff5c00000000000L); TAB_LOGC[7] = Double.longBitsToDouble(0xbfd3a64c55694800L); TAB_LOGCTAIL[7] = Double.longBitsToDouble(0x3d20b1c686519460L);
        TAB_INVC[8] = Double.longBitsToDouble(0x3ff5a00000000000L); TAB_LOGC[8] = Double.longBitsToDouble(0xbfd347dd9a988000L); TAB_LOGCTAIL[8] = Double.longBitsToDouble(0x3d25594dd4c58092L);
        TAB_INVC[9] = Double.longBitsToDouble(0x3ff5800000000000L); TAB_LOGC[9] = Double.longBitsToDouble(0xbfd2e8e2bae12000L); TAB_LOGCTAIL[9] = Double.longBitsToDouble(0x3d267b1e99b72bd8L);
        TAB_INVC[10] = Double.longBitsToDouble(0x3ff5600000000000L); TAB_LOGC[10] = Double.longBitsToDouble(0xbfd2895a13de8800L); TAB_LOGCTAIL[10] = Double.longBitsToDouble(0x3d15ca14b6cfb03fL);
        TAB_INVC[11] = Double.longBitsToDouble(0x3ff5600000000000L); TAB_LOGC[11] = Double.longBitsToDouble(0xbfd2895a13de8800L); TAB_LOGCTAIL[11] = Double.longBitsToDouble(0x3d15ca14b6cfb03fL);
        TAB_INVC[12] = Double.longBitsToDouble(0x3ff5400000000000L); TAB_LOGC[12] = Double.longBitsToDouble(0xbfd22941fbcf7800L); TAB_LOGCTAIL[12] = Double.longBitsToDouble(0xbd165a242853da76L);
        TAB_INVC[13] = Double.longBitsToDouble(0x3ff5200000000000L); TAB_LOGC[13] = Double.longBitsToDouble(0xbfd1c898c1699800L); TAB_LOGCTAIL[13] = Double.longBitsToDouble(0xbd1fafbc68e75404L);
        TAB_INVC[14] = Double.longBitsToDouble(0x3ff5000000000000L); TAB_LOGC[14] = Double.longBitsToDouble(0xbfd1675cababa800L); TAB_LOGCTAIL[14] = Double.longBitsToDouble(0x3d1f1fc63382a8f0L);
        TAB_INVC[15] = Double.longBitsToDouble(0x3ff4e00000000000L); TAB_LOGC[15] = Double.longBitsToDouble(0xbfd1058bf9ae4800L); TAB_LOGCTAIL[15] = Double.longBitsToDouble(0xbd26a8c4fd055a66L);
        TAB_INVC[16] = Double.longBitsToDouble(0x3ff4c00000000000L); TAB_LOGC[16] = Double.longBitsToDouble(0xbfd0a324e2739000L); TAB_LOGCTAIL[16] = Double.longBitsToDouble(0xbd0c6bee7ef4030eL);
        TAB_INVC[17] = Double.longBitsToDouble(0x3ff4a00000000000L); TAB_LOGC[17] = Double.longBitsToDouble(0xbfd0402594b4d000L); TAB_LOGCTAIL[17] = Double.longBitsToDouble(0xbcf036b89ef42d7fL);
        TAB_INVC[18] = Double.longBitsToDouble(0x3ff4a00000000000L); TAB_LOGC[18] = Double.longBitsToDouble(0xbfd0402594b4d000L); TAB_LOGCTAIL[18] = Double.longBitsToDouble(0xbcf036b89ef42d7fL);
        TAB_INVC[19] = Double.longBitsToDouble(0x3ff4800000000000L); TAB_LOGC[19] = Double.longBitsToDouble(0xbfcfb9186d5e4000L); TAB_LOGCTAIL[19] = Double.longBitsToDouble(0x3d0d572aab993c87L);
        TAB_INVC[20] = Double.longBitsToDouble(0x3ff4600000000000L); TAB_LOGC[20] = Double.longBitsToDouble(0xbfcef0adcbdc6000L); TAB_LOGCTAIL[20] = Double.longBitsToDouble(0x3d2b26b79c86af24L);
        TAB_INVC[21] = Double.longBitsToDouble(0x3ff4400000000000L); TAB_LOGC[21] = Double.longBitsToDouble(0xbfce27076e2af000L); TAB_LOGCTAIL[21] = Double.longBitsToDouble(0xbd172f4f543fff10L);
        TAB_INVC[22] = Double.longBitsToDouble(0x3ff4200000000000L); TAB_LOGC[22] = Double.longBitsToDouble(0xbfcd5c216b4fc000L); TAB_LOGCTAIL[22] = Double.longBitsToDouble(0x3d21ba91bbca681bL);
        TAB_INVC[23] = Double.longBitsToDouble(0x3ff4000000000000L); TAB_LOGC[23] = Double.longBitsToDouble(0xbfcc8ff7c79aa000L); TAB_LOGCTAIL[23] = Double.longBitsToDouble(0x3d27794f689f8434L);
        TAB_INVC[24] = Double.longBitsToDouble(0x3ff4000000000000L); TAB_LOGC[24] = Double.longBitsToDouble(0xbfcc8ff7c79aa000L); TAB_LOGCTAIL[24] = Double.longBitsToDouble(0x3d27794f689f8434L);
        TAB_INVC[25] = Double.longBitsToDouble(0x3ff3e00000000000L); TAB_LOGC[25] = Double.longBitsToDouble(0xbfcbc286742d9000L); TAB_LOGCTAIL[25] = Double.longBitsToDouble(0x3d194eb0318bb78fL);
        TAB_INVC[26] = Double.longBitsToDouble(0x3ff3c00000000000L); TAB_LOGC[26] = Double.longBitsToDouble(0xbfcaf3c94e80c000L); TAB_LOGCTAIL[26] = Double.longBitsToDouble(0x3cba4e633fcd9066L);
        TAB_INVC[27] = Double.longBitsToDouble(0x3ff3a00000000000L); TAB_LOGC[27] = Double.longBitsToDouble(0xbfca23bc1fe2b000L); TAB_LOGCTAIL[27] = Double.longBitsToDouble(0xbd258c64dc46c1eaL);
        TAB_INVC[28] = Double.longBitsToDouble(0x3ff3a00000000000L); TAB_LOGC[28] = Double.longBitsToDouble(0xbfca23bc1fe2b000L); TAB_LOGCTAIL[28] = Double.longBitsToDouble(0xbd258c64dc46c1eaL);
        TAB_INVC[29] = Double.longBitsToDouble(0x3ff3800000000000L); TAB_LOGC[29] = Double.longBitsToDouble(0xbfc9525a9cf45000L); TAB_LOGCTAIL[29] = Double.longBitsToDouble(0xbd2ad1d904c1d4e3L);
        TAB_INVC[30] = Double.longBitsToDouble(0x3ff3600000000000L); TAB_LOGC[30] = Double.longBitsToDouble(0xbfc87fa06520d000L); TAB_LOGCTAIL[30] = Double.longBitsToDouble(0x3d2bbdbf7fdbfa09L);
        TAB_INVC[31] = Double.longBitsToDouble(0x3ff3400000000000L); TAB_LOGC[31] = Double.longBitsToDouble(0xbfc7ab890210e000L); TAB_LOGCTAIL[31] = Double.longBitsToDouble(0x3d2bdb9072534a58L);
        TAB_INVC[32] = Double.longBitsToDouble(0x3ff3400000000000L); TAB_LOGC[32] = Double.longBitsToDouble(0xbfc7ab890210e000L); TAB_LOGCTAIL[32] = Double.longBitsToDouble(0x3d2bdb9072534a58L);
        TAB_INVC[33] = Double.longBitsToDouble(0x3ff3200000000000L); TAB_LOGC[33] = Double.longBitsToDouble(0xbfc6d60fe719d000L); TAB_LOGCTAIL[33] = Double.longBitsToDouble(0xbd10e46aa3b2e266L);
        TAB_INVC[34] = Double.longBitsToDouble(0x3ff3000000000000L); TAB_LOGC[34] = Double.longBitsToDouble(0xbfc5ff3070a79000L); TAB_LOGCTAIL[34] = Double.longBitsToDouble(0xbd1e9e439f105039L);
        TAB_INVC[35] = Double.longBitsToDouble(0x3ff3000000000000L); TAB_LOGC[35] = Double.longBitsToDouble(0xbfc5ff3070a79000L); TAB_LOGCTAIL[35] = Double.longBitsToDouble(0xbd1e9e439f105039L);
        TAB_INVC[36] = Double.longBitsToDouble(0x3ff2e00000000000L); TAB_LOGC[36] = Double.longBitsToDouble(0xbfc526e5e3a1b000L); TAB_LOGCTAIL[36] = Double.longBitsToDouble(0xbd20de8b90075b8fL);
        TAB_INVC[37] = Double.longBitsToDouble(0x3ff2c00000000000L); TAB_LOGC[37] = Double.longBitsToDouble(0xbfc44d2b6ccb8000L); TAB_LOGCTAIL[37] = Double.longBitsToDouble(0x3d170cc16135783cL);
        TAB_INVC[38] = Double.longBitsToDouble(0x3ff2c00000000000L); TAB_LOGC[38] = Double.longBitsToDouble(0xbfc44d2b6ccb8000L); TAB_LOGCTAIL[38] = Double.longBitsToDouble(0x3d170cc16135783cL);
        TAB_INVC[39] = Double.longBitsToDouble(0x3ff2a00000000000L); TAB_LOGC[39] = Double.longBitsToDouble(0xbfc371fc201e9000L); TAB_LOGCTAIL[39] = Double.longBitsToDouble(0x3cf178864d27543aL);
        TAB_INVC[40] = Double.longBitsToDouble(0x3ff2800000000000L); TAB_LOGC[40] = Double.longBitsToDouble(0xbfc29552f81ff000L); TAB_LOGCTAIL[40] = Double.longBitsToDouble(0xbd248d301771c408L);
        TAB_INVC[41] = Double.longBitsToDouble(0x3ff2600000000000L); TAB_LOGC[41] = Double.longBitsToDouble(0xbfc1b72ad52f6000L); TAB_LOGCTAIL[41] = Double.longBitsToDouble(0xbd2e80a41811a396L);
        TAB_INVC[42] = Double.longBitsToDouble(0x3ff2600000000000L); TAB_LOGC[42] = Double.longBitsToDouble(0xbfc1b72ad52f6000L); TAB_LOGCTAIL[42] = Double.longBitsToDouble(0xbd2e80a41811a396L);
        TAB_INVC[43] = Double.longBitsToDouble(0x3ff2400000000000L); TAB_LOGC[43] = Double.longBitsToDouble(0xbfc0d77e7cd09000L); TAB_LOGCTAIL[43] = Double.longBitsToDouble(0x3d0a699688e85bf4L);
        TAB_INVC[44] = Double.longBitsToDouble(0x3ff2400000000000L); TAB_LOGC[44] = Double.longBitsToDouble(0xbfc0d77e7cd09000L); TAB_LOGCTAIL[44] = Double.longBitsToDouble(0x3d0a699688e85bf4L);
        TAB_INVC[45] = Double.longBitsToDouble(0x3ff2200000000000L); TAB_LOGC[45] = Double.longBitsToDouble(0xbfbfec9131dbe000L); TAB_LOGCTAIL[45] = Double.longBitsToDouble(0xbd2575545ca333f2L);
        TAB_INVC[46] = Double.longBitsToDouble(0x3ff2000000000000L); TAB_LOGC[46] = Double.longBitsToDouble(0xbfbe27076e2b0000L); TAB_LOGCTAIL[46] = Double.longBitsToDouble(0x3d2a342c2af0003cL);
        TAB_INVC[47] = Double.longBitsToDouble(0x3ff2000000000000L); TAB_LOGC[47] = Double.longBitsToDouble(0xbfbe27076e2b0000L); TAB_LOGCTAIL[47] = Double.longBitsToDouble(0x3d2a342c2af0003cL);
        TAB_INVC[48] = Double.longBitsToDouble(0x3ff1e00000000000L); TAB_LOGC[48] = Double.longBitsToDouble(0xbfbc5e548f5bc000L); TAB_LOGCTAIL[48] = Double.longBitsToDouble(0xbd1d0c57585fbe06L);
        TAB_INVC[49] = Double.longBitsToDouble(0x3ff1c00000000000L); TAB_LOGC[49] = Double.longBitsToDouble(0xbfba926d3a4ae000L); TAB_LOGCTAIL[49] = Double.longBitsToDouble(0x3d253935e85baac8L);
        TAB_INVC[50] = Double.longBitsToDouble(0x3ff1c00000000000L); TAB_LOGC[50] = Double.longBitsToDouble(0xbfba926d3a4ae000L); TAB_LOGCTAIL[50] = Double.longBitsToDouble(0x3d253935e85baac8L);
        TAB_INVC[51] = Double.longBitsToDouble(0x3ff1a00000000000L); TAB_LOGC[51] = Double.longBitsToDouble(0xbfb8c345d631a000L); TAB_LOGCTAIL[51] = Double.longBitsToDouble(0x3d137c294d2f5668L);
        TAB_INVC[52] = Double.longBitsToDouble(0x3ff1a00000000000L); TAB_LOGC[52] = Double.longBitsToDouble(0xbfb8c345d631a000L); TAB_LOGCTAIL[52] = Double.longBitsToDouble(0x3d137c294d2f5668L);
        TAB_INVC[53] = Double.longBitsToDouble(0x3ff1800000000000L); TAB_LOGC[53] = Double.longBitsToDouble(0xbfb6f0d28ae56000L); TAB_LOGCTAIL[53] = Double.longBitsToDouble(0xbd269737c93373daL);
        TAB_INVC[54] = Double.longBitsToDouble(0x3ff1600000000000L); TAB_LOGC[54] = Double.longBitsToDouble(0xbfb51b073f062000L); TAB_LOGCTAIL[54] = Double.longBitsToDouble(0x3d1f025b61c65e57L);
        TAB_INVC[55] = Double.longBitsToDouble(0x3ff1600000000000L); TAB_LOGC[55] = Double.longBitsToDouble(0xbfb51b073f062000L); TAB_LOGCTAIL[55] = Double.longBitsToDouble(0x3d1f025b61c65e57L);
        TAB_INVC[56] = Double.longBitsToDouble(0x3ff1400000000000L); TAB_LOGC[56] = Double.longBitsToDouble(0xbfb341d7961be000L); TAB_LOGCTAIL[56] = Double.longBitsToDouble(0x3d2c5edaccf913dfL);
        TAB_INVC[57] = Double.longBitsToDouble(0x3ff1400000000000L); TAB_LOGC[57] = Double.longBitsToDouble(0xbfb341d7961be000L); TAB_LOGCTAIL[57] = Double.longBitsToDouble(0x3d2c5edaccf913dfL);
        TAB_INVC[58] = Double.longBitsToDouble(0x3ff1200000000000L); TAB_LOGC[58] = Double.longBitsToDouble(0xbfb16536eea38000L); TAB_LOGCTAIL[58] = Double.longBitsToDouble(0x3d147c5e768fa309L);
        TAB_INVC[59] = Double.longBitsToDouble(0x3ff1000000000000L); TAB_LOGC[59] = Double.longBitsToDouble(0xbfaf0a30c0118000L); TAB_LOGCTAIL[59] = Double.longBitsToDouble(0x3d2d599e83368e91L);
        TAB_INVC[60] = Double.longBitsToDouble(0x3ff1000000000000L); TAB_LOGC[60] = Double.longBitsToDouble(0xbfaf0a30c0118000L); TAB_LOGCTAIL[60] = Double.longBitsToDouble(0x3d2d599e83368e91L);
        TAB_INVC[61] = Double.longBitsToDouble(0x3ff0e00000000000L); TAB_LOGC[61] = Double.longBitsToDouble(0xbfab42dd71198000L); TAB_LOGCTAIL[61] = Double.longBitsToDouble(0x3d1c827ae5d6704cL);
        TAB_INVC[62] = Double.longBitsToDouble(0x3ff0e00000000000L); TAB_LOGC[62] = Double.longBitsToDouble(0xbfab42dd71198000L); TAB_LOGCTAIL[62] = Double.longBitsToDouble(0x3d1c827ae5d6704cL);
        TAB_INVC[63] = Double.longBitsToDouble(0x3ff0c00000000000L); TAB_LOGC[63] = Double.longBitsToDouble(0xbfa77458f632c000L); TAB_LOGCTAIL[63] = Double.longBitsToDouble(0xbd2cfc4634f2a1eeL);
        TAB_INVC[64] = Double.longBitsToDouble(0x3ff0c00000000000L); TAB_LOGC[64] = Double.longBitsToDouble(0xbfa77458f632c000L); TAB_LOGCTAIL[64] = Double.longBitsToDouble(0xbd2cfc4634f2a1eeL);
        TAB_INVC[65] = Double.longBitsToDouble(0x3ff0a00000000000L); TAB_LOGC[65] = Double.longBitsToDouble(0xbfa39e87b9fec000L); TAB_LOGCTAIL[65] = Double.longBitsToDouble(0x3cf502b7f526feaaL);
        TAB_INVC[66] = Double.longBitsToDouble(0x3ff0a00000000000L); TAB_LOGC[66] = Double.longBitsToDouble(0xbfa39e87b9fec000L); TAB_LOGCTAIL[66] = Double.longBitsToDouble(0x3cf502b7f526feaaL);
        TAB_INVC[67] = Double.longBitsToDouble(0x3ff0800000000000L); TAB_LOGC[67] = Double.longBitsToDouble(0xbf9f829b0e780000L); TAB_LOGCTAIL[67] = Double.longBitsToDouble(0xbd2980267c7e09e4L);
        TAB_INVC[68] = Double.longBitsToDouble(0x3ff0800000000000L); TAB_LOGC[68] = Double.longBitsToDouble(0xbf9f829b0e780000L); TAB_LOGCTAIL[68] = Double.longBitsToDouble(0xbd2980267c7e09e4L);
        TAB_INVC[69] = Double.longBitsToDouble(0x3ff0600000000000L); TAB_LOGC[69] = Double.longBitsToDouble(0xbf97b91b07d58000L); TAB_LOGCTAIL[69] = Double.longBitsToDouble(0xbd288d5493faa639L);
        TAB_INVC[70] = Double.longBitsToDouble(0x3ff0400000000000L); TAB_LOGC[70] = Double.longBitsToDouble(0xbf8fc0a8b0fc0000L); TAB_LOGCTAIL[70] = Double.longBitsToDouble(0xbcdf1e7cf6d3a69cL);
        TAB_INVC[71] = Double.longBitsToDouble(0x3ff0400000000000L); TAB_LOGC[71] = Double.longBitsToDouble(0xbf8fc0a8b0fc0000L); TAB_LOGCTAIL[71] = Double.longBitsToDouble(0xbcdf1e7cf6d3a69cL);
        TAB_INVC[72] = Double.longBitsToDouble(0x3ff0200000000000L); TAB_LOGC[72] = Double.longBitsToDouble(0xbf7fe02a6b100000L); TAB_LOGCTAIL[72] = Double.longBitsToDouble(0xbd19e23f0dda40e4L);
        TAB_INVC[73] = Double.longBitsToDouble(0x3ff0200000000000L); TAB_LOGC[73] = Double.longBitsToDouble(0xbf7fe02a6b100000L); TAB_LOGCTAIL[73] = Double.longBitsToDouble(0xbd19e23f0dda40e4L);
        TAB_INVC[74] = Double.longBitsToDouble(0x3ff0000000000000L); TAB_LOGC[74] = Double.longBitsToDouble(0x0000000000000000L); TAB_LOGCTAIL[74] = Double.longBitsToDouble(0x0000000000000000L);
        TAB_INVC[75] = Double.longBitsToDouble(0x3ff0000000000000L); TAB_LOGC[75] = Double.longBitsToDouble(0x0000000000000000L); TAB_LOGCTAIL[75] = Double.longBitsToDouble(0x0000000000000000L);
        TAB_INVC[76] = Double.longBitsToDouble(0x3fefc00000000000L); TAB_LOGC[76] = Double.longBitsToDouble(0x3f80101575890000L); TAB_LOGCTAIL[76] = Double.longBitsToDouble(0xbd10c76b999d2be8L);
        TAB_INVC[77] = Double.longBitsToDouble(0x3fef800000000000L); TAB_LOGC[77] = Double.longBitsToDouble(0x3f90205658938000L); TAB_LOGCTAIL[77] = Double.longBitsToDouble(0xbd23dc5b06e2f7d2L);
        TAB_INVC[78] = Double.longBitsToDouble(0x3fef400000000000L); TAB_LOGC[78] = Double.longBitsToDouble(0x3f98492528c90000L); TAB_LOGCTAIL[78] = Double.longBitsToDouble(0xbd2aa0ba325a0c34L);
        TAB_INVC[79] = Double.longBitsToDouble(0x3fef000000000000L); TAB_LOGC[79] = Double.longBitsToDouble(0x3fa0415d89e74000L); TAB_LOGCTAIL[79] = Double.longBitsToDouble(0x3d0111c05cf1d753L);
        TAB_INVC[80] = Double.longBitsToDouble(0x3feec00000000000L); TAB_LOGC[80] = Double.longBitsToDouble(0x3fa466aed42e0000L); TAB_LOGCTAIL[80] = Double.longBitsToDouble(0xbd2c167375bdfd28L);
        TAB_INVC[81] = Double.longBitsToDouble(0x3fee800000000000L); TAB_LOGC[81] = Double.longBitsToDouble(0x3fa894aa149fc000L); TAB_LOGCTAIL[81] = Double.longBitsToDouble(0xbd197995d05a267dL);
        TAB_INVC[82] = Double.longBitsToDouble(0x3fee400000000000L); TAB_LOGC[82] = Double.longBitsToDouble(0x3faccb73cdddc000L); TAB_LOGCTAIL[82] = Double.longBitsToDouble(0xbd1a68f247d82807L);
        TAB_INVC[83] = Double.longBitsToDouble(0x3fee200000000000L); TAB_LOGC[83] = Double.longBitsToDouble(0x3faeea31c006c000L); TAB_LOGCTAIL[83] = Double.longBitsToDouble(0xbd0e113e4fc93b7bL);
        TAB_INVC[84] = Double.longBitsToDouble(0x3fede00000000000L); TAB_LOGC[84] = Double.longBitsToDouble(0x3fb1973bd1466000L); TAB_LOGCTAIL[84] = Double.longBitsToDouble(0xbd25325d560d9e9bL);
        TAB_INVC[85] = Double.longBitsToDouble(0x3feda00000000000L); TAB_LOGC[85] = Double.longBitsToDouble(0x3fb3bdf5a7d1e000L); TAB_LOGCTAIL[85] = Double.longBitsToDouble(0x3d2cc85ea5db4ed7L);
        TAB_INVC[86] = Double.longBitsToDouble(0x3fed600000000000L); TAB_LOGC[86] = Double.longBitsToDouble(0x3fb5e95a4d97a000L); TAB_LOGCTAIL[86] = Double.longBitsToDouble(0xbd2c69063c5d1d1eL);
        TAB_INVC[87] = Double.longBitsToDouble(0x3fed400000000000L); TAB_LOGC[87] = Double.longBitsToDouble(0x3fb700d30aeac000L); TAB_LOGCTAIL[87] = Double.longBitsToDouble(0x3cec1e8da99ded32L);
        TAB_INVC[88] = Double.longBitsToDouble(0x3fed000000000000L); TAB_LOGC[88] = Double.longBitsToDouble(0x3fb9335e5d594000L); TAB_LOGCTAIL[88] = Double.longBitsToDouble(0x3d23115c3abd47daL);
        TAB_INVC[89] = Double.longBitsToDouble(0x3fecc00000000000L); TAB_LOGC[89] = Double.longBitsToDouble(0x3fbb6ac88dad6000L); TAB_LOGCTAIL[89] = Double.longBitsToDouble(0xbd1390802bf768e5L);
        TAB_INVC[90] = Double.longBitsToDouble(0x3feca00000000000L); TAB_LOGC[90] = Double.longBitsToDouble(0x3fbc885801bc4000L); TAB_LOGCTAIL[90] = Double.longBitsToDouble(0x3d2646d1c65aacd3L);
        TAB_INVC[91] = Double.longBitsToDouble(0x3fec600000000000L); TAB_LOGC[91] = Double.longBitsToDouble(0x3fbec739830a2000L); TAB_LOGCTAIL[91] = Double.longBitsToDouble(0xbd2dc068afe645e0L);
        TAB_INVC[92] = Double.longBitsToDouble(0x3fec400000000000L); TAB_LOGC[92] = Double.longBitsToDouble(0x3fbfe89139dbe000L); TAB_LOGCTAIL[92] = Double.longBitsToDouble(0xbd2534d64fa10afdL);
        TAB_INVC[93] = Double.longBitsToDouble(0x3fec000000000000L); TAB_LOGC[93] = Double.longBitsToDouble(0x3fc1178e8227e000L); TAB_LOGCTAIL[93] = Double.longBitsToDouble(0x3d21ef78ce2d07f2L);
        TAB_INVC[94] = Double.longBitsToDouble(0x3febe00000000000L); TAB_LOGC[94] = Double.longBitsToDouble(0x3fc1aa2b7e23f000L); TAB_LOGCTAIL[94] = Double.longBitsToDouble(0x3d2ca78e44389934L);
        TAB_INVC[95] = Double.longBitsToDouble(0x3feba00000000000L); TAB_LOGC[95] = Double.longBitsToDouble(0x3fc2d1610c868000L); TAB_LOGCTAIL[95] = Double.longBitsToDouble(0x3d039d6ccb81b4a1L);
        TAB_INVC[96] = Double.longBitsToDouble(0x3feb800000000000L); TAB_LOGC[96] = Double.longBitsToDouble(0x3fc365fcb0159000L); TAB_LOGCTAIL[96] = Double.longBitsToDouble(0x3cc62fa8234b7289L);
        TAB_INVC[97] = Double.longBitsToDouble(0x3feb400000000000L); TAB_LOGC[97] = Double.longBitsToDouble(0x3fc4913d8333b000L); TAB_LOGCTAIL[97] = Double.longBitsToDouble(0x3d25837954fdb678L);
        TAB_INVC[98] = Double.longBitsToDouble(0x3feb200000000000L); TAB_LOGC[98] = Double.longBitsToDouble(0x3fc527e5e4a1b000L); TAB_LOGCTAIL[98] = Double.longBitsToDouble(0x3d2633e8e5697dc7L);
        TAB_INVC[99] = Double.longBitsToDouble(0x3feae00000000000L); TAB_LOGC[99] = Double.longBitsToDouble(0x3fc6574ebe8c1000L); TAB_LOGCTAIL[99] = Double.longBitsToDouble(0x3d19cf8b2c3c2e78L);
        TAB_INVC[100] = Double.longBitsToDouble(0x3feac00000000000L); TAB_LOGC[100] = Double.longBitsToDouble(0x3fc6f0128b757000L); TAB_LOGCTAIL[100] = Double.longBitsToDouble(0xbd25118de59c21e1L);
        TAB_INVC[101] = Double.longBitsToDouble(0x3feaa00000000000L); TAB_LOGC[101] = Double.longBitsToDouble(0x3fc7898d85445000L); TAB_LOGCTAIL[101] = Double.longBitsToDouble(0xbd1c661070914305L);
        TAB_INVC[102] = Double.longBitsToDouble(0x3fea600000000000L); TAB_LOGC[102] = Double.longBitsToDouble(0x3fc8beafeb390000L); TAB_LOGCTAIL[102] = Double.longBitsToDouble(0xbd073d54aae92cd1L);
        TAB_INVC[103] = Double.longBitsToDouble(0x3fea400000000000L); TAB_LOGC[103] = Double.longBitsToDouble(0x3fc95a5adcf70000L); TAB_LOGCTAIL[103] = Double.longBitsToDouble(0x3d07f22858a0ff6fL);
        TAB_INVC[104] = Double.longBitsToDouble(0x3fea000000000000L); TAB_LOGC[104] = Double.longBitsToDouble(0x3fca93ed3c8ae000L); TAB_LOGCTAIL[104] = Double.longBitsToDouble(0xbd28724350562169L);
        TAB_INVC[105] = Double.longBitsToDouble(0x3fe9e00000000000L); TAB_LOGC[105] = Double.longBitsToDouble(0x3fcb31d8575bd000L); TAB_LOGCTAIL[105] = Double.longBitsToDouble(0xbd0c358d4eace1aaL);
        TAB_INVC[106] = Double.longBitsToDouble(0x3fe9c00000000000L); TAB_LOGC[106] = Double.longBitsToDouble(0x3fcbd087383be000L); TAB_LOGCTAIL[106] = Double.longBitsToDouble(0xbd2d4bc4595412b6L);
        TAB_INVC[107] = Double.longBitsToDouble(0x3fe9a00000000000L); TAB_LOGC[107] = Double.longBitsToDouble(0x3fcc6ffbc6f01000L); TAB_LOGCTAIL[107] = Double.longBitsToDouble(0xbcf1ec72c5962bd2L);
        TAB_INVC[108] = Double.longBitsToDouble(0x3fe9600000000000L); TAB_LOGC[108] = Double.longBitsToDouble(0x3fcdb13db0d49000L); TAB_LOGCTAIL[108] = Double.longBitsToDouble(0xbd2aff2af715b035L);
        TAB_INVC[109] = Double.longBitsToDouble(0x3fe9400000000000L); TAB_LOGC[109] = Double.longBitsToDouble(0x3fce530effe71000L); TAB_LOGCTAIL[109] = Double.longBitsToDouble(0x3cc212276041f430L);
        TAB_INVC[110] = Double.longBitsToDouble(0x3fe9200000000000L); TAB_LOGC[110] = Double.longBitsToDouble(0x3fcef5ade4dd0000L); TAB_LOGCTAIL[110] = Double.longBitsToDouble(0xbcca211565bb8e11L);
        TAB_INVC[111] = Double.longBitsToDouble(0x3fe9000000000000L); TAB_LOGC[111] = Double.longBitsToDouble(0x3fcf991c6cb3b000L); TAB_LOGCTAIL[111] = Double.longBitsToDouble(0x3d1bcbecca0cdf30L);
        TAB_INVC[112] = Double.longBitsToDouble(0x3fe8c00000000000L); TAB_LOGC[112] = Double.longBitsToDouble(0x3fd07138604d5800L); TAB_LOGCTAIL[112] = Double.longBitsToDouble(0x3cf89cdb16ed4e91L);
        TAB_INVC[113] = Double.longBitsToDouble(0x3fe8a00000000000L); TAB_LOGC[113] = Double.longBitsToDouble(0x3fd0c42d67616000L); TAB_LOGCTAIL[113] = Double.longBitsToDouble(0x3d27188b163ceae9L);
        TAB_INVC[114] = Double.longBitsToDouble(0x3fe8800000000000L); TAB_LOGC[114] = Double.longBitsToDouble(0x3fd1178e8227e800L); TAB_LOGCTAIL[114] = Double.longBitsToDouble(0xbd2c210e63a5f01cL);
        TAB_INVC[115] = Double.longBitsToDouble(0x3fe8600000000000L); TAB_LOGC[115] = Double.longBitsToDouble(0x3fd16b5ccbacf800L); TAB_LOGCTAIL[115] = Double.longBitsToDouble(0x3d2b9acdf7a51681L);
        TAB_INVC[116] = Double.longBitsToDouble(0x3fe8400000000000L); TAB_LOGC[116] = Double.longBitsToDouble(0x3fd1bf99635a6800L); TAB_LOGCTAIL[116] = Double.longBitsToDouble(0x3d2ca6ed5147bdb7L);
        TAB_INVC[117] = Double.longBitsToDouble(0x3fe8200000000000L); TAB_LOGC[117] = Double.longBitsToDouble(0x3fd214456d0eb800L); TAB_LOGCTAIL[117] = Double.longBitsToDouble(0x3d0a87deba46baeaL);
        TAB_INVC[118] = Double.longBitsToDouble(0x3fe7e00000000000L); TAB_LOGC[118] = Double.longBitsToDouble(0x3fd2bef07cdc9000L); TAB_LOGCTAIL[118] = Double.longBitsToDouble(0x3d2a9cfa4a5004f4L);
        TAB_INVC[119] = Double.longBitsToDouble(0x3fe7c00000000000L); TAB_LOGC[119] = Double.longBitsToDouble(0x3fd314f1e1d36000L); TAB_LOGCTAIL[119] = Double.longBitsToDouble(0xbd28e27ad3213cb8L);
        TAB_INVC[120] = Double.longBitsToDouble(0x3fe7a00000000000L); TAB_LOGC[120] = Double.longBitsToDouble(0x3fd36b6776be1000L); TAB_LOGCTAIL[120] = Double.longBitsToDouble(0x3d116ecdb0f177c8L);
        TAB_INVC[121] = Double.longBitsToDouble(0x3fe7800000000000L); TAB_LOGC[121] = Double.longBitsToDouble(0x3fd3c25277333000L); TAB_LOGCTAIL[121] = Double.longBitsToDouble(0x3d183b54b606bd5cL);
        TAB_INVC[122] = Double.longBitsToDouble(0x3fe7600000000000L); TAB_LOGC[122] = Double.longBitsToDouble(0x3fd419b423d5e800L); TAB_LOGCTAIL[122] = Double.longBitsToDouble(0x3d08e436ec90e09dL);
        TAB_INVC[123] = Double.longBitsToDouble(0x3fe7400000000000L); TAB_LOGC[123] = Double.longBitsToDouble(0x3fd4718dc271c800L); TAB_LOGCTAIL[123] = Double.longBitsToDouble(0xbd2f27ce0967d675L);
        TAB_INVC[124] = Double.longBitsToDouble(0x3fe7200000000000L); TAB_LOGC[124] = Double.longBitsToDouble(0x3fd4c9e09e173000L); TAB_LOGCTAIL[124] = Double.longBitsToDouble(0xbd2e20891b0ad8a4L);
        TAB_INVC[125] = Double.longBitsToDouble(0x3fe7000000000000L); TAB_LOGC[125] = Double.longBitsToDouble(0x3fd522ae0738a000L); TAB_LOGCTAIL[125] = Double.longBitsToDouble(0x3d2ebe708164c759L);
        TAB_INVC[126] = Double.longBitsToDouble(0x3fe6e00000000000L); TAB_LOGC[126] = Double.longBitsToDouble(0x3fd57bf753c8d000L); TAB_LOGCTAIL[126] = Double.longBitsToDouble(0x3d1fadedee5d40efL);
        TAB_INVC[127] = Double.longBitsToDouble(0x3fe6c00000000000L); TAB_LOGC[127] = Double.longBitsToDouble(0x3fd5d5bddf596000L); TAB_LOGCTAIL[127] = Double.longBitsToDouble(0xbd0a0b2a08a465dcL);
        EXP_TAIL[0] = Double.longBitsToDouble(0x0000000000000000L); EXP_SBITS[1] = 0x3ff0000000000000L;
        EXP_TAIL[2] = Double.longBitsToDouble(0x3c9b3b4f1a88bf6eL); EXP_SBITS[3] = 0x3feff63da9fb3335L;
        EXP_TAIL[4] = Double.longBitsToDouble(0xbc7160139cd8dc5dL); EXP_SBITS[5] = 0x3fefec9a3e778061L;
        EXP_TAIL[6] = Double.longBitsToDouble(0xbc905e7a108766d1L); EXP_SBITS[7] = 0x3fefe315e86e7f85L;
        EXP_TAIL[8] = Double.longBitsToDouble(0x3c8cd2523567f613L); EXP_SBITS[9] = 0x3fefd9b0d3158574L;
        EXP_TAIL[10] = Double.longBitsToDouble(0xbc8bce8023f98efaL); EXP_SBITS[11] = 0x3fefd06b29ddf6deL;
        EXP_TAIL[12] = Double.longBitsToDouble(0x3c60f74e61e6c861L); EXP_SBITS[13] = 0x3fefc74518759bc8L;
        EXP_TAIL[14] = Double.longBitsToDouble(0x3c90a3e45b33d399L); EXP_SBITS[15] = 0x3fefbe3ecac6f383L;
        EXP_TAIL[16] = Double.longBitsToDouble(0x3c979aa65d837b6dL); EXP_SBITS[17] = 0x3fefb5586cf9890fL;
        EXP_TAIL[18] = Double.longBitsToDouble(0x3c8eb51a92fdeffcL); EXP_SBITS[19] = 0x3fefac922b7247f7L;
        EXP_TAIL[20] = Double.longBitsToDouble(0x3c3ebe3d702f9cd1L); EXP_SBITS[21] = 0x3fefa3ec32d3d1a2L;
        EXP_TAIL[22] = Double.longBitsToDouble(0xbc6a033489906e0bL); EXP_SBITS[23] = 0x3fef9b66affed31bL;
        EXP_TAIL[24] = Double.longBitsToDouble(0xbc9556522a2fbd0eL); EXP_SBITS[25] = 0x3fef9301d0125b51L;
        EXP_TAIL[26] = Double.longBitsToDouble(0xbc5080ef8c4eea55L); EXP_SBITS[27] = 0x3fef8abdc06c31ccL;
        EXP_TAIL[28] = Double.longBitsToDouble(0xbc91c923b9d5f416L); EXP_SBITS[29] = 0x3fef829aaea92de0L;
        EXP_TAIL[30] = Double.longBitsToDouble(0x3c80d3e3e95c55afL); EXP_SBITS[31] = 0x3fef7a98c8a58e51L;
        EXP_TAIL[32] = Double.longBitsToDouble(0xbc801b15eaa59348L); EXP_SBITS[33] = 0x3fef72b83c7d517bL;
        EXP_TAIL[34] = Double.longBitsToDouble(0xbc8f1ff055de323dL); EXP_SBITS[35] = 0x3fef6af9388c8deaL;
        EXP_TAIL[36] = Double.longBitsToDouble(0x3c8b898c3f1353bfL); EXP_SBITS[37] = 0x3fef635beb6fcb75L;
        EXP_TAIL[38] = Double.longBitsToDouble(0xbc96d99c7611eb26L); EXP_SBITS[39] = 0x3fef5be084045cd4L;
        EXP_TAIL[40] = Double.longBitsToDouble(0x3c9aecf73e3a2f60L); EXP_SBITS[41] = 0x3fef54873168b9aaL;
        EXP_TAIL[42] = Double.longBitsToDouble(0xbc8fe782cb86389dL); EXP_SBITS[43] = 0x3fef4d5022fcd91dL;
        EXP_TAIL[44] = Double.longBitsToDouble(0x3c8a6f4144a6c38dL); EXP_SBITS[45] = 0x3fef463b88628cd6L;
        EXP_TAIL[46] = Double.longBitsToDouble(0x3c807a05b0e4047dL); EXP_SBITS[47] = 0x3fef3f49917ddc96L;
        EXP_TAIL[48] = Double.longBitsToDouble(0x3c968efde3a8a894L); EXP_SBITS[49] = 0x3fef387a6e756238L;
        EXP_TAIL[50] = Double.longBitsToDouble(0x3c875e18f274487dL); EXP_SBITS[51] = 0x3fef31ce4fb2a63fL;
        EXP_TAIL[52] = Double.longBitsToDouble(0x3c80472b981fe7f2L); EXP_SBITS[53] = 0x3fef2b4565e27cddL;
        EXP_TAIL[54] = Double.longBitsToDouble(0xbc96b87b3f71085eL); EXP_SBITS[55] = 0x3fef24dfe1f56381L;
        EXP_TAIL[56] = Double.longBitsToDouble(0x3c82f7e16d09ab31L); EXP_SBITS[57] = 0x3fef1e9df51fdee1L;
        EXP_TAIL[58] = Double.longBitsToDouble(0xbc3d219b1a6fbffaL); EXP_SBITS[59] = 0x3fef187fd0dad990L;
        EXP_TAIL[60] = Double.longBitsToDouble(0x3c8b3782720c0ab4L); EXP_SBITS[61] = 0x3fef1285a6e4030bL;
        EXP_TAIL[62] = Double.longBitsToDouble(0x3c6e149289cecb8fL); EXP_SBITS[63] = 0x3fef0cafa93e2f56L;
        EXP_TAIL[64] = Double.longBitsToDouble(0x3c834d754db0abb6L); EXP_SBITS[65] = 0x3fef06fe0a31b715L;
        EXP_TAIL[66] = Double.longBitsToDouble(0x3c864201e2ac744cL); EXP_SBITS[67] = 0x3fef0170fc4cd831L;
        EXP_TAIL[68] = Double.longBitsToDouble(0x3c8fdd395dd3f84aL); EXP_SBITS[69] = 0x3feefc08b26416ffL;
        EXP_TAIL[70] = Double.longBitsToDouble(0xbc86a3803b8e5b04L); EXP_SBITS[71] = 0x3feef6c55f929ff1L;
        EXP_TAIL[72] = Double.longBitsToDouble(0xbc924aedcc4b5068L); EXP_SBITS[73] = 0x3feef1a7373aa9cbL;
        EXP_TAIL[74] = Double.longBitsToDouble(0xbc9907f81b512d8eL); EXP_SBITS[75] = 0x3feeecae6d05d866L;
        EXP_TAIL[76] = Double.longBitsToDouble(0xbc71d1e83e9436d2L); EXP_SBITS[77] = 0x3feee7db34e59ff7L;
        EXP_TAIL[78] = Double.longBitsToDouble(0xbc991919b3ce1b15L); EXP_SBITS[79] = 0x3feee32dc313a8e5L;
        EXP_TAIL[80] = Double.longBitsToDouble(0x3c859f48a72a4c6dL); EXP_SBITS[81] = 0x3feedea64c123422L;
        EXP_TAIL[82] = Double.longBitsToDouble(0xbc9312607a28698aL); EXP_SBITS[83] = 0x3feeda4504ac801cL;
        EXP_TAIL[84] = Double.longBitsToDouble(0xbc58a78f4817895bL); EXP_SBITS[85] = 0x3feed60a21f72e2aL;
        EXP_TAIL[86] = Double.longBitsToDouble(0xbc7c2c9b67499a1bL); EXP_SBITS[87] = 0x3feed1f5d950a897L;
        EXP_TAIL[88] = Double.longBitsToDouble(0x3c4363ed60c2ac11L); EXP_SBITS[89] = 0x3feece086061892dL;
        EXP_TAIL[90] = Double.longBitsToDouble(0x3c9666093b0664efL); EXP_SBITS[91] = 0x3feeca41ed1d0057L;
        EXP_TAIL[92] = Double.longBitsToDouble(0x3c6ecce1daa10379L); EXP_SBITS[93] = 0x3feec6a2b5c13cd0L;
        EXP_TAIL[94] = Double.longBitsToDouble(0x3c93ff8e3f0f1230L); EXP_SBITS[95] = 0x3feec32af0d7d3deL;
        EXP_TAIL[96] = Double.longBitsToDouble(0x3c7690cebb7aafb0L); EXP_SBITS[97] = 0x3feebfdad5362a27L;
        EXP_TAIL[98] = Double.longBitsToDouble(0x3c931dbdeb54e077L); EXP_SBITS[99] = 0x3feebcb299fddd0dL;
        EXP_TAIL[100] = Double.longBitsToDouble(0xbc8f94340071a38eL); EXP_SBITS[101] = 0x3feeb9b2769d2ca7L;
        EXP_TAIL[102] = Double.longBitsToDouble(0xbc87deccdc93a349L); EXP_SBITS[103] = 0x3feeb6daa2cf6642L;
        EXP_TAIL[104] = Double.longBitsToDouble(0xbc78dec6bd0f385fL); EXP_SBITS[105] = 0x3feeb42b569d4f82L;
        EXP_TAIL[106] = Double.longBitsToDouble(0xbc861246ec7b5cf6L); EXP_SBITS[107] = 0x3feeb1a4ca5d920fL;
        EXP_TAIL[108] = Double.longBitsToDouble(0x3c93350518fdd78eL); EXP_SBITS[109] = 0x3feeaf4736b527daL;
        EXP_TAIL[110] = Double.longBitsToDouble(0x3c7b98b72f8a9b05L); EXP_SBITS[111] = 0x3feead12d497c7fdL;
        EXP_TAIL[112] = Double.longBitsToDouble(0x3c9063e1e21c5409L); EXP_SBITS[113] = 0x3feeab07dd485429L;
        EXP_TAIL[114] = Double.longBitsToDouble(0x3c34c7855019c6eaL); EXP_SBITS[115] = 0x3feea9268a5946b7L;
        EXP_TAIL[116] = Double.longBitsToDouble(0x3c9432e62b64c035L); EXP_SBITS[117] = 0x3feea76f15ad2148L;
        EXP_TAIL[118] = Double.longBitsToDouble(0xbc8ce44a6199769fL); EXP_SBITS[119] = 0x3feea5e1b976dc09L;
        EXP_TAIL[120] = Double.longBitsToDouble(0xbc8c33c53bef4da8L); EXP_SBITS[121] = 0x3feea47eb03a5585L;
        EXP_TAIL[122] = Double.longBitsToDouble(0xbc845378892be9aeL); EXP_SBITS[123] = 0x3feea34634ccc320L;
        EXP_TAIL[124] = Double.longBitsToDouble(0xbc93cedd78565858L); EXP_SBITS[125] = 0x3feea23882552225L;
        EXP_TAIL[126] = Double.longBitsToDouble(0x3c5710aa807e1964L); EXP_SBITS[127] = 0x3feea155d44ca973L;
        EXP_TAIL[128] = Double.longBitsToDouble(0xbc93b3efbf5e2228L); EXP_SBITS[129] = 0x3feea09e667f3bcdL;
        EXP_TAIL[130] = Double.longBitsToDouble(0xbc6a12ad8734b982L); EXP_SBITS[131] = 0x3feea012750bdabfL;
        EXP_TAIL[132] = Double.longBitsToDouble(0xbc6367efb86da9eeL); EXP_SBITS[133] = 0x3fee9fb23c651a2fL;
        EXP_TAIL[134] = Double.longBitsToDouble(0xbc80dc3d54e08851L); EXP_SBITS[135] = 0x3fee9f7df9519484L;
        EXP_TAIL[136] = Double.longBitsToDouble(0xbc781f647e5a3ecfL); EXP_SBITS[137] = 0x3fee9f75e8ec5f74L;
        EXP_TAIL[138] = Double.longBitsToDouble(0xbc86ee4ac08b7db0L); EXP_SBITS[139] = 0x3fee9f9a48a58174L;
        EXP_TAIL[140] = Double.longBitsToDouble(0xbc8619321e55e68aL); EXP_SBITS[141] = 0x3fee9feb564267c9L;
        EXP_TAIL[142] = Double.longBitsToDouble(0x3c909ccb5e09d4d3L); EXP_SBITS[143] = 0x3feea0694fde5d3fL;
        EXP_TAIL[144] = Double.longBitsToDouble(0xbc7b32dcb94da51dL); EXP_SBITS[145] = 0x3feea11473eb0187L;
        EXP_TAIL[146] = Double.longBitsToDouble(0x3c94ecfd5467c06bL); EXP_SBITS[147] = 0x3feea1ed0130c132L;
        EXP_TAIL[148] = Double.longBitsToDouble(0x3c65ebe1abd66c55L); EXP_SBITS[149] = 0x3feea2f336cf4e62L;
        EXP_TAIL[150] = Double.longBitsToDouble(0xbc88a1c52fb3cf42L); EXP_SBITS[151] = 0x3feea427543e1a12L;
        EXP_TAIL[152] = Double.longBitsToDouble(0xbc9369b6f13b3734L); EXP_SBITS[153] = 0x3feea589994cce13L;
        EXP_TAIL[154] = Double.longBitsToDouble(0xbc805e843a19ff1eL); EXP_SBITS[155] = 0x3feea71a4623c7adL;
        EXP_TAIL[156] = Double.longBitsToDouble(0xbc94d450d872576eL); EXP_SBITS[157] = 0x3feea8d99b4492edL;
        EXP_TAIL[158] = Double.longBitsToDouble(0x3c90ad675b0e8a00L); EXP_SBITS[159] = 0x3feeaac7d98a6699L;
        EXP_TAIL[160] = Double.longBitsToDouble(0x3c8db72fc1f0eab4L); EXP_SBITS[161] = 0x3feeace5422aa0dbL;
        EXP_TAIL[162] = Double.longBitsToDouble(0xbc65b6609cc5e7ffL); EXP_SBITS[163] = 0x3feeaf3216b5448cL;
        EXP_TAIL[164] = Double.longBitsToDouble(0x3c7bf68359f35f44L); EXP_SBITS[165] = 0x3feeb1ae99157736L;
        EXP_TAIL[166] = Double.longBitsToDouble(0xbc93091fa71e3d83L); EXP_SBITS[167] = 0x3feeb45b0b91ffc6L;
        EXP_TAIL[168] = Double.longBitsToDouble(0xbc5da9b88b6c1e29L); EXP_SBITS[169] = 0x3feeb737b0cdc5e5L;
        EXP_TAIL[170] = Double.longBitsToDouble(0xbc6c23f97c90b959L); EXP_SBITS[171] = 0x3feeba44cbc8520fL;
        EXP_TAIL[172] = Double.longBitsToDouble(0xbc92434322f4f9aaL); EXP_SBITS[173] = 0x3feebd829fde4e50L;
        EXP_TAIL[174] = Double.longBitsToDouble(0xbc85ca6cd7668e4bL); EXP_SBITS[175] = 0x3feec0f170ca07baL;
        EXP_TAIL[176] = Double.longBitsToDouble(0x3c71affc2b91ce27L); EXP_SBITS[177] = 0x3feec49182a3f090L;
        EXP_TAIL[178] = Double.longBitsToDouble(0x3c6dd235e10a73bbL); EXP_SBITS[179] = 0x3feec86319e32323L;
        EXP_TAIL[180] = Double.longBitsToDouble(0xbc87c50422622263L); EXP_SBITS[181] = 0x3feecc667b5de565L;
        EXP_TAIL[182] = Double.longBitsToDouble(0x3c8b1c86e3e231d5L); EXP_SBITS[183] = 0x3feed09bec4a2d33L;
        EXP_TAIL[184] = Double.longBitsToDouble(0xbc91bbd1d3bcbb15L); EXP_SBITS[185] = 0x3feed503b23e255dL;
        EXP_TAIL[186] = Double.longBitsToDouble(0x3c90cc319cee31d2L); EXP_SBITS[187] = 0x3feed99e1330b358L;
        EXP_TAIL[188] = Double.longBitsToDouble(0x3c8469846e735ab3L); EXP_SBITS[189] = 0x3feede6b5579fdbfL;
        EXP_TAIL[190] = Double.longBitsToDouble(0xbc82dfcd978e9db4L); EXP_SBITS[191] = 0x3feee36bbfd3f37aL;
        EXP_TAIL[192] = Double.longBitsToDouble(0x3c8c1a7792cb3387L); EXP_SBITS[193] = 0x3feee89f995ad3adL;
        EXP_TAIL[194] = Double.longBitsToDouble(0xbc907b8f4ad1d9faL); EXP_SBITS[195] = 0x3feeee07298db666L;
        EXP_TAIL[196] = Double.longBitsToDouble(0xbc55c3d956dcaebaL); EXP_SBITS[197] = 0x3feef3a2b84f15fbL;
        EXP_TAIL[198] = Double.longBitsToDouble(0xbc90a40e3da6f640L); EXP_SBITS[199] = 0x3feef9728de5593aL;
        EXP_TAIL[200] = Double.longBitsToDouble(0xbc68d6f438ad9334L); EXP_SBITS[201] = 0x3feeff76f2fb5e47L;
        EXP_TAIL[202] = Double.longBitsToDouble(0xbc91eee26b588a35L); EXP_SBITS[203] = 0x3fef05b030a1064aL;
        EXP_TAIL[204] = Double.longBitsToDouble(0x3c74ffd70a5fddcdL); EXP_SBITS[205] = 0x3fef0c1e904bc1d2L;
        EXP_TAIL[206] = Double.longBitsToDouble(0xbc91bdfbfa9298acL); EXP_SBITS[207] = 0x3fef12c25bd71e09L;
        EXP_TAIL[208] = Double.longBitsToDouble(0x3c736eae30af0cb3L); EXP_SBITS[209] = 0x3fef199bdd85529cL;
        EXP_TAIL[210] = Double.longBitsToDouble(0x3c8ee3325c9ffd94L); EXP_SBITS[211] = 0x3fef20ab5fffd07aL;
        EXP_TAIL[212] = Double.longBitsToDouble(0x3c84e08fd10959acL); EXP_SBITS[213] = 0x3fef27f12e57d14bL;
        EXP_TAIL[214] = Double.longBitsToDouble(0x3c63cdaf384e1a67L); EXP_SBITS[215] = 0x3fef2f6d9406e7b5L;
        EXP_TAIL[216] = Double.longBitsToDouble(0x3c676b2c6c921968L); EXP_SBITS[217] = 0x3fef3720dcef9069L;
        EXP_TAIL[218] = Double.longBitsToDouble(0xbc808a1883ccb5d2L); EXP_SBITS[219] = 0x3fef3f0b555dc3faL;
        EXP_TAIL[220] = Double.longBitsToDouble(0xbc8fad5d3ffffa6fL); EXP_SBITS[221] = 0x3fef472d4a07897cL;
        EXP_TAIL[222] = Double.longBitsToDouble(0xbc900dae3875a949L); EXP_SBITS[223] = 0x3fef4f87080d89f2L;
        EXP_TAIL[224] = Double.longBitsToDouble(0x3c74a385a63d07a7L); EXP_SBITS[225] = 0x3fef5818dcfba487L;
        EXP_TAIL[226] = Double.longBitsToDouble(0xbc82919e2040220fL); EXP_SBITS[227] = 0x3fef60e316c98398L;
        EXP_TAIL[228] = Double.longBitsToDouble(0x3c8e5a50d5c192acL); EXP_SBITS[229] = 0x3fef69e603db3285L;
        EXP_TAIL[230] = Double.longBitsToDouble(0x3c843a59ac016b4bL); EXP_SBITS[231] = 0x3fef7321f301b460L;
        EXP_TAIL[232] = Double.longBitsToDouble(0xbc82d52107b43e1fL); EXP_SBITS[233] = 0x3fef7c97337b9b5fL;
        EXP_TAIL[234] = Double.longBitsToDouble(0xbc892ab93b470dc9L); EXP_SBITS[235] = 0x3fef864614f5a129L;
        EXP_TAIL[236] = Double.longBitsToDouble(0x3c74b604603a88d3L); EXP_SBITS[237] = 0x3fef902ee78b3ff6L;
        EXP_TAIL[238] = Double.longBitsToDouble(0x3c83c5ec519d7271L); EXP_SBITS[239] = 0x3fef9a51fbc74c83L;
        EXP_TAIL[240] = Double.longBitsToDouble(0xbc8ff7128fd391f0L); EXP_SBITS[241] = 0x3fefa4afa2a490daL;
        EXP_TAIL[242] = Double.longBitsToDouble(0xbc8dae98e223747dL); EXP_SBITS[243] = 0x3fefaf482d8e67f1L;
        EXP_TAIL[244] = Double.longBitsToDouble(0x3c8ec3bc41aa2008L); EXP_SBITS[245] = 0x3fefba1bee615a27L;
        EXP_TAIL[246] = Double.longBitsToDouble(0x3c842b94c3a9eb32L); EXP_SBITS[247] = 0x3fefc52b376bba97L;
        EXP_TAIL[248] = Double.longBitsToDouble(0x3c8a64a931d185eeL); EXP_SBITS[249] = 0x3fefd0765b6e4540L;
        EXP_TAIL[250] = Double.longBitsToDouble(0xbc8e37bae43be3edL); EXP_SBITS[251] = 0x3fefdbfdad9cbe14L;
        EXP_TAIL[252] = Double.longBitsToDouble(0x3c77893b4d91cd9dL); EXP_SBITS[253] = 0x3fefe7c1819e90d8L;
        EXP_TAIL[254] = Double.longBitsToDouble(0x3c5305c14160cc89L); EXP_SBITS[255] = 0x3feff3c22b8f71f1L;
    }

    public static double pow(double x, double y) {
        return __pow(x, y);
    }

    private static int checkint(long iy) {
        int e = (int) ((iy >>> 52) & 0x7ff);
        if (e < 0x3ff) return 0;
        if (e > 0x3ff + 52) return 2;
        if ((iy & ((1L << (0x3ff + 52 - e)) - 1)) != 0) return 0;
        if ((iy & (1L << (0x3ff + 52 - e))) != 0) return 1;
        return 2;
    }

    private static boolean zeroinfnan(long i) {
        // C unsigned semantics: compare (2*i - 1) as uint64 vs (2*inf - 1)
        long inf2m1 = (Double.doubleToRawLongBits(Double.POSITIVE_INFINITY) << 1) - 1;
        long lhs = (i << 1) - 1;
        return Long.compareUnsigned(lhs, inf2m1) >= 0;
    }


    /** tailOut[0] receives the log tail (per-call, thread-safe). */
    private static double logInline(long ix, double[] tailOut) {
        long tmp = ix - OFF;
        int i = (int) ((tmp >>> (52 - POW_LOG_TABLE_BITS)) % N_LOG);
        int k = (int) (tmp >> 52);
        // C: iz = ix - (tmp & 0xfffULL << 52) — precedence: tmp & (0xfff<<52),
        // i.e. the TOP 12 BITS of tmp (= k), NOT (tmp&0xfff)<<52
        long iz = ix - (tmp & (0xfffL << 52));
        double z = Double.longBitsToDouble(iz);
        double kd = k;
        double invc = TAB_INVC[i];
        double logc = TAB_LOGC[i];
        double logctail = TAB_LOGCTAIL[i];
        double r = Math.fma(z, invc, -1.0);
        // GCC fp-contract: kd * Ln2hi + logc -> fma
        double t1 = Math.fma(kd, LN2HI, logc);
        double t2 = t1 + r;
        // GCC fp-contract: kd * Ln2lo + logctail -> fma
        double lo1 = Math.fma(kd, LN2LO, logctail);
        double lo2 = t1 - t2 + r;
        double ar = APOLY[0] * r;
        double ar2 = r * ar;
        double ar3 = r * ar2;
        double hi = t2 + ar2;
        double lo3 = Math.fma(ar, r, -ar2);
        double lo4 = t2 - hi + ar2;
        // GCC fp-contract includes the final ar3*poly + accumulated correction.
        double poly = Math.fma(ar2,
                Math.fma(ar2, Math.fma(r, APOLY[6], APOLY[5]), Math.fma(r, APOLY[4], APOLY[3])),
                Math.fma(r, APOLY[2], APOLY[1]));
        double lo = Math.fma(ar3, poly, lo1 + lo2 + lo3 + lo4);
        double y = hi + lo;
        tailOut[0] = hi - y + lo;
        if (POWDBG) { System.err.printf("L ix=%016x r=%s t1=%s t2=%s lo1=%s lo2=%s hipre=%s lo3=%s lo4=%s p=%s y=%s tail=%s%n", ix, hx(r), hx(t1), hx(t2), hx(lo1), hx(lo2), hx(hi), hx(lo3), hx(lo4), hx(ar3 * poly), hx(y), hx(tailOut[0]));
            System.err.printf("L2 invc=%s logc=%s logctail=%s z=%s kd=%s i=%d k=%d ar=%s ar2=%s ar3=%s%n", hx(invc), hx(logc), hx(logctail), hx(z), hx(kd), i, k, hx(ar), hx(ar2), hx(ar3)); }
        return y;
    }

    private static double expInline(double x, double xtail, int signBias) {
        long xb = Double.doubleToRawLongBits(x);
        int abstop = (int) ((xb >>> 52) & 0x7ff);
        int lo54 = (int) ((Double.doubleToRawLongBits(0x1p-54) >>> 52));
        int hi512 = (int) ((Double.doubleToRawLongBits(512.0) >>> 52));
        if (Integer.compareUnsigned(abstop - lo54, hi512 - lo54) >= 0) {
            if (Integer.compareUnsigned(abstop - lo54, 0x80000000) >= 0) {
                return signBias != 0 ? -(1.0 + x) : 1.0 + x;
            }
            if (abstop >= (int) ((Double.doubleToRawLongBits(1024.0) >>> 52))) {
                if ((xb >>> 63) != 0)
                    return signBias != 0 ? -0.0 : 0.0;
                return signBias != 0 ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
            }
            abstop = 0;
        }
        double z = INVLN2N * x;
        double kd = z + SHIFT;
        long ki = Double.doubleToRawLongBits(kd);
        kd -= SHIFT;
        // __ieee754_pow_fma: r = fma(kd, NegLn2loN, fma(kd, NegLn2hiN, x)) + xtail
        double r = Math.fma(kd, NEGLN2LON, Math.fma(kd, NEGLN2HIN, x));
        if (POWDBG) { System.err.printf("E-IN x=%s xtail=%s sb=%d z=%s kd=%s ki=%016x r=%s%n", hx(x), hx(xtail), signBias, hx(z), hx(kd), ki, hx(r)); }
        r += xtail;
        long idx = 2 * (Long.remainderUnsigned(ki, N_EXP));
        long top = (ki + signBias) << (52 - EXP_TABLE_BITS);
        double tail = EXP_TAIL[(int) idx];
        long sbits = EXP_SBITS[(int) idx + 1] + top;
        double r2 = r * r;
        double p1 = Math.fma(r, C3, C2);
        double p2 = Math.fma(r, C5, C4);
        double w = tail + r;
        // fma-path polynomial, contracted LEFT TO RIGHT as GCC does for
        //   ((tail + r) + r2 * (C2 + r*C3)) + r2*r2 * (C4 + r*C5):
        //   Q = fma(r2, P1, tail + r);  tmp = fma(r2*r2, P2, Q)
        // (e_pow_fma disassembly: vfmadd132sd r2,P1,W then vfmadd132sd r4,P2,Q).
        // Fusing the r4*P2 term first gives the same bits almost always, but
        // differs by 1 ulp on rare inputs (e.g. pow(0x4071f64b00feac20, -1)).
        double tmp = Math.fma(r2 * r2, p2, Math.fma(r2, p1, w));
        if (abstop == 0) {
            return specialcase(tmp, sbits, ki);
        }
        double scale = Double.longBitsToDouble(sbits);
        if (POWDBG) { System.err.printf("E-OUT r=%s r2=%s p1=%s p2=%s w=%s r4=%s tmp=%s tail=%s sbits=%016x scale=%s res=%s%n", hx(r), hx(r2), hx(p1), hx(p2), hx(w), hx(r2 * r2), hx(tmp), hx(tail), sbits, hx(scale), hx(Math.fma(scale, tmp, scale))); }
        return Math.fma(scale, tmp, scale);
    }

    private static double specialcase(double tmp, long sbits, long ki) {
        if ((ki & 0x80000000L) == 0) {   // C: uint64 & 0x80000000u (bit 31 only)
            sbits -= 1009L << 52;
        double scale = Double.longBitsToDouble(sbits);
            return 0x1p1009 * Math.fma(scale, tmp, scale);
        }
        sbits += 1022L << 52;
        double scale = Double.longBitsToDouble(sbits);
        double y = scale + scale * tmp;
        if (Math.abs(y) < 1.0) {
            double one = y < 0.0 ? -1.0 : 1.0;
            double lo = Math.fma(scale, tmp, scale - y);
            double hi = one + y;
            lo = one - hi + y + lo;
            y = (hi + lo) - one;
            if (y == 0.0) {
                y = Double.longBitsToDouble(sbits & 0x8000000000000000L);
            }
        }
        return 0x1p-1022 * y;
    }

    private static double __pow(double x, double y) {
        int signBias = 0;
        long ix = Double.doubleToRawLongBits(x);
        long iy = Double.doubleToRawLongBits(y);
        int topx = (int) (ix >>> 52);
        int topy = (int) (iy >>> 52);
        long oneBits = Double.doubleToRawLongBits(1.0);
        long infBits = Double.doubleToRawLongBits(Double.POSITIVE_INFINITY);
        // C e_pow.c: topx - 0x001 >= 0x7ff - 0x001 || (topy & 0x7ff) - 0x3be >= 0x43e - 0x3be
        // (uint32 arithmetic - unsigned wrap matters for topx < 1 and topy < 0x3be)
        if (Integer.compareUnsigned(topx - 0x001, 0x7ff - 0x001) >= 0
                || Integer.compareUnsigned((topy & 0x7ff) - 0x3be, 0x43e - 0x3be) >= 0) {
            if (zeroinfnan(iy)) {
                if (2 * iy == 0) return 1.0;
                if (ix == oneBits) return 1.0;
                if (Long.compareUnsigned(ix << 1, infBits << 1) > 0 || Long.compareUnsigned(iy << 1, infBits << 1) > 0) return x + y;
                if ((ix << 1) == (oneBits << 1)) return 1.0;
                boolean xlt1 = Long.compareUnsigned(ix << 1, oneBits << 1) < 0;
                boolean ypos = (iy >>> 63) == 0;
                // C: (2*ix < 2*1.0) == !(iy >> 63) - compare the raw sign bit
                if (xlt1 == ypos) return 0.0;
                return y * y;
            }
            if (zeroinfnan(ix)) {
                double x2 = x * x;
                if ((ix >>> 63) != 0 && checkint(iy) == 1) {
                    x2 = -x2;
                    signBias = SIGN_BIAS;
                }
                if ((iy >>> 63) != 0) return 1 / x2;
                return x2;
            }
            if ((ix >>> 63) != 0) {
                int yint = checkint(iy);
                // glibc __math_invalid(x) = (x-x)/(x-x) = SSE 0/0 = the
                // negative "indefinite" QNaN on the x86-64 reference platform
                if (yint == 0) return Double.longBitsToDouble(0xFFF8000000000000L);
                if (yint == 1) signBias = SIGN_BIAS;
                ix &= 0x7fffffffffffffffL;
                topx &= 0x7ff;
            }
            if (Integer.compareUnsigned((topy & 0x7ff) - 0x3be, 0x43e - 0x3be) >= 0) {
                if (ix == oneBits) return 1.0;
                if ((topy & 0x7ff) < 0x3be) {
                    return ix > oneBits ? 1.0 + y : 1.0 - y;
                }
                boolean xgt1 = ix > oneBits;
                boolean ysmall = topy < 0x800;
                if (xgt1 == ysmall) {
                    return Double.POSITIVE_INFINITY * (signBias != 0 ? -1.0 : 1.0);
                }
                return 0.0 * (signBias != 0 ? -1.0 : 1.0);
            }
            if (topx == 0) {
                ix = Double.doubleToRawLongBits(x * 0x1p52);
                ix &= 0x7fffffffffffffffL;
                ix -= 52L << 52;
            }
        }
        if (POWDBG) { System.err.printf("LOG-DONE%n"); }
        double[] tail = new double[1];
        double hi = logInline(ix, tail);
        double lo = tail[0];
        double ehi = y * hi;
        double elo = Math.fma(y, lo, Math.fma(y, hi, -ehi));
        if (POWDBG) { System.err.printf("P y=%s hi=%s lo=%s ehi=%s elo=%s%n", hx(y), hx(hi), hx(lo), hx(ehi), hx(elo)); }
        return expInline(ehi, elo, signBias);
    }

    private static final boolean POWDBG = System.getProperty("powdbg") != null;

    /** raw bits (debug tracing only) */
    public static String hx(double v) {
        return String.format("%016x", Double.doubleToRawLongBits(v));
    }
}
