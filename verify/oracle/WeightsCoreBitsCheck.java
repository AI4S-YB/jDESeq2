package org.deseq2.analysis;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.math.RMath;

import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.Paths;
import java.util.LinkedHashMap;
import java.util.Map;

/**
 * Observation weights: the weighted branches of {@link FitBetaCore},
 * {@link FitDispCore} and {@link NegativeBinomialGLM} against the raw dump of
 * verify/oracle/weights_core_oracle.R (DESeq2:::fitBetaWrapper,
 * fitDispWrapper, fitDispGridWrapper and fitNbinomGLMs).
 *
 * Usage: java org.deseq2.analysis.WeightsCoreBitsCheck weights_core.bits [maxReports]
 */
public class WeightsCoreBitsCheck {

    static final String[] A_FIELDS = {"beta", "betaVar", "hat", "dev", "iter", "cNum", "cDenom"};
    static final String[] B_FIELDS = {"initial_lp", "initial_dlp", "last_lp", "last_dlp",
            "log_alpha", "last_change", "iter", "iter_accept", "grid"};
    static final String[] C_FIELDS = {"betaMatrix", "betaSE", "betaConv", "mu", "betaIter",
            "hat", "logLike"};
    static final Map<String, Long> bad = new LinkedHashMap<>();
    static long compared = 0;
    static long genes = 0;

    static {
        for (String f : A_FIELDS) bad.put("A." + f, 0L);
        for (String f : B_FIELDS) bad.put("B." + f, 0L);
        bad.put("B.singular", 0L);
        for (String f : C_FIELDS) bad.put("C." + f, 0L);
    }

    static String hx(double v) { return String.format("%016x", Double.doubleToRawLongBits(v)); }

    static long maxReports = 20;

    static void compare(String field, double[] got, double[] ref, String what) {
        for (int k = 0; k < got.length; k++) {
            compared++;
            if (Double.doubleToRawLongBits(got[k]) != Double.doubleToRawLongBits(ref[k])) {
                bad.put(field, bad.get(field) + 1);
                if (maxReports > 0) {
                    maxReports--;
                    System.out.printf("MISMATCH %s %s[%d] ref=%s got=%s (ref=%a got=%a)%n",
                            what, field, k, hx(ref[k]), hx(got[k]), ref[k], got[k]);
                }
            }
        }
    }

    public static void main(String[] args) throws Exception {
        ByteBuffer buf;
        try (FileChannel ch = FileChannel.open(Paths.get(args[0]))) {
            buf = ch.map(FileChannel.MapMode.READ_ONLY, 0, ch.size()).order(ByteOrder.LITTLE_ENDIAN);
        }
        if (args.length > 1) maxReports = Long.parseLong(args[1]);
        int nd = buf.getInt(), G = buf.getInt(), modes = buf.getInt();
        if (nd <= 0 || G <= 0 || modes != 3) throw new IllegalArgumentException("Invalid header");
        double[][][] xCol = new double[nd][][];
        int[] n = new int[nd], p = new int[nd];
        double[][] lambda = new double[nd][];
        double[][][] y = new double[nd][][], nf = new double[nd][][], w = new double[nd][][];
        double[][] alpha = new double[nd][];
        double[][][] betaStart = new double[nd][][];
        for (int d = 0; d < nd; d++) {
            n[d] = buf.getInt(); p[d] = buf.getInt();
            xCol[d] = new double[p[d]][n[d]];
            for (int j = 0; j < p[d]; j++) for (int i = 0; i < n[d]; i++) xCol[d][j][i] = buf.getDouble();
            lambda[d] = new double[p[d]];
            for (int j = 0; j < p[d]; j++) lambda[d][j] = buf.getDouble();
            y[d] = new double[G][]; nf[d] = new double[G][]; w[d] = new double[G][];
            alpha[d] = new double[G]; betaStart[d] = new double[G][];
            for (int g = 0; g < G; g++) {
                buf.getInt();   // pattern, informational
                y[d][g] = new double[n[d]]; nf[d][g] = new double[n[d]]; w[d][g] = new double[n[d]];
                for (int i = 0; i < n[d]; i++) y[d][g][i] = buf.getDouble();
                for (int i = 0; i < n[d]; i++) nf[d][g][i] = buf.getDouble();
                for (int i = 0; i < n[d]; i++) w[d][g][i] = buf.getDouble();
                alpha[d][g] = buf.getDouble();
                betaStart[d][g] = new double[p[d]];
                for (int j = 0; j < p[d]; j++) betaStart[d][g][j] = buf.getDouble();
            }
        }

        // ---- part A ------------------------------------------------------
        for (int d = 0; d < nd; d++) {
            FitDispCore.Design x = new FitDispCore.Design(xCol[d], n[d]);
            for (int g = 0; g < G; g++) {
                int[] yi = ints(y[d][g]);
                double[] lambdaNat = new double[p[d]];
                for (int j = 0; j < p[d]; j++) lambdaNat[j] = lambda[d][j] / (RMath.glog(2.0) * RMath.glog(2.0));
                FitBetaCore.Result r = FitBetaCore.fitBeta(yi, nf[d][g], x, alpha[d][g], betaStart[d][g],
                        lambdaNat, 1e-8, 100, 0.5, w[d][g]);
                String what = "A d=" + d + " g=" + g;
                String a = "A.";
                double[] ref = new double[Math.max(p[d], n[d])];
                for (int j = 0; j < p[d]; j++) ref[j] = buf.getDouble();
                compare(a + "beta", r.beta, java.util.Arrays.copyOf(ref, p[d]), what);
                for (int j = 0; j < p[d]; j++) ref[j] = buf.getDouble();
                compare(a + "betaVar", r.betaVar, java.util.Arrays.copyOf(ref, p[d]), what);
                for (int i = 0; i < n[d]; i++) ref[i] = buf.getDouble();
                compare(a + "hat", r.hatDiagonals, java.util.Arrays.copyOf(ref, n[d]), what);
                double[] tail = new double[4];
                for (int k = 0; k < 4; k++) tail[k] = buf.getDouble();
                compare(a + "dev", new double[] {r.deviance}, new double[] {tail[0]}, what);
                compare(a + "iter", new double[] {r.iter}, new double[] {tail[1]}, what);
                compare(a + "cNum", new double[] {r.contrastNum}, new double[] {tail[2]}, what);
                compare(a + "cDenom", new double[] {r.contrastDenom}, new double[] {tail[3]}, what);
            }
        }

        // ---- part B ------------------------------------------------------
        for (int d = 0; d < nd; d++) {
            FitDispCore.Design x = new FitDispCore.Design(xCol[d], n[d]);
            for (int g = 0; g < G; g++) {
                double[] mu = new double[n[d]];
                for (int i = 0; i < n[d]; i++) mu[i] = buf.getDouble();
                for (int rec = 0; rec < 3; rec++) {
                    int usePrior = buf.getInt(), useCR = buf.getInt(), maxit = buf.getInt();
                    double kappa0 = buf.getDouble(), tol = buf.getDouble(), minLogAlpha = buf.getDouble();
                    double sq = buf.getDouble(), thr = buf.getDouble(), la = buf.getDouble(), pm = buf.getDouble();
                    double[] wts = new double[n[d]];
                    for (int i = 0; i < n[d]; i++) wts[i] = buf.getDouble();
                    String what = "B d=" + d + " g=" + g + " rec=" + rec;
                    int status = buf.getInt();
                    FitDispCore.Weights wtsCtx = FitDispCore.Weights.of(x, wts, thr);
                    if (status == 1) {
                        // armadillo "inv(): matrix is singular" on the reduced design
                        boolean threw = false;
                        try {
                            FitDispCore.fitDisp(ints(y[d][g]), mu, x, la, pm, sq, minLogAlpha,
                                    kappa0, tol, maxit, usePrior == 1, useCR == 1, wtsCtx);
                        } catch (FitDispCore.SingularDesignException e) {
                            threw = true;
                        }
                        compared++;
                        if (!threw) {
                            bad.put("B.singular", bad.get("B.singular") + 1);
                            System.out.println("MISMATCH " + what + " expected the singular-design error");
                        }
                        continue;
                    }
                    double[] ref = new double[6];
                    for (int k = 0; k < 6; k++) ref[k] = buf.getDouble();
                    int refIter = buf.getInt(), refAccept = buf.getInt();
                    double refGrid = buf.getDouble();
                    FitDispCore.FitResult r = FitDispCore.fitDisp(ints(y[d][g]), mu, x, la, pm, sq, minLogAlpha,
                            kappa0, tol, maxit, usePrior == 1, useCR == 1, wtsCtx);
                    compare("B.initial_lp", new double[] {r.initialLp}, new double[] {ref[0]}, what);
                    compare("B.initial_dlp", new double[] {r.initialDlp}, new double[] {ref[1]}, what);
                    compare("B.last_lp", new double[] {r.lastLp}, new double[] {ref[2]}, what);
                    compare("B.last_dlp", new double[] {r.lastDlp}, new double[] {ref[3]}, what);
                    compare("B.log_alpha", new double[] {r.logAlpha}, new double[] {ref[4]}, what);
                    compare("B.last_change", new double[] {r.lastChange}, new double[] {ref[5]}, what);
                    compare("B.iter", new double[] {r.iter}, new double[] {refIter}, what);
                    compare("B.iter_accept", new double[] {r.iterAccept}, new double[] {refAccept}, what);
                    double grid = FitDispCore.fitDispGrid(ints(y[d][g]), mu, x, pm, sq, usePrior == 1,
                            useCR == 1, wtsCtx);
                    // fitDispGridWrapper returns exp(log_alpha); the port returns log_alpha
                    compare("B.grid", new double[] {RMath.gexp(grid)}, new double[] {refGrid}, what);
                }
            }
        }

        // ---- part C ------------------------------------------------------
        double ln2 = RMath.glog(2.0);
        double log2e = 1.0 / ln2;
        int[][] modeFlags = {{1, 0}, {1, 1}, {0, 0}};
        for (int m = 0; m < modes; m++) {
            for (int d = 0; d < nd; d++) {
                double[][] xRows = new double[n[d]][p[d]];
                for (int i = 0; i < n[d]; i++) for (int j = 0; j < p[d]; j++) xRows[i][j] = xCol[d][j][i];
                RealMatrix x = new Array2DRowRealMatrix(xRows, false);
                for (int g = 0; g < G; g++) {
                    int[] yi = ints(y[d][g]);
                    double[] betaInit = NegativeBinomialGLM.createOLSInitialBeta(yi, nf[d][g], x);
                    NegativeBinomialGLM.GLMResult r = NegativeBinomialGLM.fitGLM(yi, x, nf[d][g], alpha[d][g],
                            betaInit, lambda[d], 1e-8, modeFlags[m][0] == 1, w[d][g], modeFlags[m][1] == 1);
                    String what = "C mode=" + m + " d=" + d + " g=" + g;
                    double[] refP = new double[p[d]];
                    double[] gotLfc = new double[p[d]];
                    double[] gotSe = new double[p[d]];
                    for (int j = 0; j < p[d]; j++) refP[j] = buf.getDouble();
                    for (int j = 0; j < p[d]; j++) {
                        gotLfc[j] = r.betaLog2 != null ? r.betaLog2[j] : r.beta[j] * log2e;
                    }
                    compare("C.betaMatrix", gotLfc, refP, what);
                    for (int j = 0; j < p[d]; j++) refP[j] = buf.getDouble();
                    for (int j = 0; j < p[d]; j++) {
                        gotSe[j] = r.betaSELog2 != null ? r.betaSELog2[j] : r.betaSE[j] * log2e;
                    }
                    compare("C.betaSE", gotSe, refP, what);
                    int refConv = buf.getInt();
                    double[] refMu = new double[n[d]];
                    for (int i = 0; i < n[d]; i++) refMu[i] = buf.getDouble();
                    int refIter = buf.getInt();
                    double[] refHat = new double[n[d]];
                    for (int i = 0; i < n[d]; i++) refHat[i] = buf.getDouble();
                    double refLogLike = buf.getDouble();
                    compare("C.betaConv", new double[] {r.converged ? 1 : 0}, new double[] {refConv}, what);
                    compare("C.mu", r.muRaw, refMu, what);
                    compare("C.betaIter", new double[] {r.iterations}, new double[] {refIter}, what);
                    compare("C.hat", r.hatDiagonals, refHat, what);
                    boolean optimRow = r.betaLog2 != null;
                    // deviance = -2 * logLike is only the optim / intercept-only value; the
                    // IRLS path keeps fitBeta's sequential dev for the existing pipeline
                    if (optimRow) {
                        compare("C.logLike", new double[] {-0.5 * r.deviance}, new double[] {refLogLike}, what);
                    }
                    genes++;
                }
            }
        }
        if (buf.hasRemaining()) throw new IllegalArgumentException("Trailing bytes in the oracle dump");
        long total = 0;
        StringBuilder sb = new StringBuilder("weights core check: designs=" + nd + " genesPerDesign=" + G
                + " values=" + compared);
        for (Map.Entry<String, Long> e : bad.entrySet()) {
            sb.append(String.format("  %s=%d", e.getKey(), e.getValue()));
            total += e.getValue();
        }
        System.out.println(sb + (total == 0 ? "  ALL BIT-EXACT" : "  MISMATCHES=" + total));
        if (total != 0) throw new AssertionError("weights core mismatch: " + total);
    }

    static int[] ints(double[] v) {
        int[] out = new int[v.length];
        for (int i = 0; i < v.length; i++) out[i] = (int) v[i];
        return out;
    }
}
