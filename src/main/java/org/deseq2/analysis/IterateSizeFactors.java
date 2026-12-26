package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.data.DESeqDataSet;
import org.deseq2.math.Lbfgsb;
import org.deseq2.math.RMath;
import org.deseq2.math.RSpecial;
import org.deseq2.math.X87Sum;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Port of core.R:2573-2607 {@code estimateSizeFactorsIterate} (DESeq2 1.34.0),
 * the {@code estimateSizeFactors(dds, type="iterate")} engine.
 *
 * Each iteration re-runs the full estimateDispersions chain of the intercept-only
 * design (gene-wise estimate, fitType="mean" fit with trim=0.001, MAP with the
 * Cox-Reid corrected line search and the adaptive-grid refit, outlier handling)
 * through the existing stage classes, then maximises the Q-trimmed gene
 * log-likelihood sum over log size factors with R optim's L-BFGS-B (fnscale=-1,
 * default controls: lmm=5, factr=1e7, pgtol=0, maxit=100, ndeps=1e-3
 * boundary-aware central-difference gradient).
 */
public final class IterateSizeFactors {

    private static final boolean DUMP = Boolean.getBoolean("iterate.dump");

    private IterateSizeFactors() {
    }

    /** hex(double) debug lines for verify tooling (iterate.dump=true). */
    private static void dumpLine(String line) {
        if (DUMP) System.err.println(line);
    }

    private static String hex(double v) {
        return "0x" + Long.toHexString(Double.doubleToRawLongBits(v));
    }

    /** estimateSizeFactorsIterate(object) — defaults niter=10, Q=0.05. */
    public static double[] estimateSizeFactorsIterate(DESeqDataSet object) {
        return estimateSizeFactorsIterate(object, 10, 0.05);
    }

    /**
     * core.R:2573. Works on the intercept-only design like R, but R's
     * {@code object} is a lazy copy: the caller's design, base means and
     * dispersion estimates are restored on every exit path and only the size
     * factors of {@code object} carry the result.
     *
     * @param niter maximum iterations (R default 10; 0 runs no iteration and
     *              leaves unit size factors, as {@code seq_len(0)} does)
     * @param Q     quantile trim of the gene log-likelihood sum (R default 0.05)
     * @throws IllegalStateException with R's message when optim does not converge
     *         within an iteration, or when the loop has not converged at the
     *         last iteration (always for niter == 1, as in R)
     */
    public static double[] estimateSizeFactorsIterate(DESeqDataSet object, int niter, double Q) {
        if (niter < 0) {
            // seq_len(niter) with a negative argument
            throw new IllegalArgumentException("argument must be coercible to non-negative integer");
        }
        if (Double.isNaN(Q)) {
            throw new IllegalArgumentException("missing value where TRUE/FALSE needed");
        }
        if (Q < 0.0 || Q > 1.0) {
            // quantile.default in R 4.1.2: probs outside [0, 1]; Q == 1 is
            // accepted and keeps no gene, which leaves unit size factors
            throw new IllegalArgumentException("'probs' outside [0,1]");
        }
        int m = object.getNumSamples();
        int g = object.getNumGenes();
        int[][] counts = object.getCounts().getCounts();

        // sf <- rep(1, ncol(object))
        double[] sf = new double[m];
        Arrays.fill(sf, 1.0);
        if (niter == 0) return sf;

        // The fields the loop overwrites on the object (R's local copy).
        RealMatrix savedDesign = object.getDesignMatrix();
        double[] savedSizeFactors = object.getSizeFactors();
        double[] savedBaseMean = object.getBaseMeans();
        double[] savedBaseVar = object.getBaseVars();
        double[] savedGeneEst = object.getDispersionGeneEst();
        try {
            return run(object, niter, Q, sf);
        } finally {
            object.setDesignMatrix(savedDesign);
            object.setSizeFactors(savedSizeFactors);
            object.setBaseMeans(savedBaseMean);
            object.setBaseVars(savedBaseVar);
            object.setDispersionGeneEst(savedGeneEst);
        }
    }

    private static double[] run(DESeqDataSet object, int niter, double Q, double[] sf) {
        int m = object.getNumSamples();
        int g = object.getNumGenes();
        int[][] counts = object.getCounts().getCounts();

        // estimateDispersions.DESeqDataSet guard (methods.R:529-531), which the
        // iterate loop reaches through estimateDispersions(object, fitType="mean").
        boolean allGenesConstant = true;
        for (int[] row : counts) {
            boolean constant = true;
            for (int j = 0; j < m; j++) {
                if (row[j] != row[0]) {
                    constant = false;
                    break;
                }
            }
            if (!constant) {
                allGenesConstant = false;
                break;
            }
        }
        if (allGenesConstant) {
            throw new IllegalStateException(
                "all genes have equal values for all samples. will not be able to perform differential analysis");
        }

        // design(object) <- ~ 1: one column of ones (R getModelMatrix for ~1).
        RealMatrix design = DesignMatrix.createInterceptOnlyDesignMatrix(m);
        object.setDesignMatrix(design);

        // checkForExperimentalReplicates (methods.R:574-597): m == p means no replicates.
        if (design.getRowDimension() == design.getColumnDimension()) {
            throw new IllegalStateException(
                "\n\n  The design matrix has the same number of samples and coefficients to fit,"
                + "\n  so estimation of dispersion is not possible. Treating samples"
                + "\n  as replicates was deprecated in v1.20 and no longer supported since v1.22."
                + "\n\n");
        }

        // idx <- rowSums(counts(object)) > 0 ; cts <- counts(object)[idx,]
        List<int[]> ctsRows = new ArrayList<>();
        int[] idxRows = new int[g];
        int nIdx = 0;
        for (int i = 0; i < g; i++) {
            long rowSum = 0;
            for (int j = 0; j < m; j++) rowSum += counts[i][j];
            if (rowSum > 0) {
                idxRows[nIdx++] = i;
                ctsRows.add(counts[i]);
            }
        }
        int ng = nIdx;
        int[][] cts = ctsRows.toArray(new int[0][]);

        double minDisp = 1e-8;
        double maxDisp = Math.max(10.0, m);
        int maxit = 100;

        double[] logSfOld = new double[m];
        double[] dispersions = new double[ng];
        double[][] q = new double[ng][m];

        for (int iter = 1; iter <= niter; iter++) {
            // sizeFactors(object) <- sf
            object.setSizeFactors(sf);

            // object <- estimateDispersions(object, fitType="mean", quiet=TRUE)
            // --- getBaseMeansAndVariances (core.R:1124-1137) ---
            double[] baseMean = new double[g];
            double[] baseVar = new double[g];
            for (int i = 0; i < g; i++) {
                double[] normCounts = new double[m];
                for (int j = 0; j < m; j++) normCounts[j] = counts[i][j] / sf[j];
                baseMean[i] = X87Sum.rRowMean(normCounts);
                baseVar[i] = X87Sum.rRowVars(normCounts);
            }
            object.setBaseMeans(baseMean);
            object.setBaseVars(baseVar);

            // --- estimateDispersionsGeneEst (core.R:656-856) ---
            double[] alphaInit = DispersionInitializer.getInitialAlpha(object, design, minDisp, maxDisp);
            NegativeBinomialGLM.GLMResult[] noGLMs = new NegativeBinomialGLM.GLMResult[g];
            // the mu assay of the gene-est stage (core.R:844): linearModelMuNormalized
            // for the one-way layout ~1, clamped at minmu
            double[][] mu = DispersionEstimator.mapInputMu(object, design, noGLMs);
            DispersionEstimator.estimateDispersionsGeneEstWithGLM(object, noGLMs);
            double[] dispGeneEst = object.getDispersionGeneEst();

            // --- estimateDispersionsFit + estimateDispersionsMAP (core.R:851-1107) ---
            DispersionMAP.MAPResult mapRes = DispersionMAP.estimateDispersionsComplete(
                object, design, mu, baseMean, dispGeneEst, "mean", minDisp);
            // dispersions(object): the MAP values with outlier gene-wise estimates restored
            double[] disp = mapRes.dispersion;
            dumpLine("ITER " + iter + " MEANDISP " + hex(mapRes.dispersionFunction.coefficients[0])
                    + " VARLOG " + hex(mapRes.dispersionFunction.varLogDispEsts)
                    + " PRIORVAR " + hex(mapRes.dispPriorVar));

            // q <- t(t(assays(object)[["mu"]])/sf)[idx,]
            for (int r = 0; r < ng; r++) {
                int i = idxRows[r];
                for (int j = 0; j < m; j++) q[r][j] = mu[i][j] / sf[j];
                dispersions[r] = disp[i];
            }

            for (int j = 0; j < m; j++) logSfOld[j] = RMath.glog(sf[j]);

            // fn <- function(p) { ... }; optim(log(sf.old), fn, fnscale=-1, "L-BFGS-B")
            // R's fn assigns sf <- exp(p - mean(p)) to a LOCAL variable; the
            // scratch array below stands in for it and never touches the loop's sf.
            final double[] fnSf = new double[m];
            Lbfgsb.Objective fn = new Lbfgsb.Objective() {
                @Override
                public double value(double[] x) {
                    // optim divides fn(par) by fnscale = -1: the objective the
                    // L-BFGS-B driver minimises is exactly -fn(p).
                    return -trimmedSum(x, cts, fnSf, q, dispersions, Q);
                }
            };
            double[] lower = new double[m];
            double[] upper = new double[m];
            Arrays.fill(lower, Double.NEGATIVE_INFINITY);
            Arrays.fill(upper, Double.POSITIVE_INFINITY);
            Lbfgsb.Result res = Lbfgsb.optimLbfgsb(logSfOld.clone(), lower, upper, fn, 5, maxit);
            if (res.fail != 0) {
                throw new IllegalStateException(
                    "iterative size factor normalization did not converge within an iteration");
            }

            // sf <- exp(res$par - mean(res$par))
            double meanPar = X87Sum.rMean(res.par);
            for (int j = 0; j < m; j++) sf[j] = RMath.gexp(res.par[j] - meanPar);
            StringBuilder dmp = new StringBuilder("ITER " + iter + " SFOUT");
            for (int j = 0; j < m; j++) dmp.append(' ').append(hex(sf[j]));
            StringBuilder dmpPar = new StringBuilder("ITER " + iter + " PAR");
            for (int j = 0; j < m; j++) dmpPar.append(' ').append(hex(res.par[j]));
            dumpLine(dmpPar.toString());
            dumpLine(dmp.toString());

            // loop more than once, and test for convergence
            if (iter > 1) {
                X87Sum delta = new X87Sum();
                for (int j = 0; j < m; j++) {
                    double d = RMath.glog(sf[j]) - logSfOld[j];
                    delta.add(d * d);
                }
                if (delta.sum() < 1e-4) {
                    break;
                }
            }
            if (iter == niter) {
                throw new IllegalStateException(
                    "iterative size factor normalization did not converge");
            }
        }
        return sf;
    }

    /**
     * fn body (core.R:2585-2592): sf = exp(p - mean(p)); the Q-trimmed sum of
     * per-gene dnbinom log-likelihoods at mu.new = t(t(q)*sf).
     * {@code x} is the 1-based optim parameter vector.
     */
    private static double trimmedSum(double[] x, int[][] cts, double[] sf,
                                     double[][] q, double[] disps, double Q) {
        int m = sf.length;
        int ng = q.length;
        double[] p = new double[m];
        for (int j = 0; j < m; j++) p[j] = x[j + 1];
        double meanP = X87Sum.rMean(p);
        for (int j = 0; j < m; j++) sf[j] = RMath.gexp(p[j] - meanP);

        double[] geneLl = new double[ng];
        for (int r = 0; r < ng; r++) {
            double size = 1.0 / disps[r];
            X87Sum ll = new X87Sum();
            int[] row = cts[r];
            for (int j = 0; j < m; j++) {
                double muNew = q[r][j] * sf[j];
                ll.add(RSpecial.dnbinomMu(row[j], size, muNew));
            }
            geneLl[r] = ll.sum();
        }
        double cut = IndependentFiltering.quantileType7(geneLl, new double[]{Q})[0];
        X87Sum trimmed = new X87Sum();
        for (int r = 0; r < ng; r++) {
            if (geneLl[r] > cut) trimmed.add(geneLl[r]);
        }
        return trimmed.sum();
    }
}
