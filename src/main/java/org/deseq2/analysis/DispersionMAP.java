package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.math.RMath;
import org.deseq2.data.DESeqDataSet;
import org.deseq2.data.CountMatrix;
import org.deseq2.math.RRng;
import org.deseq2.math.RSpecial;

import java.util.*;

/**
 * MAP (Maximum A Posteriori) dispersion estimation for DESeq2.
 *
 * Combines gene-wise dispersion estimates with fitted trend using empirical Bayes shrinkage.
 */
public class DispersionMAP {

    /**
     * Estimates dispersion prior variance from the data.
     *
     * This quantifies how much dispersions vary around the fitted trend.
     *
     * @param dispGeneEst gene-wise dispersion estimates
     * @param dispFit fitted dispersion values
     * @param minDisp minimum dispersion threshold
     * @param numSamples number of samples
     * @param numCoef number of coefficients in design matrix
     * @return estimated prior variance on log scale
     */
    public static double estimateDispersionPriorVariance(double[] dispGeneEst,
                                                          double[] dispFit,
                                                          double minDisp,
                                                          int numSamples,
                                                          int numCoef) {
        // Filter genes: use those with dispGeneEst >= minDisp * 100
        // R code: aboveMinDisp <- dispGeneEst >= minDisp*100
        List<Double> logResiduals = new ArrayList<>();

        for (int i = 0; i < dispGeneEst.length; i++) {
            if (dispGeneEst[i] >= minDisp * 100 && dispFit[i] > 0 &&
                !Double.isNaN(dispGeneEst[i]) && !Double.isNaN(dispFit[i])) {
                // Residual on log scale
                double logResid = RMath.glog(dispGeneEst[i]) - RMath.glog(dispFit[i]);
                logResiduals.add(logResid);
            }
        }

        if (logResiduals.isEmpty()) {
            return 0.25;  // Default value
        }

        // R methods.R:183: varLogDispEsts <- mad(dispResiduals[aboveMinDisp])^2
        // — R's mad() INCLUDES the 1.4826 consistency constant by default
        // (mad = 1.4826 * median|x - median(x)|), so squaring directly gives
        // the variance; dividing by 0.6745 first (≈ 1/1.4826) is NOT what R
        // does and double-applies the constant.
        double mad = computeMAD(logResiduals);
        double varLogDispEsts = mad * mad;

        // Apply correction for expected variance of log dispersion estimates
        // Formula from DESeq2: dispPriorVar = max(varLogDispEsts - trigamma((m-p)/2), 0.25)
        // R core.R 1141-1166: for small residual df ((m-p) <= 3 & m > p) the
        // MAD-based estimator is replaced by a seeded Monte-Carlo KL match.
        if (numSamples > numCoef) {
            if ((numSamples - numCoef) <= 3) {
                return monteCarloPriorVar(logResiduals, numSamples - numCoef);
            }
            double df = (numSamples - numCoef) / 2.0;
            double expVarLogDisp = trigamma(df);
            double dispPriorVar = Math.max(varLogDispEsts - expVarLogDisp, 0.25);
            return dispPriorVar;
        } else {
            return varLogDispEsts;
        }
    }

    /**
     * R core.R estimateDispersionsPriorVar Monte-Carlo branch
     * ((m - p) <= 3 & m > p), core.R lines 1141-1166:
     * set.seed(2); match the observed log-dispersion residual distribution
     * against log(rchisq(1e4, df=m-p)) + rnorm(1e4, 0, sqrt(x)) - log(m-p)
     * over a 200-point variance grid via a binned KL divergence, smooth the
     * KL curve with loess(span=.2), take the argmin over a 1000-point fine
     * grid, and floor at 0.25.
     */
    static double monteCarloPriorVar(List<Double> logResiduals, int df) {
        RRng rng = new RRng();
        rng.setSeed(2);

        final double lo = -10.0, hi = 10.0;          // brks <- -20:20/2
        final int nBins = 40;                        // 41 breaks -> 40 cells
        final double binW = (hi - lo) / nBins;

        double[] obs = logResiduals.stream()
                .filter(v -> v > lo && v < hi)
                .mapToDouble(Double::doubleValue).toArray();
        double[] obsDensity = histDensity(obs, obs.length, binW);

        int nGrid = 200;
        double[] klDivs = new double[nGrid];
        double[] klGrid = new double[nGrid];
        for (int g = 0; g < nGrid; g++) {
            double x = 8.0 * g / (nGrid - 1.0);
            klGrid[g] = x;
            double sd = StrictMath.sqrt(x);
            double lm = RMath.glog(df);
            // R evaluates log(rchisq(1e4, df)) + rnorm(1e4, 0, sqrt(x)) -
            // log(m-p) with full-block vectorization: ALL chisq draws first,
            // then ALL normals; and rnorm with sd == 0 short-circuits
            // (rnorm.c: sigma == 0 -> return mu) consuming no uniforms.
            double[] rand = new double[10000];
            double[] draws = new double[10000];
            for (int i = 0; i < 10000; i++) {
                draws[i] = rng.chisq(df);
            }
            int nr = 0;
            for (int i = 0; i < 10000; i++) {
                double v = RMath.glog(draws[i]) - lm
                        + (sd == 0 ? 0 : rng.norm() * sd);
                if (v > lo && v < hi) {
                    rand[nr++] = v;
                }
            }
            double[] randDensity = histDensity(rand, nr, binW);
            double small = Double.POSITIVE_INFINITY;
            for (int b = 0; b < nBins; b++) {
                if (obsDensity[b] > 0 && obsDensity[b] < small) {
                    small = obsDensity[b];
                }
                if (randDensity[b] > 0 && randDensity[b] < small) {
                    small = randDensity[b];
                }
            }
            double kl = 0.0;
            for (int b = 0; b < nBins; b++) {
                kl += obsDensity[b] * (RMath.glog(obsDensity[b] + small)
                        - RMath.glog(randDensity[b] + small));
            }
            klDivs[g] = kl;
        }
        if (System.getProperty("deseq2.debug.mckl") != null) {
            StringBuilder sb = new StringBuilder();
            for (double v : klDivs) {
                sb.append(String.format("%.17g%n", v));
            }
            try {
                java.nio.file.Files.write(
                        java.nio.file.Paths.get(System.getProperty("deseq2.debug.mckl")),
                        sb.toString().getBytes());
            } catch (Exception ex) {
                System.err.println("mckl dump failed: " + ex.getMessage());
            }
        }

        // loess(klDivs ~ obsVarGrid, span=.2); predict over the fine grid
        int nFine = 1000;
        double[] fine = new double[nFine];
        for (int i = 0; i < nFine; i++) {
            fine[i] = 8.0 * i / (nFine - 1.0);
        }
        double[] fitted = loess1D(klGrid, klDivs, fine);
        int argmin = 0;
        for (int i = 1; i < nFine; i++) {
            if (fitted[i] < fitted[argmin]) {
                argmin = i;
            }
        }
        return Math.max(fine[argmin], 0.25);
    }

    /** R hist(..., breaks, plot=FALSE)$density = counts / (n * binwidth);
     *  right-closed cells (a, b] with the first cell closed on the left
     *  (include.lowest), matching .bincode(right=TRUE). */
    private static double[] histDensity(double[] values, int n, double binW) {
        double[] density = new double[nBins()];
        if (n == 0) {
            return density;
        }
        // R hist(x, breaks=brks, plot=FALSE): only the first n entries are
        // samples (the caller passes a padded 10000-slot buffer whose unused
        // tail is zeros — counting them divided the density by n/nr)
        for (int i = 0; i < n; i++) {
            double v = values[i];
            int b;
            if (v == -10.0) {
                b = 0;                       // include.lowest
            } else {
                // right-closed: v == break -> previous cell
                b = (int) StrictMath.ceil((v + 10.0) / binW) - 1;
            }
            if (b < 0) {
                b = 0;
            }
            if (b >= nBins()) {
                b = nBins() - 1;
            }
            density[b] += 1.0;
        }
        for (int b = 0; b < nBins(); b++) {
            density[b] /= (n * binW);
        }
        return density;
    }

    private static int nBins() {
        return 40;
    }

    /**
     * 1-D loess with degree 2 and nearest-neighbor span 0.2 (R's defaults):
     * at each node a tricube-weighted quadratic WLS over the floor(span*n)
     * nearest points; prediction at a fine point blends the two bounding
     * nodes' local fits evaluated at that point (linear in relative position).
     */
    private static double[] loess1D(double[] x, double[] y, double[] fine) {
        int n = x.length;
        int q = (int) (0.2 * n);              // nearest-neighbor window size
        if (q < 3) {
            q = 3;
        }
        // node fits: for each node, quadratic WLS over its q nearest points
        double[] nodeFit = new double[n];
        double[] nodeSlope = new double[n];
        double[] d = new double[n];
        Integer[] idx = new Integer[n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                d[j] = StrictMath.abs(x[j] - x[i]);
                idx[j] = j;
            }
            java.util.Arrays.sort(idx, (a, b) -> Double.compare(d[a], d[b]));
            double h = d[idx[q - 1]];
            if (h <= 0) {
                h = 1e-10;
            }
            // weighted quadratic WLS: basis {1, dx, dx^2}
            double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
            double b0 = 0, b1 = 0, b2 = 0;
            for (int k = 0; k < q; k++) {
                int j = idx[k];
                double dx = x[j] - x[i];
                double u = d[j] / h;
                double w = u < 1.0 ? StrictMath.pow(1.0 - u * u * u, 3) : 0.0;
                s0 += w;
                s1 += w * dx;
                s2 += w * dx * dx;
                s3 += w * dx * dx * dx;
                s4 += w * dx * dx * dx * dx;
                b0 += w * y[j];
                b1 += w * dx * y[j];
                b2 += w * dx * dx * y[j];
            }
            // solve the 3x3 normal system (well-conditioned for loess windows)
            double[][] A = {{s0, s1, s2}, {s1, s2, s3}, {s2, s3, s4}};
            double[] rhs = {b0, b1, b2};
            double det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
                    - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
                    + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
            if (Math.abs(det) < 1e-300) {
                nodeFit[i] = y[i];
                nodeSlope[i] = 0.0;
                continue;
            }
            double c0 = (rhs[0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
                    - A[0][1] * (rhs[1] * A[2][2] - A[1][2] * rhs[2])
                    + A[0][2] * (rhs[1] * A[2][1] - A[1][1] * rhs[2])) / det;
            double c1 = (A[0][0] * (rhs[1] * A[2][2] - A[1][2] * rhs[2])
                    - rhs[0] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
                    + A[0][2] * (A[1][0] * rhs[2] - rhs[1] * A[2][0])) / det;
            nodeFit[i] = c0;
            nodeSlope[i] = c1;
        }
        // prediction: blend the two bounding nodes' local quadratics at t
        double[] out = new double[fine.length];
        for (int f = 0; f < fine.length; f++) {
            double t = fine[f];
            if (t <= x[0]) {
                out[f] = evalQuad(x[0], nodeFit[0], nodeSlope[0],
                        secondAt(0, x, y, nodeFit, nodeSlope), t);
                continue;
            }
            if (t >= x[n - 1]) {
                out[f] = evalQuad(x[n - 1], nodeFit[n - 1], nodeSlope[n - 1],
                        secondAt(n - 1, x, y, nodeFit, nodeSlope), t);
                continue;
            }
            int hi2 = 1;
            while (x[hi2] < t) {
                hi2++;
            }
            int loI = hi2 - 1;
            double w = (t - x[loI]) / (x[hi2] - x[loI]);
            double vLo = evalQuad(x[loI], nodeFit[loI], nodeSlope[loI],
                    secondAt(loI, x, y, nodeFit, nodeSlope), t);
            double vHi = evalQuad(x[hi2], nodeFit[hi2], nodeSlope[hi2],
                    secondAt(hi2, x, y, nodeFit, nodeSlope), t);
            out[f] = (1 - w) * vLo + w * vHi;
        }
        return out;
    }

    private static double secondAt(int i, double[] x, double[] y,
                                   double[] fit, double[] slope) {
        // second derivative placeholder: use the finite difference of slopes
        int n = x.length;
        int l = Math.max(i - 1, 0);
        int r = Math.min(i + 1, n - 1);
        if (r == l) {
            return 0.0;
        }
        return (slope[r] - slope[l]) / (x[r] - x[l]);
    }

    private static double evalQuad(double c, double f0, double d0, double d20, double t) {
        double dx = t - c;
        return f0 + d0 * dx + 0.5 * d20 * dx * dx;
    }

    /**
     * Trigamma function (second derivative of log-gamma).
     */
    private static double trigamma(double x) {
        return RSpecial.trigamma(x);
    }

    /**
     * Computes Median Absolute Deviation (MAD).
     */
    private static double computeMAD(List<Double> values) {
        if (values.isEmpty()) {
            return 0.0;
        }

        // Compute median
        List<Double> sorted = new ArrayList<>(values);
        Collections.sort(sorted);
        double median;
        int n = sorted.size();
        if (n % 2 == 0) {
            median = (sorted.get(n/2 - 1) + sorted.get(n/2)) / 2.0;
        } else {
            median = sorted.get(n/2);
        }

        // Compute absolute deviations from median
        List<Double> absDeviations = new ArrayList<>();
        for (double v : values) {
            absDeviations.add(Math.abs(v - median));
        }

        // Return median of absolute deviations scaled by R's mad() default
        // consistency constant 1.4826 (= 1/qnorm(3/4))
        Collections.sort(absDeviations);
        double raw;
        if (absDeviations.size() % 2 == 0) {
            int mid = absDeviations.size() / 2;
            raw = (absDeviations.get(mid - 1) + absDeviations.get(mid)) / 2.0;
        } else {
            raw = absDeviations.get(absDeviations.size() / 2);
        }
        return raw * 1.4826;
    }

    /**
     * Computes MAP dispersion estimates using empirical Bayes shrinkage.
     *
     * For each gene, the MAP estimate shrinks the MLE (dispersionGeneEst, clamped at minmu) towards
     * the fitted value (dispFit) based on the prior variance.
     *
     * @param dds DESeq dataset
     * @param designMatrix design matrix
     * @param muHat gene-est stage mu (R core.R:998, clamped at minmu)
     * @param dispGeneEst gene-wise MLE dispersion estimates
     * @param dispFit fitted dispersion values
     * @param dispPriorVar prior variance on log scale
     * @param minDisp minimum dispersion
     * @return MAP dispersion estimates
     */
    public static double[] estimateDispersionsMAP(DESeqDataSet dds,
                                                   RealMatrix designMatrix,
                                                   double[][] muHat,
                                                   double[] dispGeneEst,
                                                   double[] dispFit,
                                                   double dispPriorVar,
                                                   double minDisp) {
        return estimateDispersionsMAP(dds, designMatrix, muHat, dispGeneEst, dispFit,
                dispPriorVar, minDisp, null, DEFAULT_WEIGHT_THRESHOLD, null, null);
    }

    /** R estimateDispersionsMAP's weightThreshold default (core.R:933). */
    public static final double DEFAULT_WEIGHT_THRESHOLD = 1e-2;

    /**
     * MAP with observation weights: {@code ow == null} is the unweighted fit;
     * with weights the line search and grid refit use the max-normalized row
     * (NOT clamped at 1e-6 — that clamp is only in estimateDispersionsGeneEst)
     * with R's weightThreshold (1e-2).
     */
    public static double[] estimateDispersionsMAP(DESeqDataSet dds,
                                                   RealMatrix designMatrix,
                                                   double[][] muHat,
                                                   double[] dispGeneEst,
                                                   double[] dispFit,
                                                   double dispPriorVar,
                                                   double minDisp,
                                                   ObservationWeights ow,
                                                   double weightThreshold,
                                                   boolean[] excludedRows,
                                                   double[] dispIterOut) {
        int numGenes = dispGeneEst.length;
        double[] dispMAP = new double[numGenes];
        boolean useWeights = ow != null && ow.useWeights;

        // Compute maxDisp to match R's behavior (R code: max(10, ncol(object)))
        double maxDisp = Math.max(10.0, dds.getNumSamples());

        CountMatrix countMatrix = dds.getCounts();

        // R core.R:1026-1085: dispMAP <- exp(dispResMAP$log_alpha), genes that
        // did not converge (iter == maxit) are refit on the adaptive grid with
        // the prior, then dispMAP <- pmin(pmax(dispMAP, minDisp), maxDisp).
        // The fit itself is the bit-exact DESeq2.cpp fitDisp (FitDispCore).
        FitDispCore.Design design = FitDispCore.Design.from(designMatrix);
        // log(minDisp/10): stop if dispersions are going to -infinity (core.R:1017)
        final double minLogAlpha = RMath.glog(minDisp / 10.0);

        for (int i = 0; i < numGenes; i++) {
            int[] geneCounts = countMatrix.getGeneCounts(i);

            // R works on objectNZ = object[!allZero]: genes whose counts are
            // all zero never enter estimateDispersionsMAP and keep NA for
            // dispGeneEst / dispFit / dispMAP (buildDataFrameWithNARows).
            // Fitting them would feed NA dispFit into the line search and the
            // grid refit would clamp to minDisp.
            boolean allZero = true;
            for (int c : geneCounts) {
                if (c != 0) {
                    allZero = false;
                    break;
                }
            }
            if (allZero || (excludedRows != null && excludedRows[i])) {
                dispMAP[i] = org.deseq2.math.RDpq.NA_REAL;
                continue;
            }

            // start fitting at gene estimate unless the points are one order of
            // magnitude below the fitted line, then start at fitted line
            double alphaInit;
            if (dispGeneEst[i] > 0.1 * dispFit[i]) {
                alphaInit = dispGeneEst[i];
            } else {
                alphaInit = dispFit[i];
            }

            // if any missing values, fill in the fitted value to initialize
            if (Double.isNaN(alphaInit)) {
                alphaInit = dispFit[i];
            }

            // run with prior on the gene-est stage mu (R core.R:998)
            double[] muHatGene = muHat[i];
            double logPriorMean = RMath.glog(dispFit[i]);

            // log_alpha_prior_sigmasq is dispPriorVar
            FitDispCore.Weights geneW = useWeights
                    ? FitDispCore.Weights.of(design, ow.row[i], weightThreshold) : null;
            FitDispCore.FitResult fit = FitDispCore.fitDisp(geneCounts, muHatGene, design,
                    RMath.glog(alphaInit), logPriorMean, dispPriorVar,
                    minLogAlpha, 1.0, 1e-6, 100, true, true, geneW);
            double logAlpha = fit.logAlpha;
            if (dispIterOut != null) {
                dispIterOut[i] = fit.iter;
            }

            // when lacking convergence from fitDisp() (C++) we use a function
            // to maximize dispersion parameter along an adaptive grid
            // (refitDisp <- !(dispResMAP$iter < maxit))
            if (!(fit.iter < 100)) {
                logAlpha = FitDispCore.fitDispGrid(geneCounts, muHatGene, design,
                        logPriorMean, dispPriorVar, true, true, geneW);
            }

            // bound the dispersion estimate between minDisp and maxDisp for
            // numeric stability (NaN propagates like R's pmax/pmin)
            double disp = RMath.gexp(logAlpha);
            dispMAP[i] = Math.max(minDisp, Math.min(disp, maxDisp));
        }

        return dispMAP;
    }

    /**
     * Full pipeline: estimate dispFit and dispMAP from dispGeneEst.
     *
     * @param dds DESeq dataset with dispGeneEst already estimated
     * @param designMatrix design matrix
     * @param muHat gene-est stage mu (R core.R:998, clamped at minmu)
     * @param baseMeans base mean expression levels
     * @param dispGeneEst gene-wise dispersion estimates
     * @param fitType "parametric" or "mean"
     * @param minDisp minimum dispersion
     * @return MAP dispersion estimates
     */
    public static MAPResult estimateDispersionsComplete(DESeqDataSet dds,
                                                         RealMatrix designMatrix,
                                                         double[][] muHat,
                                                         double[] baseMeans,
                                                         double[] dispGeneEst,
                                                         String fitType,
                                                         double minDisp) {
        return estimateDispersionsComplete(dds, designMatrix, muHat, baseMeans,
                dispGeneEst, fitType, minDisp, null);
    }

    /** Overload with an explicit dispPriorVar (refitWithoutOutliers passes the
     *  original run's dispPriorVar; null = estimate from this data). */
    public static MAPResult estimateDispersionsComplete(DESeqDataSet dds,
                                                         RealMatrix designMatrix,
                                                         double[][] muHat,
                                                         double[] baseMeans,
                                                         double[] dispGeneEst,
                                                         String fitType,
                                                         double minDisp,
                                                         Double dispPriorVarOverride) {
        return estimateDispersionsComplete(dds, designMatrix, muHat, baseMeans,
                dispGeneEst, fitType, minDisp, dispPriorVarOverride, null);
    }

    /** Overload for the refit stage (refitWithoutOutliers): the dispersion
     *  curve is the ORIGINAL run's function re-evaluated at the refit genes'
     *  (replacement-updated) base means — R does NOT refit the curve on the
     *  subset (dispersionFunction(objectSub) returns the original slot). */
    public static MAPResult estimateDispersionsComplete(DESeqDataSet dds,
                                                         RealMatrix designMatrix,
                                                         double[][] muHat,
                                                         double[] baseMeans,
                                                         double[] dispGeneEst,
                                                         String fitType,
                                                         double minDisp,
                                                         Double dispPriorVarOverride,
                                                         DispersionFit.DispersionFunction curveOverride) {
        return estimateDispersionsComplete(dds, designMatrix, muHat, baseMeans,
                dispGeneEst, fitType, minDisp, dispPriorVarOverride, curveOverride,
                null, DEFAULT_WEIGHT_THRESHOLD, null);
    }

    /** Complete pipeline with observation weights (the MAP stage of DESeq()). */
    public static MAPResult estimateDispersionsComplete(DESeqDataSet dds,
                                                         RealMatrix designMatrix,
                                                         double[][] muHat,
                                                         double[] baseMeans,
                                                         double[] dispGeneEst,
                                                         String fitType,
                                                         double minDisp,
                                                         Double dispPriorVarOverride,
                                                         DispersionFit.DispersionFunction curveOverride,
                                                         ObservationWeights ow,
                                                         double weightThreshold,
                                                         boolean[] excludedRows) {
        // Step 1: Fit dispersion-mean curve
        DispersionFit.DispersionFunction dispFunc;
        double[] dispFit = null;

        if (curveOverride != null) {
            // refit stage: original curve re-evaluated at the refit genes'
            // (replacement-updated) base means; do NOT mutate the shared curve
            dispFunc = curveOverride;
            dispFit = new double[baseMeans.length];
            for (int i = 0; i < baseMeans.length; i++) {
                dispFit[i] = dispFunc.predict(baseMeans[i]);
            }
        } else {
        // R's estimateDispersionsFit stops outright when no gene is above
        // 100*minDisp (core.R:859) — before any curve fitting. Replicate so the
        // degenerate inputs R rejects stay rejected (error-path parity).
        int useForFitCount = 0;
        for (double dg : dispGeneEst) {
            if (!Double.isNaN(dg) && dg > 100 * minDisp) {
                useForFitCount++;
            }
        }
        if (useForFitCount == 0) {
            throw new RuntimeException(
                    "all gene-wise dispersion estimates are within 2 orders of magnitude");
        }

        if (fitType.equals("parametric")) {
            try {
                dispFunc = DispersionFit.fitParametric(baseMeans, dispGeneEst, minDisp);
            } catch (RuntimeException e) {
                // R catches the parametric failure only. A failed local fit
                // propagates instead of silently changing the model to mean.
                System.err.println("Parametric fit failed, using local: " + e.getMessage());
                dispFunc = DispersionFit.fitLocalTrend(baseMeans, dispGeneEst, minDisp);
            }
        } else if (fitType.equals("local")) {
            dispFunc = DispersionFit.fitLocalTrend(baseMeans, dispGeneEst, minDisp);
        } else if (fitType.equals("mean")) {
            dispFunc = DispersionFit.fitMean(dispGeneEst, minDisp);
        } else {
            throw new IllegalArgumentException("Unsupported fitType: " + fitType);
        }
        }

        if (dispFit == null) {
            dispFit = dispFunc.fittedValues;
        }

        // Step 2: Estimate prior variance with trigamma correction
        int numSamples = designMatrix.getRowDimension();
        int numCoef = designMatrix.getColumnDimension();
        double dispPriorVar = dispPriorVarOverride != null
                ? dispPriorVarOverride
                : estimateDispersionPriorVariance(dispGeneEst, dispFit, minDisp,
                        numSamples, numCoef);

        // DEBUG: Print prior variance
        System.err.println("\n=== Dispersion Prior Variance ===");
        System.err.println(String.format("dispPriorVar: %.10f", dispPriorVar));
        System.err.println(String.format("numSamples: %d, numCoef: %d", numSamples, numCoef));

        // Step 3: Compute MAP estimates
        double[] dispIterOut = new double[dispGeneEst.length];
        java.util.Arrays.fill(dispIterOut, Double.NaN);
        double[] dispMAP = estimateDispersionsMAP(dds, designMatrix, muHat, dispGeneEst, dispFit,
                                                  dispPriorVar, minDisp, ow, weightThreshold, excludedRows,
                                                  dispIterOut);

        // Outlier detection (R code: core.R lines 1118-1122)
        // dispOutlier <- log(dispersionGeneEst, clamped at minmu) > log(dispFit) + outlierSD * sqrt(varLogDispEsts)
        // NOTE: R uses varLogDispEsts (from MAD of residuals), NOT dispPriorVar!
        double outlierSD = 2.0;  // Default value from R
        double varLogDispEsts = dispFunc.varLogDispEsts;  // Get from fitted dispersion function
        boolean[] dispOutlier = new boolean[dispGeneEst.length];

        System.err.println(String.format("\nOutlier detection using varLogDispEsts = %.10f (sqrt = %.10f)",
                varLogDispEsts, Math.sqrt(varLogDispEsts)));

        for (int i = 0; i < dispGeneEst.length; i++) {
            if (!Double.isNaN(dispGeneEst[i]) && !Double.isNaN(dispFit[i]) &&
                dispGeneEst[i] > 0 && dispFit[i] > 0) {
                double threshold = RMath.glog(dispFit[i]) + outlierSD * Math.sqrt(varLogDispEsts);
                dispOutlier[i] = RMath.glog(dispGeneEst[i]) > threshold;
            } else {
                dispOutlier[i] = false;
            }
        }

        // Count outliers for debugging
        int outlierCount = 0;
        for (boolean out : dispOutlier) {
            if (out) outlierCount++;
        }
        System.err.println(String.format("Outlier detection: %d genes marked as outliers (%.2f%%)",
                outlierCount, outlierCount * 100.0 / dispGeneEst.length));

        // dispersionFinal <- dispMAP; dispersionFinal[dispOutlier] <- dispGeneEst
        // (core.R:1087-1099): the outliers keep their gene-wise estimate in
        // the FINAL dispersion, while mcols()$dispMAP — the column results
        // tables and plotDispEsts report — stays the shrunken MAP value.
        double[] dispersionFinal = dispMAP.clone();
        for (int i = 0; i < dispOutlier.length; i++) {
            if (dispOutlier[i]) {
                dispersionFinal[i] = dispGeneEst[i];
            }
        }

        // buildDataFrameWithNARows: the allZero rows report NA for dispFit,
        // whatever the curve evaluates to there (the fit itself used every value)
        double[] dispFitReported = dispFit.clone();
        for (int i = 0; i < dispFitReported.length; i++) {
            if (baseMeans[i] == 0 || (excludedRows != null && excludedRows[i])) {
                dispFitReported[i] = org.deseq2.math.RDpq.NA_REAL;
            }
        }

        MAPResult result = new MAPResult();
        result.dispFit = dispFitReported;
        result.dispMAP = dispMAP;
        result.dispersion = dispersionFinal;
        result.dispIter = dispIterOut;
        result.dispPriorVar = dispPriorVar;
        result.dispOutlier = dispOutlier;
        result.dispersionFunction = dispFunc;

        return result;
    }

    /**
     * Result of MAP dispersion estimation.
     */
    public static class MAPResult {
        public double[] dispFit;
        /** shrunken MAP estimates for every gene, outliers included (mcols()$dispMAP) */
        public double[] dispMAP;
        /** dispMAP with the outliers' gene-wise estimates restored (mcols()$dispersion): what the GLMs are fitted with */
        public double[] dispersion;
        /** R mcols()$dispIter (fitDisp iteration count; NaN where excluded) */
        public double[] dispIter;
        public double dispPriorVar;
        public boolean[] dispOutlier;
        public DispersionFit.DispersionFunction dispersionFunction;
    }

}
