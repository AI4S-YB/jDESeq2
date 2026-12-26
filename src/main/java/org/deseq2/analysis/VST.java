package org.deseq2.analysis;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.data.ColData;
import org.deseq2.data.CountMatrix;
import org.deseq2.data.DESeqDataSet;
import org.deseq2.math.GlibcHyperbolic;
import org.deseq2.math.GlibcLog2;
import org.deseq2.math.RMath;
import org.deseq2.math.X87Sum;

/**
 * varianceStabilizingTransformation / getVarianceStabilizedData
 * (DESeq2 vst.R 149-199, blind=FALSE flow using the fitted dispersion
 * function). Three paths by the dispersion function's fitType:
 *
 * - parametric: vst(q) = log2((1 + b + 2a q + 2 sqrt(a q (1 + b + a q))) / (4a))
 * - mean:       vst(q) = (2 asinh(sqrt(alpha q)) - log(alpha) - log(4)) / log(2)
 * - local:      numerical integration of 1/sqrt(alpha(q) q^2 + xim q) on an
 *               asinh grid (trapezoid), smoothed by R's fmm cubic spline
 *               (splinefun default), anchored to log2 scale at the 95%/99.9%
 *               quantiles of the row means.
 */
public final class VST {

    private VST() {
    }

    /** getVarianceStabilizedData for one gene's normalized counts
     *  (parametric/mean closed forms; the local path requires the full
     *  matrix — use transformMatrix). */
    public static double[] transform(DispersionFit.DispersionFunction df,
                                     double[] normCounts, double[] sizeFactors) {
        if ("parametric".equals(df.fitType)) {
            double a = df.coefficients[0];
            double b = df.coefficients[1];
            double[] out = new double[normCounts.length];
            for (int i = 0; i < normCounts.length; i++) {
                double q = normCounts[i];
                out[i] = RMath.glog((1.0 + b + 2.0 * a * q
                        + 2.0 * StrictMath.sqrt(a * q * (1.0 + b + a * q)))
                        / (4.0 * a)) / RMath.glog(2.0);
            }
            return out;
        }
        if ("mean".equals(df.fitType)) {
            double alpha = df.coefficients[0];
            double[] out = new double[normCounts.length];
            for (int i = 0; i < normCounts.length; i++) {
                double q = normCounts[i];
                out[i] = (2.0 * asinh(StrictMath.sqrt(alpha * q))
                        - RMath.glog(alpha) - RMath.glog(4.0))
                        / RMath.glog(2.0);
            }
            return out;
        }
        // local: requires the full matrix (anchoring quantiles) — use
        // transformMatrix
        throw new IllegalStateException(
                "local-fitType VST requires transformMatrix (needs row means)");
    }

    /**
     * Full-matrix local path (needs the row means for the anchoring
     * quantiles): returns transposed matrix vst[genes][samples] and expects
     * normCounts[genes][samples].
     */
    public static double[][] transformMatrix(DispersionFit.DispersionFunction df,
                                             double[][] normCounts,
                                             double[] sizeFactors) {
        int g = normCounts.length;
        int m = sizeFactors.length;
        if (!"local".equals(df.fitType)) {
            double[][] out = new double[g][];
            for (int i = 0; i < g; i++) {
                out[i] = transform(df, normCounts[i], sizeFactors);
            }
            return out;
        }
        // row means for anchoring
        double[] rowMeans = new double[g];
        double maxCounts = 0.0;
        for (int i = 0; i < g; i++) {
            for (int s2 = 0; s2 < m; s2++) {
                if (normCounts[i][s2] > maxCounts) {
                    maxCounts = normCounts[i][s2];
                }
            }
            rowMeans[i] = X87Sum.rRowMean(normCounts[i]);
        }
        double[] inverse = new double[m];
        for (int j = 0; j < m; j++) inverse[j] = 1.0 / sizeFactors[j];
        double xim = X87Sum.rMean(inverse);
        int nGrid = 1000;
        double asinhMax = asinh(maxCounts);
        double[] grid = FitDispCore.rSeqLengthOut(0, asinhMax, nGrid);
        double[] xg = new double[nGrid - 1];
        for (int i = 0; i < nGrid - 1; i++) {
            xg[i] = GlibcHyperbolic.sinh(grid[i + 1]);
        }
        int ng = xg.length;
        double[] integrand = new double[ng];
        for (int i = 0; i < ng; i++) {
            integrand[i] = 1.0 / StrictMath.sqrt(df.predict(xg[i]) * (xg[i] * xg[i]) + xim * xg[i]);
        }
        double[] splX = new double[ng - 1];
        double[] splY = new double[ng - 1];
        X87Sum acc = new X87Sum();
        for (int i = 1; i < ng; i++) {
            acc.add((xg[i] - xg[i - 1]) * (integrand[i] + integrand[i - 1]) / 2.0);
            splX[i - 1] = asinh((xg[i] + xg[i - 1]) / 2.0);
            splY[i - 1] = acc.toDouble();
        }
        double[] splCoef = fmmSpline(splX, splY);
        double h1 = quantile7(rowMeans, 0.95);
        double h2 = quantile7(rowMeans, 0.999);
        double s1 = fmmEval(splX, splY, splCoef, asinh(h1));
        double s2 = fmmEval(splX, splY, splCoef, asinh(h2));
        double eta = (log2(h2) - log2(h1)) / (s2 - s1);
        double xi = log2(h1) - eta * s1;
        double[][] out = new double[g][m];
        for (int i = 0; i < g; i++) {
            for (int s = 0; s < m; s++) {
                out[i][s] = eta * fmmEval(splX, splY, splCoef,
                        asinh(normCounts[i][s])) + xi;
            }
        }
        return out;
    }

    private static double asinh(double x) {
        return GlibcHyperbolic.asinh(x);
    }

    private static double log2(double v) {
        return GlibcLog2.log2(v);
    }

    /** R's default quantile (type 7), exactly as stats:::quantile.default
     *  computes it: index = 1 + (n-1)*p; lo = floor(index); hi = ceiling(index);
     *  qs = xs[lo]; h = index - lo; qs = qs + h * (xs[hi] - qs)
     *  (an INCREMENTAL interpolation, not the algebraically equivalent
     *  weighted sum, which rounds differently). */
    static double quantile7(double[] v, double p) {
        double[] s = v.clone();
        Arrays.sort(s);
        double index = 1.0 + (s.length - 1) * p; // 1-based position
        int lo1 = (int) StrictMath.floor(index); // 1-based lower
        int hi1 = (int) StrictMath.ceil(index);  // 1-based upper
        if (lo1 < 1) {
            lo1 = 1;
        }
        if (hi1 > s.length) {
            hi1 = s.length;
        }
        double qs = s[lo1 - 1];
        double h = index - StrictMath.floor(index);
        return qs + h * (s[hi1 - 1] - qs);
    }

    /** R splinefun(method="fmm") coefficients (splines.c fmm_spline). */
    static double[] fmmSpline(double[] x, double[] y) {
        int n = x.length;
        double[] b = new double[n];
        double[] c = new double[n];
        double[] d = new double[n];
        // 1-based style via shifted indices; arrays 0-based below
        if (n < 2) {
            return new double[0];
        }
        if (n < 3) {
            double t = (y[1] - y[0]);
            b[0] = t / (x[1] - x[0]);
            b[1] = b[0];
            return new double[]{b[0], b[1], 0.0, 0.0, 0.0, 0.0};
        }
        int nm1 = n - 1;
        double[] dd = new double[n + 1];
        double[] bb = new double[n + 1];
        double[] cc = new double[n + 1];
        double[] m1x = new double[n + 1];
        double[] m1y = new double[n + 1];
        for (int i = 1; i <= n; i++) {
            m1x[i] = x[i - 1];
            m1y[i] = y[i - 1];
        }
        dd[1] = m1x[2] - m1x[1];
        cc[2] = (m1y[2] - m1y[1]) / dd[1];
        for (int i = 2; i < n; i++) {
            dd[i] = m1x[i + 1] - m1x[i];
            bb[i] = 2.0 * (dd[i - 1] + dd[i]);
            cc[i + 1] = (m1y[i + 1] - m1y[i]) / dd[i];
            cc[i] = cc[i + 1] - cc[i];
        }
        bb[1] = -dd[1];
        bb[n] = -dd[nm1];
        cc[1] = 0.0;
        cc[n] = 0.0;
        if (n > 3) {
            cc[1] = cc[3] / (m1x[4] - m1x[2]) - cc[2] / (m1x[3] - m1x[1]);
            cc[n] = cc[nm1] / (m1x[n] - m1x[n - 2]) - cc[n - 2] / (m1x[nm1] - m1x[n - 3]);
            cc[1] = cc[1] * dd[1] * dd[1] / (m1x[4] - m1x[1]);
            cc[n] = -cc[n] * dd[nm1] * dd[nm1] / (m1x[n] - m1x[n - 3]);
        }
        for (int i = 2; i <= n; i++) {
            double t = dd[i - 1] / bb[i - 1];
            bb[i] = bb[i] - t * dd[i - 1];
            cc[i] = cc[i] - t * cc[i - 1];
        }
        cc[n] = cc[n] / bb[n];
        for (int i = nm1; i >= 1; i--) {
            cc[i] = (cc[i] - dd[i] * cc[i + 1]) / bb[i];
        }
        bb[n] = (m1y[n] - m1y[n - 1]) / dd[n - 1] + dd[n - 1] * (cc[n - 1] + 2.0 * cc[n]);
        double[] bOut = new double[n];
        double[] cOut = new double[n];
        double[] dOut = new double[n];
        for (int i = 1; i <= nm1; i++) {
            bOut[i - 1] = (m1y[i + 1] - m1y[i]) / dd[i] - dd[i] * (cc[i + 1] + 2.0 * cc[i]);
            dOut[i - 1] = (cc[i + 1] - cc[i]) / dd[i];
            cOut[i - 1] = 3.0 * cc[i];
        }
        bOut[n - 1] = bb[n];
        cOut[n - 1] = 3.0 * cc[n];
        dOut[n - 1] = dOut[nm1 - 1];
        // pack [b..., c..., d...] for the evaluator
        double[] packed = new double[3 * n];
        for (int i = 0; i < n; i++) {
            packed[i] = bOut[i];
            packed[n + i] = cOut[i];
            packed[2 * n + i] = dOut[i];
        }
        return packed;
    }

    /** spline_eval for non-periodic methods. packed = [b | c | d]. */
    static double fmmEval(double[] x, double[] y, double[] packed, double u) {
        int n = x.length;
        int i = 0;
        int n1 = n - 1;
        if (u < x[i] || (i < n1 && x[i + 1] < u)) {
            i = 0;
            int j = n;
            do {
                int k = (i + j) / 2;
                if (u < x[k]) {
                    j = k;
                } else {
                    i = k;
                }
            } while (j > i + 1);
        }
        double dx = u - x[i];
        return y[i] + dx * (packed[i] + dx * (packed[n + i] + dx * packed[2 * n + i]));
    }

    // =====================================================================
    // Fast vst (DESeq2 vst.R 228-275): the dispersion trend is re-estimated
    // on a deterministic subset of nsub genes and applied to the full matrix.
    // =====================================================================

    /** Result of the fast vst: the transformed matrix plus the pieces R
     *  exposes through the stored dispersion function and the selection. */
    public static final class VstResult {
        /** assay(vsd): genes x samples transformed values. */
        public double[][] vsd;
        /** the dispersion function fitted on the subset (what R stores via
         *  dispersionFunction(object) &lt;- dispersionFunction(object.sub)). */
        public DispersionFit.DispersionFunction dispersionFunction;
        /** 0-based gene indices of the selected subset (R: idx - 1). */
        public int[] selectedGenes0;
        /** R's o = order(baseMean[baseMean &gt; 5]), 1-based. */
        public double[] orderOneBased;
        /** seq(from=1, to=length(o), length=nsub) values. */
        public double[] seqOut;
        /** round(seqOut) (R 4.1.2 nearbyint, ties to even). */
        public double[] idxOut;
        /** idx = o[round(seq(...))] — the 1-based selected positions in the
         *  eligible subset (R's idx variable). */
        public double[] idxSelectedOneBased;
        /** baseMean of the eligible genes (baseMean &gt; 5), subset order. */
        public double[] eligibleBaseMean;
        /** gene-est dispersions of the subset (diagnostic). */
        public double[] subsetDispGeneEst;
    }

    /** Error R raises when nrow(object) &lt; nsub. */
    public static final String ERR_ROWS =
            "less than 'nsub' rows,\n  it is recommended to use "
            + "varianceStabilizingTransformation directly";
    /** Error R raises when fewer than nsub rows have mean normalized count > 5. */
    public static final String ERR_ELIGIBLE =
            "less than 'nsub' rows with mean normalized count > 5, \n  it is "
            + "recommended to use varianceStabilizingTransformation directly";

    /**
     * R vst(object, blind=blind, nsub=nsub, fitType=fitType) for a DESeqDataSet
     * that already has size factors (R estimates them when absent; the caller
     * supplies them so this step stays outside the verification scope).
     *
     * @param counts  raw counts, genes x samples
     * @param sizeFactors the size factors of the full object
     * @param blind R's blind: TRUE forces a ~1 design for the subset estimation
     * @param nsub number of genes to subset to
     * @param fitType "parametric", "local" or "mean"
     * @param designOrNull the model matrix of the full object (samples x coefs);
     *                     null means ~1 (the blind=TRUE case). Must describe a
     *                     one-way layout (one unique row pattern per
     *                     coefficient) like R's designs here.
     */
    public static VstResult vst(int[][] counts, double[] sizeFactors, boolean blind,
                                int nsub, String fitType, double[][] designOrNull) {
        int g = counts.length;
        int m = sizeFactors.length;
        if (g < nsub) {
            throw new IllegalStateException(ERR_ROWS);
        }

        // normalized counts + baseMean (rowMeans is R's long double mean)
        double[][] norm = new double[g][m];
        double[] baseMean = new double[g];
        for (int i = 0; i < g; i++) {
            for (int j = 0; j < m; j++) {
                norm[i][j] = counts[i][j] / sizeFactors[j];
            }
            baseMean[i] = X87Sum.rRowMean(norm[i]);
        }

        // eligible genes (baseMean > 5, 1-based positions)
        List<Integer> eligibleList = new ArrayList<>();
        for (int i = 0; i < g; i++) {
            if (baseMean[i] > 5.0) {
                eligibleList.add(i);
            }
        }
        int nElig = eligibleList.size();
        if (nElig < nsub) {
            throw new IllegalStateException(ERR_ELIGIBLE);
        }
        double[] eligibleBaseMean = new double[nElig];
        for (int k = 0; k < nElig; k++) {
            eligibleBaseMean[k] = baseMean[eligibleList.get(k)];
        }

        // o <- order(baseMean): orderVector1's total order is (value asc,
        // original index asc), so a plain sort on that key reproduces
        // sort2_with_index bit for bit (including ties).
        Integer[] o = new Integer[nElig];
        for (int k = 0; k < nElig; k++) {
            o[k] = k;
        }
        final double[] bm = eligibleBaseMean;
        Arrays.sort(o, (a, b2) -> {
            int c = Double.compare(bm[a], bm[b2]);
            return c != 0 ? c : Integer.compare(a, b2);
        });
        double[] orderOneBased = new double[nElig];
        for (int k = 0; k < nElig; k++) {
            orderOneBased[k] = o[k] + 1.0;
        }

        // idx <- o[round(seq(from=1, to=length(o), length=nsub))]
        double[] seqOut = FitDispCore.rSeqLengthOut(1.0, (double) nElig, nsub);
        double[] idxOut = new double[nsub];
        double[] idxSelectedOneBased = new double[nsub];
        int[] selectedGenes0 = new int[nsub];
        for (int k = 0; k < nsub; k++) {
            idxOut[k] = Math.rint(seqOut[k]);
            // o[k] indexes eligibleBaseMean; the gene index is eligibleList[o[k]]
            selectedGenes0[k] = eligibleList.get(o[(int) idxOut[k] - 1]);
            idxSelectedOneBased[k] = o[(int) idxOut[k] - 1] + 1.0;
        }

        // object.sub <- object.sub[idx,]: the subset keeps the design and the
        // size factors; every selected gene has baseMean > 5 (non-all-zero).
        List<String> geneNames = new ArrayList<>();
        for (int k = 0; k < nsub; k++) {
            geneNames.add("gene" + (selectedGenes0[k] + 1));
        }
        List<String> sampleNames = new ArrayList<>();
        for (int j = 0; j < m; j++) {
            sampleNames.add("sample" + (j + 1));
        }
        int[][] subCounts = new int[nsub][];
        double[][] subNorm = new double[nsub][];
        double[] subBaseMean = new double[nsub];
        double[] subBaseVar = new double[nsub];
        for (int k = 0; k < nsub; k++) {
            int gi = selectedGenes0[k];
            subCounts[k] = counts[gi];
            subNorm[k] = norm[gi];
            subBaseMean[k] = X87Sum.rRowMean(subNorm[k]);
            subBaseVar[k] = X87Sum.rRowVars(subNorm[k]);
        }

        DESeqDataSet subDds = new DESeqDataSet(
                new CountMatrix(subCounts, geneNames, sampleNames),
                new ColData(sampleNames), "~1");
        RealMatrix design = designOrNull == null
                ? DesignMatrix.createInterceptOnlyDesignMatrix(m)
                : MatrixUtils.createRealMatrix(designOrNull);
        subDds.setSizeFactors(sizeFactors.clone());
        subDds.setDesignMatrix(design);
        subDds.setBaseMeans(subBaseMean);
        subDds.setBaseVars(subBaseVar);

        // estimateDispersionsGeneEst(object.sub, quiet=TRUE)
        DispersionEstimator.estimateDispersionsGeneEstWithGLM(subDds,
                new NegativeBinomialGLM.GLMResult[nsub]);
        double[] subDispGeneEst = subDds.getDispersionGeneEst();

        // estimateDispersionsFit(object.sub, fitType=fitType, quiet=TRUE)
        DispersionFit.DispersionFunction dispFunc;
        if ("parametric".equals(fitType)) {
            try {
                dispFunc = DispersionFit.fitParametric(subBaseMean, subDispGeneEst, 1e-8);
            } catch (RuntimeException ex) {
                // R wraps parametricDispersionFit in try(...) and falls back to
                // the local fit with fitType <- "local" (message suppressed).
                dispFunc = DispersionFit.fitLocalTrend(subBaseMean, subDispGeneEst, 1e-8);
            }
        } else if ("local".equals(fitType)) {
            dispFunc = DispersionFit.fitLocalTrend(subBaseMean, subDispGeneEst, 1e-8);
        } else if ("mean".equals(fitType)) {
            dispFunc = DispersionFit.fitMean(subDispGeneEst, 1e-8);
        } else {
            throw new IllegalArgumentException("unknown fitType");
        }

        // varianceStabilizingTransformation(object, blind=FALSE) on the full
        // object: dispersionFunction now present, so straight to
        // getVarianceStabilizedData (all genes, counts / size factors).
        VstResult res = new VstResult();
        res.dispersionFunction = dispFunc;
        res.selectedGenes0 = selectedGenes0;
        res.orderOneBased = orderOneBased;
        res.seqOut = seqOut;
        res.idxOut = idxOut;
        res.idxSelectedOneBased = idxSelectedOneBased;
        res.eligibleBaseMean = eligibleBaseMean;
        res.subsetDispGeneEst = subDispGeneEst;
        res.vsd = transformMatrix(dispFunc, norm, sizeFactors);
        return res;
    }
}
