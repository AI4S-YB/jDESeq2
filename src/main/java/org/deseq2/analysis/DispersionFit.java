package org.deseq2.analysis;

import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.fitting.WeightedObservedPoint;
import org.apache.commons.math3.optim.nonlinear.vector.jacobian.LevenbergMarquardtOptimizer;
import org.apache.commons.math3.fitting.SimpleCurveFitter;
import org.apache.commons.math3.fitting.AbstractCurveFitter;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.optim.PointVectorValuePair;
import org.deseq2.math.RMath;
import org.deseq2.math.X87Sum;

import java.util.*;

/**
 * Dispersion fitting functions for DESeq2.
 *
 * Implements parametric and local regression fitting of dispersion-mean relationship.
 */
public class DispersionFit {

    /**
     * Result of dispersion fitting.
     */
    public static class DispersionFunction {
        public String fitType;
        public double[] fittedValues;
        public double[] coefficients;  // For parametric: [asymptDisp, extraPois]
        public double varLogDispEsts;  // Variance of log dispersion estimates (for outlier detection)
        // The fitted locfit tree (local fitType only) for predictions at
        // arbitrary base means (e.g. the VST integration grid).
        Object localTree;

        /**
         * Predicts dispersion for given base means.
         */
        public double predict(double baseMean) {
            if (fitType.equals("parametric")) {
                // Formula: asymptDisp + extraPois / baseMean
                // Handle zero/near-zero baseMean to avoid Infinity
                if (baseMean < 1e-10) {
                    return Double.NaN;
                }
                return coefficients[0] + coefficients[1] / baseMean;
            } else if (fitType.equals("mean")) {
                // Constant dispersion
                return coefficients[0];
            } else if (fitType.equals("local")) {
                if (localTree instanceof LfTree) {
                    return RMath.gexp(((LfTree) localTree).predict(RMath.glog(baseMean)));
                }
                if (coefficients != null && coefficients.length == 1) {
                    return coefficients[0];
                }
                throw new UnsupportedOperationException("Local fit tree missing");
            } else {
                throw new UnsupportedOperationException("Unknown fitType " + fitType);
            }
        }

        public double[] predict(double[] baseMeans) {
            double[] predictions = new double[baseMeans.length];
            for (int i = 0; i < baseMeans.length; i++) {
                predictions[i] = predict(baseMeans[i]);
            }
            return predictions;
        }
    }

    /**
     * Fits the parametric dispersion curve dispersion = asymptDisp +
     * extraPois / baseMean on the genes R uses for the fit
     * (estimateDispersionsFit: useForFit = dispGeneEst &gt; 100 * minDisp).
     *
     * <p>The curve itself is DESeq2:::parametricDispersionFit (core.R:2150):
     * up to 11 rounds of {@code glm(disps[good] ~ I(1/means[good]),
     * family = Gamma(link = "identity"), start = coefs)} over the genes whose
     * residual ratio disps/(a + b/mean) lies in (1e-4, 15), until
     * {@code sum(log(coefs/oldcoefs)^2) < 1e-6} and the glm converged. The glm
     * is the bit-exact port {@link org.deseq2.math.RGlmFit}.
     *
     * @param baseMeans base mean expression levels
     * @param dispersions gene-wise dispersion estimates
     * @param minDisp minimum dispersion threshold
     * @return fitted dispersion function
     * @throws IllegalStateException where R's try() catches an error
     */
    public static DispersionFunction fitParametric(double[] baseMeans, double[] dispersions,
                                                    double minDisp) {
        // useForFit <- mcols(objectNZ)$dispGeneEst > 100*minDisp
        List<Integer> useIdx = new ArrayList<>();
        for (int i = 0; i < dispersions.length; i++) {
            if (!Double.isNaN(dispersions[i]) && dispersions[i] > 100 * minDisp) {
                useIdx.add(i);
            }
        }
        if (useIdx.isEmpty()) {
            throw new IllegalStateException("all gene-wise dispersion estimates are within 2 "
                    + "orders of magnitude from the minimum value, and so the standard curve "
                    + "fitting techniques will not work.");
        }

        double[] means = new double[useIdx.size()];
        double[] disps = new double[useIdx.size()];
        for (int i = 0; i < useIdx.size(); i++) {
            means[i] = baseMeans[useIdx.get(i)];
            disps[i] = dispersions[useIdx.get(i)];
        }

        double[] coefs = parametricDispersionFit(means, disps);

        DispersionFunction dispFunc = new DispersionFunction();
        dispFunc.fitType = "parametric";
        dispFunc.coefficients = coefs;

        // dispFit <- value(baseMean) (dispFun.replace, methods.R:164); the
        // all-zero genes keep NaN where R keeps NA
        dispFunc.fittedValues = new double[baseMeans.length];
        for (int i = 0; i < baseMeans.length; i++) {
            dispFunc.fittedValues[i] = dispFunc.predict(baseMeans[i]);
        }

        // varLogDispEsts <- mad(dispResiduals[aboveMinDisp], na.rm = TRUE)^2
        // with dispResiduals <- log(dispGeneEst) - log(dispFit) and
        // aboveMinDisp <- dispGeneEst >= minDisp*100 (methods.R:180-183)
        List<Double> residuals = new ArrayList<>();
        for (int i = 0; i < baseMeans.length; i++) {
            if (Double.isNaN(dispersions[i]) || !(dispersions[i] >= minDisp * 100)) {
                continue;
            }
            double residual = RMath.glog(dispersions[i]) - RMath.glog(dispFunc.fittedValues[i]);
            if (!Double.isNaN(residual)) {          // na.rm = TRUE
                residuals.add(residual);
            }
        }

        if (!residuals.isEmpty()) {
            double mad = computeMAD(residuals);
            dispFunc.varLogDispEsts = mad * mad;
        }
        return dispFunc;
    }

    /**
     * DESeq2:::parametricDispersionFit(means, disps) (core.R:2150-2173),
     * returning the coefficients c(asymptDisp, extraPois).
     *
     * @throws IllegalStateException with R's error where the fit fails
     */
    public static double[] parametricDispersionFit(double[] means, double[] disps) {
        double[] coefs = {0.1, 1.0};
        int iter = 0;
        while (true) {
            // good <- which((residuals > 1e-4) & (residuals < 15)) with
            // residuals <- disps / (coefs[1] + coefs[2] / means)
            List<Integer> good = new ArrayList<>();
            for (int i = 0; i < means.length; i++) {
                double residual = disps[i] / (coefs[0] + coefs[1] / means[i]);
                if (residual > 1e-4 && residual < 15) {
                    good.add(i);
                }
            }
            int g = good.size();
            if (g == 0) {
                throw new IllegalStateException("0 (non-NA) cases per variable");
            }
            double[] x2 = new double[g];
            double[] y = new double[g];
            for (int k = 0; k < g; k++) {
                int i = good.get(k);
                x2[k] = 1.0 / means[i];
                y[k] = disps[i];
            }

            // glm(disps[good] ~ I(1/means[good]), family = Gamma(link = "identity"), start = coefs)
            org.deseq2.math.RGlmFit.Fit fit = org.deseq2.math.RGlmFit.gammaIdentity(x2, y, coefs);

            double[] oldcoefs = coefs;
            coefs = fit.coefficients;
            // if (!all(coefs > 0)) stop("parametric dispersion fit failed")
            // (NA coefficients make the condition NA: "missing value where TRUE/FALSE needed")
            if (coefs == null) {
                throw new IllegalStateException("missing value where TRUE/FALSE needed");
            }
            if (!(coefs[0] > 0 && coefs[1] > 0)) {
                throw new IllegalStateException(Double.isNaN(coefs[0]) || Double.isNaN(coefs[1])
                        ? "missing value where TRUE/FALSE needed"
                        : "parametric dispersion fit failed");
            }
            // sum(log(coefs / oldcoefs)^2): two terms accumulated in a long double
            double conv = 0.0;
            for (int k = 0; k < 2; k++) {
                double logRatio = RMath.glog(coefs[k] / oldcoefs[k]);
                conv += logRatio * logRatio;
            }
            if (conv < 1e-6 && fit.converged) {
                return coefs;
            }
            iter++;
            if (iter > 10) {
                throw new IllegalStateException("dispersion fit did not converge");
            }
        }
    }

    /**
     * Computes Median Absolute Deviation (MAD).
     * MAD = median(|x - median(x)|) * 1.4826
     * The constant 1.4826 makes MAD a consistent estimator for standard deviation.
     */
    private static double computeMAD(List<Double> values) {
        if (values.isEmpty()) {
            return 0.0;
        }

        // Compute median
        List<Double> sorted = new ArrayList<>(values);
        Collections.sort(sorted);
        double median = getMedian(sorted);

        // Compute absolute deviations from median
        List<Double> absDeviations = new ArrayList<>();
        for (double v : values) {
            absDeviations.add(Math.abs(v - median));
        }

        // Compute median of absolute deviations
        Collections.sort(absDeviations);
        double mad = getMedian(absDeviations);

        // Scale by 1.4826 (makes MAD consistent with SD for normal distribution)
        return mad * 1.4826;
    }

    /**
     * Computes median of a sorted list.
     */
    private static double getMedian(List<Double> sortedValues) {
        int n = sortedValues.size();
        if (n == 0) return 0.0;
        if (n % 2 == 1) {
            return sortedValues.get(n / 2);
        } else {
            return (sortedValues.get(n / 2 - 1) + sortedValues.get(n / 2)) / 2.0;
        }
    }

    /**
     * Fits mean dispersion (simple average).
     *
     * @param dispersions gene-wise dispersion estimates
     * @param minDisp minimum dispersion threshold
     * @return fitted dispersion function
     */
    public static DispersionFunction fitMean(double[] dispersions, double minDisp) {
        // useForMean <- mcols(objectNZ)$dispGeneEst > 10*minDisp
        List<Double> validDisps = new ArrayList<>();
        for (double d : dispersions) {
            if (d > 10 * minDisp) {
                validDisps.add(d);
            }
        }

        if (validDisps.isEmpty()) {
            throw new RuntimeException("No valid dispersions for mean fit");
        }

        // meanDisp <- mean(dispGeneEst[useForMean], na.rm = TRUE, trim = 0.001):
        // mean.default drops floor(n * trim) sorted values from each end and
        // takes R's two-pass long double mean of the rest (X87Sum.rMean)
        Collections.sort(validDisps);
        int n = validDisps.size();
        int trimCount = (int) (n * 0.001);
        double[] kept = new double[n - 2 * trimCount];
        for (int i = trimCount; i < n - trimCount; i++) {
            kept[i - trimCount] = validDisps.get(i);
        }
        double meanDisp = X87Sum.rMean(kept);

        DispersionFunction dispFunc = new DispersionFunction();
        dispFunc.fitType = "mean";
        dispFunc.coefficients = new double[]{meanDisp};
        dispFunc.fittedValues = new double[dispersions.length];
        Arrays.fill(dispFunc.fittedValues, meanDisp);

        // Compute varLogDispEsts for mean fit
        List<Double> residuals = new ArrayList<>();
        for (double d : dispersions) {
            if (d > minDisp * 100 && !Double.isNaN(d) && meanDisp > 0) {
                double residual = RMath.glog(d) - RMath.glog(meanDisp);
                residuals.add(residual);
            }
        }

        if (residuals.isEmpty()) {
            dispFunc.varLogDispEsts = 0.25;
        } else {
            double mad = computeMAD(residuals);
            dispFunc.varLogDispEsts = mad * mad;
        }

        return dispFunc;
    }

    // =====================================================================
    // Local regression fit — exact port of locfit 1.5-9.4's 1-D adaptive-tree
    // algorithm as invoked by DESeq2's localDispersionFit (core.R):
    //   locfit(logDisps ~ logMeans, weights = means)  [defaults: deg=2,
    //   kern=tcub, nn=0.7, ev=tree, scale=1]
    // Sources: locfit/src/{ev_atree.c, ev_interp.c, lf_nbhd.c, lf_fitfun.c,
    // weight.c}; validated against locfit::predict in R at 1e-8 agreement on
    // the differential corpus (verify/work/proto_locfit.R + proto_validate.R).
    // =====================================================================

    private static final double LOCFIT_NN = 0.7;   // nn(sp): nearest-neighbor fraction
    private static final double LOCFIT_CUT = 0.8;  // ev$cut: tree split threshold

    /** Tree vertex: fitted local quadratic (value + derivative) at x. */
    private static class LfVertex {
        double x;
        double h;
        double c0;      // coef[0]: fitted value at the vertex
        double c1;      // coef[1]: first derivative (natural-log basis {1,dx,dx^2/2})
        boolean pseudo; // pseudo-vertex (blended, not fitted)
        int lo = -1;
        int hi = -1;
    }

    /**
     * Local dispersion fit. R guards: if all(disps < minDisp*10) the fit is the
     * constant minDisp; the fit set is disps >= minDisp*10. The fitted curve is
     * exp(tree prediction) on the log scale.
     */
    public static DispersionFunction fitLocal(double[] baseMeans, double[] dispersions,
                                              double minDisp) {
        return fitLocal(baseMeans, dispersions, minDisp, false);
    }

    /** estimateDispersionsFit's outer training mask; predictions retain all genes. */
    public static DispersionFunction fitLocalTrend(double[] baseMeans, double[] dispersions,
                                                   double minDisp) {
        return fitLocal(baseMeans, dispersions, minDisp, true);
    }

    private static DispersionFunction fitLocal(double[] baseMeans, double[] dispersions,
                                               double minDisp, boolean trend) {
        if (baseMeans.length != dispersions.length) {
            throw new IllegalArgumentException("means and dispersions must have equal lengths");
        }
        List<Integer> useIdx = new ArrayList<>();
        for (int i = 0; i < dispersions.length; i++) {
            if (trend ? dispersions[i] > minDisp * 100 : dispersions[i] >= minDisp * 10) {
                useIdx.add(i);
            }
        }
        if (trend && useIdx.isEmpty()) {
            throw new IllegalArgumentException("no gene-wise dispersion estimates above minDisp");
        }

        DispersionFunction dispFunc = new DispersionFunction();
        dispFunc.fitType = "local";

        if (useIdx.isEmpty()) {
            dispFunc.coefficients = new double[]{minDisp};
            dispFunc.fittedValues = new double[dispersions.length];
            Arrays.fill(dispFunc.fittedValues, minDisp);
            dispFunc.varLogDispEsts = 0.25;
            return dispFunc;
        }

        int nFit = useIdx.size();
        double[] x = new double[nFit];
        double[] y = new double[nFit];
        double[] w = new double[nFit];
        for (int i = 0; i < nFit; i++) {
            int idx = useIdx.get(i);
            x[i] = RMath.glog(baseMeans[idx]);
            y[i] = RMath.glog(dispersions[idx]);
            w[i] = baseMeans[idx];
        }
        // startlf detects sorted input but never sorts it. Both the parametric
        // component and the general neighbourhood retain the original order.
        LfTree tree = buildTree(x, y, w, x, y, w);
        dispFunc.localTree = tree;

        dispFunc.fittedValues = new double[dispersions.length];
        for (int g = 0; g < dispersions.length; g++) {
            double m = baseMeans[g];
            if (Double.isNaN(m) || m <= 0) {
                dispFunc.fittedValues[g] = Double.NaN;
                continue;
            }
            double predLog = tree.predict(RMath.glog(m));
            dispFunc.fittedValues[g] = RMath.gexp(predLog);
        }

        // varLogDispEsts: MAD of log residuals over the >=100*minDisp set
        List<Double> residuals = new ArrayList<>();
        for (int i = 0; i < dispersions.length; i++) {
            if (!Double.isNaN(dispersions[i]) && dispersions[i] >= minDisp * 100
                    && !Double.isNaN(dispFunc.fittedValues[i])
                    && dispFunc.fittedValues[i] > 0) {
                residuals.add(RMath.glog(dispersions[i])
                        - RMath.glog(dispFunc.fittedValues[i]));
            }
        }
        if (residuals.isEmpty()) {
            dispFunc.varLogDispEsts = 0.25;
        } else {
            double mad = computeMAD(residuals);
            dispFunc.varLogDispEsts = mad * mad;
        }

        return dispFunc;
    }

    /** The adaptive tree (atree_start/atree_grow/atree_int, 1-D). */
    private static class LfTree {
        double[] x;
        double[] y;
        double[] w;
        /** the same data in the order locfit received it (gene order) */
        double[] xo;
        double[] yo;
        double[] wo;
        /** lfdata.ord: x already non-decreasing in that order -> nbhd1, else the general nbhd */
        boolean ord;
        int k;
        int nvm;        // vertex budget (atree_guessnv); C errors beyond it
        double xMin;
        double xMax;
        List<LfVertex> verts = new ArrayList<>();
        // Parametric component (pcomp.c compparcomp): a GLOBAL quadratic fit
        // at xbar (prior-weighted mean of x) with UNIFORM kernel weights,
        // one EIGD pseudo-inverse Newton step from the weighted mean. The
        // stored vertex coefs have the pc subtracted (subparcomp) and the
        // prediction adds pc(x) back (addparcomp). For full-rank vertices the
        // round trip is a mathematical identity; for rank-deficient windows
        // (few fit genes) it is what produces locfit's actual curve.
        double xbar;
        double pc0;
        double pc1;
        double pc2;
        double[] previousCoef;

        LfTree(double[] x, double[] y, double[] w, double[] xo, double[] yo, double[] wo) {
            this.x = x;
            this.y = y;
            this.w = w;
            this.xo = xo;
            this.yo = yo;
            this.wo = wo;
            this.ord = true;
            for (int i = 1; i < xo.length; i++) {
                if (xo[i] < xo[i - 1]) {
                    this.ord = false;
                    break;
                }
            }
            this.k = (int) (x.length * LOCFIT_NN + 1e-12);
            // atree_guessnv: the C spelling "(...)* *vc" is multiplication
            // by 2^d, not exponentiation. Default d=1 yields 19 vertices.
            double a0 = LOCFIT_NN > 1.0 ? 1.0 : 1.0 / LOCFIT_NN;
            this.nvm = (int) ((5.0 * a0 / LOCFIT_CUT + 1.0) * 2.0);
            this.xMin = x[0];
            this.xMax = x[0];
            for (double v : x) {
                if (v < xMin) xMin = v;
                if (v > xMax) xMax = v;
            }
            computeParametricComponent();
        }

        /** compparcomp: the local fit at xbar (prior-weighted mean of x) with
         *  unit kernel weights; the vertex coefs below have pc(x), pc'(x)
         *  subtracted (subparcomp) and the prediction adds pc(x) back. */
        private void computeParametricComponent() {
            // compparcomp iterates over the data as passed to locfit (gene order)
            double[] pc = LocfitCore.compparcomp(xo, yo, wo);
            xbar = pc[0];
            pc0 = pc[1];
            pc1 = pc[2];
            pc2 = pc[3];
            previousCoef = new double[]{pc0, pc1, pc2};
        }

        double pcVal(double t) {
            return LocfitCore.pcVal(new double[]{pc0, pc1, pc2}, xbar, t);
        }

        double pcSlope(double t) {
            return LocfitCore.pcSlope(new double[]{pc0, pc1, pc2}, xbar, t);
        }

        /** locfit() at t: nbhd1 window + the one-step EIGD Newton fit (LocfitCore),
         *  then subparcomp (coef[0] - pc(t), coef[1] - pc'(t)). Returns null
         *  when the window has no positive weight (LF_NOPT). */
        double[] vertexFit(double t) {
            LocfitCore.Window win = ord ? LocfitCore.nbhd1(x, t, k) : LocfitCore.nbhd(xo, t, k);
            double[] coef = LocfitCore.localFit(xo, yo, wo, win.ind, win.w, win.n, t);
            if (coef == null) {
                // reginit returns LF_NOPT before clearing des->cf; procvraw
                // still stores the previous coefficients after subparcomp.
                coef = previousCoef.clone();
            } else {
                previousCoef = coef.clone();
            }
            double[] pc = {pc0, pc1, pc2};
            coef[0] -= LocfitCore.pcVal(pc, xbar, t);
            coef[1] -= LocfitCore.pcSlope(pc, xbar, t);
            return new double[]{coef[0], coef[1], win.h};
        }

        int addVertex(double t, double h, double c0, double c1, boolean pseudo,
                      int lo, int hi) {
            LfVertex v = new LfVertex();
            v.x = t;
            v.h = h;
            v.c0 = c0;
            v.c1 = c1;
            v.pseudo = pseudo;
            v.lo = lo;
            v.hi = hi;
            verts.add(v);
            return verts.size() - 1;
        }

        int findpt(int i0, int i1) {
            for (int i = 0; i < verts.size(); i++) {
                LfVertex v = verts.get(i);
                if ((v.lo == i0 && v.hi == i1) || (v.lo == i1 && v.hi == i0)) {
                    return i;
                }
            }
            return -1;
        }

        int newsplit(int i0, int i1, boolean pv) {
            int ex = findpt(i0, i1);
            if (ex >= 0) {
                return ex;
            }
            if (verts.size() >= nvm) {
                // Match newsplit's hard vertex limit; R does not turn this
                // local-fit error into a successful mean fit.
                throw new RuntimeException("newsplit: out of vertex space");
            }
            if (i0 > i1) {
                int t0 = i0;
                i0 = i1;
                i1 = t0;
            }
            double mid = (verts.get(i0).x + verts.get(i1).x) / 2.0;
            if (pv) {
                double mh = (verts.get(i0).h + verts.get(i1).h) / 2.0;
                return addVertex(mid, mh, 0.0, 0.0, true, i0, i1);
            }
            double[] c = vertexFit(mid);
            return addVertex(mid, c[2], c[0], c[1], false, i0, i1);
        }

        /** atree_split: -1 = leaf, else the split dimension (always 0 in 1-D). */
        int splitDim(int i0, int i1, double ll, double ur) {
            double h0 = verts.get(i0).h;
            double h1 = verts.get(i1).h;
            double hmin = 0.0;
            if (h0 > 0 && (hmin == 0 || h0 < hmin)) {
                hmin = h0;
            }
            if (h1 > 0 && (hmin == 0 || h1 < hmin)) {
                hmin = h1;
            }
            double le = ur - ll;
            double score = (hmin == 0)
                ? 2.0 * (ur - ll) / (xMax - xMin)
                : le / hmin;
            return (LOCFIT_CUT < score) ? 0 : -1;
        }

        void grow(int i0, int i1, double ll, double ur, int depth) {
            if (depth > 5000 || splitDim(i0, i1, ll, ur) == -1) {
                return;
            }
            double le = ur - ll;
            boolean pv = le < LOCFIT_CUT * StrictMath.min(verts.get(i0).h, verts.get(i1).h);
            int nv = newsplit(i0, i1, pv);
            if (nv < 0) {
                return;
            }
            grow(i0, nv, ll, (ll + ur) / 2.0, depth + 1);
            grow(nv, i1, (ll + ur) / 2.0, ur, depth + 1);
        }

        LfTree build() {
            double[] c1 = vertexFit(xMin);
            double[] c2 = vertexFit(xMax);
            // atree_start always stores both endpoints, even when they coincide.
            int n1 = addVertex(xMin, c1[2], c1[0], c1[1], false, -1, -1);
            int n2 = addVertex(xMax, c2[2], c2[0], c2[1], false, -1, -1);
            grow(n1, n2, xMin, xMax, 0);
            if (Boolean.getBoolean("locfit.debug")) {
                System.err.println("LOCTREE n=" + verts.size());
                for (LfVertex v : verts) {
                    System.err.printf("  V x=%.17g h=%.17g c0=%.17g c1=%.17g pseudo=%b%n",
                            v.x, v.h, v.c0, v.c1, v.pseudo);
                }
            }
            return this;
        }

        /** atree_int: descend the tree, then Hermite interpolation in the leaf. */
        double predict(double t) {
            int guard = 0;
            int i0 = 0;
            int i1 = 1;
            LfVertex a = verts.get(i0);
            LfVertex b = verts.get(i1);
            double f0 = a.c0, f1 = b.c0, d0 = a.c1, d1 = b.c1;
            int vi0 = i0, vi1 = i1;
            while (true) {
                if (++guard > 100000) {
                    System.err.printf("LOCFIT HANG predict t=%.17g vi0=%d vi1=%d vx=%.17g..%.17g%n",
                            t, vi0, vi1, verts.get(vi0).x, verts.get(vi1).x);
                    break;
                }
                double ll = verts.get(vi0).x;
                double ur = verts.get(vi1).x;
                if (splitDim(vi0, vi1, ll, ur) == -1) {
                    break;
                }
                double h = ur - ll;
                int nv = findpt(vi0, vi1);
                if (nv < 0) {
                    break;
                }
                boolean goLeft = (2.0 * (t - ll)) < h;
                if (goLeft) {
                    // far vertex = vi1 replaced by nv
                    if (verts.get(nv).pseudo) {
                        double vl0 = f0, vl1 = d0, vr0 = f1, vr1 = d1;
                        f1 = (vl0 + vr0) / 2.0 + h * (vl1 - vr1) / 8.0;
                        d1 = 1.5 * (vr0 - vl0) / h - (vl1 + vr1) / 4.0;
                    } else {
                        f1 = verts.get(nv).c0;
                        d1 = verts.get(nv).c1;
                    }
                    vi1 = nv;
                } else {
                    if (verts.get(nv).pseudo) {
                        double vl0 = f0, vl1 = d0, vr0 = f1, vr1 = d1;
                        f0 = (vl0 + vr0) / 2.0 + h * (vl1 - vr1) / 8.0;
                        d0 = 1.5 * (vr0 - vl0) / h - (vl1 + vr1) / 4.0;
                    } else {
                        f0 = verts.get(nv).c0;
                        d0 = verts.get(nv).c1;
                    }
                    vi0 = nv;
                }
            }
            double ll = verts.get(vi0).x;
            double ur = verts.get(vi1).x;
            double length = ur - ll;
            double p0, p1, p2, p3;
            if (length == 0.0) {
                p0 = 1.0; p1 = p2 = p3 = 0.0;
            } else {
                double h = (t - ll) / length;
                if (h < 0.0) {
                    p0 = 1.0; p1 = 0.0; p2 = h; p3 = 0.0;
                } else if (h > 1.0) {
                    p0 = 0.0; p1 = 1.0; p2 = 0.0; p3 = h - 1.0;
                } else {
                    p1 = h * h * (3.0 - 2.0 * h);
                    p0 = 1.0 - p1;
                    p2 = h * (1.0 - h) * (1.0 - h);
                    p3 = h * h * (h - 1.0);
                }
            }
            // rectcell_interp scales each derivative weight separately, then
            // adds four terms left-to-right; addparcomp runs afterwards.
            p2 *= length;
            p3 *= length;
            return p0 * f0 + p1 * f1 + p2 * d0 + p3 * d1 + pcVal(t);
        }
    }

    private static boolean nearlyFlat(double[] x) {
        for (double v : x) {
            if (v != x[0]) {
                return false;
            }
        }
        return true;
    }

    private static LfTree buildTree(double[] x, double[] y, double[] w,
                                     double[] xo, double[] yo, double[] wo) {
        return new LfTree(x, y, w, xo, yo, wo).build();
    }

    /**
     * Strict-layer oracle hook (verify/oracle/locfit_bits_oracle.R): the
     * fitted tree as R stores it in fit$eva -- row 0 is {xbar, pc0, pc1, pc2}
     * (fit$eva$pc and its evaluation point), the other rows are the vertices
     * {x, h, coef0, coef1, pseudo} (fit$eva$xev / fit$eva$coef).
     */
    static double[][] locfitTree(double[] baseMeans, double[] dispersions, double minDisp) {
        return locfitTree(fitLocal(baseMeans, dispersions, minDisp));
    }

    static double localLogPrediction(DispersionFunction f, double baseMean) {
        if (f.localTree instanceof LfTree) {
            return ((LfTree) f.localTree).predict(RMath.glog(baseMean));
        }
        return RMath.glog(f.predict(baseMean));
    }

    static double[][] locfitTree(DispersionFunction f) {
        LfTree t = (LfTree) f.localTree;
        if (t == null) {
            return new double[0][];
        }
        double[][] out = new double[t.verts.size() + 1][];
        out[0] = new double[]{t.xbar, t.pc0, t.pc1, t.pc2};
        for (int i = 0; i < t.verts.size(); i++) {
            LfVertex v = t.verts.get(i);
            out[i + 1] = new double[]{v.x, v.h, v.c0, v.c1, v.pseudo ? 1.0 : 0.0,
                    i < 2 ? 0.0 : v.lo, i < 2 ? 0.0 : v.hi, 2.0};
        }
        return out;
    }
}
