package org.deseq2.analysis;

/**
 * Bit-exact port of the part of locfit 1.5-9.x that DESeq2's
 * {@code localDispersionFit} exercises ({@code locfit(logDisps ~ logMeans,
 * weights = means)}: gaussian family, identity link, deg = 2, tricube
 * kernel, nn = 0.7, scale = 1, ordered 1-d data):
 *
 * <pre>
 *  nbhd1 (lf_nbhd.c)        the k nearest points, in locfit's own order:
 *                           from the closest point leftwards (descending
 *                           index), then rightwards (ascending); weights
 *                           W(|x_i - t| / h) with W(u) = (1 - u^3)^3, h = the
 *                           far side of the k-point window
 *  reginit (locfit.c)       cf[0] = sum(w * prwt * y) / sum(w * prwt)
 *  likereg + max_nr (m_max.c)  one Newton step: gradient f1 = sum X (w prwt)
 *                           (y - th), Hessian Z = sum X X' (w prwt); TGAUS with
 *                           the identity link returns NR_BREAK on the first
 *                           evaluation, so coef = cf + delta
 *  jacob_solve (m_jacob.c)  always JAC_EIGD: dg-normalized Jacobi eigen
 *                           decomposition (eig_dec, E_MAXIT = 20) and the
 *                           pseudo-inverse solve (eig_solve, tol = 1e-8 max D)
 *  pcomp.c                  the parametric component: the same local fit at
 *                           xbar with unit kernel weights; vertices store
 *                           coef - pc(x), coef' - pc'(x) (subparcomp)
 * </pre>
 *
 * Every expression keeps the C evaluation order (left to right), since the
 * earlier structural port (DispersionFit) agreed with R only to ~1e-9.
 */
final class LocfitCore {
    private LocfitCore() {
    }

    /** the window returned by nbhd1: first n entries of ind / w are valid */
    static final class Window {
        final int[] ind;
        final double[] w;
        final int n;
        final double h;

        Window(int[] ind, double[] w, int n, double h) {
            this.ind = ind;
            this.w = w;
            this.n = n;
            this.h = h;
        }
    }

    /** WTCUB: u = fabs(u); if (u > 1) 0 else { u = 1 - u^3; u^3 }. */
    static double wtcub(double u) {
        u = Math.abs(u);
        if (u > 1.0) {
            return 0.0;
        }
        u = 1.0 - u * u * u;
        return u * u * u;
    }

    /**
     * nbhd1 for ordered x (scale 1, no xlim): the k-point window around t.
     * h is the far side of the window (fixh = 0), points with zero kernel
     * weight are dropped and stop the scan on their side.
     */
    static Window nbhd1(double[] xd, double t, int k) {
        final int n = xd.length;
        // find closest data point to t
        int z;
        if (t <= xd[0]) {
            z = 0;
        } else if (t >= xd[n - 1]) {
            z = n - 1;
        } else {
            int l = 0;
            int r = n - 1;
            while (r - l > 1) {
                z = (r + l) / 2;
                if (xd[z] > t) {
                    r = z;
                } else {
                    l = z;
                }
            }
            z = (t - xd[l]) > (xd[r] - t) ? r : l;
        }
        double h;
        if (k > 0) {
            int l = z;
            int r = z;
            if (l == 0) {
                r = k - 1;
            }
            if (r == n - 1) {
                l = n - k;
            }
            while (r - l < k - 1) {
                if ((t - xd[l - 1]) < (xd[r + 1] - t)) {
                    l--;
                } else {
                    r++;
                }
                if (l == 0) {
                    r = k - 1;
                }
                if (r == n - 1) {
                    l = n - k;
                }
            }
            h = t - xd[l];
            if (h < xd[r] - t) {
                h = xd[r] - t;
            }
        } else {
            h = 0.0;
        }
        // h /= sc (sc = 1); if (h < fixh) h = fixh (fixh = 0)
        int[] ind = new int[n];
        double[] w = new double[n];
        int m = 0;
        if (xd[z] > t) {
            z--;      // so xd[z] <= t
        }
        // look left
        for (int i = z; i >= 0; i--) {
            double wt = weightSpherical(xd[i] - t, h);
            if (wt > 0.0) {
                ind[m] = i;
                w[m] = wt;
                m++;
            } else {
                break;
            }
        }
        // look right
        for (int i = z + 1; i < n; i++) {
            double wt = weightSpherical(xd[i] - t, h);
            if (wt > 0.0) {
                ind[m] = i;
                w[m] = wt;
                m++;
            } else {
                break;
            }
        }
        return new Window(ind, w, m, h);
    }

    /**
     * nbhd() for data that is not sorted (lfdata.ord == 0): di = |x_i - t| for
     * every point, h = compbandwid = the k-th order statistic of the distances
     * (kordstat; fixh = 0), then the points with positive kernel weight in the
     * order the data came in.
     */
    static Window nbhd(double[] xd, double t, int k) {
        final int n = xd.length;
        double[] di = new double[n];
        double maxDi = 0.0;
        for (int i = 0; i < n; i++) {
            di[i] = Math.abs(xd[i] - t);
            if (di[i] > maxDi) {
                maxDi = di[i];
            }
        }
        double h;
        if (k == 0) {
            h = 0.0;                                   // fixh
        } else if (k < n) {
            h = kordstat(di, k);                      // k-th smallest distance
        } else {
            h = maxDi * org.deseq2.math.RMath.gexp(
                    org.deseq2.math.RMath.glog((double) k / n));
        }
        int[] ind = new int[n];
        double[] w = new double[n];
        int m = 0;
        for (int i = 0; i < n; i++) {
            double wt = weightSpherical(xd[i] - t, h);
            if (wt > 0.0) {
                ind[m] = i;
                w[m] = wt;
                m++;
            }
        }
        return new Window(ind, w, m, h);
    }

    /** kordstat(x, k, n, ind): the k-th smallest of x (1-based k), as locfit's quickselect returns it. */
    private static double kordstat(double[] x, int k) {
        if (k < 1) {
            return 0.0;
        }
        double[] s = x.clone();
        java.util.Arrays.sort(s);
        return s[k - 1];
    }

    /** weightsph with scale = 1 (locfit's default kt="sph"). */
    private static double weightSpherical(double u, double h) {
        double distance = Math.abs(u);
        if (h == 0.0) {
            return distance == 0.0 ? 1.0 : 0.0;
        }
        return wtcub(distance / h);
    }

    /**
     * locfit() at xev given the window: gaussian family, identity link,
     * deg = 2 in one dimension, no censoring, prior weights prwt.
     * Returns des->cf (3 coefficients), or null for LF_NOPT (s0 == 0).
     */
    static double[] localFit(double[] x, double[] y, double[] prwt, int[] ind, double[] w, int n,
                             double xev) {
        // ---- reginit ----
        double s0 = 0.0;
        double s1 = 0.0;
        double sb = 0.0;
        for (int i = 0; i < n; i++) {
            int ii = ind[i];
            // famgaus with LINIT: res[ZDLL] = w * y
            double zdllInit = prwt[ii] * y[ii];
            s1 += w[i] * zdllInit;
            s0 += w[i] * prwt[ii];
            sb += w[i] * prwt[ii] * 0.0;       // * base(lfd,ii), base = 0
        }
        if (s0 == 0.0) {
            return null;
        }
        double[] cf = new double[]{0.0, 0.0, 0.0};
        // tol = 1.0e-6 * s0 (only read on the iterating path)
        cf[0] = (s1 - sb) / s0;

        // ---- likereg(coef = cf) ----
        double[] f1 = new double[3];
        double[][] z = new double[3][3];
        double lk = 0.0;
        for (int i = 0; i < n; i++) {
            int ii = ind[i];
            double dx = x[ii] - xev;
            // fitfun, deg 2, no derivative: {1, dx, (dx * dx) / 2}
            double[] xx = {1.0, dx, dx * dx / 2.0};
            // th = base(0) + innerprod(coef, X, 3)
            double th = 0.0;
            th += cf[0] * xx[0];
            th += cf[1] * xx[1];
            th += cf[2] * xx[2];
            th = 0.0 + th;
            // famgaus, identity link, uncensored
            double zres = y[ii] - th;
            double zlik = -prwt[ii] * zres * zres / 2.0;
            double zdll = prwt[ii] * zres;
            double zddll = prwt[ii];
            double ww = w[i];
            lk += ww * zlik;
            for (int j = 0; j < 3; j++) {
                f1[j] += xx[j] * ww * zdll;
            }
            // addouter(Z, X, X, 3, ww * link[ZDDLL])
            double c = ww * zddll;
            for (int a = 0; a < 3; a++) {
                for (int b = 0; b < 3; b++) {
                    z[a][b] += c * xx[a] * xx[b];
                }
            }
        }
        // TGAUS with the identity link and no &128 flag: NR_BREAK -> max_nr does
        // one step: rank = jacob_solve(J, f1); delta = f1; coef = cf + 1.0 * delta

        // ---- jacob_solve, JAC_EIGD ----
        double[][] q = new double[3][3];
        double[] wk = new double[3];
        double[] dg = new double[3];
        for (int i = 0; i < 3; i++) {
            dg[i] = (z[i][i] <= 0.0) ? 0.0 : 1.0 / Math.sqrt(z[i][i]);
        }
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                z[i][j] *= dg[i] * dg[j];
            }
        }
        eigDec(z, q, 3);
        for (int i = 0; i < 3; i++) {
            f1[i] *= dg[i];
        }
        int rank = eigSolve(z, q, wk, f1, 3);
        for (int i = 0; i < 3; i++) {
            f1[i] *= dg[i];
        }
        double[] delta = f1.clone();
        if (rank == 0) {
            delta[0] = -lk / f1[0];
        }
        double[] coef = new double[3];
        for (int j = 0; j < 3; j++) {
            coef[j] = cf[j] + 1.0 * delta[j];
        }
        return coef;
    }

    /** eig_dec (m_eigen.c): cyclic Jacobi, E_MAXIT = 20 sweeps, in place on X (d x d). */
    static void eigDec(double[][] x, double[][] p, int d) {
        for (int i = 0; i < d; i++) {
            for (int j = 0; j < d; j++) {
                p[i][j] = (i == j) ? 1.0 : 0.0;
            }
        }
        for (int iter = 0; iter < 20; iter++) {
            boolean ms = false;
            for (int i = 0; i < d; i++) {
                for (int j = i + 1; j < d; j++) {
                    double oij = x[i][j];
                    if (oij * oij > 1.0e-15 * Math.abs(x[i][i] * x[j][j])) {
                        double c = (x[j][j] - x[i][i]) / 2.0;
                        double s = -oij;
                        double r = Math.sqrt(c * c + s * s);
                        c /= r;
                        s = Math.sqrt((1.0 - c) / 2.0) * (2.0 * (s > 0.0 ? 1.0 : 0.0) - 1.0);
                        c = Math.sqrt((1.0 + c) / 2.0);
                        for (int kk = 0; kk < d; kk++) {
                            double u = x[i][kk];
                            double v = x[j][kk];
                            x[i][kk] = u * c + v * s;
                            x[j][kk] = v * c - u * s;
                        }
                        for (int kk = 0; kk < d; kk++) {
                            double u = x[kk][i];
                            double v = x[kk][j];
                            x[kk][i] = u * c + v * s;
                            x[kk][j] = v * c - u * s;
                        }
                        x[i][j] = 0.0;
                        x[j][i] = 0.0;
                        for (int kk = 0; kk < d; kk++) {
                            double u = p[kk][i];
                            double v = p[kk][j];
                            p[kk][i] = u * c + v * s;
                            p[kk][j] = v * c - u * s;
                        }
                        ms = true;
                    }
                }
            }
            if (!ms) {
                return;
            }
        }
        // eig_dec not converged: locfit prints a message and goes on
    }

    /** e_tol: E_TOL * max diagonal. */
    private static double eTol(double[][] d, int p) {
        double mx = d[0][0];
        for (int i = 1; i < p; i++) {
            if (d[i][i] > mx) {
                mx = d[i][i];
            }
        }
        return 1.0e-8 * mx;
    }

    /** eig_solve (P = Q): x <- Q (D^+ (P' x)); returns the rank. */
    static int eigSolve(double[][] d, double[][] q, double[] wk, double[] x, int dim) {
        double tol = eTol(d, dim);
        int rank = 0;
        for (int i = 0; i < dim; i++) {
            wk[i] = 0.0;
            for (int j = 0; j < dim; j++) {
                wk[i] += q[j][i] * x[j];
            }
        }
        for (int i = 0; i < dim; i++) {
            if (d[i][i] > tol) {
                wk[i] /= d[i][i];
                rank++;
            }
        }
        for (int i = 0; i < dim; i++) {
            x[i] = 0.0;
            for (int j = 0; j < dim; j++) {
                x[i] += q[i][j] * wk[j];
            }
        }
        return rank;
    }

    /**
     * compparcomp: the parametric component -- the local fit at
     * xbar = sum(x prwt) / sum(prwt) with unit kernel weights on all points.
     * Returns {xbar, pc0, pc1, pc2}.
     */
    static double[] compparcomp(double[] x, double[] y, double[] prwt) {
        int n = x.length;
        double sw = 0.0;
        double xbar = 0.0;
        int[] ind = new int[n];
        double[] w = new double[n];
        for (int i = 0; i < n; i++) {
            double wt = prwt[i];
            sw += wt;
            xbar += x[i] * wt;
            ind[i] = i;
            w[i] = 1.0;
        }
        xbar /= sw;
        double[] coef = localFit(x, y, prwt, ind, w, n, xbar);
        return new double[]{xbar, coef[0], coef[1], coef[2]};
    }

    /** innerprod(pc->coef, fitfun(xev; xbar)) with no derivative: pc(x). */
    static double pcVal(double[] pc, double xbar, double xev) {
        double dx = xev - xbar;
        double[] f = {1.0, dx, dx * dx / 2.0};
        double s = 0.0;
        for (int i = 0; i < 3; i++) {
            s += pc[i] * f[i];
        }
        return s;
    }

    /** innerprod(pc->coef, fitfun(xev; xbar, d/dx)) = pc'(x): f = {0, 1, dx}. */
    static double pcSlope(double[] pc, double xbar, double xev) {
        double dx = xev - xbar;
        double[] f = {0.0, 1.0, dx};
        double s = 0.0;
        for (int i = 0; i < 3; i++) {
            s += pc[i] * f[i];
        }
        return s;
    }
}
