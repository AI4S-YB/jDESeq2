package org.deseq2.analysis;

import org.apache.commons.math3.linear.*;
import org.deseq2.math.NegativeBinomial;
import org.deseq2.math.MatrixUtils;
import org.deseq2.math.RMath;

/**
 * Negative Binomial GLM fitting using IRLS (Iteratively Reweighted Least Squares).
 * Corresponds to fitBeta function in DESeq2 C++ code.
 */
public class NegativeBinomialGLM {

    // Default parameters
    // betaTol: R's fitNbinomGLMs default (fitNbinomGLMs.R:40), used by
    // nbinomWaldTest/nbinomLRT (core.R:1319/1772) — was wrongly 1e-6 before.
    private static final double DEFAULT_TOL = 1e-8;
    private static final int DEFAULT_MAXIT = 100;
    private static final double MIN_MU = 0.5;
    private static final double LARGE_BETA = 30.0;
    /** R nmath.h M_LN_SQRT_2PI = log(sqrt(2*pi)), correctly rounded. */
    private static final double M_LN_SQRT_2PI =
            Double.parseDouble("0.91893853320467274178032973640561767786");

    /** Opt-out convention: -D<name>=0 disables, absent (or any other value)
     *  enables. The R-faithful paths are the DEFAULTS since the 2026-10-24
     *  flip; "0" restores the pre-flip legacy behavior. */
    private static boolean flagOn(String name) {
        String v = System.getProperty(name);
        return v == null || !"0".equals(v.trim());
    }

    /** Bit-exact augmented-QR WLS solve (DESeq2.cpp fitBeta, useQR=TRUE) —
     *  the default; -Ddeseq2.qrsolve=0 restores the EJML normal equations. */
    private static final boolean QRSOLVE = flagOn("deseq2.qrsolve");
    private static final java.util.concurrent.atomic.AtomicLong FBIDX =
            new java.util.concurrent.atomic.AtomicLong();
    // R fitBeta always uses useQR=TRUE — the QR-OLS beta init is the default
    static final boolean RQR_INIT = flagOn("deseq2.glibcexp");

    /**
     * fitBeta's QR path (DESeq2.cpp 331-349): form the augmented matrix
     * A = [X .* sqrt(w) ; diag(sqrt(lambda))] ((m+p) x p) and b = [z*sqrt(w); 0],
     * factor A = QR via Householder (LAPACK DGEQR2 semantics, LinpackRef),
     * build the EXPLICIT economy Q (LAPACK DORG2R — R's armadillo qr_econ
     * materializes Q via orgqr rather than applying reflectors to the rhs),
     * gamma = Q^T b as a reference-DGEMV transposed matvec, then solve
     * R beta = gamma exactly as armadillo solve() does: analytic inverse
     * for p <= 4 (op_inv apply_tiny_noalias + gemm_emul order), DGESV
     * (dgetf2 partial-pivot LU + dgetrs) for larger p.
     */
    private static double[] solveWlsAugmentedQR(RealMatrix designMatrix, double[] w,
                                                double[] z, double[] lambdaNat) {
        int m = designMatrix.getRowDimension();
        int p = designMatrix.getColumnDimension();
        int mp = m + p;
        double[][] a = new double[mp][p];
        double[] b = new double[mp];
        for (int s = 0; s < m; s++) {
            double sw = StrictMath.sqrt(w[s]);
            for (int j = 0; j < p; j++) {
                a[s][j] = designMatrix.getEntry(s, j) * sw;
            }
            b[s] = z[s] * sw;
        }
        for (int j = 0; j < p; j++) {
            a[m + j][j] = StrictMath.sqrt(lambdaNat[j]);
        }
        double[] tau = org.deseq2.math.LinpackRef.dgeqr2(a, mp, p);

        // extract R (upper triangle) before orgqr overwrites the factors
        double[][] r = new double[p][p];
        for (int c = 0; c < p; c++) {
            for (int rr = 0; rr <= c; rr++) {
                r[rr][c] = a[rr][c];
            }
        }
        org.deseq2.math.LinpackRef.dorg2r(a, mp, p, tau);

        // gamma = Q^T b: reference DGEMV 'T' accumulation per column
        double[] gamma = new double[p];
        for (int i = 0; i < p; i++) {
            double temp = a[0][i] * b[0];
            for (int r2 = 1; r2 < mp; r2++) {
                temp += a[r2][i] * b[r2];
            }
            gamma[i] = temp;
        }

        // armadillo solve(): square tiny (p<=4) analytic inverse, else DGESV
        return solveExact(r, gamma, p);
    }

    /** armadillo auxlib::solve_square_fast dispatch on R (p x p). */
    private static double[] solveExact(double[][] r, double[] gamma, int p) {
        if (p >= 2 && p <= 4) {
            double det;
            if (p == 2) {
                det = r[0][0] * r[1][1] - r[0][1] * r[1][0];
            } else if (p == 3) {
                det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
                        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
                        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
            } else {
                det = r[0][0] * (r[1][1] * (r[2][2] * r[3][3] - r[2][3] * r[3][2])
                        - r[1][2] * (r[2][1] * r[3][3] - r[2][3] * r[3][1])
                        + r[1][3] * (r[2][1] * r[3][2] - r[2][2] * r[3][1]))
                        - r[0][1] * (r[1][0] * (r[2][2] * r[3][3] - r[2][3] * r[3][2])
                        - r[1][2] * (r[2][0] * r[3][3] - r[2][3] * r[3][0])
                        + r[1][3] * (r[2][0] * r[3][2] - r[2][2] * r[3][0]))
                        + r[0][2] * (r[1][0] * (r[2][1] * r[3][3] - r[2][3] * r[3][1])
                        - r[1][1] * (r[2][0] * r[3][3] - r[2][3] * r[3][0])
                        + r[1][3] * (r[2][0] * r[3][1] - r[2][1] * r[3][0]))
                        - r[0][3] * (r[1][0] * (r[2][1] * r[3][2] - r[2][2] * r[3][1])
                        - r[1][1] * (r[2][0] * r[3][2] - r[2][2] * r[3][0])
                        + r[1][2] * (r[2][0] * r[3][1] - r[2][1] * r[3][0]));
            }
            double absDet = StrictMath.abs(det);
            if (absDet >= 2.220446049250313e-16 && absDet <= 4.503599627370496e15) {
                double[][] inv = new double[p][p];
                if (p == 2) {
                    inv[0][0] = r[1][1] / det;
                    inv[0][1] = -r[0][1] / det;
                    inv[1][0] = -r[1][0] / det;
                    inv[1][1] = r[0][0] / det;
                } else if (p == 3) {
                    // armadillo op_inv apply_tiny N==3
                    inv[0][0] = (r[1][1] * r[2][2] - r[1][2] * r[2][1]) / det;
                    inv[1][0] = -(r[1][0] * r[2][2] - r[1][2] * r[2][0]) / det;
                    inv[2][0] = (r[1][0] * r[2][1] - r[1][1] * r[2][0]) / det;
                    inv[0][1] = -(r[0][1] * r[2][2] - r[0][2] * r[2][1]) / det;
                    inv[1][1] = (r[0][0] * r[2][2] - r[0][2] * r[2][0]) / det;
                    inv[2][1] = -(r[0][0] * r[2][1] - r[0][1] * r[2][0]) / det;
                    inv[0][2] = (r[0][1] * r[1][2] - r[0][2] * r[1][1]) / det;
                    inv[1][2] = -(r[0][0] * r[1][2] - r[0][2] * r[1][0]) / det;
                    inv[2][2] = (r[0][0] * r[1][1] - r[0][1] * r[1][0]) / det;
                } else {
                    // p == 4: cofactor matrix over det, armadillo element order
                    double[][] x = r;
                    inv[0][0] = (x[1][2] * x[2][3] * x[3][1] - x[1][3] * x[2][2] * x[3][1] + x[1][3] * x[2][1] * x[3][2] - x[1][1] * x[2][3] * x[3][2] - x[1][2] * x[2][1] * x[3][3] + x[1][1] * x[2][2] * x[3][3]) / det;
                    inv[1][0] = (x[1][3] * x[2][2] * x[3][0] - x[1][2] * x[2][3] * x[3][0] - x[1][3] * x[2][0] * x[3][2] + x[1][0] * x[2][3] * x[3][2] + x[1][2] * x[2][0] * x[3][3] - x[1][0] * x[2][2] * x[3][3]) / det;
                    inv[2][0] = (x[1][1] * x[2][3] * x[3][0] - x[1][3] * x[2][1] * x[3][0] + x[1][3] * x[2][0] * x[3][1] - x[1][0] * x[2][3] * x[3][1] - x[1][1] * x[2][0] * x[3][3] + x[1][0] * x[2][1] * x[3][3]) / det;
                    inv[3][0] = (x[1][2] * x[2][1] * x[3][0] - x[1][1] * x[2][2] * x[3][0] - x[1][2] * x[2][0] * x[3][1] + x[1][0] * x[2][2] * x[3][1] + x[1][1] * x[2][0] * x[3][2] - x[1][0] * x[2][1] * x[3][2]) / det;
                    inv[0][1] = (x[0][3] * x[2][2] * x[3][1] - x[0][2] * x[2][3] * x[3][1] - x[0][3] * x[2][1] * x[3][2] + x[0][1] * x[2][3] * x[3][2] + x[0][2] * x[2][1] * x[3][3] - x[0][1] * x[2][2] * x[3][3]) / det;
                    inv[1][1] = (x[0][2] * x[2][3] * x[3][0] - x[0][3] * x[2][2] * x[3][0] + x[0][3] * x[2][0] * x[3][2] - x[0][0] * x[2][3] * x[3][2] - x[0][2] * x[2][0] * x[3][3] + x[0][0] * x[2][2] * x[3][3]) / det;
                    inv[2][1] = (x[0][3] * x[2][1] * x[3][0] - x[0][1] * x[2][3] * x[3][0] - x[0][3] * x[2][0] * x[3][1] + x[0][0] * x[2][3] * x[3][1] + x[0][1] * x[2][0] * x[3][3] - x[0][0] * x[2][1] * x[3][3]) / det;
                    inv[3][1] = (x[0][1] * x[2][2] * x[3][0] - x[0][2] * x[2][1] * x[3][0] + x[0][2] * x[2][0] * x[3][1] - x[0][0] * x[2][2] * x[3][1] - x[0][1] * x[2][0] * x[3][2] + x[0][0] * x[2][1] * x[3][2]) / det;
                    inv[0][2] = (x[0][2] * x[1][3] * x[3][1] - x[0][3] * x[1][2] * x[3][1] + x[0][3] * x[1][1] * x[3][2] - x[0][1] * x[1][3] * x[3][2] - x[0][2] * x[1][1] * x[3][3] + x[0][1] * x[1][2] * x[3][3]) / det;
                    inv[1][2] = (x[0][3] * x[1][2] * x[3][0] - x[0][2] * x[1][3] * x[3][0] - x[0][3] * x[1][0] * x[3][2] + x[0][0] * x[1][3] * x[3][2] + x[0][2] * x[1][0] * x[3][3] - x[0][0] * x[1][2] * x[3][3]) / det;
                    inv[2][2] = (x[0][1] * x[1][3] * x[3][0] - x[0][3] * x[1][1] * x[3][0] + x[0][3] * x[1][0] * x[3][1] - x[0][0] * x[1][3] * x[3][1] - x[0][1] * x[1][0] * x[3][3] + x[0][0] * x[1][1] * x[3][3]) / det;
                    inv[3][2] = (x[0][2] * x[1][1] * x[3][0] - x[0][1] * x[1][2] * x[3][0] - x[0][2] * x[1][0] * x[3][1] + x[0][0] * x[1][2] * x[3][1] + x[0][1] * x[1][0] * x[3][2] - x[0][0] * x[1][1] * x[3][2]) / det;
                    inv[0][3] = (x[0][3] * x[1][2] * x[2][1] - x[0][2] * x[1][3] * x[2][1] - x[0][3] * x[1][1] * x[2][2] + x[0][1] * x[1][3] * x[2][2] + x[0][2] * x[1][1] * x[2][3] - x[0][1] * x[1][2] * x[2][3]) / det;
                    inv[1][3] = (x[0][2] * x[1][3] * x[2][0] - x[0][3] * x[1][2] * x[2][0] + x[0][3] * x[1][0] * x[2][2] - x[0][0] * x[1][3] * x[2][2] - x[0][2] * x[1][0] * x[2][3] + x[0][0] * x[1][2] * x[2][3]) / det;
                    inv[2][3] = (x[0][3] * x[1][1] * x[2][0] - x[0][1] * x[1][3] * x[2][0] - x[0][3] * x[1][0] * x[2][1] + x[0][0] * x[1][3] * x[2][1] + x[0][1] * x[1][0] * x[2][3] - x[0][0] * x[1][1] * x[2][3]) / det;
                    inv[3][3] = (x[0][1] * x[1][2] * x[2][0] - x[0][2] * x[1][1] * x[2][0] + x[0][2] * x[1][0] * x[2][1] - x[0][0] * x[1][2] * x[2][1] - x[0][1] * x[1][0] * x[2][2] + x[0][0] * x[1][1] * x[2][2]) / det;
                }
                // gemm_emul: beta[i] = sum_k inv[i][k]*gamma[k], k ascending
                double[] beta = new double[p];
                for (int i = 0; i < p; i++) {
                    double acc = 0.0;
                    for (int k = 0; k < p; k++) {
                        acc += inv[i][k] * gamma[k];
                    }
                    beta[i] = acc;
                }
                return beta;
            }
        }
        // p == 1 or det outside armadillo's tiny bounds or p > 4: DGESV
        double[][] a = new double[p][];
        for (int i = 0; i < p; i++) {
            a[i] = r[i].clone();
        }
        double[] beta = gamma.clone();
        org.deseq2.math.LinpackRef.gesv(a, beta, p);
        return beta;
    }

    /**
     * R fitNbinomGLMs.R full-rank init, verbatim chain (the forensic-gate
     * variant of createOLSInitialBeta):
     *   qrx <- qr(modelMatrix)            (LINPACK dqrdc2, tol=1e-7)
     *   Q   <- qr.Q(qrx); Rm <- qr.R(qrx) (stored upper triangle, -nrmxl diag)
     *   beta <- solve(Rm, t(Q) %*% y)     (DGESV back-substitution order)
     * with y = log(counts/sizeFactors + 0.1). Falls back to the normal
     * equations if dqrdc2 pivots.
     */
    private static double[] createOLSInitialBetaQR(int[] counts, double[] sizeFactors,
                                                   org.apache.commons.math3.linear.RealMatrix designMatrix) {
        int p = designMatrix.getColumnDimension();
        int m = designMatrix.getRowDimension();
        double[] y = new double[m];
        for (int s = 0; s < m; s++) {
            y[s] = RMath.glog(counts[s] / sizeFactors[s] + 0.1);
        }
        double[][] xr = new double[m][];
        for (int i = 0; i < m; i++) {
            xr[i] = new double[p];
            for (int j = 0; j < p; j++) {
                xr[i][j] = designMatrix.getEntry(i, j);
            }
        }
        double[] qraux = new double[p];
        int[] jpvt = new int[p];
        for (int j = 0; j < p; j++) {
            jpvt[j] = j;
        }
        double[][] wrk = new double[p][2];
        org.deseq2.math.LinpackRef.dqrdc2(xr, m, p, 1e-7, qraux, jpvt, wrk);
        boolean pivoted = false;
        for (int j = 0; j < p; j++) {
            if (jpvt[j] != j) {
                pivoted = true;
                break;
            }
        }
        if (pivoted) {
            double[] xty = new double[p];
            double[][] xtxArr = new double[p][p];
            for (int a = 0; a < p; a++) {
                for (int s2 = 0; s2 < m; s2++) {
                    double xa = designMatrix.getEntry(s2, a);
                    xty[a] += xa * y[s2];
                    for (int b = 0; b < p; b++) {
                        xtxArr[a][b] += xa * designMatrix.getEntry(s2, b);
                    }
                }
            }
            org.apache.commons.math3.linear.RealMatrix xtx =
                    org.apache.commons.math3.linear.MatrixUtils.createRealMatrix(xtxArr);
            org.apache.commons.math3.linear.RealVector beta =
                    org.deseq2.util.EJMLSolver.solveQR(xtx,
                            org.apache.commons.math3.linear.MatrixUtils.createRealVector(xty));
            double[] out = beta.toArray();
            for (int j = 0; j < p; j++) {
                if (!Double.isFinite(out[j])) {
                    out[j] = 0.0;
                }
            }
            return out;
        }
        // Q = [qy(e_0), ..., qy(e_{p-1})] (economy, m x p)
        double[][] q = new double[m][p];
        for (int j = 0; j < p; j++) {
            double[] ej = new double[m];
            ej[j] = 1.0;
            double[] qj = org.deseq2.math.LinpackRef.dqrdc2Qy(xr, qraux, ej);
            for (int i = 0; i < m; i++) {
                q[i][j] = qj[i];
            }
        }
        // gamma = t(Q) %*% y (reference DGEMV 'T' order)
        double[] gamma = new double[p];
        for (int i = 0; i < p; i++) {
            double temp = q[0][i] * y[0];
            for (int r2 = 1; r2 < m; r2++) {
                temp += q[r2][i] * y[r2];
            }
            gamma[i] = temp;
        }
        // solve(R, gamma) = LAPACK dgesv on qr.R(qrx) (R's solve() always
        // goes through dgesv: dgetf2 LU + dgetrs). For the upper triangular R
        // the pivots are the diagonal and the unit-L step is a no-op, but the
        // back-substitution is DTRSM's column-oriented one (divide, then
        // subtract multiples from the rows above), which rounds differently
        // from the textbook row-oriented loop that used to be here (about 12%
        // of the genes differed in the last bit of the starting beta).
        double[][] rMat = new double[p][p];
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                rMat[i][j] = i <= j ? xr[i][j] : 0.0;
            }
        }
        double[] beta = org.deseq2.math.ArmaLapack.dgesvSolve(rMat, gamma);
        if (beta == null) {
            // R: solve() errors on a singular R ("Lapack routine dgesv: system
            // is exactly singular") -- a rank-deficient design never gets here
            // (the pivoted branch above), so surface it instead of inventing 0s
            throw new ArithmeticException("solve(): system is exactly singular");
        }
        return beta;
    }

    /**
     * Result of GLM fitting for one gene.
     */
    public static class GLMResult {
        public double[] beta;          // Coefficients (natural log scale)
        public double[] betaSE;        // Standard errors (natural log scale)
        // Native R optim outputs. Null on the ordinary IRLS path. Consumers
        // producing log2 results must prefer these over a natural-log roundtrip.
        public double[] betaLog2;
        public double[] betaSELog2;
        public double[] mu;            // Fitted means
        public double deviance;        // Deviance
        public int iterations;         // Number of iterations
        public boolean converged;      // Convergence status
        public double[] hatDiagonals;  // Hat matrix diagonal per sample (fitBeta hat_diagonals)
        public double[][] betaCovariance; // sandwich covariance matrix Sigma (natural log scale)
        // Needed for DESeq2's zero-iteration re-evaluation of numeric contrasts.
        double dispersion = Double.NaN;
        double[] priorPrecision;
        public double[] muRaw;        // R's mu assay: nf * exp(x beta), not clamped at minmu

        public GLMResult(int numCoef, int numSamples) {
            this.beta = new double[numCoef];
            this.betaSE = new double[numCoef];
            this.mu = new double[numSamples];
            this.deviance = Double.NaN;
            this.iterations = 0;
            this.converged = false;
        }
    }

    /**
     * Fits negative binomial GLM for one gene using IRLS.
     *
     * @param counts observed counts for the gene
     * @param designMatrix design matrix (samples x coefficients)
     * @param sizeFactors normalization factors
     * @param alpha dispersion parameter
     * @param betaInit initial beta coefficients
     * @param lambda ridge penalty per coefficient, in R's LOG2-scale units
     *               (fitNbinomGLMs.R converts it to the natural-log scale used
     *                by fitBeta by dividing by log(2)^2 — done here, D6)
     * @return GLM result
     */
    public static GLMResult fitGLM(int[] counts, RealMatrix designMatrix,
                                   double[] sizeFactors, double alpha,
                                   double[] betaInit, double[] lambda) {
        return fitGLM(counts, designMatrix, sizeFactors, alpha, betaInit, lambda, 1e-8);
    }

    /** fitGLM with an explicit deviance tolerance (rlog uses betaTol=1e-4). */
    /**
     * One gene, exactly as R's nbinomWaldTest fits it:
     * fitNbinomGLMs -> fitBetaWrapper -> fitBeta (the QR IRLS, ported bit for
     * bit in FitBetaCore and validated gene by gene against R on four layouts,
     * 103,425 genes), followed by the optim refit of the rows R flags
     * (rowsForOptim = !betaConv | !rowStable | !rowVarPositive).
     *
     * @param counts       observed counts of the gene
     * @param designMatrix design matrix (samples x coefficients)
     * @param sizeFactors  normalization factors
     * @param alpha        dispersion parameter
     * @param betaInit     starting beta, natural log scale (R: the QR-OLS fit of
     *                     log(normalized counts + 0.1), see createOLSInitialBeta)
     * @param lambda       ridge per coefficient in R's LOG2-scale units; R hands
     *                     lambda/log(2)^2 to fitBeta (a division -- D6)
     * @param tol          betaTol
     */
    public static GLMResult fitGLM(int[] counts, RealMatrix designMatrix,
                                   double[] sizeFactors, double alpha,
                                   double[] betaInit, double[] lambda, double tol) {
        return fitGLM(counts, designMatrix, sizeFactors, alpha, betaInit, lambda, tol, true);
    }

    // R rlog uses useOptim=FALSE: unstable or nonpositive-variance rows
    // still trigger optim, but failure to converge by itself does not.
    static GLMResult fitGLM(int[] counts, RealMatrix designMatrix,
                            double[] sizeFactors, double alpha, double[] betaInit,
                            double[] lambda, double tol, boolean useOptim) {
        return fitGLM(counts, designMatrix, sizeFactors, alpha, betaInit, lambda, tol, useOptim,
                null, false);
    }

    /**
     * R fitNbinomGLMs for one gene with the observation weights of this gene
     * (the row of R's {@code weights} from getAndCheckWeights: divided by its
     * maximum, NOT clamped at 1e-6), or null for the unweighted fit.
     */
    static GLMResult fitGLM(int[] counts, RealMatrix designMatrix,
                            double[] sizeFactors, double alpha, double[] betaInit,
                            double[] lambda, double tol, boolean useOptim, double[] weights) {
        return fitGLM(counts, designMatrix, sizeFactors, alpha, betaInit, lambda, tol, useOptim,
                weights, false);
    }

    /** The same fit with {@code forceOptim = TRUE}: every row goes through optim. */
    static GLMResult fitGLM(int[] counts, RealMatrix designMatrix,
                            double[] sizeFactors, double alpha, double[] betaInit,
                            double[] lambda, double tol, boolean useOptim, double[] weights,
                            boolean forceOptim) {
        final int numSamples = counts.length;
        final int numCoef = designMatrix.getColumnDimension();
        GLMResult result = new GLMResult(numCoef, numSamples);

        final double ln2 = RMath.glog(2.0);
        final double[] lambdaNat = new double[numCoef];
        boolean smallRidge = true;
        for (int i = 0; i < numCoef; i++) {
            lambdaNat[i] = lambda[i] / (ln2 * ln2);
            if (!(lambda[i] <= 1e-6)) smallRidge = false;
        }

        // fitNbinomGLMs: justIntercept &amp; all(lambda &lt;= 1e-6) is closed form
        if (numCoef == 1 && smallRidge && isAllOnes(designMatrix)) {
            interceptOnly(counts, sizeFactors, alpha, result, weights);
            return result;
        }

        FitBetaCore.Result r = FitBetaCore.fitBeta(counts, sizeFactors,
                designFor(designMatrix), alpha, betaInit, lambdaNat, tol,
                DEFAULT_MAXIT, MIN_MU, weights);

        result.beta = r.beta;
        result.dispersion = alpha;
        result.priorPrecision = lambda.clone();
        // betaSE (natural scale) = sqrt(pmax(beta_var_mat, 0)); R multiplies
        // the log2-scale copy by log2(exp(1)) at the consumer.
        result.betaSE = new double[numCoef];
        for (int i = 0; i < numCoef; i++) {
            result.betaSE[i] = Math.sqrt(Math.max(r.betaVar[i], 0.0));
        }
        result.betaCovariance = r.sigma;
        result.hatDiagonals = r.hatDiagonals;
        result.deviance = r.deviance;
        result.iterations = r.iter;
        result.converged = r.iter < DEFAULT_MAXIT;
        result.mu = r.mu;
        result.muRaw = r.muRaw;

        // D4: R's useOptim fallback (fitNbinomGLMs.R rowsForOptim). allZero rows
        // never reach it in R (objectNZ excludes them before fitNbinomGLMs).
        boolean allZero = true;
        for (int c : counts) {
            if (c != 0) {
                allZero = false;
                break;
            }
        }
        boolean rowStable = true;
        for (double b : r.beta) {
            if (!Double.isFinite(b)) {
                rowStable = false;
                break;
            }
        }
        boolean rowVarPositive = true;
        for (double v : r.betaVar) {
            if (!(v > 0)) {
                rowVarPositive = false;
                break;
            }
        }
        // forceOptim: rowsForOptim <- seq_along(betaConv), all-zero rows included
        if ((forceOptim || !allZero)
                && (forceOptim || (useOptim && !result.converged) || !rowStable || !rowVarPositive)) {
            if (System.getProperty("deseq2.debug.optim") != null) {
                System.err.println("OPTIM_TRIGGER conv=" + result.converged
                        + " stable=" + rowStable + " varPos=" + rowVarPositive);
            }
            refineNonConvergedWithOptim(counts, designMatrix, sizeFactors,
                                        alpha, r.beta, lambda, lambdaNat, result, weights);
        }
        return result;
    }

    private static boolean isAllOnes(RealMatrix designMatrix) {
        for (int i = 0; i < designMatrix.getRowDimension(); i++) {
            if (designMatrix.getEntry(i, 0) != 1.0) return false;
        }
        return true;
    }

    /**
     * fitNbinomGLMs' justIntercept branch (a single column of ones and no
     * ridge): there is no IRLS. R stores the log2 pooled mean as the
     * coefficient, {@code mu = nf * 2^beta}, and the log likelihood is a
     * rowSums (long double accumulation):
     *
     * <pre>
     *   beta     = log2(rowMeans(normalized))                     (unweighted)
     *            = log2(rowSums(w * normalized) / rowSums(w))     (weighted)
     *   mu       = nf * 2^beta
     *   logLike  = rowSums(dnbinom(counts, mu, 1/alpha, log))    [w * ... weighted]
     *   w        = (mu^-1 + alpha)^-1                             [w * ... weighted]
     *   sigma    = rowSums(w)^-1
     *   SE       = log2(exp(1)) * sqrt(sigma);  hat = w * rowSums(w)^-1
     * </pre>
     *
     * mu is never clamped here and betaConv is TRUE with one iteration.
     */
    private static void interceptOnly(int[] counts, double[] nf, double alpha,
                                      GLMResult result, double[] wts) {
        int n = counts.length;
        double mean;
        if (wts == null) {
            double[] norm = new double[n];
            for (int i = 0; i < n; i++) norm[i] = counts[i] / nf[i];
            mean = org.deseq2.math.X87Sum.rRowMean(norm);
        } else {
            org.deseq2.math.X87Sum num = new org.deseq2.math.X87Sum();
            org.deseq2.math.X87Sum den = new org.deseq2.math.X87Sum();
            for (int i = 0; i < n; i++) {
                num.add(wts[i] * (counts[i] / nf[i]));
                den.add(wts[i]);
            }
            mean = num.sum() / den.sum();
        }
        double betaLog2 = org.deseq2.math.GlibcLog2.log2(mean);
        double size = 1.0 / alpha;
        double[] mu = new double[n];
        for (int i = 0; i < n; i++) {
            mu[i] = nf[i] * org.deseq2.math.GlibcPow.pow(2.0, betaLog2);
        }
        org.deseq2.math.X87Sum logLike = new org.deseq2.math.X87Sum();
        org.deseq2.math.X87Sum xtwxSum = new org.deseq2.math.X87Sum();
        double[] w = new double[n];
        for (int i = 0; i < n; i++) {
            double ll = org.deseq2.math.RSpecial.dnbinomMu(counts[i], size, mu[i]);
            logLike.add(wts == null ? ll : wts[i] * ll);
            // w = (mu^-1 + alpha)^-1, multiplied by the weights when they are used
            double wi = org.deseq2.math.GlibcPow.pow(
                    org.deseq2.math.GlibcPow.pow(mu[i], -1.0) + alpha, -1.0);
            w[i] = wts == null ? wi : wts[i] * wi;
            xtwxSum.add(w[i]);
        }
        double xtwx = xtwxSum.sum();
        double sigma = org.deseq2.math.GlibcPow.pow(xtwx, -1.0);
        double ln2 = RMath.glog(2.0);
        result.beta = new double[] {ln2 * betaLog2};
        result.betaLog2 = new double[] {betaLog2};
        result.betaSE = new double[] {Math.sqrt(sigma)};
        result.betaSELog2 = new double[] {(1.0 / ln2) * Math.sqrt(sigma)};
        result.betaCovariance = new double[][] {{sigma}};
        result.hatDiagonals = new double[n];
        for (int i = 0; i < n; i++) {
            result.hatDiagonals[i] = w[i] * org.deseq2.math.GlibcPow.pow(xtwx, -1.0);
        }
        result.mu = mu;
        result.muRaw = mu.clone();
        result.deviance = -2.0 * logLike.sum();
        result.iterations = 1;
        result.converged = true;
        result.dispersion = alpha;
    }

    static FitDispCore.Design designFor(RealMatrix x) {
        return FitDispCore.Design.forFit(x);
    }

    /**
     * D4: bounded maximization of NB log-lik + normal prior for rows the IRLS
     * could not converge — R fitNbinomGLMsOptim semantics: L-BFGS-B on the
     * LOG2-scale coefficients with ±30 bounds; objective = full-density
     * dnbinom loglik + dnorm(0, sqrt(1/lambda)) prior (the y*log(mu) term
     * does NOT cancel — it moves the optimum, so the omitted-constant IRLS
     * form must not be used here); non-finite -> 1e300.
     * The optimizer is the line-verified port of R's appl/lbfgsb.c driven with
     * R optim defaults (lmm=5, factr=1e7, pgtol=0, maxit=100, ndeps=1e-3
     * boundary-aware FD gradient) — endpoints bit-match WSL R optim on a
     * 40-problem randomized corpus (verify/work/LbfgsbDiff, %a comparison).
     */
    private static void refineNonConvergedWithOptim(int[] counts, RealMatrix x,
                                                    double[] nf, double alpha,
                                                    double[] betaStart,
                                                    double[] lambda,
                                                    double[] lambdaNat,
                                                    GLMResult result) {
        refineNonConvergedWithOptim(counts, x, nf, alpha, betaStart, lambda, lambdaNat, result, null);
    }

    /**
     * With observation weights the objective and the reported log likelihood
     * are {@code sum(weights[row,] * logLikeVector)}; the covariance weights
     * are NOT multiplied by them (R uses {@code diag((mu^-1 + alpha)^-1)} when
     * weights are used and {@code diag(weights * (mu^-1 + alpha)^-1)} when
     * they are not — with weights all one that is the same number).
     */
    private static void refineNonConvergedWithOptim(int[] counts, RealMatrix x,
                                                    double[] nf, double alpha,
                                                    double[] betaStart,
                                                    double[] lambda,
                                                    double[] lambdaNat,
                                                    GLMResult result,
                                                    double[] wts) {
        final int numCoef = x.getColumnDimension();
        final int numSamples = counts.length;
        final double large = 30.0;                 // R: ±30 in log2 scale
        final double ln2 = RMath.glog(2.0);
        final double log2e = 1.0 / ln2;            // == R's log2(exp(1)), bit for bit
        final boolean irlsConverged = result.converged;
        // R fitNbinomGLMsOptim: sd <- sqrt(1/lambda) on the log2-scale lambda
        final double[] sdLog2 = new double[numCoef];
        for (int i = 0; i < numCoef; i++) {
            sdLog2[i] = Math.sqrt(1.0 / lambda[i]);
        }
        // R fitNbinomGLMsOptim:
        //   betaRow <- if (rowStable[row] & all(abs(betaMatrix[row,]) < large))
        //                betaMatrix[row,] else beta_mat[row,]
        // where betaMatrix = log2(exp(1)) * IRLS beta and beta_mat = the
        // QR-OLS init on log(counts_norm + 0.1). Quirk: the fallback start is
        // fed UNCONVERTED into the log2-scale parameterization.
        final double[] startLog2 = new double[numCoef];
        final double[] lowerB = new double[numCoef];
        final double[] upperB = new double[numCoef];
        boolean stable = true, allInside = true;
        for (int i = 0; i < numCoef; i++) {
            // betaMatrix[row,] = log2(exp(1)) * betaRes$beta_mat[row,] (a product)
            double v = betaStart[i] * log2e;
            if (!Double.isFinite(v)) {
                stable = false;
            }
            if (Math.abs(v) >= large) {
                allInside = false;
            }
            startLog2[i] = v;
            lowerB[i] = -large;
            upperB[i] = large;
        }
        if (!(stable && allInside)) {
            double[] ols = createOLSInitialBeta(counts, nf, x);
            for (int i = 0; i < numCoef; i++) {
                startLog2[i] = ols[i];
            }
        }

        // R's results() Cook's filter consumes fitBeta's hat_diagonals — the
        // IRLS-state hats, computed with the STORED beta_hat even when the
        // optim refit replaces the coefficients. optim-refitted rows need
        // these hats or the filter silently skips the row.
        if (result.hatDiagonals == null) {
            double[] muIrls = new double[numSamples];
            for (int k = 0; k < numSamples; k++) {
                double eta = 0.0;
                for (int i = 0; i < numCoef; i++) {
                    eta += x.getEntry(k, i) * betaStart[i];
                }
                muIrls[k] = Math.max(nf[k] * RMath.gexp(eta), MIN_MU);
            }
            double[] wIrls = new double[numSamples];
            for (int k = 0; k < numSamples; k++) {
                wIrls[k] = muIrls[k] / (1.0 + alpha * muIrls[k]);
            }
            RealMatrix xtwxIrls = computeXtWX(x, wIrls);
            RealMatrix xtwxrIrls = xtwxIrls.add(
                    MatrixUtils.createDiagonalMatrix(lambdaNat));
            result.hatDiagonals = computeHatDiagonals(x, wIrls, xtwxrIrls);
        }

        org.deseq2.math.Lbfgsb.Objective objective =
            p -> {
                // optimLbfgsb's Objective contract passes the driver's
                // 1-based work array: coefficient i lives at p[1 + i]
                // (p[0] is the unused Fortran slot).
                //
                // R objectiveFn: mu_row <- nf * 2^(x %*% p);
                // logLike <- sum(dnbinom(k, mu, size=1/alpha, log=TRUE));
                // logPrior <- sum(dnorm(p, 0, sqrt(1/lambda), log=TRUE));
                // negLogPost <- -1 * (logLike + logPrior)  [10^300 if !finite]
                // R's sum() accumulates in 80-bit long double (X87Sum).
                org.deseq2.math.X87Sum ll = new org.deseq2.math.X87Sum();
                double sz = 1.0 / alpha;
                for (int k = 0; k < numSamples; k++) {
                    double eta = 0.0;
                    for (int i = 0; i < numCoef; i++) {
                        eta += x.getEntry(k, i) * p[1 + i];
                    }
                    // glibc pow (bit-exact, see GlibcPow) — R calls the libm pow
                    double mu = nf[k] * org.deseq2.math.GlibcPow.pow(2.0, eta);
                    // R dnbinom(k, mu, size=1/alpha, log=TRUE): full density
                    double term = org.deseq2.math.RSpecial.dnbinomMu(counts[k], sz, mu);
                    ll.add(wts == null ? term : wts[k] * term);
                }
                org.deseq2.math.X87Sum prior = new org.deseq2.math.X87Sum();
                for (int i = 0; i < numCoef; i++) {
                    double sd = sdLog2[i];
                    // R dnorm4(x, 0, sd, give_log=1):
                    //   z = (x - 0)/sd; z = fabs(z);
                    //   -(M_LN_SQRT_2PI + 0.5*z*z + log(sd))  [left-to-right]
                    double z = Math.abs(p[1 + i] / sd);
                    prior.add(-(M_LN_SQRT_2PI + 0.5 * z * z
                            + org.deseq2.math.GlibcLog.log(sd)));
                }
                double negLogPost = -1.0 * (ll.sum() + prior.sum());
                return Double.isFinite(negLogPost) ? negLogPost : 1e300;
            };

        try {
            // R fitNbinomGLMsOptim: optim(..., method = "L-BFGS-B", lower = -30,
            // upper = 30) with optim's default controls (lmm=5, factr=1e7,
            // pgtol=0, maxit=100) and optim's boundary-aware FD gradient.
            org.deseq2.math.Lbfgsb.Result o = org.deseq2.math.Lbfgsb.optimLbfgsb(
                    startLog2, lowerB, upperB, objective, 5, 100);
            double[] betaLog2 = o.par;
            if (System.getProperty("deseq2.debug.optim") != null) {
                StringBuilder sb = new StringBuilder("OPTIM start=");
                for (double v : startLog2) {
                    sb.append(String.format("%.6g ", v));
                }
                sb.append("lam=");
                for (double v : lambdaNat) {
                    sb.append(String.format("%.6g ", v));
                }
                sb.append("fail=").append(o.fail).append(" fmin=")
                        .append(String.format("%.10g", o.fmin)).append(" par=");
                for (double v : betaLog2) {
                    sb.append(String.format("%.10g ", v));
                }
                System.err.println(sb);
            }
            // R fitNbinomGLMsOptim: if (o$convergence == 0) betaConv <- TRUE.
            // A row that already converged via IRLS keeps betaConv TRUE even
            // when the optim refit warns (betaConv is never demoted); only a
            // non-converged row ends FALSE when optim fails, and results()
            // then sets the pvalue NA. fail==0 is optim's convergence==0.
            if (!irlsConverged) {
                result.converged = (o.fail == 0);
            }
            applyOptimResult(counts, x, nf, alpha, betaLog2, lambdaNat, result, wts);
            // result.converged was already set from the optim exit status
            // (R: if (o$convergence == 0) betaConv[row] <- TRUE)
        } catch (Exception e) {
            // optimizer failed: fall back to the pre-optim IRLS coefficients
            // (never leave the result zeroed); an optim error is not a
            // convergence=0 event
            result.beta = betaStart.clone();
            double[] muRaw0 = new double[numSamples];
            double[] mu0 = new double[numSamples];
            for (int k = 0; k < numSamples; k++) {
                double eta = 0.0;
                for (int i = 0; i < numCoef; i++) {
                    eta += x.getEntry(k, i) * betaStart[i];
                }
                muRaw0[k] = nf[k] * RMath.gexp(eta);
                mu0[k] = Math.max(muRaw0[k], MIN_MU);
            }
            result.mu = mu0;
            result.deviance = computeDeviance(counts, muRaw0, alpha);
            double[] w0 = new double[numSamples];
            for (int k = 0; k < numSamples; k++) {
                w0[k] = mu0[k] / (1.0 + alpha * mu0[k]);
            }
            RealMatrix xtw = computeXtWX(x, w0);
            RealMatrix xtwr = xtw.add(MatrixUtils.createDiagonalMatrix(lambdaNat));
            RealMatrix ss2 = computeSharedSandwich(xtw, xtwr);
            result.betaSE = seFromSandwich(ss2);
            result.betaCovariance = covarianceFromSandwich(ss2);
            result.converged = false;
            if (System.getProperty("deseq2.debug.optim") != null) {
                System.err.println("OPTIM_FAIL " + e);
            }
        }
    }

    /**
     * DESeq2 1.34.0 fitNbinomGLMsOptim tail. This is not the fitBeta
     * (Armadillo) covariance path: R evaluates (t(x) %*% w) %*% x, uses
     * solve() / DGESV for the inverse, and left-associates the two %*%'s.
     * The IRLS hats, iteration count and convergence decision are untouched.
     */
    private static void applyOptimResult(int[] counts, RealMatrix x, double[] nf,
                                         double alpha, double[] betaLog2,
                                         double[] lambdaNat, GLMResult result) {
        applyOptimResult(counts, x, nf, alpha, betaLog2, lambdaNat, result, null);
    }

    private static void applyOptimResult(int[] counts, RealMatrix x, double[] nf,
                                         double alpha, double[] betaLog2,
                                         double[] lambdaNat, GLMResult result,
                                         double[] wts) {
        int n = counts.length;
        int p = betaLog2.length;
        double ln2 = RMath.glog(2.0);
        double log2e = 1.0 / ln2;
        double[] beta = new double[p];
        for (int j = 0; j < p; j++) {
            beta[j] = betaLog2[j] * ln2;
        }
        double[] eta = designTimesBeta(x, betaLog2);
        double[] muRaw = new double[n];
        double[] mu = new double[n];
        for (int i = 0; i < n; i++) {
            muRaw[i] = nf[i] * org.deseq2.math.GlibcPow.pow(2.0, eta[i]);
            mu[i] = Math.max(muRaw[i], MIN_MU);
        }
        double[] w = optimWeights(mu, alpha);
        // Unlike fitBeta, the first product stores the weight on the LEFT
        // design factor. computeXtWX has exactly that multiplication order.
        double[][] xtwx = computeXtWX(x, w).getData();
        double[][] xtwxRidge = new double[p][];
        for (int j = 0; j < p; j++) {
            xtwxRidge[j] = xtwx[j].clone();
            xtwxRidge[j][j] += lambdaNat[j];
        }
        double[][] inv = org.deseq2.math.ArmaLapack.dgesvInverse(xtwxRidge);
        if (inv == null) {
            throw new ArithmeticException("optim solve(): system is exactly singular");
        }
        double[][] sigma = org.deseq2.math.ArmaLapack.armaMatProd(
                org.deseq2.math.ArmaLapack.armaMatProd(inv, xtwx), inv);
        double[] se = new double[p];
        double[] seLog2 = new double[p];
        for (int j = 0; j < p; j++) {
            se[j] = Math.sqrt(Math.max(sigma[j][j], 0.0));
            seLog2[j] = log2e * se[j];
        }
        // R stores the RAW mu assay above, but evaluates the refit's logLike
        // after mu_row is clamped. sum() accumulates in long double, then
        // nbinomWaldTest forms deviance = -2 * logLike (not sum(-2 * ll)).
        org.deseq2.math.X87Sum logLike = new org.deseq2.math.X87Sum();
        for (int i = 0; i < n; i++) {
            double term = org.deseq2.math.RSpecial.dnbinomMu(counts[i], 1.0 / alpha, mu[i]);
            logLike.add(wts == null ? term : wts[i] * term);
        }
        result.beta = beta;
        result.betaLog2 = betaLog2.clone();
        result.betaSE = se;
        result.betaSELog2 = seLog2;
        result.betaCovariance = sigma;
        result.mu = mu;
        result.muRaw = muRaw;
        result.deviance = -2.0 * logLike.sum();
    }

    /** R_pow(x, -1) calls libm pow; replacing either power by division (or
     * by mu/(1+alpha*mu)) changes the last bit for legitimate finite inputs. */
    private static double[] optimWeights(double[] mu, double alpha) {
        double[] w = new double[mu.length];
        for (int i = 0; i < mu.length; i++) {
            double reciprocal = org.deseq2.math.GlibcPow.pow(mu[i], -1.0);
            w[i] = org.deseq2.math.GlibcPow.pow(reciprocal + alpha, -1.0);
        }
        return w;
    }

    /**
     * Hat diagonals per sample (R fitBeta: hat_matrix_diag). R computes
     * rowSums(xw * inv * xw) with xw = sqrt(w)*x, i.e.
     * h_i = w_i * x_i' (X'WX + ridge)^-1 x_i.
     */
    private static double[] computeHatDiagonals(RealMatrix X, double[] w,
                                                RealMatrix XtWXplusRidge) {
        int n = X.getRowDimension();
        RealMatrix inv = org.deseq2.math.MatrixUtils.inverse(XtWXplusRidge);
        double[] out = new double[n];
        for (int i = 0; i < n; i++) {
            double acc = 0.0;
            for (int j = 0; j < X.getColumnDimension(); j++) {
                double row = 0.0;
                for (int k = 0; k < X.getColumnDimension(); k++) {
                    row += inv.getEntry(j, k) * X.getEntry(i, k);
                }
                acc += X.getEntry(i, j) * row;
            }
            out[i] = acc * w[i];
        }
        return out;
    }

    /**
     * R fitBeta tail, verbatim arithmetic. xtwxr_inv = (X'WX + ridge).i() is
     * the LAPACK dgetrf+dgetri inverse (armadillo .i()); xw = x.each_col() %
     * sqrt(w) is formed first (fl(x*sqw)) and the diagonal accumulator runs
     * (idx1 outer, idx2 inner) over xw(jp,idx1) * (xw(jp,idx2) * inv(idx2,idx1)).
     */
    private static double[] computeHatDiagonalsReference(RealMatrix X, double[] w,
                                                         RealMatrix XtWXplusRidge) {
        int m = X.getRowDimension();
        int p = X.getColumnDimension();
        RealMatrix xtwxrInv = org.deseq2.util.NetlibSolver.invert(XtWXplusRidge);
        double[] out = new double[m];
        for (int jp = 0; jp < m; jp++) {
            double sqw = StrictMath.sqrt(w[jp]);
            double acc = 0.0;
            for (int idx1 = 0; idx1 < p; idx1++) {
                double xw1 = X.getEntry(jp, idx1) * sqw;
                for (int idx2 = 0; idx2 < p; idx2++) {
                    double xw2 = X.getEntry(jp, idx2) * sqw;
                    acc += xw1 * (xw2 * xtwxrInv.getEntry(idx2, idx1));
                }
            }
            out[jp] = acc;
        }
        return out;
    }

    /**
     * R fitBeta: x.t() * (x.each_col() % w_vec) — the weighted matrix is
     * formed and stored first (each entry fl(x_kj * w_k)), then the dgemm
     * accumulates ascending k of X(k,i) * Wx(k,j). The ungated
     * {@link #computeXtWX} instead attaches w to the left factor
     * (fl(fl(x_ki*w_k)*x_kj)) — a different rounding path.
     */
    private static RealMatrix computeXtWXReference(RealMatrix X, double[] w) {
        int n = X.getRowDimension();
        int p = X.getColumnDimension();
        double[][] wx = new double[n][p];
        for (int k = 0; k < n; k++) {
            for (int j = 0; j < p; j++) {
                wx[k][j] = X.getEntry(k, j) * w[k];
            }
        }
        RealMatrix XtWX = MatrixUtils.createMatrix(new double[p][p]);
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                double sum = 0.0;
                for (int k = 0; k < n; k++) {
                    sum += X.getEntry(k, i) * wx[k][j];
                }
                XtWX.setEntry(i, j, sum);
            }
        }
        return XtWX;
    }

    /**
     * Reference DGEMV ('N'): eta(i) = sum_j ascending of X(i,j)*beta(j),
     * each product rounded then accumulated — the armadillo x * beta_hat
     * sequence (with the reference BLAS the R binary links).
     */
    private static double[] designTimesBeta(RealMatrix x, double[] beta) {
        int m = x.getRowDimension();
        int p = x.getColumnDimension();
        double[] eta = new double[m];
        for (int i = 0; i < m; i++) {
            double acc = 0.0;
            for (int j = 0; j < p; j++) {
                acc += x.getEntry(i, j) * beta[j];
            }
            eta[i] = acc;
        }
        return eta;
    }

    /**
     * Computes X^T W X.
     */
    private static RealMatrix computeXtWX(RealMatrix X, double[] w) {
        int n = X.getRowDimension();
        int p = X.getColumnDimension();

        RealMatrix XtWX = MatrixUtils.createMatrix(new double[p][p]);

        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                double sum = 0.0;
                for (int k = 0; k < n; k++) {
                    sum += X.getEntry(k, i) * w[k] * X.getEntry(k, j);
                }
                XtWX.setEntry(i, j, sum);
            }
        }

        return XtWX;
    }

    /**
     * Computes X^T W z.
     */
    private static RealVector computeXtWz(RealMatrix X, double[] w, double[] z) {
        int n = X.getRowDimension();
        int p = X.getColumnDimension();

        double[] XtWz = new double[p];

        for (int i = 0; i < p; i++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++) {
                sum += X.getEntry(k, i) * w[k] * z[k];
            }
            XtWz[i] = sum;
        }

        return MatrixUtils.createVector(XtWz);
    }

    /**
     * Computes deviance for negative binomial.
     */
    private static double computeDeviance(int[] counts, double[] mu, double alpha) {
        double dev = 0.0;
        for (int i = 0; i < counts.length; i++) {
            // Deviance = -2 * log-likelihood
            dev += -2.0 * NegativeBinomial.logLikelihood(counts[i], mu[i], alpha);
        }
        return dev;
    }

    /**
     * Computes standard errors for beta coefficients using R-compatible simplified estimator.
     * Changed from sandwich estimator (true) to R-compatible (false) for exact R matching.
     *
     * @param XtWX precomputed X^T W X matrix (without ridge)
     * @param XtWXplusRidge X^T W X + ridge matrix
     * @return standard errors (sqrt of diagonal of variance matrix)
     */
    private static double[] computeBetaSE(RealMatrix XtWX, RealMatrix XtWXplusRidge) {
        return computeBetaSE(XtWX, XtWXplusRidge, true);  // Use R's sandwich estimator formula
    }

    /**
     * Sandwich covariance matrix Sigma = (X'WX + ridge)^-1 X'WX (X'WX + ridge)^-1
     * (natural log scale) — needed for arbitrary contrast standard errors,
     * lfcSE(contrast) = sqrt(c' Sigma c).
     */
    public static double[][] computeBetaCovariance(RealMatrix XtWX, RealMatrix XtWXplusRidge) {
        try {
            RealMatrix ridge = XtWXplusRidge.subtract(XtWX);
            RealMatrix sigma = org.deseq2.util.NetlibSolver.computeSandwichVariance(XtWX, ridge);
            int p = sigma.getRowDimension();
            double[][] out = new double[p][p];
            for (int i = 0; i < p; i++) {
                for (int j = 0; j < p; j++) {
                    out[i][j] = sigma.getEntry(i, j);
                }
            }
            return out;
        } catch (Exception e) {
            return null;
        }
    }

    /**
     * Computes standard errors for beta coefficients.
     *
     * Two methods available:
     * 1. Sandwich estimator (more conservative, theoretically correct with ridge):
     *    Var(beta) = (X^T W X + ridge)^-1 * X^T W X * (X^T W X + ridge)^-1
     *
     * 2. Simplified estimator (R-compatible, when ridge is small):
     *    Var(beta) = (X^T W X + ridge)^-1
     *
     * When ridge is very small, both methods give similar results.
     *
     * @param XtWX precomputed X^T W X matrix (without ridge)
     * @param XtWXplusRidge X^T W X + ridge matrix
     * @param useSandwich if true, use sandwich estimator; if false, use R-compatible simplified formula
     * @return standard errors (sqrt of diagonal of variance matrix)
     */
    private static double[] computeBetaSE(RealMatrix XtWX, RealMatrix XtWXplusRidge, boolean useSandwich) {
        int p = XtWX.getRowDimension();

        try {
            RealMatrix sigma;

            if (useSandwich) {
                // Sandwich estimator (R's formula) using netlib LAPACK (same as R)
                // Var = (X'WX + ridge)^-1 * X'WX * (X'WX + ridge)^-1
                // Compute ridge matrix
                RealMatrix ridge = XtWXplusRidge.subtract(XtWX);
                sigma = org.deseq2.util.NetlibSolver.computeSandwichVariance(XtWX, ridge);
            } else {
                // Simplified R-compatible estimator
                // Var = (X'WX + ridge)^-1
                sigma = org.deseq2.util.NetlibSolver.invert(XtWXplusRidge);
            }

            double[] betaSE = new double[p];
            for (int i = 0; i < p; i++) {
                double variance = sigma.getEntry(i, i);
                betaSE[i] = Math.sqrt(Math.max(0, variance));
            }
            return betaSE;

        } catch (Exception e) {
            // If matrix inversion fails, return NaN
            double[] betaSE = new double[p];
            for (int i = 0; i < p; i++) {
                betaSE[i] = Double.NaN;
            }
            return betaSE;
        }
    }

    /**
     * T15: computes the sandwich covariance matrix ONCE and derives both
     * the SE (diagonal) and the full covariance from the same result.
     * Previously computeBetaSE and computeBetaCovariance each called
     * NetlibSolver.computeSandwichVariance independently -- two matrix
     * inversions + two triple products per gene when one suffices.
     */
    private static RealMatrix computeSharedSandwich(RealMatrix XtWX,
                                                    RealMatrix XtWXplusRidge) {
        RealMatrix ridge = XtWXplusRidge.subtract(XtWX);
        return org.deseq2.util.NetlibSolver.computeSandwichVariance(XtWX, ridge);
    }

    /** SE from the diagonal of the sandwich covariance: sqrt(max(0, sigma[i][i])). */
    private static double[] seFromSandwich(RealMatrix sandwich) {
        int p = sandwich.getRowDimension();
        double[] se = new double[p];
        for (int i = 0; i < p; i++) {
            se[i] = Math.sqrt(Math.max(0, sandwich.getEntry(i, i)));
        }
        return se;
    }

    /** Full sandwich covariance as a double[][] (same as computeBetaCovariance). */
    private static double[][] covarianceFromSandwich(RealMatrix sandwich) {
        int p = sandwich.getRowDimension();
        double[][] out = new double[p][p];
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                out[i][j] = sandwich.getEntry(i, j);
            }
        }
        return out;
    }

    /**
     * Creates initial beta estimates (all zeros on log scale).
     */
    public static double[] createInitialBeta(int numCoef) {
        return new double[numCoef];
    }

    /**
     * Creates initial beta estimates based on mean counts.
     *
     * @param counts observed counts
     * @param sizeFactors normalization factors
     * @param numCoef number of coefficients
     * @return initial beta estimates
     */
    public static double[] createInitialBetaFromCounts(int[] counts, double[] sizeFactors, int numCoef) {
        // Compute mean of normalized counts: mean(counts / sizeFactors)
        // This matches R's: log(rowMeans(counts(object, normalized=TRUE)))
        double sum = 0.0;
        for (int i = 0; i < counts.length; i++) {
            sum += counts[i] / sizeFactors[i];
        }
        double meanNormalized = sum / counts.length;

        // Initial beta: intercept = log(meanNormalized), others = 0
        double[] beta = new double[numCoef];
        beta[0] = RMath.glog(Math.max(meanNormalized, 0.1)); // Intercept
        // Other coefficients start at 0
        return beta;
    }

    /**
     * R fitNbinomGLMs.R (lines 138-145): when the design is full rank the
     * initial betas come from an OLS fit of log(normalized counts + 0.1):
     * beta_mat = t(solve(R, t(Q) %*% y)) with y = log(norm + 0.1).
     */
    public static double[] createOLSInitialBeta(int[] counts, double[] sizeFactors,
                                                org.apache.commons.math3.linear.RealMatrix designMatrix) {
        if (RQR_INIT) {
            return createOLSInitialBetaQR(counts, sizeFactors, designMatrix);
        }
        int p = designMatrix.getColumnDimension();
        int m = designMatrix.getRowDimension();
        double[] y = new double[m];
        for (int s = 0; s < m; s++) {
            y[s] = RMath.glog(counts[s] / sizeFactors[s] + 0.1);
        }
        double[] xty = new double[p];
        double[][] xtxArr = new double[p][p];
        for (int a = 0; a < p; a++) {
            for (int s = 0; s < m; s++) {
                double xa = designMatrix.getEntry(s, a);
                xty[a] += xa * y[s];
                for (int b = 0; b < p; b++) {
                    xtxArr[a][b] += xa * designMatrix.getEntry(s, b);
                }
            }
        }
        org.apache.commons.math3.linear.RealMatrix xtx =
                org.apache.commons.math3.linear.MatrixUtils.createRealMatrix(xtxArr);
        org.apache.commons.math3.linear.RealVector beta =
                org.deseq2.util.EJMLSolver.solveQR(xtx,
                        org.apache.commons.math3.linear.MatrixUtils.createRealVector(xty));
        double[] out = beta.toArray();
        for (int j = 0; j < p; j++) {
            if (!Double.isFinite(out[j])) {
                out[j] = 0.0;
            }
        }
        return out;
    }

    /**
     * Creates ridge penalty vector (small positive values).
     */
    public static double[] createRidgePenalty(int numCoef) {
        double[] lambda = new double[numCoef];
        for (int i = 0; i < numCoef; i++) {
            lambda[i] = 1e-6; // Small ridge penalty
        }
        return lambda;
    }
}
