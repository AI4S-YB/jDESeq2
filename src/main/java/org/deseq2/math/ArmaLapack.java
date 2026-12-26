package org.deseq2.math;

/**
 * T11 strict: bit-exact ports of the armadillo 10.7.3 Cox-Reid matrix chain
 * of the reference DESeq2.so onto reference netlib LAPACK 3.10.0 / BLAS
 * semantics.
 *
 * The version matters. The Ubuntu binary of DESeq2 1.34.0 (r-bioc-deseq2
 * 1.34.0+dfsg-1, built 2021-11-26) was compiled against r-cran-rcpparmadillo
 * 0.10.7.3.0 (Armadillo 10.7.3, Rcpp 1.0.7, g++ 11.2.0), not against the
 * 0.10.8.1 that is installed now and that the later source packages (ashr,
 * mixsqp, apeglm) were built with. Armadillo is header-only, so DESeq2.so
 * carries 10.7.3 code. The two versions agree on every path the unweighted
 * corpus takes and differ in op_inv::apply_direct: 10.7.3 asks
 * sympd_helper::guess_sympd_anysize (sizes >= 2) before the LU fallback,
 * 10.8.1 asks guess_sympd (sizes >= 4). A 2x2 or 3x3 matrix whose tiny
 * analytic inverse is rejected therefore takes the Cholesky route in the
 * reference and the LU route in 10.8.1; that is reached only when weights or
 * a near-singular design make x'Wx + ridge ill-conditioned.
 *
 * Everything here replicates the rounding order of the DESeq2.cpp expressions
 *  - b = x.t() * (x.each_col() % w_diag)        (xtWx)
 *  - det(b)                                    (armaDet)
 *  - trace(b.i() * db)                         (armaInv + armaTraceProd)
 *  - trace(b_i * db * b_i * db)                (armaInv + armaTraceProd4)
 * as evaluated by armadillo:
 *  - subview_each1_aux::operator_schur materialises x.each_col() % w with
 *    entries fl(x_ij * w_i);
 *  - glue_times -> gemm::apply -> apply_blas_type: reference BLAS dgemm
 *    unless n == p <= 4 (gemm_emul_tinysq, the same sequential sum), and
 *    dgemv for a single column. op_dot::direct_dot_arma (the 2-way split)
 *    is only reached on non-BLAS builds and is kept here for reference;
 *  - fn_trace.hpp: trace(Glue<T1,T2,glue_times>) forms no product and
 *    accumulates the diagonal terms A(k,i)*B(i,k) in two accumulators
 *    (even/odd over i, per k), acc1 + acc2 at the end; a nested Glue such
 *    as trace(A*B*C*D) matches it too, with T1 = ((A*B)*C) evaluated first
 *    (glue_times_redirect<4>);
 *  - op_det::apply / op_inv::apply_direct routing (10.7.3): tiny p <= 4 with
 *    eps guards and the check_val test -> diagmat -> trimat ->
 *    guess_sympd_anysize -> sympd (potrf/potri) -> LU (getrf/getri);
 *  - reference LAPACK: dgetrf2 (recursive partial-pivot LU; dgetrf's small-matrix path), dtrsm, dgemm,
 *    dgemv, dtrmv, dtrti2, dlauu2, dsyrk, dpotrf2 (Cholesky), dgetri
 *    (unblocked), dlaswp, dswap, dscal, idamax, ddot (5-way unrolled).
 *
 * The target BLAS/LAPACK is the Debian reference netlib 3.10.0 build (no FMA,
 * no reassociation), compiled with gfortran -O2 without -ffast-math: every
 * expression evaluates strictly left-associative, which Java mirrors.
 */
public final class ArmaLapack {

    private ArmaLapack() {
    }

    /** double epsilon (op_det/op_inv guard constant). */
    private static final double EPS = 2.220446049250313e-16;

    /** DLAMCH('S') safe minimum for IEEE double. */
    private static final double SFMIN = 2.2250738585072014e-308;

    // ------------------------------------------------------------------
    // armadillo op_dot::direct_dot_arma (non-complex generic version)
    // ------------------------------------------------------------------

    /**
     * op_dot::direct_dot_arma: even-index terms accumulate in val1, odd-index
     * terms in val2, a possible trailing even term joins val1, result is
     * val1 + val2 (one final rounding on the join).
     */
    public static double directDotArma(int n, double[] a, int aOff, double[] b, int bOff) {
        double val1 = 0.0;
        double val2 = 0.0;
        int i = 0;
        int j = 1;
        while (j < n) {
            val1 += a[aOff + i] * b[bOff + i];
            val2 += a[aOff + j] * b[bOff + j];
            i += 2;
            j += 2;
        }
        if (i < n) {
            val1 += a[aOff + i] * b[bOff + i];
        }
        return val1 + val2;
    }

    /** Full-array convenience overload. */
    public static double directDotArma(double[] a, double[] b) {
        return directDotArma(a.length, a, 0, b, 0);
    }

    // ------------------------------------------------------------------
    // armadillo glue_times gemm_emul_large (non-transposed branch)
    // ------------------------------------------------------------------

    /**
     * armadillo Mat*Mat for real doubles (mul_gemm.hpp gemm::apply ->
     * apply_blas_type). Outside the tiny-square case armadillo calls
     * reference BLAS dgemm('N','N'): per column j, per l: TEMP = ALPHA*B(L,J),
     * C(I,J) = C(I,J) + TEMP*A(I,L) — i.e. sequential accumulation over l.
     * The n <= 4 square case uses gemm_emul_tinysq, whose acc is the same
     * left-associated sum. With alpha = 1 the two extra roundings are exact,
     * so one implementation serves both.
     *
     * (op_dot::direct_dot_arma, the 2-way even/odd split, is NOT reached
     * here: glue_times only falls back to gemm_emul on non-BLAS builds.)
     */
    public static double[][] armaMatProd(double[][] a, double[][] b) {
        int m = a.length;
        int kk = a[0].length;
        int n = b[0].length;
        double[][] c = new double[m][n];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) {
                double temp = 0.0;
                for (int l = 0; l < kk; l++) {
                    temp += a[i][l] * b[l][j];
                }
                c[i][j] = temp;
            }
        }
        return c;
    }

    /**
     * trace of a plain matrix (fn_trace.hpp generic overload): the diagonal
     * is summed with the 2-way even/odd split, val1 + val2 at the end.
     *
     * This generic overload is NOT what trace(A*B*C*D) uses: the nested
     * expression is still a Glue<T1,T2,glue_times> and therefore matches the
     * fast path below, with T1 = ((A*B)*C) evaluated into a temporary
     * (glue_times_redirect<4> picks (A*B*C)*D when the storage costs are
     * equal) and T2 = D.
     */
    public static double armaTrace(double[][] a) {
        int n = Math.min(a.length, a[0].length);
        double val1 = 0.0;
        double val2 = 0.0;
        int i = 0;
        int j = 1;
        while (j < n) {
            val1 += a[i][i];
            val2 += a[j][j];
            i += 2;
            j += 2;
        }
        if (i < n) {
            val1 += a[i][i];
        }
        return val1 + val2;
    }

    /**
     * DESeq2.cpp: b = x.t() * (x.each_col() % w).
     *
     * x.each_col() % w first materialises a temporary Mat with entries
     * fl(x(i,j) * w(i)) (subview_each1_aux::operator_schur). x.t() * temp then
     * reaches reference BLAS dgemm('T','N') for n != p (gemm::apply ->
     * apply_blas_type), the tinysq emulation for n == p <= 4, and dgemv('T')
     * for p == 1 — all three accumulate TEMP = TEMP + x(l,i) * temp(l,j) over
     * the samples in order, so the result is the same sum.
     *
     * @param xCols column-major design: xCols[j][i] = x(i,j)
     * @param n     number of samples (rows)
     * @param p     number of coefficients (columns)
     * @param w     diagonal weights, length n
     * @return b as row-major p x p (b[i][j] = b(i,j))
     */
    public static double[][] xtWx(double[][] xCols, int n, int p, double[] w) {
        double[][] temp = new double[n][p];
        for (int i = 0; i < n; i++) {
            double wi = w[i];
            for (int j = 0; j < p; j++) {
                temp[i][j] = xCols[j][i] * wi;
            }
        }
        double[][] b = new double[p][p];
        for (int j = 0; j < p; j++) {
            double[] xj = xCols[j];
            for (int k = 0; k < p; k++) {
                double acc = 0.0;
                for (int i = 0; i < n; i++) {
                    acc += xj[i] * temp[i][k];
                }
                b[j][k] = acc;
            }
        }
        return b;
    }

    // ------------------------------------------------------------------
    // armadillo fn_trace trace(A*B) fast path (non-trans branch)
    // ------------------------------------------------------------------

    /**
     * trace(A*B) fast path: the product is never formed. acc1 accumulates the
     * even-index diagonal-product terms across every k, acc2 the odd-index
     * terms; result is acc1 + acc2 (single final join).
     */
    public static double armaTraceProd(double[][] a, double[][] b) {
        int aNcols = a[0].length;
        int n = Math.min(a.length, b[0].length);
        double acc1 = 0.0;
        double acc2 = 0.0;
        for (int k = 0; k < n; k++) {
            int j;
            for (j = 1; j < aNcols; j += 2) {
                int i = j - 1;
                acc1 += a[k][i] * b[i][k];
                acc2 += a[k][j] * b[j][k];
            }
            int i = j - 1;
            if (i < aNcols) {
                acc1 += a[k][i] * b[i][k];
            }
        }
        return acc1 + acc2;
    }

    /**
     * trace(A*B*C*D) as armadillo evaluates it (the d2log_posterior form
     * trace(b_i * db * b_i * db)): glue_times_redirect<4> forms
     * M = ((A*B)*C) (equal storage costs take the "<=" branch), each
     * product through armaMatProd; the remaining M*D matches the
     * trace(Glue) fast path, so no product is formed for it.
     */
    public static double armaTraceProd4(double[][] a, double[][] b,
                                        double[][] c, double[][] d) {
        return armaTraceProd(armaMatProd(armaMatProd(a, b), c), d);
    }

    // ------------------------------------------------------------------
    // armadillo op_det::apply routing (real matrices)
    // ------------------------------------------------------------------

    /**
     * op_det::apply_direct: tiny p<=4 (guards: |det| in (eps, 1/eps)),
     * then diagmat (product of diagonal), then trimat (same product), then
     * auxlib::det (dgetrf + diagonal product + pivot sign).
     */
    public static double armaDet(int p, double[][] b) {
        if (p <= 4) {
            double detVal = detTinyP(b, p);
            double absDet = Math.abs(detVal);
            if (absDet > EPS && absDet < 1.0 / EPS) {
                return detVal;
            }
            // fallthrough if det_val is suspect
        }
        if (isDiagmat(b, p)) {
            return diagProduct(b, p);
        }
        if (isTriu(b, p) || isTril(b, p)) {
            return diagProduct(b, p);
        }
        return luDet(p, b);
    }

    /** armadillo op_det::apply_tiny verbatim, p = 1..4 (NaN sentinel above 4). */
    public static double detTinyP(double[][] b, int p) {
        switch (p) {
            case 1:
                return b[0][0];
            case 2:
                return b[0][0] * b[1][1] - b[0][1] * b[1][0];
            case 3: {
                double val1 = b[0][0] * (b[2][2] * b[1][1] - b[2][1] * b[1][2]);
                double val2 = b[1][0] * (b[2][2] * b[0][1] - b[2][1] * b[0][2]);
                double val3 = b[2][0] * (b[1][2] * b[0][1] - b[1][1] * b[0][2]);
                return val1 - val2 + val3;
            }
            case 4: {
                double v03_12 = b[0][3] * b[1][2];
                double v02_13 = b[0][2] * b[1][3];
                double v03_11 = b[0][3] * b[1][1];
                double v01_13 = b[0][1] * b[1][3];
                double v02_11 = b[0][2] * b[1][1];
                double v01_12 = b[0][1] * b[1][2];
                double v03_10 = b[0][3] * b[1][0];
                double v00_13 = b[0][0] * b[1][3];
                double v02_10 = b[0][2] * b[1][0];
                double v00_12 = b[0][0] * b[1][2];
                double v01_10 = b[0][1] * b[1][0];
                double v00_11 = b[0][0] * b[1][1];
                double v21_30 = b[2][1] * b[3][0];
                double v22_30 = b[2][2] * b[3][0];
                double v23_30 = b[2][3] * b[3][0];
                double v20_31 = b[2][0] * b[3][1];
                double v22_31 = b[2][2] * b[3][1];
                double v23_31 = b[2][3] * b[3][1];
                double v20_32 = b[2][0] * b[3][2];
                double v21_32 = b[2][1] * b[3][2];
                double v23_32 = b[2][3] * b[3][2];
                double v20_33 = b[2][0] * b[3][3];
                double v21_33 = b[2][1] * b[3][3];
                double v22_33 = b[2][2] * b[3][3];
                return v03_12 * v21_30
                        - v02_13 * v21_30
                        - v03_11 * v22_30
                        + v01_13 * v22_30
                        + v02_11 * v23_30
                        - v01_12 * v23_30
                        - v03_12 * v20_31
                        + v02_13 * v20_31
                        + v03_10 * v22_31
                        - v00_13 * v22_31
                        - v02_10 * v23_31
                        + v00_12 * v23_31
                        + v03_11 * v20_32
                        - v01_13 * v20_32
                        - v03_10 * v21_32
                        + v00_13 * v21_32
                        + v01_10 * v23_32
                        - v00_11 * v23_32
                        - v02_11 * v20_33
                        + v01_12 * v20_33
                        + v02_10 * v21_33
                        - v00_12 * v21_33
                        - v01_10 * v22_33
                        + v00_11 * v22_33;
            }
            default:
                return Double.NaN;
        }
    }

    // ------------------------------------------------------------------
    // armadillo op_inv::apply_direct routing (real matrices)
    // ------------------------------------------------------------------

    /**
     * op_inv::apply_direct of armadillo 10.7.3: tiny p<=4 (det guards +
     * check_val), then diagmat (1/diag; fails on a zero diagonal), then
     * trimat (dtrtri with the zero-diagonal check of DTRTRI), then
     * guess_sympd_anysize -> potrf/potri (any size >= 2), else
     * getrf/getri. Returns null when armadillo would fail (it throws
     * "inv(): matrix is singular" in that case).
     */
    public static double[][] armaInv(int p, double[][] b) {
        if (p <= 4) {
            double[][] inv = invTinyP(b, p);
            if (inv != null) {
                return inv;
            }
            // fallthrough if optimisation failed
        }
        if (isDiagmat(b, p)) {
            // op_inv::apply_diagmat: status = false as soon as one
            // diagonal entry is zero (1/0 is still stored, but the caller
            // resets the result and throws).
            for (int i = 0; i < p; i++) {
                if (b[i][i] == 0.0) {
                    return null;
                }
            }
            double[][] out = new double[p][p];
            for (int i = 0; i < p; i++) {
                out[i][i] = 1.0 / b[i][i];
            }
            return out;
        }
        boolean triu = isTriu(b, p);
        boolean tril = triu ? false : isTril(b, p);
        if (triu || tril) {
            return invTr(p, b, triu);
        }
        double[] inv = invGeneral(p, b);
        return inv == null ? null : toRowMajor(inv, p);
    }

    /**
     * auxlib::inv_tr: DTRTRI(uplo, 'N') — which first scans the diagonal
     * for an exact zero (info > 0, armadillo fails) and otherwise uses the
     * unblocked DTRTI2 — followed by zeroing the other triangle.
     */
    static double[][] invTr(int p, double[][] b, boolean upper) {
        for (int i = 0; i < p; i++) {
            if (b[i][i] == 0.0) {
                return null;
            }
        }
        double[][] out = new double[p][p];
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                boolean keep = upper ? (j >= i) : (j <= i);
                out[i][j] = keep ? b[i][j] : 0.0;
            }
        }
        double[] a = toColMajor(out, p);
        dtrti2(p, upper, a, p, 0);
        return toRowMajor(a, p);
    }

    /** Diagnostics / tests: which op_inv::apply_direct branch is taken. */
    public static String armaInvRoute(int p, double[][] b) {
        if (p <= 4 && invTinyP(b, p) != null) {
            return "tiny";
        }
        if (isDiagmat(b, p)) {
            return "diag";
        }
        boolean triu = isTriu(b, p);
        boolean tril = triu ? false : isTril(b, p);
        if (triu || tril) {
            return triu ? "triu" : "tril";
        }
        if (guessSympdAnySize(p, b)) {
            double[] tmp = toColMajor(b, p);
            return invSympdInPlace(p, tmp) ? "sympd" : "sympd-failed->lu";
        }
        return "lu";
    }

    /**
     * op_inv::apply_tiny_noalias verbatim (armadillo 10.8.1), p = 1..4 with
     * the det_min/det_max guards and the check_val verification; null when
     * armadillo falls back.
     */
    public static double[][] invTinyP(double[][] b, int p) {
        final double detMin = EPS;
        final double detMax = 1.0 / EPS;
        double[][] out = new double[p][p];
        if (p == 1) {
            out[0][0] = 1.0 / b[0][0];
            return out;
        }
        if (p == 2) {
            double detVal = b[0][0] * b[1][1] - b[0][1] * b[1][0];
            double absDet = Math.abs(detVal);
            if (absDet < detMin || absDet > detMax) {
                return null;
            }
            out[0][0] = b[1][1] / detVal;
            out[0][1] = -b[0][1] / detVal;
            out[1][0] = -b[1][0] / detVal;
            out[1][1] = b[0][0] / detVal;
            return out;
        }
        double detVal = detTinyP(b, p);
        double absDet = Math.abs(detVal);
        if (absDet < detMin || absDet > detMax) {
            return null;
        }
        if (p == 3) {
            out[0][0] = (b[2][2] * b[1][1] - b[2][1] * b[1][2]) / detVal;
            out[1][0] = -(b[2][2] * b[1][0] - b[2][0] * b[1][2]) / detVal;
            out[2][0] = (b[2][1] * b[1][0] - b[2][0] * b[1][1]) / detVal;
            out[0][1] = -(b[2][2] * b[0][1] - b[2][1] * b[0][2]) / detVal;
            out[1][1] = (b[2][2] * b[0][0] - b[2][0] * b[0][2]) / detVal;
            out[2][1] = -(b[2][1] * b[0][0] - b[2][0] * b[0][1]) / detVal;
            out[0][2] = (b[1][2] * b[0][1] - b[1][1] * b[0][2]) / detVal;
            out[1][2] = -(b[1][2] * b[0][0] - b[1][0] * b[0][2]) / detVal;
            out[2][2] = (b[1][1] * b[0][0] - b[1][0] * b[0][1]) / detVal;
            double checkVal = b[0][0] * out[0][0] + b[0][1] * out[1][0]
                    + b[0][2] * out[2][0];
            if (Math.abs(1.0 - checkVal) >= 1e-10) {
                return null;
            }
            return out;
        }
        if (p == 4) {
            out[0][0] = (b[1][2] * b[2][3] * b[3][1] - b[1][3] * b[2][2] * b[3][1] + b[1][3] * b[2][1] * b[3][2] - b[1][1] * b[2][3] * b[3][2] - b[1][2] * b[2][1] * b[3][3] + b[1][1] * b[2][2] * b[3][3]) / detVal;
            out[1][0] = (b[1][3] * b[2][2] * b[3][0] - b[1][2] * b[2][3] * b[3][0] - b[1][3] * b[2][0] * b[3][2] + b[1][0] * b[2][3] * b[3][2] + b[1][2] * b[2][0] * b[3][3] - b[1][0] * b[2][2] * b[3][3]) / detVal;
            out[2][0] = (b[1][1] * b[2][3] * b[3][0] - b[1][3] * b[2][1] * b[3][0] + b[1][3] * b[2][0] * b[3][1] - b[1][0] * b[2][3] * b[3][1] - b[1][1] * b[2][0] * b[3][3] + b[1][0] * b[2][1] * b[3][3]) / detVal;
            out[3][0] = (b[1][2] * b[2][1] * b[3][0] - b[1][1] * b[2][2] * b[3][0] - b[1][2] * b[2][0] * b[3][1] + b[1][0] * b[2][2] * b[3][1] + b[1][1] * b[2][0] * b[3][2] - b[1][0] * b[2][1] * b[3][2]) / detVal;
            out[0][1] = (b[0][3] * b[2][2] * b[3][1] - b[0][2] * b[2][3] * b[3][1] - b[0][3] * b[2][1] * b[3][2] + b[0][1] * b[2][3] * b[3][2] + b[0][2] * b[2][1] * b[3][3] - b[0][1] * b[2][2] * b[3][3]) / detVal;
            out[1][1] = (b[0][2] * b[2][3] * b[3][0] - b[0][3] * b[2][2] * b[3][0] + b[0][3] * b[2][0] * b[3][2] - b[0][0] * b[2][3] * b[3][2] - b[0][2] * b[2][0] * b[3][3] + b[0][0] * b[2][2] * b[3][3]) / detVal;
            out[2][1] = (b[0][3] * b[2][1] * b[3][0] - b[0][1] * b[2][3] * b[3][0] - b[0][3] * b[2][0] * b[3][1] + b[0][0] * b[2][3] * b[3][1] + b[0][1] * b[2][0] * b[3][3] - b[0][0] * b[2][1] * b[3][3]) / detVal;
            out[3][1] = (b[0][1] * b[2][2] * b[3][0] - b[0][2] * b[2][1] * b[3][0] + b[0][2] * b[2][0] * b[3][1] - b[0][0] * b[2][2] * b[3][1] - b[0][1] * b[2][0] * b[3][2] + b[0][0] * b[2][1] * b[3][2]) / detVal;
            out[0][2] = (b[0][2] * b[1][3] * b[3][1] - b[0][3] * b[1][2] * b[3][1] + b[0][3] * b[1][1] * b[3][2] - b[0][1] * b[1][3] * b[3][2] - b[0][2] * b[1][1] * b[3][3] + b[0][1] * b[1][2] * b[3][3]) / detVal;
            out[1][2] = (b[0][3] * b[1][2] * b[3][0] - b[0][2] * b[1][3] * b[3][0] - b[0][3] * b[1][0] * b[3][2] + b[0][0] * b[1][3] * b[3][2] + b[0][2] * b[1][0] * b[3][3] - b[0][0] * b[1][2] * b[3][3]) / detVal;
            out[2][2] = (b[0][1] * b[1][3] * b[3][0] - b[0][3] * b[1][1] * b[3][0] + b[0][3] * b[1][0] * b[3][1] - b[0][0] * b[1][3] * b[3][1] - b[0][1] * b[1][0] * b[3][3] + b[0][0] * b[1][1] * b[3][3]) / detVal;
            out[3][2] = (b[0][2] * b[1][1] * b[3][0] - b[0][1] * b[1][2] * b[3][0] - b[0][2] * b[1][0] * b[3][1] + b[0][0] * b[1][2] * b[3][1] + b[0][1] * b[1][0] * b[3][2] - b[0][0] * b[1][1] * b[3][2]) / detVal;
            out[0][3] = (b[0][3] * b[1][2] * b[2][1] - b[0][2] * b[1][3] * b[2][1] - b[0][3] * b[1][1] * b[2][2] + b[0][1] * b[1][3] * b[2][2] + b[0][2] * b[1][1] * b[2][3] - b[0][1] * b[1][2] * b[2][3]) / detVal;
            out[1][3] = (b[0][2] * b[1][3] * b[2][0] - b[0][3] * b[1][2] * b[2][0] + b[0][3] * b[1][0] * b[2][2] - b[0][0] * b[1][3] * b[2][2] - b[0][2] * b[1][0] * b[2][3] + b[0][0] * b[1][2] * b[2][3]) / detVal;
            out[2][3] = (b[0][3] * b[1][1] * b[2][0] - b[0][1] * b[1][3] * b[2][0] - b[0][3] * b[1][0] * b[2][1] + b[0][0] * b[1][3] * b[2][1] + b[0][1] * b[1][0] * b[2][3] - b[0][0] * b[1][1] * b[2][3]) / detVal;
            out[3][3] = (b[0][1] * b[1][2] * b[2][0] - b[0][2] * b[1][1] * b[2][0] + b[0][2] * b[1][0] * b[2][1] - b[0][0] * b[1][2] * b[2][1] - b[0][1] * b[1][0] * b[2][2] + b[0][0] * b[1][1] * b[2][2]) / detVal;
            double checkVal = b[0][0] * out[0][0] + b[0][1] * out[1][0]
                    + b[0][2] * out[2][0] + b[0][3] * out[3][0];
            if (Math.abs(1.0 - checkVal) >= 1e-10) {
                return null;
            }
            return out;
        }
        return null;
    }

    // ------------------------------------------------------------------
    // sympd_helper::guess_sympd / guess_sympd_anysize (armadillo 10.7.3)
    // ------------------------------------------------------------------

    /**
     * sympd_helper::guess_sympd (armadillo 10.7.3, real matrices): the
     * wrapper only analyses square matrices "with size >= 16x16" in 10.7.3
     * (>= 4x4 in 10.8.1). op_inv does not use it, see {@link #guessSympdAnySize}.
     */
    public static boolean guessSympd(int n, double[][] b) {
        if (n < 4) {
            return false;
        }
        return guessSympdWorker(b);
    }

    /**
     * sympd_helper::guess_sympd_anysize (armadillo 10.7.3): the test that
     * op_inv::apply_direct applies before the LU fallback — square matrices
     * of size >= 2x2 pass on to the worker, so 2x2 and 3x3 matrices take the
     * Cholesky route whenever the tiny inverse was rejected.
     */
    static boolean guessSympdAnySize(int n, double[][] b) {
        if (n < 2) {
            return false;
        }
        return guessSympdWorker(b);
    }

    /**
     * guess_sympd_worker: all diagonal entries &gt; 0, then for every pair
     * (j &lt; i): |A_ij| &lt; max_diag, symmetry within tol, and 2|A_ij| &lt;
     * A_ii + A_jj. tol = 100 * eps.
     */
    private static boolean guessSympdWorker(double[][] b) {
        int n = b.length;
        double tol = 100.0 * EPS;

        double maxDiag = 0.0;
        for (int j = 0; j < n; j++) {
            double ajj = b[j][j];
            if (ajj <= 0.0) {
                return false;
            }
            maxDiag = (ajj > maxDiag) ? ajj : maxDiag;
        }

        for (int j = 0; j < n - 1; j++) {
            double ajj = b[j][j];
            for (int i = j + 1; i < n; i++) {
                double aij = b[i][j];
                double aji = b[j][i];
                double aijAbs = Math.abs(aij);
                double ajiAbs = Math.abs(aji);

                if (aijAbs >= maxDiag) {
                    return false;
                }

                double aDelta = Math.abs(aij - aji);
                double aAbsMax = Math.max(aijAbs, ajiAbs);

                if ((aDelta > tol) && (aDelta > (aAbsMax * tol))) {
                    return false;
                }

                double aii = b[i][i];

                if ((aijAbs + aijAbs) >= (aii + ajj)) {
                    return false;
                }
            }
        }

        return true;
    }

    // ------------------------------------------------------------------
    // auxlib::det / auxlib::inv (getrf) and auxlib::inv_sympd (potrf)
    // ------------------------------------------------------------------

    /**
     * auxlib::det: dgetrf (reference NB=64 >= n for CR sizes -> recursive dgetrf2),
     * then val = a(0,0); val *= a(i,i) ascending; sign flips once per pivot
     * position whose ipiv differs; negation if odd.
     */
    public static double luDet(int n, double[][] b) {
        double[] a = toColMajor(b, n);
        int[] ipiv = new int[n];
        int[] info = new int[1];
        dgetrf2(n, n, a, n, 0, ipiv, 0, info);
        double val = a[0];
        for (int i = 1; i < n; i++) {
            val *= a[i * n + i];
        }
        int sign = 1;
        for (int i = 0; i < n; i++) {
            if (i != ipiv[i] - 1) {
                sign *= -1;
            }
        }
        return (sign < 0) ? -val : val;
    }

    /**
     * auxlib::inv routing of armadillo 10.7.3: guess_sympd_anysize ->
     * potrf/potri (in-place on a copy), fallthrough to getrf/getri. Returns
     * null when the LAPACK info flags a singular matrix (armadillo would
     * propagate failure to the caller).
     */
    public static double[] invGeneral(int n, double[][] b) {
        if (guessSympdAnySize(n, b)) {
            double[] tmp = toColMajor(b, n);
            if (invSympdInPlace(n, tmp)) {
                return tmp;
            }
            // fallthrough if optimisation failed
        }
        double[] a = toColMajor(b, n);
        int[] ipiv = new int[n];
        int[] info = new int[1];
        dgetrf2(n, n, a, n, 0, ipiv, 0, info);
        if (info[0] != 0) {
            return null;
        }
        // WORK is indexed 1..n (Fortran), so it needs n+1 slots
        dgetriUnblocked(n, a, n, ipiv, new double[n + 1]);
        return a;
    }

    /** auxlib::inv_sympd: potrf('L'), potri('L'), then A = symmatl(A). */
    static boolean invSympdInPlace(int n, double[] a) {
        int[] info = new int[1];
        dpotrf2L(n, a, n, 0, info);
        if (info[0] != 0) {
            return false;
        }
        dpotriL(n, a);
        // A = symmatl(A): mirror the lower triangle onto the upper. The
        // element (row i, col j), i > j, lives at i + j*n; its upper
        // counterpart (row j, col i) at j + i*n.
        for (int j = 0; j < n; j++) {
            for (int i = j + 1; i < n; i++) {
                a[i * n + j] = a[j * n + i];
            }
        }
        return true;
    }

    // ------------------------------------------------------------------
    // dgetrf2 (recursive partial-pivot LU) — reference LAPACK 3.10.0
    // ------------------------------------------------------------------

    /**
     * DGETRF2, column-major with 1-based pivots. Reference 3.10.0
     * SRC/dgetrf.f:164-180 calls this both for min(m,n) <= NB (NB=64)
     * and for each panel of the blocked algorithm, not DGETF2.
     * This port uses the small-matrix path; the outer blocked DGETRF for
     * min(m,n) > 64 is not implemented here.
     */
    static void dgetrf2(int m, int n, double[] a, int lda, int aOff,
                        int[] ipiv, int ipivOff, int[] info) {
        info[0] = 0;
        if (m == 0 || n == 0) {
            return;
        }
        if (m == 1) {
            ipiv[ipivOff] = 1;
            if (a[aOff] == 0.0) {
                info[0] = 1;
            }
        } else if (n == 1) {
            int i = idamax(m, a, aOff, 1);
            ipiv[ipivOff] = i + 1;
            if (a[aOff + i] != 0.0) {
                if (i != 0) {
                    double temp = a[aOff];
                    a[aOff] = a[aOff + i];
                    a[aOff + i] = temp;
                }
                if (Math.abs(a[aOff]) >= SFMIN) {
                    dscal(m - 1, 1.0 / a[aOff], a, aOff + 1, 1);
                } else {
                    for (int t = 1; t < m; t++) {
                        a[aOff + t] = a[aOff + t] / a[aOff];
                    }
                }
            } else {
                info[0] = 1;
            }
        } else {
            int n1 = Math.min(m, n) / 2;
            int n2 = n - n1;

            // Factor [A11; A21], then apply its pivots to the right panel.
            dgetrf2(m, n1, a, lda, aOff, ipiv, ipivOff, info);
            dlaswp(n2, a, lda, aOff + n1 * lda, 1, n1, ipiv, ipivOff);
            dtrsmLLLNU(n1, n2, a, lda, aOff, a, lda, aOff + n1 * lda);
            dgemmNN(-1.0, m - n1, n2, n1,
                    a, lda, aOff + n1,
                    a, lda, aOff + n1 * lda,
                    1.0, a, lda, aOff + n1 * lda + n1);

            int[] iinfo = new int[1];
            dgetrf2(m - n1, n2, a, lda, aOff + n1 * lda + n1,
                    ipiv, ipivOff + n1, iinfo);
            if (info[0] == 0 && iinfo[0] > 0) {
                info[0] = iinfo[0] + n1;
            }
            for (int t = n1; t < Math.min(m, n); t++) {
                ipiv[ipivOff + t] += n1;
            }
            // Apply the trailing block's pivots to A21 as well.
            dlaswp(n1, a, lda, aOff, n1 + 1, Math.min(m, n), ipiv, ipivOff);
        }
    }

    /** DLASWP forward: rows I1..I2 interchanged per IPIV over n columns. */
    static void dlaswp(int n, double[] a, int lda, int aOff,
                       int i1, int i2, int[] ipiv, int ipivOff) {
        for (int i = i1; i <= i2; i++) {
            int ip = ipiv[ipivOff + i - 1];
            if (ip != i) {
                for (int k = 0; k < n; k++) {
                    int r1 = aOff + k * lda + (i - 1);
                    int r2 = aOff + k * lda + (ip - 1);
                    double temp = a[r1];
                    a[r1] = a[r2];
                    a[r2] = temp;
                }
            }
        }
    }

    /** IDAMAX: index (0-based) of the first element with strictly maximal |x|. */
    static int idamax(int n, double[] x, int xOff, int incx) {
        int best = 0;
        if (n == 1) {
            return 0;
        }
        double dmax = Math.abs(x[xOff]);
        for (int i = 1; i < n; i++) {
            double v = Math.abs(x[xOff + i * incx]);
            if (v > dmax) {
                best = i;
                dmax = v;
            }
        }
        return best;
    }

    /** DSCAL: x(i) = alpha * x(i) sequentially. */
    static void dscal(int n, double alpha, double[] x, int xOff, int incx) {
        for (int i = 0; i < n; i++) {
            x[xOff + i * incx] = alpha * x[xOff + i * incx];
        }
    }

    /** DSWAP over n elements. */
    static void dswap(int n, double[] x, int xOff, int incx,
                      double[] y, int yOff, int incy) {
        for (int i = 0; i < n; i++) {
            int xi = xOff + i * incx;
            int yi = yOff + i * incy;
            double temp = x[xi];
            x[xi] = y[yi];
            y[yi] = temp;
        }
    }

    /**
     * DTRSM('L','L','N','U'): B := inv(L11) * B for unit lower L, alpha = 1.
     * The B(K,J) != 0 skip is part of the reference semantics.
     */
    static void dtrsmLLLNU(int m, int n, double[] a, int lda, int aOff,
                           double[] b, int ldb, int bOff) {
        for (int j = 0; j < n; j++) {
            for (int k = 0; k < m; k++) {
                double bkj = b[bOff + j * ldb + k];
                if (bkj != 0.0) {
                    // NOUNIT = false: no diagonal division
                    for (int i = k + 1; i < m; i++) {
                        b[bOff + j * ldb + i] -= bkj * a[aOff + k * lda + i];
                    }
                }
            }
        }
    }

    /**
     * DTRSM('L','U','N','N'): B := inv(U) * B for non-unit upper U, alpha = 1.
     * Reference order: K descending; B(K,J) is divided by A(K,K) first and
     * the final x(K) is then substituted into the rows above.
     */
    static void dtrsmLUUNN(int m, double[] a, int lda, int aOff,
                           double[] b, int ldb, int bOff) {
        for (int k = m - 1; k >= 0; k--) {
            double bkj = b[bOff + k];
            if (bkj != 0.0) {
                bkj = bkj / a[aOff + k * lda + k];
                b[bOff + k] = bkj;
                for (int i = 0; i < k; i++) {
                    b[bOff + i] -= bkj * a[aOff + k * lda + i];
                }
            }
        }
    }

    /**
     * LAPACK DGESV(A, B) with B = I — R's {@code solve(a)} (solve.default
     * without {@code tol}: La_solve calls dgesv directly and errors on an
     * exactly singular U). dgetrf2 once, then dgetrs per column of the
     * identity: DLASWP, DTRSM('L','L','N','U'), DTRSM('L','U','N','N').
     *
     * @param b square row-major matrix (not modified)
     * @return the inverse, row-major; null if info &gt; 0 (singular)
     */
    public static double[][] dgesvInverse(double[][] b) {
        int n = b.length;
        if (n == 0) {
            return new double[0][];
        }
        double[] a = toColMajor(b, n);
        int[] ipiv = new int[n];
        int[] info = new int[1];
        dgetrf2(n, n, a, n, 0, ipiv, 0, info);
        if (info[0] != 0) {
            return null;
        }
        double[][] x = new double[n][n];
        double[] col = new double[n];
        for (int j = 0; j < n; j++) {
            java.util.Arrays.fill(col, 0.0);
            col[j] = 1.0;
            dlaswp(1, col, 1, 0, 1, n, ipiv, 0);
            dtrsmLLLNU(n, 1, a, n, 0, col, 1, 0);
            dtrsmLUUNN(n, a, n, 0, col, 1, 0);
            for (int i = 0; i < n; i++) {
                x[i][j] = col[i];
            }
        }
        return x;
    }

    /**
     * LAPACK DGESV with one right-hand side — R's {@code solve(a, b)}: dgetrf2
     * LU (dgetrf's path for n &lt;= NB), then dgetrs = DLASWP + DTRSM('L','L',
     * 'N','U') + DTRSM('L','U','N','N'). For a triangular or otherwise
     * well-behaved a this is still the arithmetic R performs (the unit-L step
     * subtracts multiples of zeros, which changes nothing); a textbook
     * row-oriented back-substitution rounds differently.
     *
     * @return x (length n); null if info &gt; 0 (exactly singular U)
     */
    public static double[] dgesvSolve(double[][] aIn, double[] bIn) {
        int n = aIn.length;
        double[] a = toColMajor(aIn, n);
        int[] ipiv = new int[n];
        int[] info = new int[1];
        dgetrf2(n, n, a, n, 0, ipiv, 0, info);
        if (info[0] != 0) {
            return null;
        }
        double[] b = bIn.clone();
        dlaswp(1, b, 1, 0, 1, n, ipiv, 0);
        dtrsmLLLNU(n, 1, a, n, 0, b, 1, 0);
        dtrsmLUUNN(n, a, n, 0, b, 1, 0);
        return b;
    }

    /**
     * DTRSM('R','L','T','N'): B := B * inv(A**T) for lower A with non-unit
     * diagonal, alpha = 1 (used by dpotrf2).
     */
    static void dtrsmRLTN(int m, int n, double[] a, int lda, int aOff,
                          double[] b, int ldb, int bOff) {
        for (int k = 1; k <= n; k++) {
            double temp = 1.0 / a[aOff + (k - 1) * lda + (k - 1)];
            for (int i = 1; i <= m; i++) {
                b[bOff + (k - 1) * ldb + (i - 1)] *= temp;
            }
            for (int j = k + 1; j <= n; j++) {
                double ajk = a[aOff + (k - 1) * lda + (j - 1)];
                if (ajk != 0.0) {
                    for (int i = 1; i <= m; i++) {
                        b[bOff + (j - 1) * ldb + (i - 1)] -=
                                ajk * b[bOff + (k - 1) * ldb + (i - 1)];
                    }
                }
            }
        }
    }

    /**
     * DGEMM('N','N'): C := alpha*A*B + beta*C, reference netlib order:
     * per column j, per l: TEMP = ALPHA*B(L,J); per i: C(I,J) += TEMP*A(I,L).
     */
    static void dgemmNN(double alpha, int m, int n, int k,
                        double[] a, int lda, int aOff,
                        double[] b, int ldb, int bOff,
                        double beta, double[] c, int ldc, int cOff) {
        if (m == 0 || n == 0) {
            return;
        }
        if ((alpha == 0.0 || k == 0) && beta == 1.0) {
            return;
        }
        for (int j = 0; j < n; j++) {
            if (beta == 0.0) {
                for (int i = 0; i < m; i++) {
                    c[cOff + j * ldc + i] = 0.0;
                }
            } else if (beta != 1.0) {
                for (int i = 0; i < m; i++) {
                    c[cOff + j * ldc + i] = beta * c[cOff + j * ldc + i];
                }
            }
            for (int l = 0; l < k; l++) {
                double temp = alpha * b[bOff + j * ldb + l];
                for (int i = 0; i < m; i++) {
                    c[cOff + j * ldc + i] += temp * a[aOff + l * lda + i];
                }
            }
        }
    }

    /**
     * DGEMV('N'): y := alpha*A*x + beta*y; per column j: TEMP = ALPHA*X(J),
     * per i: Y(I) += TEMP*A(I,J).
     */
    static void dgemvN(double alpha, int m, int n,
                       double[] a, int lda, int aOff,
                       double[] x, int xOff,
                       double beta, double[] y, int yOff) {
        if (m == 0 || n == 0 || (alpha == 0.0 && beta == 1.0)) {
            return;
        }
        if (beta != 1.0) {
            if (beta == 0.0) {
                for (int i = 0; i < m; i++) {
                    y[yOff + i] = 0.0;
                }
            } else {
                for (int i = 0; i < m; i++) {
                    y[yOff + i] = beta * y[yOff + i];
                }
            }
        }
        for (int j = 0; j < n; j++) {
            double temp = alpha * x[xOff + j];
            for (int i = 0; i < m; i++) {
                y[yOff + i] += temp * a[aOff + j * lda + i];
            }
        }
    }

    /**
     * DGEMV('T'): y := alpha*A**T*x + beta*y; per column j: TEMP accumulates
     * A(I,J)*X(I) sequentially, Y(J) += ALPHA*TEMP (alpha applied after the
     * sum, one rounding).
     */
    static void dgemvT(double alpha, int m, int n,
                       double[] a, int lda, int aOff,
                       double[] x, int xOff, int incx,
                       double beta, double[] y, int yOff, int incy) {
        if (m == 0 || n == 0 || (alpha == 0.0 && beta == 1.0)) {
            return;
        }
        if (beta != 1.0) {
            for (int j = 0; j < n; j++) {
                y[yOff + j * incy] = (beta == 0.0) ? 0.0 : beta * y[yOff + j * incy];
            }
        }
        for (int j = 0; j < n; j++) {
            double temp = 0.0;
            for (int i = 0; i < m; i++) {
                temp += a[aOff + j * lda + i] * x[xOff + i * incx];
            }
            y[yOff + j * incy] += alpha * temp;
        }
    }

    /** DDOT (incx = incy = 1): 5-way unrolled netlib accumulation. */
    static double ddotNetlib(int n, double[] x, int xOff, double[] y, int yOff) {
        double dtemp = 0.0;
        int m = n % 5;
        if (m != 0) {
            for (int i = 0; i < m; i++) {
                dtemp += x[xOff + i] * y[yOff + i];
            }
            if (n < 5) {
                return dtemp;
            }
        }
        for (int i = m; i < n; i += 5) {
            dtemp = dtemp + x[xOff + i] * y[yOff + i]
                    + x[xOff + i + 1] * y[yOff + i + 1]
                    + x[xOff + i + 2] * y[yOff + i + 2]
                    + x[xOff + i + 3] * y[yOff + i + 3]
                    + x[xOff + i + 4] * y[yOff + i + 4];
        }
        return dtemp;
    }

    // ------------------------------------------------------------------
    // dpotrf2 / dpotri (Cholesky-based inverse) — reference LAPACK 3.10.0
    // ------------------------------------------------------------------

    /** DPOTRF wrapper: NB = 64 >= n for CR sizes -> unblocked dpotrf2, uplo L. */
    static void dpotrf2L(int n, double[] a, int lda, int aOff, int[] info) {
        info[0] = 0;
        if (n == 0) {
            return;
        }
        if (n == 1) {
            double a11 = a[aOff];
            if (a11 <= 0.0 || Double.isNaN(a11)) {
                info[0] = 1;
                return;
            }
            a[aOff] = Math.sqrt(a11);
        } else {
            int n1 = n / 2;
            int n2 = n - n1;

            dpotrf2L(n1, a, lda, aOff, info);
            if (info[0] != 0) {
                return;
            }

            // A21 := A21 * inv(L11**T)
            dtrsmRLTN(n2, n1, a, lda, aOff, a, lda, aOff + n1);

            // A22 := A22 - A21 * A21**T (lower triangle)
            dsyrkLN(-1.0, n2, n1, a, lda, aOff + n1,
                    1.0, a, lda, aOff + n1 * lda + n1);

            dpotrf2L(n2, a, lda, aOff + n1 * lda + n1, info);
            if (info[0] != 0) {
                info[0] += n1;
            }
        }
    }

    /**
     * DSYRK('L','N'): C := alpha*A*A**T + beta*C on the lower triangle;
     * per column j, per l with A(J,L) != 0: TEMP = ALPHA*A(J,L),
     * per I >= J: C(I,J) += TEMP*A(I,L).
     */
    static void dsyrkLN(double alpha, int n, int k,
                        double[] a, int lda, int aOff,
                        double beta, double[] c, int ldc, int cOff) {
        for (int j = 1; j <= n; j++) {
            if (beta == 0.0) {
                for (int i = j; i <= n; i++) {
                    c[cOff + (j - 1) * ldc + (i - 1)] = 0.0;
                }
            } else if (beta != 1.0) {
                for (int i = j; i <= n; i++) {
                    c[cOff + (j - 1) * ldc + (i - 1)] =
                            beta * c[cOff + (j - 1) * ldc + (i - 1)];
                }
            }
            for (int l = 1; l <= k; l++) {
                double ajl = a[aOff + (l - 1) * lda + (j - 1)];
                if (ajl != 0.0) {
                    double temp = alpha * ajl;
                    for (int i = j; i <= n; i++) {
                        c[cOff + (j - 1) * ldc + (i - 1)] +=
                                temp * a[aOff + (l - 1) * lda + (i - 1)];
                    }
                }
            }
        }
    }

    /** DPOTRI('L') = DTRTRI('L') + DLAUUM('L'). */
    static void dpotriL(int n, double[] a) {
        dtrti2(n, false, a, n, 0);
        dlauu2L(n, a, n, 0);
    }

    /**
     * DTRTI2 for uplo U (dgetri path) or L (dpotri path), non-unit diagonal.
     * U: ascending j; L: descending j; DTRMV then DSCAL by -inv(diag).
     */
    static void dtrti2(int n, boolean upper, double[] a, int lda, int aOff) {
        if (upper) {
            for (int j = 1; j <= n; j++) {
                int jj = aOff + (j - 1) * lda + (j - 1);
                a[jj] = 1.0 / a[jj];
                double ajj = -a[jj];
                // DTRMV('U','N', non-unit, J-1, A, col j rows 1..j-1)
                dtrmvU(j - 1, a, lda, aOff, a, aOff + (j - 1) * lda);
                dscal(j - 1, ajj, a, aOff + (j - 1) * lda, 1);
            }
        } else {
            for (int j = n; j >= 1; j--) {
                int jj = aOff + (j - 1) * lda + (j - 1);
                a[jj] = 1.0 / a[jj];
                double ajj = -a[jj];
                if (j < n) {
                    // DTRMV('L','N', non-unit, N-J, A(J+1,J+1), col j rows j+1..n)
                    dtrmvL(n - j, a, lda, aOff + j * lda + j,
                            a, aOff + (j - 1) * lda + j);
                    dscal(n - j, ajj, a, aOff + (j - 1) * lda + j, 1);
                }
            }
        }
    }

    /** DTRMV('U','N', non-unit, n, A, x): x := U*x with the zero skip. */
    static void dtrmvU(int n, double[] a, int lda, int aOff, double[] x, int xOff) {
        for (int j = 1; j <= n; j++) {
            double xj = x[xOff + j - 1];
            if (xj != 0.0) {
                for (int i = 1; i <= j - 1; i++) {
                    x[xOff + i - 1] += xj * a[aOff + (j - 1) * lda + (i - 1)];
                }
                x[xOff + j - 1] = x[xOff + j - 1] * a[aOff + (j - 1) * lda + (j - 1)];
            }
        }
    }

    /** DTRMV('L','N', non-unit, n, A, x): x := L*x, descending, zero skip. */
    static void dtrmvL(int n, double[] a, int lda, int aOff, double[] x, int xOff) {
        for (int j = n; j >= 1; j--) {
            double xj = x[xOff + j - 1];
            if (xj != 0.0) {
                for (int i = n; i >= j + 1; i--) {
                    x[xOff + i - 1] += xj * a[aOff + (j - 1) * lda + (i - 1)];
                }
                x[xOff + j - 1] = x[xOff + j - 1] * a[aOff + (j - 1) * lda + (j - 1)];
            }
        }
    }

    /** DLAUU2('L'): A := inv(L)**T * inv(L) in place (unblocked). */
    static void dlauu2L(int n, double[] a, int lda, int aOff) {
        for (int i = 1; i <= n; i++) {
            double aii = a[aOff + (i - 1) * lda + (i - 1)];
            if (i < n) {
                // A(I,I) = DDOT(N-I+1, col I from I, col I from I)
                int xOff = aOff + (i - 1) * lda + (i - 1);
                a[aOff + (i - 1) * lda + (i - 1)] =
                        ddotNetlib(n - i + 1, a, xOff, a, xOff);
                // DGEMV('T', N-I, I-1, ONE, A(I+1,1), A(I+1,I), AII, A(I,1)):
                // the submatrix starts at row I (0-based i), column 0; X is
                // A(I+1,I) = row i, column i-1; Y is A(I,1) = row i-1 with
                // stride LDA (one element per column).
                dgemvT(1.0, n - i, i - 1,
                        a, lda, aOff + i,
                        a, aOff + (i - 1) * lda + i, 1,
                        aii, a, aOff + (i - 1), lda);
            } else {
                // DSCAL(I, AII, A(I,1), LDA): row I, columns 1..I
                for (int t = 0; t < i; t++) {
                    int idx = aOff + (i - 1) + t * lda;
                    a[idx] = aii * a[idx];
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // dgetri unblocked (dtrtri U + dgemv sweep + column swaps)
    // ------------------------------------------------------------------

    /**
     * DGETRI unblocked: NB = 64 >= n for CR sizes, so dgetri always takes
     * the unblocked code: dtrtri('U'), then per column j (descending)
     * extract L below the diagonal into WORK, zero it, and solve
     * inv(A)(1..n, j) -= inv(U)(1..n, j+1..n) * L(j+1..n, j) via DGEMV('N')
     * with alpha=-1, beta=1; finally apply the column interchanges from
     * IPIV in descending order.
     */
    static void dgetriUnblocked(int n, double[] a, int lda, int[] ipiv, double[] work) {
        dtrti2(n, true, a, lda, 0);

        for (int j = n; j >= 1; j--) {
            // copy current column of L to WORK and replace with zeros
            for (int i = j + 1; i <= n; i++) {
                work[i] = a[(j - 1) * lda + (i - 1)];
                a[(j - 1) * lda + (i - 1)] = 0.0;
            }
            if (j < n) {
                dgemvN(-1.0, n, n - j,
                        a, lda, (j) * lda,        // A(1, J+1)
                        work, j + 1,              // WORK(J+1)
                        1.0, a, (j - 1) * lda);   // A(1, J)
            }
        }

        for (int j = n - 1; j >= 1; j--) {
            int jp = ipiv[j - 1];
            if (jp != j) {
                dswap(n, a, (j - 1) * lda, 1, a, (jp - 1) * lda, 1);
            }
        }
    }

    // ------------------------------------------------------------------
    // structural checks (armadillo trimat_helper / Mat::is_diagmat)
    // ------------------------------------------------------------------

    /** Mat::is_diagmat: every off-diagonal element exactly zero. */
    static boolean isDiagmat(double[][] b, int n) {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                if (i != j && b[i][j] != 0.0) {
                    return false;
                }
            }
        }
        return true;
    }

    /** trimat_helper::is_triu: strictly lower part exactly zero (N >= 2). */
    static boolean isTriu(double[][] b, int n) {
        if (n < 2) {
            return false;
        }
        for (int j = 0; j < n - 1; j++) {
            for (int i = j + 1; i < n; i++) {
                if (b[i][j] != 0.0) {
                    return false;
                }
            }
        }
        return true;
    }

    /** trimat_helper::is_tril: strictly upper part exactly zero (N >= 2). */
    static boolean isTril(double[][] b, int n) {
        if (n < 2) {
            return false;
        }
        for (int j = 1; j < n; j++) {
            for (int i = 0; i < j; i++) {
                if (b[i][j] != 0.0) {
                    return false;
                }
            }
        }
        return true;
    }

    /** apply_diagmat / apply_trimat det: product of the diagonal from 1. */
    static double diagProduct(double[][] b, int n) {
        double val = 1.0;
        for (int i = 0; i < n; i++) {
            val *= b[i][i];
        }
        return val;
    }

    // ------------------------------------------------------------------
    // storage conversion
    // ------------------------------------------------------------------

    static double[] toColMajor(double[][] b, int n) {
        double[] a = new double[n * n];
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                a[j * n + i] = b[i][j];
            }
        }
        return a;
    }

    static double[][] toRowMajor(double[] a, int n) {
        double[][] b = new double[n][n];
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                b[i][j] = a[j * n + i];
            }
        }
        return b;
    }
}
