package org.deseq2.math;

/**
 * Bit-exact pure-Java ports of the linear algebra used by R DESeq2:
 *
 *  - LINPACK DQRDC2 (dqrdc2.f, R 4.1.2 appl/): the qr() factorization used by
 *    roughDispEstimate's linearModelMu (Householder with the modified pivot
 *    rule, norm drift tracking, qraux = 1+diag storage convention).
 *  - DQRSL qyvec (dqrsl.f): Q*y application used by qr.Q.
 *  - LAPACK DGEQR2 + DORG2R + DTRTRS (lapack 3.10 SRC/): the unblocked economy
 *    QR used by fitBeta's qr_econ (armadillo qr_econ delegates to LAPACK
 *    dgeqrf/dorgqr, which for our sizes fall back to these unblocked
 *    routines) — IRLS augmented solve + triangular solve.
 *  - DNRM2 (LAPACK 3.10.0 BLAS/SRC/dnrm2.f90): the three-way classification
 *    norm both stacks call (NOT the classic scaled two-pass dnrm2.f).
 *
 * All ports preserve the original loop orders and scaling expressions so the
 * floating-point results match the Fortran originals at ULP level.
 */
public final class LinpackRef {

    private LinpackRef() {
    }

    // ------------------------------------------------------------------
    // DNRM2 (LAPACK 3.10.0 BLAS/SRC/dnrm2.f90, Anderson & Reyes)
    //
    // The reference BLAS shipped with LAPACK 3.10 (and therefore Debian's
    // libblas3, which R links) builds the Fortran 90 variant of DNRM2, not
    // the classic scaled two-pass dnrm2.f. It classifies each element as
    // big (> 2^486), small (< 2^-511) or medium and accumulates
    // sumsq += x**2 directly in double precision:
    //     amed = amed + ax**2 ;  DNRM2 = scl*sqrt(sumsq)
    // The scaled two-pass form differs from this in the last bit, which is
    // what threw dqrdc2's Householder reflectors off by 1 ulp.
    // ------------------------------------------------------------------
    /** tsml = radix**ceiling((minexponent - 1)/2) = 2^-511 */
    private static final double DNRM2_TSML = StrictMath.pow(2.0, -511);
    /** tbig = radix**floor((maxexponent - digits + 1)/2) = 2^486 */
    private static final double DNRM2_TBIG = StrictMath.pow(2.0, 486);
    private static final double DNRM2_SSML = StrictMath.pow(2.0, 511);
    private static final double DNRM2_SBIG = StrictMath.pow(2.0, -486);

    public static double dnrm2(double[] x, int offset, int n) {
        if (n <= 0) {
            return 0.0;
        }
        double scl = 1.0;
        double sumsq = 0.0;
        boolean notbig = true;
        double asml = 0.0;
        double amed = 0.0;
        double abig = 0.0;
        for (int i = 0; i < n; i++) {
            double ax = StrictMath.abs(x[offset + i]);
            if (ax > DNRM2_TBIG) {
                double t = ax * DNRM2_SBIG;
                abig += t * t;
                notbig = false;
            } else if (ax < DNRM2_TSML) {
                if (notbig) {
                    double t = ax * DNRM2_SSML;
                    asml += t * t;
                }
            } else {
                amed += ax * ax;
            }
        }
        if (abig > 0.0) {
            if (amed > 0.0 || amed > Double.MAX_VALUE || amed != amed) {
                double t = amed * DNRM2_SBIG;
                abig += t * DNRM2_SBIG;
            }
            scl = 1.0 / DNRM2_SBIG;
            sumsq = abig;
        } else if (asml > 0.0) {
            if (amed > 0.0 || amed > Double.MAX_VALUE || amed != amed) {
                amed = StrictMath.sqrt(amed);
                asml = StrictMath.sqrt(asml) / DNRM2_SSML;
                double ymin;
                double ymax;
                if (asml > amed) {
                    ymin = amed;
                    ymax = asml;
                } else {
                    ymin = asml;
                    ymax = amed;
                }
                scl = 1.0;
                sumsq = ymax * ymax * (1.0 + (ymin / ymax) * (ymin / ymax));
            } else {
                scl = 1.0 / DNRM2_SSML;
                sumsq = asml;
            }
        } else {
            scl = 1.0;
            sumsq = amed;
        }
        return scl * StrictMath.sqrt(sumsq);
    }

    // ------------------------------------------------------------------
    // DLAPY2 (dlapy2.f)
    // ------------------------------------------------------------------
    public static double dlapy2(double x, double y) {
        // LAPACK DLAPY2: W = max(|x|,|y|), Z = min(|x|,|y|),
        // result = W * sqrt(1 + (Z/W)^2). The previous version used |y|
        // in place of Z — exact whenever |y| <= |x| and wrong by a factor
        // up to sqrt(2) otherwise.
        double xa = StrictMath.abs(x);
        double ya = StrictMath.abs(y);
        double w = StrictMath.max(xa, ya);
        double z = StrictMath.min(xa, ya);
        if (w == 0.0) {
            return 0.0;
        }
        return w * StrictMath.sqrt(1.0 + (z / w) * (z / w));
    }

    // ------------------------------------------------------------------
    // LINPACK DQRDC2: Householder QR with the modified pivot rule.
    // a: n x p row-major, modified in place. Fills qraux, jpvt (0-based).
    // Returns rank k. Storage convention matches R's qr$qr/qraux exactly:
    // qraux(l) = 1 + diag (the "plus one" form), x(l,l) = -norm.
    // ------------------------------------------------------------------
    public static int dqrdc2(double[][] a, int n, int p, double tol,
                             double[] qraux, int[] jpvt, double[][] work) {
        for (int j = 0; j < p; j++) {
            double[] col = new double[n];
            for (int i = 0; i < n; i++) {
                col[i] = a[i][j];
            }
            qraux[j] = dnrm2(col, 0, n);
            work[j][0] = qraux[j];
            work[j][1] = qraux[j];
            if (work[j][1] == 0.0) {
                work[j][1] = 1.0;
            }
        }

        int lup = StrictMath.min(n, p);
        int k = p + 1;
        for (int l = 0; l < lup; l++) {
            // cycle columns l..p left until a non-negligible column is found
            boolean rotated;
            do {
                rotated = false;
                if (l + 1 >= k || qraux[l] >= work[l][1] * tol) {
                    break;
                }
                int lp1 = l + 1;
                for (int i = 0; i < n; i++) {
                    double t = a[i][l];
                    for (int j = lp1; j < p; j++) {
                        a[i][j - 1] = a[i][j];
                    }
                    a[i][p - 1] = t;
                }
                int i = jpvt[l];
                double t = qraux[l];
                double tt = work[l][0];
                double ttt = work[l][1];
                for (int j = lp1; j < p; j++) {
                    jpvt[j - 1] = jpvt[j];
                    qraux[j - 1] = qraux[j];
                    work[j - 1][0] = work[j][0];
                    work[j - 1][1] = work[j][1];
                }
                jpvt[p - 1] = i;
                qraux[p - 1] = t;
                work[p - 1][0] = tt;
                work[p - 1][1] = ttt;
                k = k - 1;
                rotated = true;
            } while (rotated);

            if (l == n - 1) {
                continue;
            }

            // Householder for column l
            double[] vl = new double[n - l];
            for (int i = 0; i < n - l; i++) {
                vl[i] = a[l + i][l];
            }
            double nrmxl = dnrm2(vl, 0, n - l);
            if (nrmxl == 0.0) {
                continue;
            }
            if (a[l][l] != 0.0) {
                nrmxl = (a[l][l] > 0) ? nrmxl : -nrmxl;
            }
            double inv = 1.0 / nrmxl;
            for (int i = 0; i < n - l; i++) {
                vl[i] *= inv;
                a[l + i][l] = vl[i];
            }
            a[l][l] = 1.0 + a[l][l];

            int lp1 = l + 1;
            if (p >= lp1) {
                // R's daxpy uses the STORED column x(l,l..n) — whose first
                // entry is 1+v0 ("plus one" form) — as the reflector vector;
                // the local normalized vl (v[0] = v0) is a different vector
                // and produced a different R factor.
                for (int j = lp1; j < p; j++) {
                    double d = 0.0;
                    for (int i = 0; i < n - l; i++) {
                        d += a[l + i][l] * a[l + i][j];
                    }
                    double t = -d / a[l][l];
                    for (int i = 0; i < n - l; i++) {
                        a[l + i][j] += t * a[l + i][l];
                    }
                    if (qraux[j] != 0.0) {
                        double ratio = StrictMath.abs(a[l][j]) / qraux[j];
                        double tt = 1.0 - ratio * ratio;
                        tt = StrictMath.max(tt, 0.0);
                        if (StrictMath.abs(tt) < 1e-6) {
                            double[] tail = new double[n - l - 1];
                            for (int i = 0; i < n - l - 1; i++) {
                                tail[i] = a[l + 1 + i][j];
                            }
                            qraux[j] = dnrm2(tail, 0, n - l - 1);
                            work[j][0] = qraux[j];
                        } else {
                            qraux[j] = qraux[j] * StrictMath.sqrt(tt);
                        }
                    }
                }
            }

            qraux[l] = a[l][l];
            a[l][l] = -nrmxl;
        }
        k = StrictMath.min(k - 1, n);
        return k;
    }

    // ------------------------------------------------------------------
    // DQRSL qyvec: Q * y for the DQRDC2 representation (modifies the stored
    // diagonal temporarily, restored on exit — same as Fortran).
    // ------------------------------------------------------------------
    public static double[] dqrdc2Qy(double[][] xStored, double[] qraux, double[] y) {
        int n = y.length;
        int p = qraux.length;
        double[] qy = y.clone();
        int ju = StrictMath.min(p, n - 1);
        for (int jj = 1; jj <= ju; jj++) {
            int j = ju - jj;
            if (qraux[j] == 0.0) {
                continue;
            }
            double temp = xStored[j][j];
            xStored[j][j] = qraux[j];
            double d = 0.0;
            for (int i = j; i < n; i++) {
                d += xStored[i][j] * qy[i];
            }
            double t = -d / xStored[j][j];
            for (int i = j; i < n; i++) {
                qy[i] += t * xStored[i][j];
            }
            xStored[j][j] = temp;
        }
        return qy;
    }

    // ------------------------------------------------------------------
    // DTRSM Left/Upper/No-trans/Non-unit: B := inv(A) * B, in place (A is a
    // p x p upper triangular matrix). Reference BLAS walks J = N..1 for the
    // upper case, i.e. exactly dtrtrsUpper applied to each right-hand side.
    // (The former ascending loop was the lower-triangular order and did not
    // invert an upper triangular factor.)
    // ------------------------------------------------------------------
    public static void dtrsmUpper(double[][] a, double[][] b, int m, int nrhs) {
        for (int j = 0; j < nrhs; j++) {
            double[] col = new double[m];
            for (int i = 0; i < m; i++) {
                col[i] = b[i][j];
            }
            dtrtrsUpper(a, col, m);
            for (int i = 0; i < m; i++) {
                b[i][j] = col[i];
            }
        }
    }

    // ------------------------------------------------------------------
    // LAPACK DGEQR2: unblocked Householder QR, LAPACK convention.
    // a: m x n row-major, modified in place; returns tau (length min(m,n)).
    // On exit the upper triangle holds R (negative diagonals) and the strict
    // lower triangle holds the scaled Householder vectors.
    // ------------------------------------------------------------------
    public static double[] dgeqr2(double[][] a, int m, int n) {
        int k = StrictMath.min(m, n);
        double[] tau = new double[k];
        for (int i = 0; i < k; i++) {
            // DLARFG(M-I+1, A(I,I), A(I+1:M, I)) — operates IN PLACE on the column
            double alpha = a[i][i];
            int nv = m - i;
            double[] v = new double[nv]; // v(0)=alpha placeholder, v(1:)=subdiagonal
            v[0] = alpha;
            for (int r = 1; r < nv; r++) {
                v[r] = a[i + r][i];
            }
            double[] tg = dlarfgInPlace(v); // v[0] = beta, v[1:] scaled
            double tauI = tg[0];
            tau[i] = tauI; // the update loop used the local but never stored it
            double beta = tg[1];
            a[i][i] = beta;
            for (int r = 1; r < nv; r++) {
                a[i + r][i] = v[r];
            }

            if (i < n - 1) {
                // DLARF('Left', M-I+1, N-I, v, tau): rows i..m-1, cols i+1..n-1
                double aii = a[i][i];
                a[i][i] = 1.0;
                for (int j = i + 1; j < n; j++) {
                    double acc = 0.0;
                    for (int r = 0; r < nv; r++) {
                        acc += a[i + r][i] * a[i + r][j];
                    }
                    acc *= tauI;
                    for (int r = 0; r < nv; r++) {
                        a[i + r][j] -= acc * a[i + r][i];
                    }
                }
                a[i][i] = aii;
            }
        }
        return tau;
    }

    /**
     * DLARFG port operating on the assembled vector v (v[0]=alpha, v[1:]=x).
     * On return v[0] = beta and v[1:] are the scaled x — the caller stores
     * them into the factorization. Returns {tau, beta}.
     */
    public static double[] dlarfgInPlace(double[] v) {
        int n = v.length;
        double tau;
        if (n <= 1) {
            tau = 0.0;
            return new double[]{tau, v[0]};
        }
        double[] x = new double[n - 1];
        System.arraycopy(v, 1, x, 0, n - 1);
        double xnorm = dnrm2(x, 0, n - 1);

        if (xnorm == 0.0) {
            tau = 0.0;
            return new double[]{tau, v[0]};
        }

        double alpha = v[0];
        double beta = -StrictMath.copySign(dlapy2(alpha, xnorm), alpha);
        double safmin = Double.MIN_NORMAL / 0x1p-53; // DLAMCH('S') / DLAMCH('E')
        int knt = 0;
        if (StrictMath.abs(beta) < safmin) {
            double rsafmn = 1.0 / safmin;
            do {
                knt++;
                for (int i = 1; i < n; i++) {
                    x[i - 1] *= rsafmn;
                }
                beta *= rsafmn;
                alpha *= rsafmn;
            } while (StrictMath.abs(beta) < safmin && knt < 20);
            // Recompute the norm of the scaled tail, not the original v.
            xnorm = dnrm2(x, 0, n - 1);
            beta = -StrictMath.copySign(dlapy2(alpha, xnorm), alpha);
        }
        tau = (beta - alpha) / beta;
        // LAPACK DLARFG: SCAL = ONE/(ALPHA-BETA) — the previous
        // (alpha-beta)/beta mis-scaled every reflector.
        double scal = 1.0 / (alpha - beta);
        for (int i = 1; i < n; i++) {
            v[i] = x[i - 1] * scal;
        }
        for (int j = 0; j < knt; j++) {
            beta *= safmin;
        }
        alpha = beta;
        return new double[]{tau, beta};
    }

    // ------------------------------------------------------------------
    // LAPACK DORG2R (3.10 reference, verbatim): columns 1..K KEEP the
    // dgeqr2 reflector data (nothing is initialised — only k+1:n would be,
    // and N==K for the economy case). Descending I=K..1: apply H(I) to
    // columns I+1..N when I<N, DSCAL the subcolumn by -tau, diagonal
    // A(I,I) = 1 - tau, zero the column above the diagonal.
    // ------------------------------------------------------------------
    public static void dorg2r(double[][] a, int m, int k, double[] tau) {
        for (int i = k - 1; i >= 0; i--) {
            if (i < k - 1) {
                a[i][i] = 1.0;
                for (int j = i + 1; j < k; j++) {
                    double acc = 0.0;
                    for (int r = i; r < m; r++) {
                        acc += a[r][i] * a[r][j];
                    }
                    acc *= tau[i];
                    for (int r = i; r < m; r++) {
                        a[r][j] -= acc * a[r][i];
                    }
                }
            }
            if (i < m - 1) {
                for (int r = i + 1; r < m; r++) {
                    a[r][i] *= -tau[i];
                }
            }
            a[i][i] = 1.0 - tau[i];
            for (int l = 0; l < i; l++) {
                a[l][i] = 0.0;
            }
        }
    }

    // ------------------------------------------------------------------
    // LAPACK DGESV (dgetf2 unblocked partial-pivot LU + dgetrs solve),
    // for p > 4 where armadillo's tiny analytic inverse does not apply.
    // a: n x n (destroyed), b: length n (overwritten with the solution).
    // ------------------------------------------------------------------
    public static void gesv(double[][] a, double[] b, int n) {
        int[] piv = new int[n];
        // dgetf2
        for (int j = 0; j < n; j++) {
            // idamax on column j, rows j..n-1
            int pivot = j;
            double max = Math.abs(a[j][j]);
            for (int i = j + 1; i < n; i++) {
                double v = Math.abs(a[i][j]);
                if (v > max) {
                    max = v;
                    pivot = i;
                }
            }
            piv[j] = pivot;
            if (pivot != j) {
                double[] tmp = a[j];
                a[j] = a[pivot];
                a[pivot] = tmp;
                double tb = b[j];
                b[j] = b[pivot];
                b[pivot] = tb;
            }
            if (a[j][j] != 0.0) {
                for (int i = j + 1; i < n; i++) {
                    a[i][j] /= a[j][j];
                }
            }
            for (int i2 = j + 1; i2 < n; i2++) {
                double f = a[i2][j];
                if (f != 0.0) {
                    for (int c = j + 1; c < n; c++) {
                        a[i2][c] -= f * a[j][c];
                    }
                }
            }
        }
        // dgetrs: laswp (already applied inline), L unit solve, U solve
        for (int i = 1; i < n; i++) {
            double acc = b[i];
            for (int j = 0; j < i; j++) {
                acc -= a[i][j] * b[j];
            }
            b[i] = acc;
        }
        for (int i = n - 1; i >= 0; i--) {
            double acc = b[i];
            for (int j = i + 1; j < n; j++) {
                acc -= a[i][j] * b[j];
            }
            b[i] = acc / a[i][i];
        }
    }

    // ------------------------------------------------------------------
    // LAPACK DTRTRS('U','N','N'), the unblocked loop armadillo's
    // solve_trimat_fast / solve_trimat_rcond reach for n <= nb:
    //   scan the diagonal first (a zero makes dtrtrs return info = J unsolved),
    //   then for J = N..1: X(J) = X(J) / A(J,J); DAXPY(J-1, -X(J), A(1,J), X).
    // The previous version walked J ascending, which is the forward
    // substitution of a LOWER triangular factor: for an upper triangular R it
    // does not solve R x = b at all (it sent the IRLS of fitBeta off in the
    // wrong direction). It had no caller, so nothing else was affected.
    // ------------------------------------------------------------------
    public static double[] dtrtrsUpper(double[][] r, double[] b, int n) {
        for (int j = 0; j < n; j++) {
            if (r[j][j] == 0.0) {
                throw new ArithmeticException("dtrtrs: zero diagonal at index " + j);
            }
        }
        for (int j = n - 1; j >= 0; j--) {
            if (b[j] != 0.0) {
                b[j] = b[j] / r[j][j];
                for (int i = 0; i < j; i++) {
                    b[i] = b[i] + (-b[j]) * r[i][j];
                }
            }
        }
        return b;
    }

    // ------------------------------------------------------------------
    // R appl dqrls.f: the LINPACK solve behind glm.fit's .Call(C_Cdqrls).
    // dqrdc2 (pivoted, plus-one qraux) then dqrsl's job = 1110 path:
    //  - qty = Q'y via ASCENDING Householder applications,
    //  - b = first k of qty, descending back-substitution over the pivoted R
    //    (a zero on R's diagonal makes dqrsl set info and stop — dqrls
    //    ignores it, so no exception is raised here),
    //  - b is all zero when the rank is 0 (dqrls.f's kk..p zeroing loop).
    // x: n x p row-major, destroyed in place (dqrdc2 output).
    // ------------------------------------------------------------------

    /** The pieces of R's {@code .Call(C_Cdqrls, x, y, tol)} that glm.fit consumes. */
    public static final class Dqrls {
        /** least-squares coefficients in PIVOT order, length p; 0 beyond the rank */
        public final double[] coefficients;
        public final int rank;
        /** 0-based column permutation */
        public final int[] pivot;
        /** dqrsl info: 1-based index of a zero on R's diagonal (0 = none) */
        public final int info;

        Dqrls(double[] coefficients, int rank, int[] pivot, int info) {
            this.coefficients = coefficients;
            this.rank = rank;
            this.pivot = pivot;
            this.info = info;
        }

        /** coefficients mapped back to the original columns (0 beyond the rank) */
        public double[] unpivotedCoefficients() {
            double[] coef = new double[coefficients.length];
            for (int j = 0; j < rank; j++) {
                coef[pivot[j]] = coefficients[j];
            }
            return coef;
        }
    }

    public static Dqrls dqrls(double[][] x, int n, int p, double[] y, double tol) {
        double[] qraux = new double[p];
        int[] jpvt = new int[p];
        for (int j = 0; j < p; j++) {
            jpvt[j] = j; // LINPACK contract: caller initializes the pivot vector
        }
        double[][] work = new double[p][2];
        int k = dqrdc2(x, n, p, tol, qraux, jpvt, work);

        double[] out = new double[p];
        int info = 0;
        if (k > 0) {
            int ju = StrictMath.min(k, n - 1);
            double[] qty = y.clone();
            for (int j = 0; j < ju; j++) {
                if (qraux[j] != 0.0) {
                    double temp = x[j][j];
                    x[j][j] = qraux[j];
                    double d = 0.0;
                    for (int i = j; i < n; i++) {
                        d += x[i][j] * qty[i];
                    }
                    double t = -d / x[j][j];
                    for (int i = j; i < n; i++) {
                        qty[i] += t * x[i][j];
                    }
                    x[j][j] = temp;
                }
            }
            System.arraycopy(qty, 0, out, 0, k);
            for (int jj = 1; jj <= k; jj++) {
                int j = k - jj;
                if (x[j][j] == 0.0) {
                    info = j + 1;
                    break;
                }
                out[j] = out[j] / x[j][j];
                if (j != 0) {
                    double t = -out[j];
                    for (int i = 0; i < j; i++) {
                        out[i] = out[i] + t * x[i][j];
                    }
                }
            }
        }
        return new Dqrls(out, k, jpvt, info);
    }

    /**
     * dqrls coefficients in ORIGINAL column order. Raises when dqrsl found a
     * zero on R's diagonal (the locfit caller relied on that).
     */
    public static double[] dqrlsCoef(double[][] x, int n, int p, double[] y, double tol) {
        Dqrls r = dqrls(x, n, p, y, tol);
        if (r.info != 0) {
            throw new RuntimeException("dqrls: singular R at " + (r.info - 1));
        }
        return r.unpivotedCoefficients();
    }
}
