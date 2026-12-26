package org.deseq2.util;

import dev.ludovic.netlib.blas.BLAS;
import dev.ludovic.netlib.blas.DeseqJavaBLAS;
import dev.ludovic.netlib.lapack.LAPACK;
import dev.ludovic.netlib.lapack.DeseqJavaLAPACK;
import org.netlib.util.intW;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;

/**
 * Matrix solver using pure Java BLAS/LAPACK implementations.
 * Backend selection bypasses native discovery rather than relying on a failed load.
 */
public class NetlibSolver {

    // Even JavaBLAS/JavaLAPACK factories probe JNI in ludovic 3.0.4.
    private static final BLAS blas = DeseqJavaBLAS.getInstance();
    private static final LAPACK lapack = DeseqJavaLAPACK.getInstance();

    /**
     * Computes sandwich variance estimator using pure Java LAPACK and BLAS.
     * Formula: sigma = (A + ridge)^-1 * A * (A + ridge)^-1
     */
    public static RealMatrix computeSandwichVariance(RealMatrix A, RealMatrix ridge) {
        int n = A.getRowDimension();

        // Convert to column-major format (Fortran order) as LAPACK expects
        double[] A_data = toColumnMajor(A);
        double[] ridge_data = toColumnMajor(ridge);

        // Compute A + ridge
        double[] A_plus_ridge = new double[n * n];
        for (int i = 0; i < n * n; i++) {
            A_plus_ridge[i] = A_data[i] + ridge_data[i];
        }

        // Compute (A + ridge)^-1 using LAPACK DGETRF + DGETRI
        double[] inv = invertMatrix(A_plus_ridge, n);

        // Compute inv * A using BLAS DGEMM
        double[] inv_A = matrixMultiply(inv, A_data, n, n, n);

        // Compute inv_A * inv using BLAS DGEMM
        double[] sigma = matrixMultiply(inv_A, inv, n, n, n);

        // Convert back to RealMatrix
        return fromColumnMajor(sigma, n, n);
    }

    /**
     * Inverts a matrix using LAPACK's DGETRF (LU factorization) + DGETRI (inversion).
     * This is the SAME method R uses via RcppArmadillo.
     */
    public static RealMatrix invert(RealMatrix matrix) {
        int n = matrix.getRowDimension();
        double[] data = toColumnMajor(matrix);
        double[] inv = invertMatrix(data, n);
        return fromColumnMajor(inv, n, n);
    }

    /**
     * Inverts a matrix using LAPACK DGETRF + DGETRI.
     * Input and output are in column-major format.
     */
    private static double[] invertMatrix(double[] matrix, int n) {
        // Make a copy since DGETRF/DGETRI modify in-place
        double[] a = matrix.clone();

        // LU factorization
        int[] ipiv = new int[n];
        intW info = new intW(0);
        lapack.dgetrf(n, n, a, n, ipiv, info);

        if (info.val != 0) {
            throw new RuntimeException("LAPACK DGETRF failed with info = " + info.val);
        }

        // Compute inverse from LU factorization
        int lwork = n * n;
        double[] work = new double[lwork];
        lapack.dgetri(n, a, n, ipiv, work, lwork, info);

        if (info.val != 0) {
            throw new RuntimeException("LAPACK DGETRI failed with info = " + info.val);
        }

        return a;
    }

    /**
     * Matrix multiplication C = A * B using BLAS DGEMM.
     * A is m x k, B is k x n, result is m x n.
     * All matrices are in column-major format.
     */
    private static double[] matrixMultiply(double[] A, double[] B, int m, int k, int n) {
        double[] C = new double[m * n];

        // DGEMM: C = alpha*A*B + beta*C
        // Parameters: TRANSA, TRANSB, M, N, K, ALPHA, A, LDA, B, LDB, BETA, C, LDC
        blas.dgemm(
            "N",      // TRANSA: no transpose of A
            "N",      // TRANSB: no transpose of B
            m,        // M: rows of A and C
            n,        // N: columns of B and C
            k,        // K: columns of A, rows of B
            1.0,      // ALPHA
            A,        // A matrix
            m,        // LDA: leading dimension of A
            B,        // B matrix
            k,        // LDB: leading dimension of B
            0.0,      // BETA
            C,        // C matrix (output)
            m         // LDC: leading dimension of C
        );

        return C;
    }

    /**
     * Converts RealMatrix to column-major (Fortran) format.
     * Commons Math uses row-major, LAPACK uses column-major.
     */
    private static double[] toColumnMajor(RealMatrix matrix) {
        int rows = matrix.getRowDimension();
        int cols = matrix.getColumnDimension();
        double[] result = new double[rows * cols];

        int idx = 0;
        for (int j = 0; j < cols; j++) {
            for (int i = 0; i < rows; i++) {
                result[idx++] = matrix.getEntry(i, j);
            }
        }

        return result;
    }

    /**
     * Converts column-major array back to RealMatrix.
     */
    private static RealMatrix fromColumnMajor(double[] data, int rows, int cols) {
        double[][] matrix = new double[rows][cols];

        int idx = 0;
        for (int j = 0; j < cols; j++) {
            for (int i = 0; i < rows; i++) {
                matrix[i][j] = data[idx++];
            }
        }

        return new Array2DRowRealMatrix(matrix, false);
    }
}
