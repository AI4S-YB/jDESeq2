package org.deseq2.util;

import org.ejml.data.DMatrixRMaj;
import org.ejml.dense.row.CommonOps_DDRM;
import org.ejml.dense.row.factory.LinearSolverFactory_DDRM;
import org.ejml.interfaces.linsol.LinearSolverDense;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;
import org.apache.commons.math3.linear.MatrixUtils;

/**
 * Utility class to solve linear systems using EJML library.
 * Provides drop-in replacement for Commons Math solvers.
 */
public class EJMLSolver {

    /**
     * Solves Ax = b using EJML QR decomposition.
     *
     * @param A coefficient matrix (Commons Math format)
     * @param b right-hand side vector (Commons Math format)
     * @return solution vector x (Commons Math format)
     */
    public static RealVector solveQR(RealMatrix A, RealVector b) {
        // Convert Commons Math to EJML
        DMatrixRMaj A_ej = toEJML(A);
        DMatrixRMaj b_ej = toEJML(b);

        // Solve using EJML QR
        LinearSolverDense<DMatrixRMaj> solver =
            LinearSolverFactory_DDRM.qr(A_ej.numRows, A_ej.numCols);

        if (!solver.setA(A_ej)) {
            throw new RuntimeException("Matrix is singular or ill-conditioned");
        }

        DMatrixRMaj x_ej = new DMatrixRMaj(A_ej.numCols, 1);
        solver.solve(b_ej, x_ej);

        // Convert back to Commons Math
        return toCommonsMath(x_ej);
    }

    /**
     * Converts Commons Math RealMatrix to EJML DMatrixRMaj.
     */
    private static DMatrixRMaj toEJML(RealMatrix matrix) {
        int rows = matrix.getRowDimension();
        int cols = matrix.getColumnDimension();
        DMatrixRMaj result = new DMatrixRMaj(rows, cols);

        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                result.set(i, j, matrix.getEntry(i, j));
            }
        }

        return result;
    }

    /**
     * Converts Commons Math RealVector to EJML DMatrixRMaj (column vector).
     */
    private static DMatrixRMaj toEJML(RealVector vector) {
        int dim = vector.getDimension();
        DMatrixRMaj result = new DMatrixRMaj(dim, 1);

        for (int i = 0; i < dim; i++) {
            result.set(i, 0, vector.getEntry(i));
        }

        return result;
    }

    /**
     * Converts EJML DMatrixRMaj (column vector) to Commons Math RealVector.
     */
    private static RealVector toCommonsMath(DMatrixRMaj matrix) {
        if (matrix.numCols != 1) {
            throw new IllegalArgumentException("Expected column vector");
        }

        double[] data = new double[matrix.numRows];
        for (int i = 0; i < matrix.numRows; i++) {
            data[i] = matrix.get(i, 0);
        }

        return MatrixUtils.createRealVector(data);
    }

    /**
     * Converts EJML DMatrixRMaj to Commons Math RealMatrix.
     */
    private static RealMatrix toCommonsMathMatrix(DMatrixRMaj matrix) {
        int rows = matrix.numRows;
        int cols = matrix.numCols;
        double[][] data = new double[rows][cols];

        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                data[i][j] = matrix.get(i, j);
            }
        }

        return MatrixUtils.createRealMatrix(data);
    }

    /**
     * Inverts a matrix using EJML.
     *
     * @param A matrix to invert (Commons Math format)
     * @return inverted matrix (Commons Math format)
     */
    public static RealMatrix invert(RealMatrix A) {
        DMatrixRMaj A_ej = toEJML(A);
        DMatrixRMaj inv_ej = new DMatrixRMaj(A_ej.numRows, A_ej.numCols);

        if (!CommonOps_DDRM.invert(A_ej, inv_ej)) {
            throw new RuntimeException("Matrix is singular or ill-conditioned");
        }

        return toCommonsMathMatrix(inv_ej);
    }

    /**
     * Computes sandwich variance estimator using EJML.
     * sigma = (A + ridge)^-1 * A * (A + ridge)^-1
     *
     * @param A matrix (X'WX)
     * @param ridge ridge matrix
     * @return sandwich variance matrix
     */
    public static RealMatrix computeSandwichVariance(RealMatrix A, RealMatrix ridge) {
        // Convert to EJML
        DMatrixRMaj A_ej = toEJML(A);
        DMatrixRMaj ridge_ej = toEJML(ridge);

        // A + ridge
        DMatrixRMaj A_plus_ridge = new DMatrixRMaj(A_ej.numRows, A_ej.numCols);
        CommonOps_DDRM.add(A_ej, ridge_ej, A_plus_ridge);

        // (A + ridge)^-1
        DMatrixRMaj inv = new DMatrixRMaj(A_plus_ridge.numRows, A_plus_ridge.numCols);
        if (!CommonOps_DDRM.invert(A_plus_ridge, inv)) {
            throw new RuntimeException("Matrix is singular or ill-conditioned");
        }

        // inv * A
        DMatrixRMaj inv_A = new DMatrixRMaj(inv.numRows, A_ej.numCols);
        CommonOps_DDRM.mult(inv, A_ej, inv_A);

        // inv * A * inv
        DMatrixRMaj sigma = new DMatrixRMaj(inv_A.numRows, inv.numCols);
        CommonOps_DDRM.mult(inv_A, inv, sigma);

        return toCommonsMathMatrix(sigma);
    }
}
