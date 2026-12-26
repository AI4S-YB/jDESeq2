package org.deseq2.math;

import org.apache.commons.math3.linear.*;

/**
 * Matrix utility functions for DESeq2.
 * Provides wrappers around Apache Commons Math for matrix operations.
 */
public class MatrixUtils {

    /**
     * Creates a RealMatrix from a 2D array.
     *
     * @param data 2D array (rows x columns)
     * @return RealMatrix
     */
    public static RealMatrix createMatrix(double[][] data) {
        return new Array2DRowRealMatrix(data, false);
    }

    /**
     * Creates a diagonal matrix from a vector.
     *
     * @param diagonal diagonal values
     * @return diagonal matrix
     */
    public static RealMatrix createDiagonalMatrix(double[] diagonal) {
        return org.apache.commons.math3.linear.MatrixUtils.createRealDiagonalMatrix(diagonal);
    }

    /**
     * Matrix multiplication: A * B
     *
     * @param a first matrix
     * @param b second matrix
     * @return product matrix
     */
    public static RealMatrix multiply(RealMatrix a, RealMatrix b) {
        return a.multiply(b);
    }

    /**
     * Matrix transpose.
     *
     * @param matrix input matrix
     * @return transposed matrix
     */
    public static RealMatrix transpose(RealMatrix matrix) {
        return matrix.transpose();
    }

    /**
     * Matrix inverse using LU decomposition.
     *
     * @param matrix input matrix (must be square and non-singular)
     * @return inverse matrix
     */
    public static RealMatrix inverse(RealMatrix matrix) {
        LUDecomposition lu = new LUDecomposition(matrix);
        return lu.getSolver().getInverse();
    }

    /**
     * Matrix determinant.
     *
     * @param matrix input matrix (must be square)
     * @return determinant
     */
    public static double determinant(RealMatrix matrix) {
        LUDecomposition lu = new LUDecomposition(matrix);
        return lu.getDeterminant();
    }

    /**
     * QR decomposition.
     *
     * @param matrix input matrix
     * @return QR decomposition
     */
    public static QRDecomposition qrDecomposition(RealMatrix matrix) {
        return new QRDecomposition(matrix);
    }

    /**
     * Solve linear system Ax = b.
     *
     * @param a coefficient matrix
     * @param b right-hand side vector
     * @return solution vector x
     */
    public static RealVector solve(RealMatrix a, RealVector b) {
        DecompositionSolver solver = new LUDecomposition(a).getSolver();
        return solver.solve(b);
    }

    /**
     * Element-wise multiplication of a matrix column by a scalar.
     *
     * @param matrix input matrix
     * @param colIndex column index
     * @param scalar scalar value
     * @return new matrix with scaled column
     */
    public static RealMatrix scaleColumn(RealMatrix matrix, int colIndex, double scalar) {
        RealMatrix result = matrix.copy();
        for (int i = 0; i < result.getRowDimension(); i++) {
            result.multiplyEntry(i, colIndex, scalar);
        }
        return result;
    }

    /**
     * Element-wise multiplication of matrix rows by a vector.
     *
     * @param matrix input matrix
     * @param rowScalars vector of scalars (one per row)
     * @return new matrix with scaled rows
     */
    public static RealMatrix scaleRows(RealMatrix matrix, double[] rowScalars) {
        if (rowScalars.length != matrix.getRowDimension()) {
            throw new IllegalArgumentException("Row scalars length must match row dimension");
        }

        RealMatrix result = matrix.copy();
        for (int i = 0; i < result.getRowDimension(); i++) {
            for (int j = 0; j < result.getColumnDimension(); j++) {
                result.multiplyEntry(i, j, rowScalars[i]);
            }
        }
        return result;
    }

    /**
     * Get matrix diagonal as array.
     *
     * @param matrix input matrix
     * @return diagonal values
     */
    public static double[] getDiagonal(RealMatrix matrix) {
        int n = Math.min(matrix.getRowDimension(), matrix.getColumnDimension());
        double[] diagonal = new double[n];
        for (int i = 0; i < n; i++) {
            diagonal[i] = matrix.getEntry(i, i);
        }
        return diagonal;
    }

    /**
     * Sum of all matrix elements.
     *
     * @param matrix input matrix
     * @return sum of all elements
     */
    public static double sum(RealMatrix matrix) {
        double sum = 0.0;
        for (int i = 0; i < matrix.getRowDimension(); i++) {
            for (int j = 0; j < matrix.getColumnDimension(); j++) {
                sum += matrix.getEntry(i, j);
            }
        }
        return sum;
    }

    /**
     * Row sums of a matrix.
     *
     * @param matrix input matrix
     * @return array of row sums
     */
    public static double[] rowSums(RealMatrix matrix) {
        double[] sums = new double[matrix.getRowDimension()];
        for (int i = 0; i < matrix.getRowDimension(); i++) {
            double sum = 0.0;
            for (int j = 0; j < matrix.getColumnDimension(); j++) {
                sum += matrix.getEntry(i, j);
            }
            sums[i] = sum;
        }
        return sums;
    }

    /**
     * Column sums of a matrix.
     *
     * @param matrix input matrix
     * @return array of column sums
     */
    public static double[] colSums(RealMatrix matrix) {
        double[] sums = new double[matrix.getColumnDimension()];
        for (int j = 0; j < matrix.getColumnDimension(); j++) {
            double sum = 0.0;
            for (int i = 0; i < matrix.getRowDimension(); i++) {
                sum += matrix.getEntry(i, j);
            }
            sums[j] = sum;
        }
        return sums;
    }

    /**
     * Creates a vector from an array.
     *
     * @param data array values
     * @return RealVector
     */
    public static RealVector createVector(double[] data) {
        return new ArrayRealVector(data, false);
    }

    /**
     * Convert RealVector to array.
     *
     * @param vector input vector
     * @return array
     */
    public static double[] vectorToArray(RealVector vector) {
        return vector.toArray();
    }

    /**
     * Extract a single column from a matrix as a vector.
     *
     * @param matrix input matrix
     * @param colIndex column index
     * @return column vector
     */
    public static RealVector getColumn(RealMatrix matrix, int colIndex) {
        return matrix.getColumnVector(colIndex);
    }

    /**
     * Extract a single row from a matrix as a vector.
     *
     * @param matrix input matrix
     * @param rowIndex row index
     * @return row vector
     */
    public static RealVector getRow(RealMatrix matrix, int rowIndex) {
        return matrix.getRowVector(rowIndex);
    }
}
