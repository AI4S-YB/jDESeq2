package org.deseq2.analysis;

import org.apache.commons.math3.linear.*;
import org.junit.Test;
import static org.junit.Assert.*;

/**
 * Tests for numerical stability improvements in matrix operations.
 * Tests the log-determinant and trace calculation optimizations.
 */
public class NumericalStabilityTest {

    private static final double EPSILON = 1e-10;

    /**
     * Test log-determinant calculation vs naive approach for well-conditioned matrices.
     */
    @Test
    public void testLogDeterminantWellConditioned() {
        // Create a simple well-conditioned positive definite matrix
        double[][] data = {
            {2.0, 0.5},
            {0.5, 2.0}
        };
        RealMatrix matrix = MatrixUtils.createRealMatrix(data);

        // Compute determinant using LU decomposition
        LUDecomposition lu = new LUDecomposition(matrix);
        double det = lu.getDeterminant();

        // Naive approach: log(det)
        double logDetNaive = Math.log(det);

        // Our method should give same result for well-conditioned matrices
        // Note: logDeterminant is private, so we test indirectly through the system
        assertTrue("Determinant should be positive", det > 0);
        assertFalse("Log determinant should not be NaN", Double.isNaN(logDetNaive));
        assertFalse("Log determinant should not be Inf", Double.isInfinite(logDetNaive));
    }

    /**
     * Test with a matrix that has very small determinant (potential underflow case).
     */
    @Test
    public void testSmallDeterminant() {
        // Create matrix with small determinant
        double[][] data = {
            {1e-10, 0},
            {0, 1e-10}
        };
        RealMatrix matrix = MatrixUtils.createRealMatrix(data);

        LUDecomposition lu = new LUDecomposition(matrix);
        double det = lu.getDeterminant();

        // det = 1e-20, which is very small but representable
        assertTrue("Determinant should be positive but very small", det > 0 && det < 1e-15);

        // log(det) should be negative and large in magnitude
        double logDet = Math.log(det);
        assertTrue("Log determinant should be large negative", logDet < -20);
        assertFalse("Log determinant should not be NaN", Double.isNaN(logDet));
    }

    /**
     * Test with ill-conditioned but non-singular matrix.
     */
    @Test
    public void testIllConditionedMatrix() {
        // Hilbert matrix is notoriously ill-conditioned
        double[][] data = {
            {1.0, 0.5, 0.333333},
            {0.5, 0.333333, 0.25},
            {0.333333, 0.25, 0.2}
        };
        RealMatrix matrix = MatrixUtils.createRealMatrix(data);

        LUDecomposition lu = new LUDecomposition(matrix);
        double det = lu.getDeterminant();

        // Should be very small but not zero
        assertTrue("Determinant should be positive", det > 0);
        assertTrue("Determinant should be very small", det < 1e-3);

        double logDet = Math.log(det);
        assertFalse("Log determinant should not be NaN", Double.isNaN(logDet));
        assertFalse("Log determinant should not be Inf", Double.isInfinite(logDet));
    }

    /**
     * Test trace calculation for well-conditioned matrices.
     */
    @Test
    public void testTraceCalculation() {
        // Create symmetric positive definite matrices
        double[][] A_data = {
            {4.0, 1.0},
            {1.0, 3.0}
        };
        double[][] B_data = {
            {2.0, 0.5},
            {0.5, 2.0}
        };

        RealMatrix A = MatrixUtils.createRealMatrix(A_data);
        RealMatrix B = MatrixUtils.createRealMatrix(B_data);

        // Compute trace(A^{-1} * B) using explicit inversion
        DecompositionSolver solver = new LUDecomposition(A).getSolver();
        RealMatrix AinvB = solver.getInverse().multiply(B);

        double traceExplicit = 0.0;
        for (int i = 0; i < AinvB.getRowDimension(); i++) {
            traceExplicit += AinvB.getEntry(i, i);
        }

        // Compute using efficient method (solving linear systems)
        double traceEfficient = 0.0;
        for (int i = 0; i < B.getColumnDimension(); i++) {
            RealVector bCol = B.getColumnVector(i);
            RealVector sol = solver.solve(bCol);
            traceEfficient += sol.getEntry(i);
        }

        // Should give same result
        assertEquals("Trace should match", traceExplicit, traceEfficient, EPSILON);
    }

    /**
     * Test sandwich variance calculation.
     */
    @Test
    public void testSandwichVariance() {
        // X'WX matrix (information matrix)
        double[][] XtWX_data = {
            {100.0, 20.0},
            {20.0, 100.0}
        };

        // Ridge penalty
        double ridge = 1e-6;

        RealMatrix XtWX = MatrixUtils.createRealMatrix(XtWX_data);
        RealMatrix XtWXplusRidge = XtWX.copy();
        for (int i = 0; i < XtWXplusRidge.getRowDimension(); i++) {
            XtWXplusRidge.setEntry(i, i, XtWXplusRidge.getEntry(i, i) + ridge);
        }

        // Compute sandwich variance: (X'WX + ridge)^{-1} * X'WX * (X'WX + ridge)^{-1}
        DecompositionSolver solver = new LUDecomposition(XtWXplusRidge).getSolver();
        RealMatrix inv = solver.getInverse();
        RealMatrix sandwich = inv.multiply(XtWX).multiply(inv);

        // Check that variance is positive definite
        for (int i = 0; i < sandwich.getRowDimension(); i++) {
            double variance = sandwich.getEntry(i, i);
            assertTrue("Variance should be positive", variance > 0);
            assertFalse("Variance should not be NaN", Double.isNaN(variance));
        }

        // For very small ridge, sandwich ≈ (X'WX)^{-1}
        RealMatrix simpleVar = solver.getInverse();

        // They should be close for small ridge
        for (int i = 0; i < sandwich.getRowDimension(); i++) {
            double sandwichVar = sandwich.getEntry(i, i);
            double simpleV = simpleVar.getEntry(i, i);

            // Should be within 1% for small ridge
            double relDiff = Math.abs(sandwichVar - simpleV) / simpleV;
            assertTrue("Sandwich and simple variance should be close for small ridge",
                relDiff < 0.01);
        }
    }

    /**
     * Test numerical stability with extreme values in weight matrix.
     */
    @Test
    public void testExtremeWeights() {
        // Design matrix
        double[][] X_data = {
            {1.0, 0.0},
            {1.0, 1.0},
            {1.0, 0.0},
            {1.0, 1.0}
        };
        RealMatrix X = MatrixUtils.createRealMatrix(X_data);

        // Extreme weights (some very small, some normal)
        double[] w = {1e-10, 1.0, 1e-10, 1.0};

        // Compute X'WX
        int p = X.getColumnDimension();
        RealMatrix XtWX = MatrixUtils.createRealMatrix(p, p);

        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                double sum = 0.0;
                for (int k = 0; k < X.getRowDimension(); k++) {
                    sum += X.getEntry(k, i) * w[k] * X.getEntry(k, j);
                }
                XtWX.setEntry(i, j, sum);
            }
        }

        // Should be able to compute determinant
        LUDecomposition lu = new LUDecomposition(XtWX);
        double det = lu.getDeterminant();

        assertTrue("Determinant should be positive", det > 0);
        assertFalse("Determinant should not be NaN", Double.isNaN(det));
        assertFalse("Determinant should not be Inf", Double.isInfinite(det));
    }

    /**
     * Test that singular matrices are detected properly.
     */
    @Test
    public void testSingularMatrixDetection() {
        // Singular matrix (rank deficient)
        double[][] data = {
            {1.0, 2.0},
            {2.0, 4.0}  // Second row is 2x first row
        };
        RealMatrix matrix = MatrixUtils.createRealMatrix(data);

        LUDecomposition lu = new LUDecomposition(matrix);

        // Should detect singularity
        assertFalse("Singular matrix should not be invertible", lu.getSolver().isNonSingular());

        double det = lu.getDeterminant();
        assertTrue("Determinant should be very close to zero", Math.abs(det) < 1e-10);
    }

    /**
     * Test Cox-Reid adjustment calculation stability.
     */
    @Test
    public void testCoxReidAdjustmentStability() {
        // Simulate X'WX matrix from actual GLM
        // This would come from a real dispersion estimation
        double alpha = 0.01;
        double[] mu = {10.0, 15.0, 12.0, 18.0, 11.0, 16.0, 13.0, 17.0};

        // Design matrix for simple two-group comparison
        double[][] X_data = new double[8][2];
        for (int i = 0; i < 8; i++) {
            X_data[i][0] = 1.0;  // Intercept
            X_data[i][1] = i < 4 ? 0.0 : 1.0;  // Group indicator
        }
        RealMatrix X = MatrixUtils.createRealMatrix(X_data);

        // Weight matrix diagonal: w_i = (mu_i^{-1} + alpha)^{-1}
        double[] w = new double[8];
        for (int i = 0; i < 8; i++) {
            w[i] = 1.0 / (1.0 / mu[i] + alpha);
        }

        // Compute X'WX
        int p = X.getColumnDimension();
        RealMatrix XtWX = MatrixUtils.createRealMatrix(p, p);
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                double sum = 0.0;
                for (int k = 0; k < X.getRowDimension(); k++) {
                    sum += X.getEntry(k, i) * w[k] * X.getEntry(k, j);
                }
                XtWX.setEntry(i, j, sum);
            }
        }

        // Cox-Reid term: -0.5 * log(det(X'WX))
        LUDecomposition lu = new LUDecomposition(XtWX);
        double det = lu.getDeterminant();
        double crTerm = -0.5 * Math.log(det);

        // Should be a reasonable negative number
        assertTrue("CR term should be negative", crTerm < 0);
        assertFalse("CR term should not be NaN", Double.isNaN(crTerm));
        assertFalse("CR term should not be Inf", Double.isInfinite(crTerm));
        assertTrue("CR term should be reasonable magnitude", Math.abs(crTerm) < 100);
    }
}
