import dev.ludovic.netlib.blas.BLAS;
import dev.ludovic.netlib.blas.DeseqJavaBLAS;
import dev.ludovic.netlib.blas.JavaBLAS;
import dev.ludovic.netlib.lapack.LAPACK;
import dev.ludovic.netlib.lapack.DeseqJavaLAPACK;
import dev.ludovic.netlib.lapack.JavaLAPACK;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.util.NetlibSolver;

/** Run each mode in a fresh JVM; the companion runner checks class load/init logs. */
public final class PureJavaBackendProbe {
    public static void main(String[] args) {
        if (args.length != 1) {
            throw new IllegalArgumentException("Expected pure, legacy, or java-factory");
        }
        switch (args[0]) {
            case "pure":
                checkProduction();
                break;
            case "legacy":
                // Deliberately unsafe negative control, never the production provider.
                System.out.println("LEGACY BLAS " + BLAS.getInstance().getClass().getName());
                System.out.println("LEGACY LAPACK " + LAPACK.getInstance().getClass().getName());
                break;
            case "java-factory":
                // These deceptively named factories also initialize JNI candidates.
                System.out.println("JAVA FACTORY BLAS " + JavaBLAS.getInstance().getClass().getName());
                System.out.println("JAVA FACTORY LAPACK " + JavaLAPACK.getInstance().getClass().getName());
                break;
            default:
                throw new IllegalArgumentException("Unknown mode: " + args[0]);
        }
        System.out.println("BACKEND PROBE PASS " + args[0]);
    }

    private static void checkProduction() {
        // Exercise the production provider first, including LU pivoting and inversion.
        RealMatrix matrix = new Array2DRowRealMatrix(new double[][] {{0, 2}, {1, 3}});
        checkMatrix(NetlibSolver.invert(matrix), new double[][] {{-1.5, 1}, {0.5, 0}});
        checkMatrix(matrix, new double[][] {{0, 2}, {1, 3}});
        System.out.println("PRODUCTION INVERT PASS");

        // (A + ridge)^-1 A (A + ridge)^-1 = [[93, -9], [-9, 69]] / 576.
        RealMatrix a = new Array2DRowRealMatrix(new double[][] {{4, 1}, {1, 3}});
        RealMatrix ridge = new Array2DRowRealMatrix(new double[][] {{1, 0}, {0, 2}});
        checkMatrix(NetlibSolver.computeSandwichVariance(a, ridge),
                new double[][] {{93.0 / 576, -9.0 / 576}, {-9.0 / 576, 69.0 / 576}});
        checkMatrix(a, new double[][] {{4, 1}, {1, 3}});
        checkMatrix(ridge, new double[][] {{1, 0}, {0, 2}});
        System.out.println("PRODUCTION SANDWICH PASS");

        BLAS blas = DeseqJavaBLAS.getInstance();
        LAPACK lapack = DeseqJavaLAPACK.getInstance();
        require(blas == DeseqJavaBLAS.getInstance(), "BLAS singleton changed");
        require(lapack == DeseqJavaLAPACK.getInstance(), "LAPACK singleton changed");
        require(blas.getClass().getName().equals("dev.ludovic.netlib.blas.Java11BLAS"),
                "Unexpected BLAS: " + blas.getClass().getName());
        require(lapack.getClass().getName().equals("dev.ludovic.netlib.lapack.F2jLAPACK"),
                "Unexpected LAPACK: " + lapack.getClass().getName());

        double[] product = new double[4];
        blas.dgemm("N", "N", 2, 2, 2, 1.0, new double[] {1, 3, 2, 4}, 2,
                new double[] {5, 7, 6, 8}, 2, 0.0, product, 2);
        double[] expected = {19, 43, 22, 50};
        for (int i = 0; i < product.length; i++) {
            require(product[i] == expected[i], "DGEMM mismatch at " + i + ": " + product[i]);
        }
        System.out.println("DGEMM PASS");
    }

    private static void checkMatrix(RealMatrix actual, double[][] expected) {
        require(actual.getRowDimension() == expected.length
                && actual.getColumnDimension() == expected[0].length, "Matrix dimensions differ");
        for (int row = 0; row < expected.length; row++) {
            for (int col = 0; col < expected[row].length; col++) {
                double value = actual.getEntry(row, col);
                require(Double.isFinite(value) && Math.abs(value - expected[row][col]) <= 1e-12,
                        "Matrix mismatch at " + row + "," + col + ": " + value);
            }
        }
    }

    private static void require(boolean condition, String message) {
        if (!condition) {
            throw new AssertionError(message);
        }
    }
}
