package dev.ludovic.netlib.blas;

/**
 * Direct access to ludovic 3.0.4's Java 11 singleton, without native discovery.
 * Both BLAS.getInstance() and JavaBLAS.getInstance() initialize native candidates.
 * This same-package bridge requires the unsealed dependency and bridge to share
 * a class loader on the classpath; separate JPMS named modules are not supported.
 */
public final class DeseqJavaBLAS {
    private DeseqJavaBLAS() {}

    public static BLAS getInstance() {
        return Java11BLAS.getInstance();
    }
}
