package dev.ludovic.netlib.lapack;

/**
 * Direct access to ludovic 3.0.4's F2J singleton, without native discovery.
 * Both LAPACK.getInstance() and JavaLAPACK.getInstance() initialize native candidates.
 * This same-package bridge requires the unsealed dependency and bridge to share
 * a class loader on the classpath; separate JPMS named modules are not supported.
 */
public final class DeseqJavaLAPACK {
    private DeseqJavaLAPACK() {}

    public static LAPACK getInstance() {
        return F2jLAPACK.getInstance();
    }
}
