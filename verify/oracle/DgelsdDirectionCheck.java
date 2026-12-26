package org.deseq2.math;

import java.io.BufferedInputStream;
import java.io.FileInputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;

/**
 * Gate for the ported mixSQP direction step (MixSqp.direction: solve dispatch
 * + Cholesky-with-shift loop) against the compiled reference oracle corpus
 * produced by dgelsd_direction_oracle.cpp + gen_dgelsd_oracle*.R (mixsqp
 * 0.3-54 compute_activeset_searchdir replicated with Armadillo 10.8.1 and the
 * reference LAPACK 3.10.0/BLAS in the reference R 4.1.2).
 *
 * Corpus format (all little-endian): int32 case count; per case: int32 n;
 * int32 family; double shift; int32 path; int32 guessSympd; int32 potrfInfo;
 * int32 getrfInfo; double poconRcond; double geconRcond; double[n*n] H
 * (column-major); double[n] y; double[n*n] Bfinal (column-major); double[n] p.
 *
 * CORPUS_BIN: every B and p value must match the oracle bit for bit. Prints
 * one status line per case and finishes with 'TOTAL: values compared N,
 * mismatches 0' and 'CHECK_OK' (exit 0). Any mismatch prints 'MISMATCH ...'
 * lines with the raw bits and exits nonzero.
 *
 * --refuse CORPUS_BIN: every case is one the reference solves but whose
 * result depends on the last bit of a secular-equation root (DLAED6), so the
 * port cannot reproduce it; each must raise the stable IllegalStateException
 * that MixSqp uses for inputs outside its bit-verified domain. Prints
 * 'REFUSED cases=N accepted=M wrong=K' and, only when M = K = 0,
 * 'REFUSE_OK' (exit 0).
 *
 * A truncated corpus surfaces as BufferUnderflowException.
 */
public final class DgelsdDirectionCheck {
    private DgelsdDirectionCheck() { }

    private static long valuesCompared;
    private static int mismatches;
    private static int okCases;

    /** One case read from the corpus; H is row-major as MixSqp expects. */
    private static final class Case {
        int index, n, family;
        double[][] h;
        double[] negY, bCol, pRef;
    }

    private static Case read(ByteBuffer bb, int index) {
        Case c = new Case();
        c.index = index;
        c.n = bb.getInt();
        int n = c.n;
        c.family = bb.getInt();
        bb.getDouble();                       // shift
        bb.getInt();                          // path
        bb.getInt();                          // guessSympd
        bb.getInt();                          // potrfInfo
        bb.getInt();                          // getrfInfo
        bb.getDouble();                       // poconRcond
        bb.getDouble();                       // geconRcond
        double[] hCol = new double[n * n];
        for (int i = 0; i < n * n; i++) hCol[i] = bb.getDouble();
        double[] y = new double[n];
        for (int i = 0; i < n; i++) y[i] = bb.getDouble();
        c.bCol = new double[n * n];
        for (int i = 0; i < n * n; i++) c.bCol[i] = bb.getDouble();
        c.pRef = new double[n];
        for (int i = 0; i < n; i++) c.pRef[i] = bb.getDouble();
        c.h = new double[n][n];
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) c.h[i][j] = hCol[j * n + i];
        }
        c.negY = new double[n];
        for (int i = 0; i < n; i++) c.negY[i] = -y[i];
        if (n < 1 || Double.isNaN(c.negY[0])) throw new IllegalStateException("bad case " + index);
        return c;
    }

    public static void main(String[] args) throws IOException {
        boolean refuse = args.length == 2 && "--refuse".equals(args[0]);
        if (args.length != 1 && !refuse) {
            System.err.println("usage: DgelsdDirectionCheck [--refuse] CORPUS_BIN");
            System.exit(2);
        }
        byte[] all;
        try (BufferedInputStream in = new BufferedInputStream(new FileInputStream(args[refuse ? 1 : 0]))) {
            all = in.readAllBytes();
        }
        ByteBuffer bb = ByteBuffer.wrap(all).order(ByteOrder.LITTLE_ENDIAN);
        int cases = bb.getInt();
        int accepted = 0, wrong = 0, refused = 0;
        for (int c = 0; c < cases; c++) {
            Case k = read(bb, c);
            if (refuse) {
                boolean stable = false;
                String seen = "no exception";
                try {
                    MixSqp.directionForCheck(k.h, k.negY);
                } catch (IllegalStateException e) {
                    seen = String.valueOf(e.getMessage());
                    stable = seen.contains(MixSqp.UNVERIFIED_DOMAIN);
                } catch (RuntimeException e) {
                    seen = e.getClass().getName() + ": " + e.getMessage();
                }
                if (!stable) {
                    if (seen.equals("no exception")) accepted++; else wrong++;
                    System.out.printf("NOT-REFUSED case=%d n=%d fam=%d outcome=%s%n", c, k.n, k.family, seen);
                } else {
                    refused++;
                }
                continue;
            }
            double[][] h = k.h;
            double[] pJava = MixSqp.directionForCheck(h, k.negY);
            // directionForCheck writes B = H + shift*I back into h's diagonal
            int badB = -1, badP = -1;
            for (int j = 0; j < k.n && badB < 0; j++) {
                for (int i = 0; i < k.n; i++) {
                    valuesCompared++;
                    if (Double.doubleToRawLongBits(h[i][j]) != Double.doubleToRawLongBits(k.bCol[j * k.n + i])) {
                        badB = j * k.n + i;
                        break;
                    }
                }
            }
            for (int i = 0; i < k.n; i++) {
                valuesCompared++;
                if (Double.doubleToRawLongBits(pJava[i]) != Double.doubleToRawLongBits(k.pRef[i]) && badP < 0) badP = i;
            }
            if (badB >= 0) {
                mismatches++;
                System.out.printf("MISMATCH case=%d n=%d fam=%d B(%d) R=%016x Java=%016x%n", c, k.n, k.family, badB,
                        Double.doubleToRawLongBits(k.bCol[badB]),
                        Double.doubleToRawLongBits(h[badB / k.n][badB % k.n]));
            }
            if (badP >= 0) {
                mismatches++;
                System.out.printf("MISMATCH case=%d n=%d fam=%d p(%d) R=%016x Java=%016x%n", c, k.n, k.family, badP,
                        Double.doubleToRawLongBits(k.pRef[badP]), Double.doubleToRawLongBits(pJava[badP]));
            }
            if (badB < 0 && badP < 0) {
                okCases++;
                System.out.printf("case=%d n=%d fam=%d OK%n", c, k.n, k.family);
            }
        }
        if (refuse) {
            System.out.printf("REFUSED cases=%d accepted=%d wrong=%d%n", refused, accepted, wrong);
            if (accepted == 0 && wrong == 0 && refused == cases) {
                System.out.println("REFUSE_OK");
                return;
            }
            System.out.println("REFUSE_FAILED");
            System.exit(3);
        }
        System.out.printf("TOTAL: values compared %d, mismatches %d%n", valuesCompared, mismatches);
        if (mismatches == 0 && okCases == cases) {
            System.out.println("CHECK_OK");
        } else {
            System.out.println("CHECK_FAILED");
            System.exit(3);
        }
    }
}
