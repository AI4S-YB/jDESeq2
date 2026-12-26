/*
 * Adapted from Eigen 3.3.9, src/Core/arch/SSE/MathFunctions.h and
 * src/Core/products/GeneralMatrixVector.h.
 * Copyright (C) 2007 Julien Pommier
 * Copyright (C) 2008-2009 Gael Guennebaud <gael.guennebaud@inria.fr>
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 */
package org.deseq2.analysis;

/** Arithmetic of the frozen apeglm build's Eigen SSE2 exponent packet. */
strictfp final class ApeglmEigenMath {
    private ApeglmEigenMath() {
    }

    /** One lane of pexp&lt;Packet2d&gt;, with separate multiply and add (no FMA). */
    static double expPacketLane(double eta) {
        // SSE MIN/MAX select the second operand for unordered/equal inputs.
        double x = eta < 709.437 ? eta : 709.437;
        x = x > -709.436139303 ? x : -709.436139303;
        double k = Math.floor(1.4426950408889634073599 * x + 0.5);
        x -= k * 0.693145751953125;
        x -= k * 1.42860682030941723212e-6;
        double x2 = x * x;
        double p = (1.26177193074810590878e-4 * x2 + 3.02994407707441961300e-2) * x2 + 1;
        p *= x;
        double q = ((3.00198505138664455042e-6 * x2 + 2.52448340349684104192e-3) * x2
                + 2.27265548208155028766e-1) * x2 + 2;
        double result = (2 * (p / (q - p)) + 1) * Double.longBitsToDouble(((long) k + 1023) << 52);
        return result > eta ? result : eta;
    }

    /** -X' r in Eigen's row-major matrix-vector kernel (contiguous rhs). */
    static void negativeTransposeProduct(double[][] design, double[] residual, double[] result) {
        int packed = residual.length & ~1;
        for (int j = 0; j < result.length; j++) {
            double even = 0.0, odd = 0.0;
            for (int i = 0; i < packed; i += 2) {
                even += design[i][j] * residual[i];
                odd += design[i + 1][j] * residual[i + 1];
            }
            double sum = even + odd;
            if (packed < residual.length) {
                sum += design[packed][j] * residual[packed];
            }
            result[j] = 0.0 - sum;
        }
    }
}
