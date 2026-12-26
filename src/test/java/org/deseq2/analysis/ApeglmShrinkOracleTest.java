package org.deseq2.analysis;

import java.lang.reflect.Constructor;
import java.lang.reflect.Method;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.junit.Test;
import static org.junit.Assert.*;

/**
 * Live-R goldens from DESeq2 1.34.0, apeglm 1.16.0, RcppNumerical 0.7.0,
 * R 4.1.2 (2026-12-12). Reproduce with verify/oracle/apeglm_numerics_oracle.R.
 * No cached corpus outputs or locally calculated expectations are used.
 */
public class ApeglmShrinkOracleTest {
    private static RealMatrix twoGroups(int perGroup) {
        double[][] x = new double[perGroup * 2][2];
        for (int i = 0; i < x.length; i++) {
            x[i][0] = 1;
            x[i][1] = i < perGroup ? 0 : 1;
        }
        return MatrixUtils.createRealMatrix(x);
    }

    @Test
    public void priorVarianceUsesRRootStoppingRule() {
        assertEquals(4.5734814563278769,
                ApeglmShrink.priorVar(new double[]{1, 2, 3}, new double[]{.1, .2, .3}), 0.0);
        assertEquals(4.5734814563278769,
                ApeglmShrink.priorVar(new double[]{Double.NaN, 1, 2, 3},
                        new double[]{Double.NaN, .1, .2, .3}), 0.0);
        assertEquals(0.000001,
                ApeglmShrink.priorVar(new double[]{.001, .002, .003}, new double[]{.1, .2, .3}), 0.0);
    }

    @Test(expected = IllegalArgumentException.class)
    public void unbracketedPriorRootIsNotSilentlyClamped() {
        ApeglmShrink.priorVar(new double[]{100, 100}, new double[]{.1, .1});
    }

    @Test
    public void tightCauchyUsesCentralNotForwardOrAnalyticHessian() {
        ApeglmShrink.ApeResult result = ApeglmShrink.shrink(new int[]{10, 12, 8, 15, 17, 13},
                twoGroups(3), new double[]{1, 1, 1, 1, 1, 1}, .1, 1, .001);
        assertEquals(2.4090348804458316e-6, result.lfc, 1e-9);
        assertEquals(0.0014426901083491475, result.lfcSE, 1e-12);
    }

    @Test
    public void hessianAtFixedRMapMatchesOptimHess() throws Exception {
        Class<?> posterior = Class.forName("org.deseq2.analysis.ApeglmShrink$Posterior");
        Constructor<?> constructor = posterior.getDeclaredConstructor(int[].class, RealMatrix.class,
                double[].class, double.class, int.class, double.class);
        constructor.setAccessible(true);
        Object model = constructor.newInstance(new int[]{10, 12, 8, 15, 17, 13}, twoGroups(3),
                new double[]{1, 1, 1, 1, 1, 1}, .1, 1, .001);
        Method method = posterior.getDeclaredMethod("hessian", double[].class);
        method.setAccessible(true);
        double[][] h = (double[][]) method.invoke(model,
                (Object) new double[]{2.5253910043365178, 1.669815735251593e-6});
        assertArrayEquals(new double[]{33.33902127519292, 18.519207825610451}, h[0], 0.0);
        assertArrayEquals(new double[]{18.519207825610451, 1000017.1250635871}, h[1], 0.0);
    }

    @Test
    public void keepsRFirstLbfgsModeRatherThanBasemeanBfgsMode() {
        // constant_expr / J21_vs_T21 / CE0002. Old Java chose another mode:
        // LFC was ~0.064 rather than ~1.025; posterior SD was ~0.148, not ~1.892.
        ApeglmShrink.ApeResult result = ApeglmShrink.shrink(new int[]{19, 2, 11, 43, 34, 41},
                twoGroups(3), new double[]{1.0720663200236324, 1, 1, 1, 1, 1.0118478489195972},
                0.28053095183993809, 1, 0.12088212644348478);
        assertEquals(1.0252354288719943, result.lfc, 1e-10);
        assertEquals(1.8917219704802, result.lfcSE, 1e-10);
    }

    @Test
    public void tightPriorDoesNotForceEveryEffectToZero() {
        ApeglmShrink.ApeResult result = ApeglmShrink.shrink(new int[]{0, 1, 30, 40},
                twoGroups(2), new double[]{.5, 1, 2, 3}, .1, 1, .001);
        assertEquals(3.3845128213945452, result.lfc, 1e-10);
        assertEquals(1.342848517221044, result.lfcSE, 1e-10);
    }

    @Test
    public void rBfgsFallbackAtPoissonLimit() {
        ApeglmShrink.ApeResult result = ApeglmShrink.shrink(new int[]{0, 1, 30, 40},
                twoGroups(2), new double[]{1, 1, 1, 1}, 1e-8, 1, .001);
        assertEquals(5.5097431488148629, result.lfc, 1e-9);
        assertEquals(1.2374315012307922, result.lfcSE, 1e-9);
    }

    @Test
    public void supportsNuisanceCoefficientsOnEitherSideOfShrunkCoefficient() {
        double[][] x = {{1,0,0}, {1,0,0}, {1,0,1}, {1,0,1},
                        {1,1,0}, {1,1,0}, {1,1,1}, {1,1,1}};
        int[] counts = {12,20,36,28,30,34,60,80};
        double[] sf = {.3,.5,1,2,3,5,1,.2};
        ApeglmShrink.ApeResult last = ApeglmShrink.shrink(counts,
                MatrixUtils.createRealMatrix(x), sf, .25, 2, .2);
        assertEquals(1.3901927333508759, last.lfc, 1e-10);
        assertEquals(1.0258170377103863, last.lfcSE, 1e-10);
        ApeglmShrink.ApeResult middle = ApeglmShrink.shrink(counts,
                MatrixUtils.createRealMatrix(x), sf, .25, 1, .2);
        assertEquals(0.041820977414528691, middle.lfc, 1e-10);
        assertEquals(0.20234269417401574, middle.lfcSE, 1e-10);
    }

    @Test
    public void highCountLbfgsFallbackKeepsBothRFieldsBitIdentical() {
        // high_count / J15_vs_J21 / HC0012, from lfcShrink with apeglm 1.16.0.
        // The first mode enters vmmin; the SSE2 exp path changes that start.
        double[] sf = {bits(0x3ff19b9fe8337c1fL), bits(0x3ff17bf39e282883L), bits(0x3ff0d1978ca70d3bL),
                       bits(0x3fecc1aeccaeec6bL), bits(0x3ff0fb4b314cb321L), bits(0x3ff02a0931af1b8bL)};
        ApeglmShrink.ApeResult result = ApeglmShrink.shrink(new int[]{5615, 12059, 12061, 12023, 18751, 19244},
                twoGroups(3), sf, bits(0x3fb474ef4ce1159eL), 1, bits(0x3fbde086b07076dcL));
        assertEquals(0x3fc9cca42a352572L, Double.doubleToRawLongBits(result.lfc));
        assertEquals(0x3fe15812d96b7fa3L, Double.doubleToRawLongBits(result.lfcSE));
    }

    @Test public void laplaceSdUsesRInverseOperationOrder() {
        // demodata / J15_vs_J21 / LITCHI018371. The mode and Hessian
        // already agreed; Commons Math rounded the target variance up 2 ulps.
        double[] sf = {bits(0x3ff0313499c1e6aeL), bits(0x3fef93bf02c680a0L), bits(0x3fefefb9423665dcL),
                       bits(0x3ff03c6cc52927dfL), bits(0x3ff05329ba1f0056L), bits(0x3fefee9c0f5a6f06L)};
        ApeglmShrink.ApeResult result = ApeglmShrink.shrink(new int[]{350, 390, 355, 794, 888, 973},
                twoGroups(3), sf, bits(0x3f89511187fb9c84L), 1, bits(0x3fd72f1f013838dfL));
        assertEquals(0x3ff3bcec652e99ddL, Double.doubleToRawLongBits(result.lfc));
        assertEquals(0x3fc22acf911a043bL, Double.doubleToRawLongBits(result.lfcSE));
    }

    @Test public void packetGradientPreservesLaneReduction() {
        // HC0012: residuals at the second objective evaluation of start 2.
        // A serial sum would give c0eed06b4027358f for the intercept.
        double[] r = {bits(0x40b27db3cf8ae10aL), bits(0x40c3e1e0900229bcL), bits(0x40c4011a270d25e7L),
                      bits(0x40c244ef982aa8d9L), bits(0x40cb650be43d734eL), bits(0x40cc75dce55ff9edL)};
        double[] gradient = new double[2];
        ApeglmEigenMath.negativeTransposeProduct(twoGroups(3).getData(), r, gradient);
        assertEquals(0xc0eed06b4027358eL, Double.doubleToRawLongBits(gradient[0]));
        assertEquals(0xc0e287f618720585L, Double.doubleToRawLongBits(gradient[1]));
    }

    private static double bits(long bits) {
        return Double.longBitsToDouble(bits);
    }

    @Test
    public void allZeroRowReturnsMissingMapAndSd() {
        ApeglmShrink.ApeResult result = ApeglmShrink.shrink(new int[6],
                twoGroups(3), new double[]{1,1,1,1,1,1}, .1, 1, .001);
        assertEquals(0x7ff80000000007a2L, Double.doubleToRawLongBits(result.lfc));
        assertEquals(0x7ff80000000007a2L, Double.doubleToRawLongBits(result.lfcSE));
    }

    @Test public void nonzeroRowCanHaveAFiniteModeButNoPosteriorSd() {
        // apple107, coef=2: DESeq2 multiplies the missing SD by log2(exp(1)).
        double[] sf = {bits(0x3ff51bbd7291d5aaL), bits(0x3ff094515b347f1aL), bits(0x3ff24205370338e8L),
                       bits(0x3feb9d4392e43d52L), bits(0x3feb712dcaa1ccf0L), bits(0x3fec716b11fdd2c8L)};
        ApeglmShrink.ApeResult result = ApeglmShrink.shrink(new int[]{2, 0, 0, 8, 4, 6}, twoGroups(3), sf,
                bits(0x3fdfa7623e17d809L), 1, bits(0x3fa076bff3ec594eL));
        assertEquals(0x3ff5dc2cd568d491L, Double.doubleToRawLongBits(result.lfc));
        assertEquals(0x7ff80000000007a2L, Double.doubleToRawLongBits(result.lfcSE));
    }
}
