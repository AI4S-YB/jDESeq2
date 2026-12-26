package org.deseq2.analysis;

import org.deseq2.data.ColData;
import org.deseq2.data.CountMatrix;
import org.deseq2.data.DESeqDataSet;
import org.junit.Test;

import java.util.List;

import static org.deseq2.analysis.SizeFactorEstimator.EstimationType.*;
import static org.deseq2.analysis.SizeFactorEstimator.estimateSizeFactorsForMatrix;
import static org.junit.Assert.*;

/** Raw binary64 examples from DESeq2 1.34.0 (normalization_oracle.R, first case). */
public class NormalizationTest {
    private final int[][] counts = {
        {0, 0, 0, 0, 0}, {2, 1, 1, 0, 0}, {0, 1, 3, 0, 1}, {1, 0, 2, 1, 3},
        {8, 27, 60, 92, 98}, {32, 54, 83, 81, 57}, {50, 6, 15, 35, 78}, {60, 32, 9, 81, 31}
    };

    @Test
    public void ddsPoscountsIsOptIn() {
        List<String> samples = List.of("a", "b", "c", "d", "e");
        CountMatrix k = new CountMatrix(counts, List.of("1", "2", "3", "4", "5", "6", "7", "8"), samples);
        DESeqDataSet dds = new DESeqDataSet(k, new ColData(samples), "~1");
        SizeFactorEstimator.estimateSizeFactors(dds);
        assertEquals(0x3fefb168930f8252L, Double.doubleToRawLongBits(dds.getSizeFactors()[0]));
        SizeFactorEstimator.estimateSizeFactors(dds, POSCOUNTS);
        assertEquals(0x3ff1a61c373ddd43L, Double.doubleToRawLongBits(dds.getSizeFactors()[0]));
        SizeFactorEstimator.estimateSizeFactors(dds, POSCOUNTS_DDS);
        // Sample a detects rowMeans in place of sum()/n; e detects a missing exp/log round trip.
        assertEquals(0x3fed35d58ceebdf1L, Double.doubleToRawLongBits(dds.getSizeFactors()[0]));
        assertEquals(0x3ff2fd1735e766d3L, Double.doubleToRawLongBits(dds.getSizeFactors()[4]));
    }

    @Test
    public void controlsAreZeroBasedAndFrozenMeansAreCentered() {
        int[] controls = {7, 4, 6, 6};
        double[] geo = {0, 2, 3, 7, 9, 27, 11, 5};
        double[] plain = estimateSizeFactorsForMatrix(counts, RATIO, null, controls);
        double[] frozen = estimateSizeFactorsForMatrix(counts, RATIO, geo, controls);
        assertEquals(0x3ffd832a829af374L, Double.doubleToRawLongBits(plain[0]));
        assertEquals(0x3ff64e806cdc7926L, Double.doubleToRawLongBits(frozen[0]));
        assertArrayEquals(frozen, estimateSizeFactorsForMatrix(counts, POSCOUNTS, geo, controls), 0);
        assertThrows(IllegalArgumentException.class, () -> estimateSizeFactorsForMatrix(counts, RATIO, null, new int[]{8}));
        assertThrows(IllegalArgumentException.class, () -> estimateSizeFactorsForMatrix(counts, RATIO, new double[4], controls));
    }

    @Test
    public void sparseCountsAndMissingRatios() {
        int[][] sparse = {{0, 7, 3}, {8, 0, 6}, {0, 0, 0}};
        assertThrows(IllegalStateException.class, () -> estimateSizeFactorsForMatrix(sparse));
        for (double x : estimateSizeFactorsForMatrix(sparse, POSCOUNTS_DDS)) assertTrue(x > 0);
        double[] subset = estimateSizeFactorsForMatrix(sparse, POSCOUNTS, null, new int[]{0});
        assertEquals(0x7ff00000000007a2L, Double.doubleToRawLongBits(subset[0]));
        assertTrue(Double.isFinite(subset[1]));
        assertThrows(IllegalStateException.class, () -> estimateSizeFactorsForMatrix(new int[][]{{0, 0}}, POSCOUNTS_DDS));
    }

    @Test
    public void lengthsUseDifferentRoundingOrdersAndRobustRules() {
        double[] sf = {.67, 1.33, 4.125, .92, 1.001};
        double[] bp = {151, 373, 1579, 2003, 713, 3344, 131, 1023};
        double[] kb = bp.clone();
        double[][] avg = new double[counts.length][sf.length];
        for (int i = 0; i < kb.length; i++) {
            kb[i] /= 1000;
            for (int j = 0; j < sf.length; j++) avg[i][j] = (i * sf.length + j + 1) * 7.25 + 331.125;
        }
        assertEquals(0x41024603784474c2L, Double.doubleToRawLongBits(CountsUtils.fpkm(counts, sf, kb)[4][1]));
        assertEquals(0x41024603784474c1L, Double.doubleToRawLongBits(CountsUtils.fpkmBasepairs(counts, sf, bp)[4][1]));
        assertEquals(0x41131a0016c9ff67L, Double.doubleToRawLongBits(CountsUtils.fpkmBasepairs(counts, null, bp, false)[4][1]));
        assertEquals(0x410b3d23f789854aL, Double.doubleToRawLongBits(CountsUtils.fpmAvgTxLength(counts, avg, true)[4][1]));
        assertEquals(0x4116477253b40078L, Double.doubleToRawLongBits(CountsUtils.fpkmAvgTxLength(counts, avg)[4][1]));
        assertEquals(0x411bc2629db1a6d1L, Double.doubleToRawLongBits(CountsUtils.fpkmAvgTxLength(counts, avg, false)[4][1]));
        assertThrows(IllegalArgumentException.class, () -> CountsUtils.fpkmAvgTxLength(counts, new double[1][5]));
    }
}
