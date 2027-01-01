package org.deseq2;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import org.deseq2.analysis.DESeqResults;
import org.deseq2.analysis.SizeFactorEstimator;
import org.deseq2.analysis.WaldHypothesis;
import org.deseq2.math.RStudentT;
import org.deseq2.math.X87Sum;
import org.junit.Test;

import static org.junit.Assert.*;

public class PairwiseWaldParityTest {
    @Test public void storedTPValueUsesTheOriginalGeneDf() throws IOException {
        int[][] counts = background(4);
        counts[0] = new int[8];
        counts[1] = new int[]{195, 374, 118, 172, 192, 242, 610, 500};
        double[] df = new double[counts.length];
        Arrays.fill(df, 12);
        df[0] = 3;

        // No replacement with four replicates. R subsets df by !allZero,
        // so the first fitted gene still uses its own df, not df[0].
        DESeqResults result = fit(counts, df).results;
        assertMissingRow(result, 0);
        double stat = Math.abs(result.getWaldStatistic()[1]);
        assertTrue("fixture must yield a finite nonzero statistic", Double.isFinite(stat) && stat > 0);
        double expected = 2 * RStudentT.pt(stat, df[1], false, false);
        assertNotEquals(2 * RStudentT.pt(stat, df[0], false, false), expected, 1e-8);
        assertEquals(expected, result.getPvalue()[1], 0);
    }

    @Test public void replacementToZeroReportsZerosAlongsideRefittedGenes() throws IOException {
        checkNowZero(true);
    }

    @Test public void replacementToZeroReportsZerosEvenWhenNoGeneIsRefitted() throws IOException {
        checkNowZero(false);
    }

    private static void checkNowZero(boolean mixedRefit) throws IOException {
        int[][] counts = background(8);
        counts[0] = new int[16];
        counts[0][2] = 5000;
        counts[1] = new int[16];
        if (mixedRefit) counts[2][2] += 5000;

        PairwiseWald.Fit fit = fit(counts);
        DESeqResults result = fit.results;
        assertEquals("the singleton spike must be replaced with zero", 0, result.getBaseMean()[0], 0);
        if (mixedRefit) {
            double mean = result.getBaseMean()[2];
            assertTrue("a second gene must be replaced and still expressed",
                    mean > 0 && mean < normalizedMean(counts[2], fit.sizeFactors) / 2);
        } else {
            for (int i = 2; i < counts.length; i++) {
                assertEquals("no nonzero row should change", normalizedMean(counts[i], fit.sizeFactors),
                        result.getBaseMean()[i], 0);
            }
        }
        assertMissingRow(result, 1);
        assertArrayEquals("results.R nowZero rule", new double[]{0, 0, 0, 1},
                new double[]{result.getLog2FoldChange()[0], result.getLfcSE()[0],
                        result.getWaldStatistic()[0], result.getPvalue()[0]}, 0);
    }

    private static void assertMissingRow(DESeqResults result, int i) {
        assertEquals(0, result.getBaseMean()[i], 0);
        assertTrue(Double.isNaN(result.getLog2FoldChange()[i]));
        assertTrue(Double.isNaN(result.getLfcSE()[i]));
        assertTrue(Double.isNaN(result.getWaldStatistic()[i]));
        assertTrue(Double.isNaN(result.getPvalue()[i]));
    }

    private static double normalizedMean(int[] counts, double[] sf) {
        double[] normalized = new double[counts.length];
        for (int i = 0; i < counts.length; i++) normalized[i] = counts[i] / sf[i];
        return X87Sum.rRowMean(normalized);
    }

    private static PairwiseWald.Fit fit(int[][] counts, double... df) throws IOException {
        int samples = counts[0].length;
        return PairwiseWald.fit(names("g", counts.length), counts, names("s", samples),
                samples / 2, SizeFactorEstimator.EstimationType.RATIO, true, null, null,
                new WaldHypothesis(0, WaldHypothesis.Alternative.greaterAbs, true, df));
    }

    private static List<String> names(String prefix, int size) {
        List<String> names = new ArrayList<>();
        for (int i = 0; i < size; i++) names.add(prefix + i);
        return names;
    }

    private static int[][] background(int replicates) {
        Random random = new Random(43028);
        int[][] counts = new int[40][2 * replicates];
        for (int i = 0; i < counts.length; i++) {
            int mean = 25 + 7 * i;
            for (int s = 0; s < counts[i].length; s++) {
                double center = s >= replicates && i % 4 == 0 ? 1.5 * mean : mean;
                counts[i][s] = (int) Math.round(center * (0.55 + 0.90 * random.nextDouble()));
            }
        }
        return counts;
    }
}
