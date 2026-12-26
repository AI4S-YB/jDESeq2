package org.deseq2;

import org.deseq2.analysis.SizeFactorEstimator;

import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/** Development-only protocol for the resident, preloaded benchmark. */
public final class WarmCoreWorker {
    private static final String[] NAMES = {"J15_vs_J21", "T15_vs_T21", "J15_vs_T15", "J21_vs_T21"};
    private static final int[][] INDICES = {{0,1,2,3,4,5}, {6,7,8,9,10,11}, {0,1,2,6,7,8}, {3,4,5,9,10,11}};

    private static void expect(BufferedReader in, String expected) throws Exception {
        if (!expected.equals(in.readLine())) throw new IllegalStateException("Expected " + expected);
    }

    @SuppressWarnings("unchecked")
    public static void main(String[] args) throws Exception {
        if (args.length != 3) throw new IllegalArgumentException("Expected COUNTS OUTPUT ROUNDS");
        PrintStream control = System.out;
        System.setOut(System.err); // isolated test process; reserve stdout for the protocol
        BufferedReader in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
        Map<String,Object> data = DESeqAnalysis.readCountMatrix(args[0]);
        List<String> genes = (List<String>) data.get("geneNames");
        List<String> samples = (List<String>) data.get("sampleNames");
        int[][] counts = (int[][]) data.get("countMatrix");
        int[][][] matrices = new int[4][][];
        List<List<String>> names = new ArrayList<>();
        for (int j = 0; j < 4; j++) {
            matrices[j] = DESeqAnalysis.subsetSamples(counts, INDICES[j]);
            List<String> columns = new ArrayList<>();
            for (int index : INDICES[j]) columns.add(samples.get(index));
            names.add(columns);
        }
        int rounds = Integer.parseInt(args[2]);
        control.println("READY " + genes.size());
        for (int i = 0; i < rounds; i++) {
            expect(in, "FIT " + i);
            PairwiseWald.Fit[] fits = new PairwiseWald.Fit[4];
            for (int j = 0; j < 4; j++) {
                fits[j] = PairwiseWald.fit(genes, matrices[j], names.get(j), 3,
                        SizeFactorEstimator.EstimationType.RATIO, DESeqAnalysis.FORENSIC, null);
            }
            control.println("FITTED " + i);
            expect(in, "WRITE " + i);
            Path dir = Files.createDirectory(Path.of(args[1], Integer.toString(i)));
            for (int j = 0; j < 4; j++) {
                PairwiseWald.Fit fit = fits[j];
                DESeqAnalysis.saveResults(dir.resolve(NAMES[j]).toString(), genes, fit.baseMeans, fit.dispGeneEst,
                        fit.mapResult.dispFit, fit.mapResult.dispMAP, fit.mapResult.dispOutlier,
                        fit.results, fit.sizeFactors, names.get(j));
            }
            control.println("WRITTEN " + i);
        }
        expect(in, "STOP");
        control.println("EXIT");
    }
}
