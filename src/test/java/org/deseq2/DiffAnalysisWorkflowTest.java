package org.deseq2;

import org.deseq2.gui.api.DiffAnalysisAPI;
import org.deseq2.data.CountMatrixInput;
import org.deseq2.gui.models.AnalysisResult;
import org.deseq2.gui.models.ComparisonPair;
import org.deseq2.gui.models.CountMatrixData;
import org.deseq2.gui.models.SampleGroup;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import static org.junit.Assert.*;

public class DiffAnalysisWorkflowTest {
    private static final String HEADER = "gene\tbaseMean\tlog2FoldChange\tlfcSE\tpvalue\tpadj";
    private static final String ALL = "C_vs_T_results.all.xls";
    private static final String SIG = "C_vs_T_results.padj01.logFC2.xls";

    @Rule public final TemporaryFolder tmp = new TemporaryFolder();

    private static final class Fixture {
        final List<String> samples = List.of("t2", "c1", "c3", "t1", "c2", "t3");
        final List<String> genes = new ArrayList<>();
        final int[][] rounded = new int[82][];
        final Path counts;
        final Path metadata;
        final Path comparisons;
        final SampleGroup control = new SampleGroup("C");
        final SampleGroup treatment = new SampleGroup("T");

        Fixture(Path dir) throws IOException {
            counts = dir.resolve("fractional counts.tsv");
            metadata = dir.resolve("sample.info");
            comparisons = dir.resolve("comp.info");
            StringBuilder table = new StringBuilder("gene\t" + String.join("\t", samples) + "\n");
            Random rng = new Random(31);
            for (int i = 0; i < 80; i++) {
                String gene = "g" + i;
                genes.add(gene);
                table.append(gene);
                rounded[i] = new int[samples.size()];
                for (int j = 0; j < samples.size(); j++) {
                    int value = 20 + i + rng.nextInt(28);
                    if (i % 17 == 0 && samples.get(j).startsWith("t")) value *= 8;
                    rounded[i][j] = value;
                    table.append('\t').append(value - 0.5);
                }
                table.append('\n');
            }
            table.append("boundary10\t1.1\t1.1\t0.1\t1.1\t1.1\t0.1\n");
            table.append("boundary11\t1.1\t1.1\t0.1\t1.1\t1.1\t1.1\n");
            genes.add("boundary10");
            genes.add("boundary11");
            rounded[80] = new int[]{2, 2, 1, 2, 2, 1};
            rounded[81] = new int[]{2, 2, 1, 2, 2, 2};
            Files.writeString(counts, table);
            Files.writeString(metadata, "t3\tflag\tT\nc2\tflag\tC\nc3\tflag\tC\nt2\tflag\tT\n"
                    + "c1\tflag\tC\nt1\tflag\tT\n");
            Files.writeString(comparisons, "C\tT\n");
            for (String sample : List.of("c2", "c3", "c1")) control.addSample(sample);
            for (String sample : List.of("t3", "t2", "t1")) treatment.addSample(sample);
        }

        void run(Path output, boolean refAtFirst, DiffAnalysis.Thresholds thresholds) throws Exception {
            new DiffAnalysis().runAnalysis(counts.toString(), metadata.toString(), comparisons.toString(),
                    "\t", refAtFirst, output.toString(), thresholds);
        }

        void runApi(Path output, DiffAnalysis.Thresholds thresholds) throws Exception {
            new DiffAnalysisAPI(null).runAnalysis(new CountMatrixData(counts.toString(), genes, samples, rounded),
                    List.of(control, treatment), List.of(new ComparisonPair("C", "T")),
                    output.toFile(), true, thresholds);
        }
    }

    @Test public void fileAndGuiApiProduceSameTables() throws Exception {
        Fixture fixture = new Fixture(tmp.newFolder("input").toPath());
        Path cli = tmp.newFolder("file").toPath();
        Path api = tmp.newFolder("api").toPath();
        fixture.run(cli, true, DiffAnalysis.Thresholds.DEFAULT);
        fixture.runApi(api, DiffAnalysis.Thresholds.DEFAULT);
        assertArrayEquals(Files.readAllBytes(cli.resolve(ALL)), Files.readAllBytes(api.resolve(ALL)));
        assertArrayEquals(Files.readAllBytes(cli.resolve(SIG)), Files.readAllBytes(api.resolve(SIG)));
        List<String> rows = Files.readAllLines(cli.resolve(ALL));
        assertEquals(82, rows.size());
        assertEquals(HEADER, rows.get(0));
        assertFalse(rows.stream().anyMatch(s -> s.startsWith("boundary10\t")));
        assertTrue(rows.stream().anyMatch(s -> s.startsWith("boundary11\t")));
        assertTrue(Files.readAllLines(cli.resolve(SIG)).size() > 1);
        assertTrue(lfc(rows, "g0") > 1);
        assertFalse(Files.exists(cli.resolve("T_vs_C_results.all.xls")));

        Path reverse = tmp.newFolder("reverse").toPath();
        fixture.run(reverse, false, DiffAnalysis.Thresholds.DEFAULT);
        assertTrue(lfc(Files.readAllLines(reverse.resolve(ALL)), "g0") < -1);
    }

    @Test public void appliesRowSumPadjAndLfcThresholdsFromGuiApi() throws Exception {
        Fixture fixture = new Fixture(tmp.newFolder("input").toPath());
        Path permissive = tmp.newFolder("permissive").toPath();
        Path padj = tmp.newFolder("padj").toPath();
        Path lfc = tmp.newFolder("lfc").toPath();
        fixture.runApi(permissive, new DiffAnalysis.Thresholds(11, 1, 0));
        fixture.runApi(padj, new DiffAnalysis.Thresholds(11, 0, 0));
        fixture.runApi(lfc, new DiffAnalysis.Thresholds(11, 1, 100));
        String filtered = "C_vs_T_results.filtered.xls";
        assertEquals(81, Files.readAllLines(permissive.resolve(ALL)).size());
        assertTrue(Files.readAllLines(permissive.resolve(filtered)).size() > 1);
        assertEquals(List.of(HEADER), Files.readAllLines(padj.resolve(filtered)));
        assertEquals(List.of(HEADER), Files.readAllLines(lfc.resolve(filtered)));
    }

    private static class Callback implements DiffAnalysisAPI.ProgressCallback {
        List<AnalysisResult> results;
        Exception failure;
        public void onProgress(int percent, String message) {}
        public void onLog(String message) {}
        public void onComplete(List<AnalysisResult> results) { this.results = results; }
        public void onError(Exception e) { failure = e; }
    }

    @Test public void guiPublishesAllThreeFilesWithCorrectDenominator() throws Exception {
        Fixture f = new Fixture(tmp.newFolder("inputs").toPath());
        Path cli = tmp.newFolder("cli").toPath();
        Path apiDir = tmp.newFolder("api results").toPath();
        Callback events = new Callback();
        DiffAnalysisAPI api = new DiffAnalysisAPI(events);
        String previous = System.getProperty("deseq2.pdf.epoch");
        try {
            System.setProperty("deseq2.pdf.epoch", "946684800");
            f.run(cli, true, DiffAnalysis.Thresholds.DEFAULT);
            api.runAnalysis(new CountMatrixData("unused", f.genes, f.samples, f.rounded),
                    List.of(f.control, f.treatment), List.of(new ComparisonPair("C", "T")), apiDir.toFile(), true);
        } finally {
            if (previous == null) System.clearProperty("deseq2.pdf.epoch");
            else System.setProperty("deseq2.pdf.epoch", previous);
        }
        assertNull(events.failure);
        AnalysisResult result = events.results.get(0);
        assertEquals(81, result.getTotalGenes());
        assertEquals(Files.readAllLines(cli.resolve(SIG)).size() - 1, result.getSignificantGenes());
        assertTrue(result.getTotalGenes() > result.getSignificantGenes());
        assertEquals("T_vs_C", result.getComparisonName());
        assertEquals("C_vs_T_MAplot.pdf", result.getMaPlotFile().getName());
        for (String name : List.of(ALL, SIG, "C_vs_T_MAplot.pdf")) {
            assertArrayEquals(name, Files.readAllBytes(cli.resolve(name)), Files.readAllBytes(apiDir.resolve(name)));
        }
        byte[] original = Files.readAllBytes(apiDir.resolve(ALL));
        assertThrows(IOException.class, () -> f.runApi(apiDir, DiffAnalysis.Thresholds.DEFAULT));
        assertArrayEquals(original, Files.readAllBytes(apiDir.resolve(ALL)));
    }

    @Test public void cancellationAfterFittingPublishesNothing() throws Exception {
        Fixture f = new Fixture(tmp.newFolder("data").toPath());
        Path dir = tmp.newFolder("cancelled").toPath();
        DiffAnalysisAPI[] api = new DiffAnalysisAPI[1];
        Callback events = new Callback() {
            @Override public void onProgress(int percent, String message) {
                if (percent == 95) api[0].cancel();
            }
        };
        api[0] = new DiffAnalysisAPI(events);
        try {
            assertThrows(java.util.concurrent.CancellationException.class, () -> api[0].runAnalysis(
                    new CountMatrixData("unused", f.genes, f.samples, f.rounded), List.of(f.control, f.treatment),
                    List.of(new ComparisonPair("C", "T")), dir.toFile(), true));
        } finally {
            Thread.interrupted();
        }
        assertNull(events.results);
        assertNull(events.failure);
        try (var files = Files.list(dir)) { assertEquals(0, files.count()); }
    }

    @Test public void sharedReaderRejectsCorruptionAndPreservesQuotedIdentifiers() throws Exception {
        Path counts = tmp.newFile().toPath();
        Files.writeString(counts, "\ufeffgene_id,\"s1\",s2\r\n\"g,1\",1.2,2e-10\n\"g\"\"2\",3,0\n");
        CountMatrixInput f = CountMatrixInput.read(counts, "auto", 1);
        assertEquals(List.of("g,1", "g\"2"), f.genes);
        assertArrayEquals(new int[]{2,1}, f.counts[0]);
        assertEquals(2, f.roundedValues);
        assertEquals("2e-10", f.preview[0][2]);
        assertEquals(1, f.preview.length);
        for (String malformed : List.of("g,1", "g,1,", "g,-2,0", "g,NaN,0", "g,2147483648,2", "\"g,1,2")) {
            Files.writeString(counts, "gene_id,s1,s2\n" + malformed + "\n");
            assertThrows(IOException.class, () -> CountMatrixInput.read(counts, "auto", 1));
        }
        assertThrows(IllegalArgumentException.class, () -> DiffAnalysis.comparisonPrefix("../C", "T"));
        assertThrows(IllegalArgumentException.class, () -> DiffAnalysis.comparisonPrefix("C", "T\\other"));
    }

    private static double lfc(List<String> rows, String gene) {
        return rows.stream().filter(s -> s.startsWith(gene + '\t'))
                .mapToDouble(s -> Double.parseDouble(s.split("\t")[2])).findFirst().orElseThrow();
    }
}
