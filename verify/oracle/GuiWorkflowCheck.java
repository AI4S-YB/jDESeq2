package org.deseq2.gui.panels;

import org.deseq2.data.CountMatrixInput;
import org.deseq2.gui.api.DiffAnalysisAPI;
import org.deseq2.gui.models.AnalysisResult;
import org.deseq2.gui.models.ComparisonPair;
import org.deseq2.gui.models.CountMatrixData;
import org.deseq2.gui.models.SampleGroup;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.CancellationException;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicReference;

/** Exercise the real in-memory GUI adapter and full CSV export, without an interactive desktop. */
public final class GuiWorkflowCheck implements DiffAnalysisAPI.ProgressCallback {
    private final CountMatrixData data;
    private final List<SampleGroup> groups;
    private final List<ComparisonPair> comparisons = new ArrayList<>();
    private final DiffAnalysisAPI api = new DiffAnalysisAPI(this);
    private List<AnalysisResult> results;
    private int progress;
    private Exception failure;

    private GuiWorkflowCheck(Path demo) throws IOException {
        Path path = demo.resolve("gene_count_matrix.csv");
        CountMatrixInput input = CountMatrixInput.read(path, "auto", 10);
        data = new CountMatrixData(path.toString(), input.genes, input.samples, input.counts);
        Map<String, SampleGroup> byName = new LinkedHashMap<>();
        for (String line : Files.readAllLines(demo.resolve("sample.info"))) {
            String[] fields = line.split("\t", -1);
            byName.computeIfAbsent(fields[2], SampleGroup::new).addSample(fields[0]);
        }
        groups = new ArrayList<>(byName.values());
        for (String line : Files.readAllLines(demo.resolve("comp.info"))) {
            String[] pair = line.split("\t", -1);
            comparisons.add(new ComparisonPair(pair[0], pair[1]));
        }
        require(input.genes.size() == 31896 && groups.size() == 4 && comparisons.size() == 4, "Wrong demo layout");
    }

    private static void require(boolean ok, String reason) {
        if (!ok) throw new AssertionError(reason);
    }

    @Override public void onProgress(int percent, String message) {
        require(percent >= progress && percent <= 100, "Invalid progress");
        progress = percent;
    }

    @Override public void onLog(String message) { }
    @Override public void onComplete(List<AnalysisResult> value) { results = value; }
    @Override public void onError(Exception error) { failure = error; }

    private void cancelActiveFit(Path out) throws Exception {
        AtomicReference<Throwable> thrown = new AtomicReference<>();
        Thread worker = new Thread(() -> {
            try {
                api.runAnalysis(data, groups, comparisons, out.toFile(), true);
            } catch (Throwable error) {
                thrown.set(error);
            }
        }, "gui-cancellation-test");
        worker.start();
        boolean observed = false;
        long stop = System.nanoTime() + TimeUnit.SECONDS.toNanos(30);
        while (worker.isAlive() && !observed && System.nanoTime() < stop) {
            for (StackTraceElement frame : worker.getStackTrace()) {
                if (frame.getClassName().equals("org.deseq2.PairwiseWald") && frame.getMethodName().equals("fit")) {
                    observed = true;
                    break;
                }
            }
            if (!observed) Thread.sleep(2);
        }
        long start = System.nanoTime();
        api.cancel();
        worker.join(TimeUnit.SECONDS.toMillis(60));
        long elapsed = TimeUnit.NANOSECONDS.toMillis(System.nanoTime() - start);
        require(observed && !worker.isAlive() && thrown.get() instanceof CancellationException,
                "Active-fit cancellation failed: " + thrown.get());
        require(failure == null && results == null && progress < 100, "Cancelled job reported completion");
        try (var paths = Files.list(out)) {
            require(paths.findAny().isEmpty(), "Cancelled job leaked files");
        }
        System.out.println("CANCEL activeFit=true published=0 cleanup_ms=" + elapsed);
    }

    private void run(Path out, boolean refAtFirst) throws Exception {
        progress = 0;
        results = null;
        Path resultsDir = Files.createDirectory(out.resolve("api-" + refAtFirst));
        Path csvDir = Files.createDirectory(out.resolve("csv-" + refAtFirst));
        api.runAnalysis(data, groups, comparisons, resultsDir.toFile(), refAtFirst);
        require(failure == null && progress == 100 && results != null && results.size() == comparisons.size(),
                "API did not finish all comparisons");
        for (int i = 0; i < results.size(); i++) {
            AnalysisResult result = results.get(i);
            ComparisonPair pair = comparisons.get(i);
            String prefix = pair.getControl() + "_vs_" + pair.getTreatment();
            String effect = refAtFirst ? pair.getComparisonName() : prefix;
            require(result.getComparisonName().equals(effect), "Incorrect GUI effect direction");
            require(result.getMaPlotFile().getName().equals(prefix + "_MAplot.pdf"), "Wrong plot name or order");
            for (var file : List.of(result.getAllResultsFile(), result.getFilteredResultsFile())) {
                require(file.getName().startsWith(prefix + "_results."), "Unexpected table name or order");
                ResultsPanel.exportCsv(file.toPath(), csvDir.resolve(file.getName() + ".csv"));
            }
            System.out.printf("GUIROW %s %s %s %d %d %d %d%n", refAtFirst, prefix, effect, result.getTotalGenes(),
                    result.getSignificantGenes(), result.getUpregulatedGenes(), result.getDownregulatedGenes());
        }
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 2) throw new IllegalArgumentException("Expected DEMO OUT");
        GuiWorkflowCheck probe = new GuiWorkflowCheck(Path.of(args[0]));
        Path out = Path.of(args[1]);
        probe.cancelActiveFit(Files.createDirectory(out.resolve("cancelled")));
        // Reusing the same instance after cancellation must start with clean state.
        probe.run(out, true);
        probe.run(out, false);
    }
}
