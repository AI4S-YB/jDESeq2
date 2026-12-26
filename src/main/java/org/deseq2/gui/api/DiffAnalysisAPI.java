package org.deseq2.gui.api;

import org.deseq2.DiffAnalysis;
import org.deseq2.gui.models.*;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.CancellationException;

/** GUI adapter for the same in-memory comparison and exports used by the CLI. */
public class DiffAnalysisAPI {
    private final ProgressCallback progressCallback;
    private Thread worker;
    private boolean publishing;
    // Set by cancel(): an interrupt can also surface as ClosedByInterruptException, which
    // clears the interrupt flag, so the request itself must be remembered.
    private volatile boolean cancelRequested;

    public interface ProgressCallback {
        void onProgress(int percentage, String message);
        void onLog(String message);
        void onComplete(List<AnalysisResult> results);
        void onError(Exception e);
    }

    public DiffAnalysisAPI(ProgressCallback callback) {
        this.progressCallback = callback;
    }

    public void runAnalysis(CountMatrixData countMatrix, List<SampleGroup> groups,
                            List<ComparisonPair> comparisons, File outputDir, boolean refAtFirst) throws Exception {
        runAnalysis(countMatrix, groups, comparisons, outputDir, refAtFirst, DiffAnalysis.Thresholds.DEFAULT);
    }

    public void runAnalysis(CountMatrixData countMatrix, List<SampleGroup> groups,
                            List<ComparisonPair> comparisons, File outputDir, boolean refAtFirst,
                            DiffAnalysis.Thresholds thresholds) throws Exception {
        synchronized (this) {
            if (worker != null) throw new IllegalStateException("Analysis already running");
            worker = Thread.currentThread();
            publishing = false;
            cancelRequested = false;
        }
        try {
            reportProgress(5, "Validating inputs...");
            if (countMatrix == null) throw new IllegalArgumentException("Count matrix is null");
            if (groups == null || groups.isEmpty()) throw new IllegalArgumentException("No sample groups defined");
            if (comparisons == null || comparisons.isEmpty()) throw new IllegalArgumentException("No comparisons defined");
            Map<String, String> metadata = new LinkedHashMap<>();
            for (SampleGroup group : groups) {
                for (String sample : group.getSamples()) {
                    if (metadata.putIfAbsent(sample, group.getName()) != null) {
                        throw new IllegalArgumentException("Sample belongs to multiple groups: " + sample);
                    }
                }
            }
            Path output = Files.createDirectories(outputDir.toPath());
            List<AnalysisResult> results = new ArrayList<>();
            Set<String> names = new HashSet<>();
            List<Path> targets = new ArrayList<>();
            for (ComparisonPair pair : comparisons) {
                String prefix = DiffAnalysis.comparisonPrefix(pair.getControl(), pair.getTreatment());
                if (!names.add(prefix)) throw new IllegalArgumentException("Repeated comparison: " + prefix);
                AnalysisResult result = new AnalysisResult(refAtFirst ? pair.getComparisonName() : prefix);
                result.setAllResultsFile(output.resolve(prefix + "_results.all.xls").toFile());
                result.setFilteredResultsFile(output.resolve(prefix + thresholds.filteredResultSuffix()).toFile());
                result.setMaPlotFile(output.resolve(prefix + "_MAplot.pdf").toFile());
                results.add(result);
                targets.add(result.getAllResultsFile().toPath());
                targets.add(result.getFilteredResultsFile().toPath());
                targets.add(result.getMaPlotFile().toPath());
            }
            for (Path target : targets) {
                if (Files.exists(target, LinkOption.NOFOLLOW_LINKS)) {
                    throw new IOException("Output already exists; select a new output directory: " + target);
                }
            }

            // Never expose a partially written file while fitting, or leave a
            // completed first comparison in the output folder after cancellation.
            Path stage = Files.createTempDirectory(output, ".deseq2-");
            try {
                DiffAnalysis analysis = new DiffAnalysis();
                for (int i = 0; i < comparisons.size(); i++) {
                    ComparisonPair pair = comparisons.get(i);
                    reportProgress(10 + 80 * i / comparisons.size(), "Fitting " + results.get(i).getComparisonName());
                    checkCancelled();
                    analysis.runComparison(countMatrix.getGeneIds(), countMatrix.getSampleIds(),
                            countMatrix.getCounts(), metadata, pair.getControl(), pair.getTreatment(),
                            refAtFirst, stage, thresholds);
                    checkCancelled();
                    readCounts(stage, results.get(i));
                }
                reportProgress(95, "Saving results...");
                synchronized (this) {
                    checkCancelled();
                    publishing = true;
                }
                for (Path target : targets) Files.move(stage.resolve(target.getFileName()), target);
            } finally {
                // Only the files for this run can be removed, never pre-existing results.
                for (Path target : targets) Files.deleteIfExists(stage.resolve(target.getFileName()));
                Files.deleteIfExists(stage);
            }
            reportProgress(100, "Analysis complete!");
            if (progressCallback != null) progressCallback.onComplete(results);
        } catch (CancellationException e) {
            throw e;
        } catch (Exception e) {
            // Interrupting the thread during a channel read or write fails that operation.
            // Once the user asked to cancel, that is still a cancellation, not an error.
            if (cancelRequested) throw new CancellationException("Analysis cancelled");
            if (progressCallback != null) progressCallback.onError(e);
            throw e;
        } finally {
            synchronized (this) {
                worker = null;
            }
        }
    }

    /** Interrupt the analysis thread, but do not interrupt final publication. */
    public synchronized void cancel() {
        if (worker != null && !publishing) {
            cancelRequested = true;
            worker.interrupt();
        }
    }

    private void checkCancelled() {
        if (cancelRequested || Thread.currentThread().isInterrupted()) {
            throw new CancellationException("Analysis cancelled");
        }
    }

    private static void readCounts(Path stage, AnalysisResult result) throws IOException {
        Path all = stage.resolve(result.getAllResultsFile().getName());
        Path filtered = stage.resolve(result.getFilteredResultsFile().getName());
        if (!Files.isRegularFile(stage.resolve(result.getMaPlotFile().getName()))) {
            throw new IOException("Missing MA plot for " + result.getComparisonName());
        }
        try (var rows = Files.lines(all)) {
            result.setTotalGenes(Math.toIntExact(rows.skip(1).count()));
        }
        int significant = 0, up = 0, down = 0;
        try (BufferedReader br = Files.newBufferedReader(filtered)) {
            if (br.readLine() == null) throw new IOException("Missing result header: " + filtered);
            for (String line; (line = br.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 6) throw new IOException("Malformed result table: " + filtered);
                double lfc = Double.parseDouble(fields[2]);
                if (lfc > 0) up++;
                if (lfc < 0) down++;
                significant++;
            }
        }
        result.setSignificantGenes(significant);
        result.setUpregulatedGenes(up);
        result.setDownregulatedGenes(down);
    }

    private void reportProgress(int percentage, String message) {
        if (progressCallback != null) progressCallback.onProgress(percentage, message);
    }
}
