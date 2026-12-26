package org.deseq2;

import org.junit.After;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;

import static org.junit.Assert.*;

/** The entry points refuse unread options before they read any input. */
public class CliEntryOptionsTest {
    @Rule public TemporaryFolder temp = new TemporaryFolder();

    private static final String[] USED = {"deseq2.vst", "deseq2.normMatrix", "deseq2.shrink", "deseq2.pdf.epoch",
            "deseq2.sizeFactors", "deseq2.lfcThreshold", "deseq2.altHypothesis", "deseq2.useT", "deseq2.norm"};

    private interface Task {
        void run() throws Exception;
    }

    @After
    public void clear() {
        for (String used : USED) {
            System.clearProperty(used);
        }
    }

    private static IllegalArgumentException refusal(Task task) throws Exception {
        try {
            task.run();
            fail("Expected refusal");
            return null;
        } catch (IllegalArgumentException e) {
            return e;
        }
    }

    private static void stoppedByTheMissingInput(Task task) throws Exception {
        try {
            task.run();
            fail("Expected a missing input");
        } catch (IOException expected) {
            // the option check passed; the missing counts file stopped the run
        }
    }

    @Test
    public void generalDesignCliRefusesAnOptionOfAnotherEntryPoint() throws Exception {
        System.setProperty("deseq2.vst", "fast");
        File out = new File(temp.getRoot(), "out");
        IllegalArgumentException e = refusal(() -> GeneralDesignCLI.main(
                new String[]{"missing.csv", "missing.csv", "~1", out.getPath()}));
        assertTrue(e.getMessage(), e.getMessage().startsWith(
                "Unsupported option for GeneralDesignCLI: -Ddeseq2.vst. Options read here: "));
        assertFalse(out.exists());
    }

    @Test
    public void generalDesignCliReadsTheOptionsItNames() throws Exception {
        System.setProperty("deseq2.normMatrix", "none.csv");
        stoppedByTheMissingInput(() -> GeneralDesignCLI.main(
                new String[]{"missing.csv", "missing.csv", "~1", new File(temp.getRoot(), "out").getPath()}));
    }

    @Test
    public void deseqAnalysisRefusesAnOptionOfAnotherEntryPoint() throws Exception {
        System.setProperty("deseq2.normMatrix", "none.csv");
        IllegalArgumentException e = refusal(() -> new DESeqAnalysis().run(new String[]{"missing.csv"}));
        assertTrue(e.getMessage(), e.getMessage().startsWith(
                "Unsupported option for DESeqAnalysis: -Ddeseq2.normMatrix. Options read here: "));
    }

    @Test
    public void deseqAnalysisReadsTheOptionsItNames() throws Exception {
        System.setProperty("deseq2.norm", "out.csv");
        stoppedByTheMissingInput(() -> new DESeqAnalysis().run(new String[]{"missing.csv"}));
    }

    @Test
    public void threeFileCliRefusesAnalysisOptionsAndReadsThePdfClock() throws Exception {
        System.setProperty("deseq2.shrink", "ashr");
        IllegalArgumentException e = refusal(() ->
                DiffAnalysis.main(new String[]{"missing.csv", "missing.info", "missing.comp"}));
        assertTrue(e.getMessage(), e.getMessage().startsWith(
                "Unsupported option for DiffAnalysis: -Ddeseq2.shrink. Options read here: "));
        System.clearProperty("deseq2.shrink");
        System.setProperty("deseq2.pdf.epoch", "946684800");
        stoppedByTheMissingInput(() ->
                DiffAnalysis.main(new String[]{"missing.csv", "missing.info", "missing.comp"}));
    }

    @Test
    public void factorialModeRefusesTransformOptionsButNotRestatedDefaults() throws Exception {
        System.setProperty("deseq2.vst", "fast");
        try {
            DESeqAnalysis.checkFactorialOptions();
            fail("Expected refusal");
        } catch (IllegalArgumentException e) {
            assertTrue(e.getMessage(), e.getMessage().endsWith(": deseq2.vst"));
        }
        System.clearProperty("deseq2.vst");
        System.setProperty("deseq2.sizeFactors", "ratio");
        System.setProperty("deseq2.lfcThreshold", "0");
        System.setProperty("deseq2.altHypothesis", "greaterAbs");
        System.setProperty("deseq2.useT", "false");
        DESeqAnalysis.checkFactorialOptions();
        System.setProperty("deseq2.useT", "true");
        refusal(DESeqAnalysis::checkFactorialOptions);
    }

    @Test
    public void factorialRunRefusesTransformOptionsBeforeAnalysing() throws Exception {
        File dir = temp.newFolder("factorial");
        Files.write(new File(dir, "counts.csv").toPath(), "gene,s1,s2\ng1,1,2\n".getBytes(StandardCharsets.UTF_8));
        Files.write(new File(dir, "sample_info.csv").toPath(), "sample,group\n".getBytes(StandardCharsets.UTF_8));
        Files.write(new File(dir, "annotation.csv").toPath(), "sample,stage,genotype\n".getBytes(StandardCharsets.UTF_8));
        System.setProperty("deseq2.vst", "fast");
        IllegalArgumentException e = refusal(() -> new DESeqAnalysis().run(new String[]{
                new File(dir, "counts.csv").getPath(), new File(temp.getRoot(), "out").getPath(),
                new File(dir, "sample_info.csv").getPath()}));
        assertEquals("The factorial LRT requires ratio factors and no Wald or shrinkage options: deseq2.vst",
                e.getMessage());
    }
}
