package org.deseq2;

import org.junit.After;
import org.junit.Test;

import java.util.Arrays;
import java.util.List;

import static org.junit.Assert.*;

/** An entry point refuses options it does not read instead of ignoring them. */
public class CliOptionsTest {
    private static final String[] PROBES = {"deseq2.unit.unknown", "deseq2.lfcTreshold", "deseq2.addMLE",
            "deseq2.normMatrix", "Deseq2.shrink", "desq2.debug.mckl", "deseq2shrink", "deseq2.shrink",
            "deseq2.debug.gene", "deseq2.pdf.epoch", "deseq2.norm", "deseq2.vst", "descriptive.unit.probe"};

    @After
    public void clear() {
        for (String probe : PROBES) {
            System.clearProperty(probe);
        }
    }

    @Test
    public void unknownOptionsAreListedNextToTheOnesTheEntryReads() {
        System.setProperty("deseq2.lfcTreshold", "0.5");
        System.setProperty("deseq2.addMLE", "true");
        List<String> bad = CliOptions.unsupported("deseq2.lfcThreshold");
        assertEquals(Arrays.asList("deseq2.addMLE", "deseq2.lfcTreshold"), bad);
        String message = CliOptions.message("GeneralDesignCLI", bad, "deseq2.lfcThreshold");
        assertTrue(message, message.startsWith(
                "Unsupported options for GeneralDesignCLI: -Ddeseq2.addMLE, -Ddeseq2.lfcTreshold. Options read here: "));
        String read = message.substring(message.indexOf("Options read here: "));
        assertTrue(read, read.startsWith("Options read here: -Ddeseq2.debug.gene, "));
        assertTrue(read, read.contains("-Ddeseq2.lfcThreshold"));
        assertFalse(read, read.contains("lfcTreshold"));
        assertTrue(read, read.endsWith("-Ddeseq2.rdist.coverage."));
    }

    @Test
    public void readOptionsAndUnrelatedPropertiesPass() {
        System.setProperty("deseq2.shrink", "normal");
        System.setProperty("deseq2.debug.gene", "g1");
        System.setProperty("deseq2.pdf.epoch", "946684800");
        System.setProperty("descriptive.unit.probe", "1");
        assertTrue(CliOptions.unsupported("deseq2.shrink", "deseq2.pdf.epoch").isEmpty());
        CliOptions.check("DESeqAnalysis", "deseq2.shrink", "deseq2.pdf.epoch");
        assertFalse(CliOptions.unsupported("deseq2.shrink").isEmpty());
    }

    @Test
    public void wrongCaseAndMisspelledPrefixesAreRefused() {
        System.setProperty("Deseq2.shrink", "normal");
        System.setProperty("desq2.debug.mckl", "1");
        System.setProperty("deseq2shrink", "normal");
        assertEquals(Arrays.asList("Deseq2.shrink (wrong case, use deseq2.shrink)", "deseq2shrink (misspelled option prefix, use deseq2.)",
                "desq2.debug.mckl (misspelled option prefix, use deseq2.)"),
                CliOptions.unsupported("deseq2.shrink"));
    }

    @Test
    public void checkNamesEveryOffenderAndPassesOnceTheyAreGone() {
        System.setProperty("deseq2.unit.unknown", "1");
        System.setProperty("deseq2.normMatrix", "none.csv");
        try {
            CliOptions.check("DESeqAnalysis", "deseq2.norm");
            fail("Expected refusal");
        } catch (IllegalArgumentException e) {
            assertTrue(e.getMessage(), e.getMessage().contains("-Ddeseq2.normMatrix"));
            assertTrue(e.getMessage(), e.getMessage().contains("-Ddeseq2.unit.unknown"));
        }
        System.clearProperty("deseq2.unit.unknown");
        System.clearProperty("deseq2.normMatrix");
        CliOptions.check("DESeqAnalysis", "deseq2.norm");
    }

    @Test
    public void presentKeepsTheGivenOrderAndSkipsUnsetOptions() {
        System.setProperty("deseq2.norm", "out.csv");
        System.setProperty("deseq2.vst", "fast");
        assertEquals(Arrays.asList("deseq2.vst", "deseq2.norm"),
                CliOptions.present("deseq2.vst", "deseq2.norm", "deseq2.plots"));
    }
}
