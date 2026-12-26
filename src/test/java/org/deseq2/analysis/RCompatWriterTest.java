package org.deseq2.analysis;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import org.junit.Test;
import static org.junit.Assert.*;

/** Literal outputs from R 4.1.2 formatC/write.csv, including final LF. */
public class RCompatWriterTest {
    @Test
    public void scalarG17UsesMinimumWidthAndSignedZero() {
        assertEquals("                 1", RCompatWriter.formatG17(1));
        assertEquals("                -0", RCompatWriter.formatG17(-0.0));
        assertEquals("             1e-08", RCompatWriter.formatG17(1e-8));
        // R's formatC prints NA for R's NA (either payload, low word 1954) and NaN otherwise
        assertEquals("                NA", RCompatWriter.formatG17(org.deseq2.math.RDpq.NA_REAL));
        assertEquals("                NA", RCompatWriter.formatG17(org.deseq2.math.RDpq.QUIET_NA_REAL));
        assertEquals("               NaN", RCompatWriter.formatG17(Double.NaN));
        assertEquals("               Inf", RCompatWriter.formatG17(Double.POSITIVE_INFINITY));
        assertEquals("0.33333333333333331", RCompatWriter.formatG17(1.0 / 3.0));
        assertEquals("1.2345678901234568e-150", RCompatWriter.formatG17(1.2345678901234567e-150));
    }

    @Test
    public void optionalMatricesPreserveCategoriesAndSignedZero() throws Exception {
        Path file = Files.createTempFile("optional-matrix-", ".csv");
        try {
            RCompatWriter.writeMatrix(file.toString(), Arrays.asList("基因,1", "g\"2"),
                    Arrays.asList("s1", "two,cols"), new double[][]{
                            {org.deseq2.math.RDpq.NA_REAL, Double.NaN},
                            {org.deseq2.math.RDpq.QUIET_NA_REAL, -0.0}});
            assertEquals("gene,s1,\"two,cols\"\n\"基因,1\",NA,NaN\n\"g\"\"2\",NA,-0\n", Files.readString(file));
        } finally {
            Files.deleteIfExists(file);
        }
    }

    @Test
    public void dispersionPlotDoesNotTurnMissingOutlierFlagsIntoFalse() throws Exception {
        Path file = Files.createTempFile("disp-plot-", ".csv");
        try {
            Plots.writePlotDispEsts(file.toString(), Arrays.asList("zero", "fit"), new double[]{0, 5},
                    new double[]{org.deseq2.math.RDpq.NA_REAL, 1}, new double[]{org.deseq2.math.RDpq.NA_REAL, .5},
                    new double[]{org.deseq2.math.RDpq.NA_REAL, .25}, new boolean[]{false, false});
            assertEquals("gene,baseMean,dispGeneEst,dispFit,dispMAP,dispOutlier\n"
                    + "zero,0,NA,NA,NA,NA\nfit,5,1,0.5,0.25,false\n", Files.readString(file));
        } finally {
            Files.deleteIfExists(file);
        }
    }

    @Test
    public void quotedReferenceKeepsLogicalNaAndEscapesCharacterFields() throws Exception {
        Path file = Files.createTempFile("r-write-quoted-", ".csv");
        String before = System.getProperty("deseq2.csv.profile");
        try {
            System.setProperty("deseq2.csv.profile", "quoted");
            RCompatWriter.writeCsv(file.toString(), "gene,v,dispOutlier", Arrays.asList(
                    new String[]{"a,\"b", RCompatWriter.formatG17(1),
                            RCompatWriter.formatDispersionOutlier(false, false)},
                    new String[]{"long", RCompatWriter.formatG17(Double.NaN),
                            RCompatWriter.formatDispersionOutlier(false, true)}));
            byte[] expected = ("\"gene\",\"v\",\"dispOutlier\"\n"
                    + "\"a,\"\"b\",\"                 1\",FALSE\n"
                    + "\"long\",\"               NaN\",\n").getBytes(StandardCharsets.UTF_8);
            assertArrayEquals(expected, Files.readAllBytes(file));
        } finally {
            if (before == null) System.clearProperty("deseq2.csv.profile");
            else System.setProperty("deseq2.csv.profile", before);
            Files.deleteIfExists(file);
        }
    }

    @Test
    public void writeCsvDoesNotPadTextOrRepadNumericNeighbours() throws Exception {
        Path file = Files.createTempFile("r-write-csv-", ".csv");
        try {
            RCompatWriter.writeCsv(file.toString(), "gene,v,b", Arrays.asList(
                    new String[]{"a", RCompatWriter.formatG17(1), "FALSE"},
                    new String[]{"long", RCompatWriter.formatG17(1.0/3.0), ""}));
            byte[] expected = ("gene,v,b\na,                 1,FALSE\n"
                    + "long,0.33333333333333331,\n").getBytes(StandardCharsets.UTF_8);
            assertArrayEquals(expected, Files.readAllBytes(file));
        } finally {
            Files.deleteIfExists(file);
        }
    }
}
