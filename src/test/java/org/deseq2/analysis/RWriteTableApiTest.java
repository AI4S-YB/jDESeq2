package org.deseq2.analysis;

import java.io.ByteArrayOutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import org.junit.Test;
import static org.junit.Assert.*;

public class RWriteTableApiTest {
    @Test public void formatColumnIsPerValueAndUsesFifteenDigits() {
        assertArrayEquals(new String[]{"1", "2.5", "1e-07", "1.23456789012346", "0", "NA"},
                RWriteTable.formatColumn(new double[]{1, 2.5, 1e-7, 1.2345678901234567, -0.0, Double.NaN}));
        assertArrayEquals(new String[]{"1e+00", "2.5e+00", "1e-07"},
                RWriteTable.formatColumn(new double[]{1, 2.5, 1e-7}, null, -5));
    }

    @Test public void missingMasksOverrideFiniteValuesWithoutLosingNanDistinctionInGenericFormat() throws Exception {
        assertArrayEquals(new String[]{"NA", "2"},
                RWriteTable.formatColumn(new double[]{1, 2}, new boolean[]{true, false}, 0));
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        RWriteTable.write(out,
                RWriteTable.doubles("real", new double[]{1, Double.NaN}, new boolean[]{true, false}),
                RWriteTable.integers("int", new int[]{1, Integer.MIN_VALUE}, new boolean[]{true, false}),
                RWriteTable.booleans("logical", new boolean[]{true, false}, new boolean[]{true, false}));
        assertEquals("real\tint\tlogical\nNA\tNA\tNA\nNA\tNA\tFALSE\n", out.toString("UTF-8"));
        assertArrayEquals(new String[]{" NA", "NaN"}, RWriteTable.formatVector(new double[]{
                Double.longBitsToDouble(0x7ff00000000007a2L), Double.NaN}, 7, 0));
    }

    @Test public void defensiveCopiesKeepColumnNamesAndValuesStable() throws Exception {
        double[] values = {1};
        boolean[] missing = {false};
        RWriteTable.Column c = RWriteTable.doubles("x", values, missing);
        values[0] = 9;
        missing[0] = true;
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        RWriteTable.write(out, c);
        assertEquals("x", c.name());
        assertEquals(1, c.size());
        assertEquals("x\n1\n", out.toString("UTF-8"));
    }

    @Test public void longExtensionDoesNotConvertThroughBinary64OrReserveASentinel() throws Exception {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        RWriteTable.write(out, RWriteTable.longs("x", Long.MIN_VALUE, 9007199254740993L, Long.MAX_VALUE));
        assertEquals("x\n-9223372036854775808\n9007199254740993\n9223372036854775807\n", out.toString("UTF-8"));
        out.reset();
        RWriteTable.write(out, RWriteTable.longs("x", new long[]{Long.MIN_VALUE}, new boolean[]{true}));
        assertEquals("x\nNA\n", out.toString("UTF-8"));
    }

    @Test public void pathWriterUsesUtf8LfAndDoesNotQuoteOrEscape() throws Exception {
        Path file = Files.createTempFile("r-write-table-", ".tsv");
        try {
            RWriteTable.write(file, RWriteTable.strings("gene", "\u57fa\u56e0", "tab\tquote\"\nnext"),
                    RWriteTable.doubles("baseMean", 1, -0.0));
            assertArrayEquals(("gene\tbaseMean\n\u57fa\u56e0\t1\ntab\tquote\"\nnext\t0\n")
                    .getBytes(StandardCharsets.UTF_8), Files.readAllBytes(file));
            RWriteTable.write(file, -5, RWriteTable.doubles("x", 1));
            assertArrayEquals("x\n1e+00\n".getBytes(StandardCharsets.UTF_8), Files.readAllBytes(file));
        } finally { Files.deleteIfExists(file); }
    }

    @Test public void outputStreamRemainsOpenAndIsFlushed() throws Exception {
        class Stream extends ByteArrayOutputStream {
            boolean closed;
            @Override public void close() { closed = true; }
        }
        Stream out = new Stream();
        RWriteTable.write(out, RWriteTable.strings("x", "a"));
        assertFalse(out.closed);
        assertEquals("x\na\n", out.toString("UTF-8"));
    }

    @Test public void numericFormattingIgnoresDefaultLocale() throws Exception {
        Locale before = Locale.getDefault();
        try {
            Locale.setDefault(Locale.GERMANY);
            assertEquals("1.23456789012346", RWriteTable.formatValue(1.2345678901234567));
            assertEquals("1e-150", RWriteTable.formatValue(1e-150));
        } finally { Locale.setDefault(before); }
    }

    @Test public void binary64RoundedTableLiteralsAndFixedRoundingAreNotSimplified() {
        assertEquals("1e-11", RWriteTable.formatValue(Double.longBitsToDouble(0x3da5fd7fe1796492L)));
        // R fixed format can print more than 15 significant digits; do not pre-round to 15.
        assertEquals("123456789012345680", RWriteTable.formatValue(123456789012345678.0));
        assertArrayEquals(new String[]{"9996"}, RWriteTable.formatVector(new double[]{9996}, 3, 0));
    }

    @Test public void invalidWidthsAndMasksFailBeforeWritingBytes() throws Exception {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        assertThrows(IllegalArgumentException.class, () -> RWriteTable.write(out,
                RWriteTable.strings("x", "a"), RWriteTable.doubles("y", 1, 2)));
        assertEquals(0, out.size());
        assertThrows(IllegalArgumentException.class,
                () -> RWriteTable.doubles("x", new double[]{1}, new boolean[0]));
        assertThrows(IllegalArgumentException.class,
                () -> RWriteTable.formatColumn(new double[]{1}, new boolean[0], 0));
    }

    @Test public void unsupportedDigitsAndNonRStringsFailExplicitly() {
        for (int digits : new int[]{Integer.MIN_VALUE, -1, 0, 23, Integer.MAX_VALUE}) {
            assertThrows(IllegalArgumentException.class,
                    () -> RWriteTable.formatReal(new double[]{1}, digits, 0));
        }
        assertThrows(IllegalArgumentException.class, () -> RWriteTable.strings("x", "a\0b"));
        assertThrows(IllegalArgumentException.class, () -> RWriteTable.strings("x", "\ud800"));
        assertThrows(IllegalArgumentException.class, () -> RWriteTable.strings("\udfff", "a"));
    }
}
