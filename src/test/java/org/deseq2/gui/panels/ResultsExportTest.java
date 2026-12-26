package org.deseq2.gui.panels;

import org.junit.Rule;
import javax.swing.*;
import javax.swing.table.DefaultTableModel;
import java.awt.FontMetrics;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;
import static org.junit.Assert.*;

public class ResultsExportTest {
    @Rule public TemporaryFolder tmp = new TemporaryFolder();

    @Test public void fullCsvIsNotTheRoundedHundredRowPreview() throws Exception {
        Path source = tmp.newFile().toPath();
        Path target = tmp.getRoot().toPath().resolve("export.csv");
        StringBuilder data = new StringBuilder("gene\tbaseMean\tlog2FoldChange\tlfcSE\tpvalue\tpadj\n");
        for (int i = 0; i < 150; i++) {
            data.append("基因,\"").append(i).append("\"\t1.23456789012345\t-2.1\t0.4\t1.23e-102\tNA\n");
        }
        Files.writeString(source, data);
        ResultsPanel.exportCsv(source, target);
        List<String> rows = Files.readAllLines(target);
        assertEquals(151, rows.size());
        assertEquals("gene,baseMean,log2FoldChange,lfcSE,pvalue,padj", rows.get(0));
        assertEquals("\"基因,\"\"149\"\"\",1.23456789012345,-2.1,0.4,1.23e-102,NA", rows.get(150));
        assertThrows(java.nio.file.FileAlreadyExistsException.class, () -> ResultsPanel.exportCsv(source, target));
    }

    @Test public void previewShowsFiveSignificantDigitsAndPassesOtherTokensThrough() {
        assertEquals("3938.1", ResultsPanel.previewText(ResultsPanel.previewCell("3938.112007340141")));
        assertEquals("-4.1109", ResultsPanel.previewText(ResultsPanel.previewCell("-4.11086235962458")));
        assertEquals("0.16873", ResultsPanel.previewText(ResultsPanel.previewCell("0.168733915748955")));
        assertEquals("2.3308e-33", ResultsPanel.previewText(ResultsPanel.previewCell("2.3307637323291733e-33")));
        assertEquals("1.658e-11", ResultsPanel.previewText(ResultsPanel.previewCell("1.65804066408241e-11")));
        assertEquals("0.1251", ResultsPanel.previewText(ResultsPanel.previewCell("0.125098")));
        assertEquals("10320", ResultsPanel.previewText(ResultsPanel.previewCell("10320.47123")));
        assertEquals("0", ResultsPanel.previewText(ResultsPanel.previewCell("0")));
        assertEquals("-0", ResultsPanel.previewText(ResultsPanel.previewCell("-0")));
        assertEquals("NA", ResultsPanel.previewText(ResultsPanel.previewCell("NA")));
        assertEquals("", ResultsPanel.previewText(ResultsPanel.previewCell("")));
        assertEquals("NaN", ResultsPanel.previewText(ResultsPanel.previewCell("NaN")));
        assertEquals("LtCHI019271", ResultsPanel.previewText(ResultsPanel.previewCell("LtCHI019271")));
    }

    @Test public void theSixPreviewColumnsFitWithoutHorizontalScrolling() {
        String[][] rows = {{"LtCHI019271", "3938.112007340141", "-4.11086235962458", "0.168733915748955",
                            "2.3307637323291733e-33", "1.65804066408241e-11"},
                           {"LtCHI055881", "222.0475735025557", "2.17290552490729", "0.21039357413813",
                            "2.858512035977e-12", "3.13905608205548e-08"}};
        DefaultTableModel model = new DefaultTableModel(
            new String[] {"Gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"}, 0);
        for (String[] row : rows) {
            Object[] shown = Arrays.copyOf(row, row.length, Object[].class);
            for (int column = 1; column < shown.length; column++) shown[column] = ResultsPanel.previewCell(row[column]);
            model.addRow(shown);
        }
        JTable table = new JTable(model);
        ResultsPanel.fitColumns(table);
        int width = 0;
        for (int column = 0; column < 6; column++) width += table.getColumnModel().getColumn(column).getPreferredWidth();
        assertTrue("the preview is " + width + " px wide", width <= 1000);
    }

    @Test public void previewColumnsAreWideEnoughForTheirCells() {
        DefaultTableModel model = new DefaultTableModel(new String[] {"Gene", "padj"}, 0);
        model.addRow(new Object[] {"LITCHI009559", ResultsPanel.previewCell("1.65804066408241e-11")});
        model.addRow(new Object[] {"LITCHI023120", ResultsPanel.previewCell("-0.30000000000000004")});
        JTable table = new JTable(model);
        FontMetrics metrics = table.getFontMetrics(table.getFont());
        ResultsPanel.fitColumns(table);
        for (int column = 0; column < 2; column++) {
            for (int row = -1; row < model.getRowCount(); row++) {
                Object value = row < 0 ? model.getColumnName(column) : model.getValueAt(row, column);
                String text = row < 0 ? String.valueOf(value) : ResultsPanel.previewText(value);
                assertTrue(text, table.getColumnModel().getColumn(column).getPreferredWidth()
                        >= metrics.stringWidth(text) + 20);
            }
        }
    }
}
