package org.deseq2.gui.panels;

import org.deseq2.gui.models.AnalysisResult;
import org.deseq2.gui.models.GUIDataModel;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import javax.swing.*;
import javax.swing.DefaultRowSorter;
import javax.swing.table.TableColumnModel;
import java.awt.Component;
import java.awt.Container;
import java.awt.EventQueue;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;

import static org.junit.Assert.*;

/** The results preview table: numbers are sorted and drawn as numbers, headers say what they hold. */
public class ResultsTableTest {

    private static List<JTable> tables(Container root) {
        List<JTable> found = new ArrayList<>();
        for (Component component : root.getComponents()) {
            if (component instanceof JTable) found.add((JTable) component);
            if (component instanceof Container) found.addAll(tables((Container) component));
        }
        return found;
    }

    @Rule public TemporaryFolder tmp = new TemporaryFolder();

    /** The real loading path: a selected result fills the table with numbers and shows them with five digits. */
    @Test public void loadingAResultFillsTheTableWithNumbersShownWithFiveDigits() throws Exception {
        Path file = tmp.newFile("Treated_vs_Control_results.filtered.xls").toPath();
        Files.writeString(file, "gene\tbaseMean\tlog2FoldChange\tlfcSE\tpvalue\tpadj\n"
            + "LtCHI019271\t3938.112007340141\t-4.11086235962458\t0.168733915748955\t2.3307637323291733e-33\t1.65804066408241e-11\n"
            + "LtCHI055881\t222.0475735025557\t0\t0.21039357413813\t2.858512035977e-12\t3.13905608205548e-08\n"
            + "LtCHI000001\t1.5\tNA\t0.5\tNA\tNA\n", StandardCharsets.UTF_8);
        EventQueue.invokeAndWait(() -> {
            GUIDataModel model = new GUIDataModel();
            AnalysisResult result = new AnalysisResult("Treated_vs_Control");
            result.setFilteredResultsFile(file.toFile());
            model.addResult("Treated_vs_Control", result);
            ResultsPanel panel = new ResultsPanel(model);
            panel.refreshResults();
            JTable table = tables(panel).get(0);
            assertEquals(3, table.getRowCount());
            assertEquals("LtCHI019271", table.getValueAt(0, 0));
            assertEquals(-4.11086235962458, table.getValueAt(0, 2));
            assertEquals(0.0, table.getValueAt(1, 2));
            assertEquals("NA", table.getValueAt(2, 4));
            JLabel cell = (JLabel) table.getCellRenderer(0, 5)
                .getTableCellRendererComponent(table, table.getValueAt(0, 5), false, false, 0, 5);
            assertEquals("1.658e-11", cell.getText());
            assertEquals("0", ResultsPanel.previewText(table.getValueAt(1, 2)));
            // Six columns of such cells fit the default window without a horizontal scrollbar.
            int width = 0;
            for (int column = 0; column < table.getColumnCount(); column++) {
                width += table.getColumnModel().getColumn(column).getPreferredWidth();
            }
            assertTrue("the preview is " + width + " px wide", width <= 650);
        });
    }

    @SuppressWarnings("unchecked")
    @Test public void aHeaderClickOrdersNumbersByValueAndPutsNaLast() throws Exception {
        EventQueue.invokeAndWait(() -> {
            JTable table = tables(new ResultsPanel(new GUIDataModel())).get(0);
            Comparator<Object> comparator = (Comparator<Object>) ((DefaultRowSorter<?, ?>) table.getRowSorter()).getComparator(1);
            assertNotNull("numeric columns carry their own comparator", comparator);
            List<Object> cells = new ArrayList<>(Arrays.asList(
                ResultsPanel.previewCell("10"), "NA", ResultsPanel.previewCell("2"),
                ResultsPanel.previewCell("-10.5"), ResultsPanel.previewCell("1.0293e-171")));
            cells.sort(comparator);
            assertEquals(Arrays.asList(-10.5, 1.0293e-171, 2.0, 10.0, "NA"), cells);
        });
    }

    @Test public void numericCellsAreRightAlignedAndHeadersExplainTheirColumn() throws Exception {
        EventQueue.invokeAndWait(() -> {
            JTable table = tables(new ResultsPanel(new GUIDataModel())).get(0);
            TableColumnModel columns = table.getColumnModel();
            assertEquals(6, columns.getColumnCount());
            for (int column = 1; column < columns.getColumnCount(); column++) {
                Component cell = table.getCellRenderer(0, column)
                    .getTableCellRendererComponent(table, -4.11086235962458, false, false, 0, column);
                assertEquals(SwingConstants.RIGHT, ((JLabel) cell).getHorizontalAlignment());
                assertEquals("-4.1109", ((JLabel) cell).getText());
            }
            Component na = table.getCellRenderer(0, 5).getTableCellRendererComponent(table, "NA", false, false, 0, 5);
            assertEquals("NA", ((JLabel) na).getText());
            for (int column = 0; column < columns.getColumnCount(); column++) {
                Component header = columns.getColumn(column).getHeaderRenderer()
                    .getTableCellRendererComponent(table, table.getColumnName(column), false, false, 0, column);
                assertEquals(ResultsPanel.COLUMN_NOTES[column], ((JComponent) header).getToolTipText());
            }
        });
    }
}
