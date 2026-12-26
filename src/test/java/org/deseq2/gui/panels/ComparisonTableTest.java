package org.deseq2.gui.panels;

import org.deseq2.gui.models.GUIDataModel;
import org.deseq2.gui.models.SampleGroup;
import org.junit.Test;

import javax.swing.*;
import javax.swing.table.DefaultTableCellRenderer;
import javax.swing.table.TableColumnModel;
import java.awt.Component;
import java.awt.Container;
import java.awt.EventQueue;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;

import static org.junit.Assert.*;

/** The configured-comparisons table gives its spare width to the names, not to the row numbers. */
public class ComparisonTableTest {

    private static List<JTable> tables(Container root) {
        List<JTable> found = new ArrayList<>();
        for (Component component : root.getComponents()) {
            if (component instanceof JTable) found.add((JTable) component);
            if (component instanceof Container) found.addAll(tables((Container) component));
        }
        return found;
    }

    private static ComparisonConfigPanel panelWith(String... groups) {
        GUIDataModel model = new GUIDataModel();
        for (String name : groups) {
            SampleGroup group = new SampleGroup(name);
            group.addSample(name + "_1");
            model.addSampleGroup(group);
        }
        ComparisonConfigPanel panel = new ComparisonConfigPanel(model, new AtomicInteger()::incrementAndGet);
        model.addComparison(new org.deseq2.gui.models.ComparisonPair(groups[0], groups[1]));
        panel.refreshPanel();
        return panel;
    }

    // A detached headless component tree has no RepaintManager validation root.
    // Repeat top-down layout so children can report their new width-dependent size.
    private static void layoutAt(Container panel, int width, int height) {
        panel.setSize(width, height);
        for (int pass = 0; pass < 8; pass++) layoutTree(panel);
    }

    private static void layoutTree(Container parent) {
        parent.doLayout();
        for (Component child : parent.getComponents()) {
            if (child instanceof Container) layoutTree((Container) child);
        }
    }

    private static void assertWidths(String message, JTable table, int... widths) {
        TableColumnModel columns = table.getColumnModel();
        for (int column = 0; column < widths.length; column++) {
            assertEquals(message + " column " + column, widths[column], columns.getColumn(column).getWidth());
        }
    }

    @Test public void spareWidthGoesToTheNameColumnAndTheRowNumberStaysNarrow() throws Exception {
        EventQueue.invokeAndWait(() -> {
            ComparisonConfigPanel panel = panelWith("Control", "Treated");
            layoutAt(panel, 1000, 500);
            JTable table = tables(panel).get(0);
            JScrollPane scroll = (JScrollPane) table.getParent().getParent();
            int viewport = table.getParent().getWidth();
            assertEquals("the table fills its viewport", viewport, table.getWidth());
            assertFalse("wide enough for every column", scroll.getHorizontalScrollBar().isVisible());
            assertWidths("wide window", table, 40, 150, 150, viewport - 340);
            assertEquals(SwingConstants.CENTER,
                ((DefaultTableCellRenderer) table.getColumnModel().getColumn(0).getCellRenderer()).getHorizontalAlignment());

            layoutAt(panel, 500, 500);
            assertTrue("a narrow window scrolls", scroll.getHorizontalScrollBar().isVisible());
            assertEquals(590, table.getWidth());
            assertWidths("narrow window", table, 40, 150, 150, 250);

            layoutAt(panel, 1000, 500);
            assertFalse(scroll.getHorizontalScrollBar().isVisible());
            assertWidths("wide again", table, 40, 150, 150, viewport - 340);
        });
    }

    @Test public void longGroupNamesWidenTheirOwnColumns() throws Exception {
        EventQueue.invokeAndWait(() -> {
            String longName = "water_deficit_treatment_24_hours";
            ComparisonConfigPanel panel = panelWith(longName, "Treated");
            layoutAt(panel, 1000, 500);
            JTable table = tables(panel).get(0);
            int text = table.getFontMetrics(table.getFont()).stringWidth(longName) + 24;
            assertTrue("group column of " + text + " px", text > 150 && text <= 360);
            assertWidths("long name", table, 40, text, 150, table.getParent().getWidth() - 190 - text);

            // The row number column shows a single digit whatever happens.
            assertEquals(40, table.getColumnModel().getColumn(0).getWidth());
        });
    }
}
