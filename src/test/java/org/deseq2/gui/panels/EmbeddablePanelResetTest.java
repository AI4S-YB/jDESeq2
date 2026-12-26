package org.deseq2.gui.panels;

import org.deseq2.gui.DESeqAnalysisPanel;
import org.deseq2.gui.models.ComparisonPair;
import org.deseq2.gui.models.GUIDataModel;
import org.deseq2.gui.models.SampleGroup;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import javax.swing.*;
import java.awt.Component;
import java.awt.Container;
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;

import static org.junit.Assert.*;

/** The embedded wizard panel and the import tab return to a consistent state after a reset or a load. */
public class EmbeddablePanelResetTest {
    @Rule public TemporaryFolder temp = new TemporaryFolder();

    private static List<Component> all(Container root) {
        List<Component> found = new ArrayList<>();
        for (Component component : root.getComponents()) {
            found.add(component);
            if (component instanceof Container) found.addAll(all((Container) component));
        }
        return found;
    }

    private static JButton button(Container root, String text) {
        List<JButton> found = new ArrayList<>();
        for (Component component : all(root)) {
            if (component instanceof JButton && text.equals(((JButton) component).getText())) found.add((JButton) component);
        }
        assertEquals("button '" + text + "'", 1, found.size());
        return found.get(0);
    }

    private static JTextField pathField(Container root) {
        List<JTextField> found = new ArrayList<>();
        for (Component component : all(root)) {
            if (component instanceof JTextField && !(component instanceof JFormattedTextField)
                    && !((JTextField) component).isEditable()) found.add((JTextField) component);
        }
        assertEquals("file path field", 1, found.size());
        return found.get(0);
    }

    private static JLabel label(Container root, String text) {
        List<JLabel> found = new ArrayList<>();
        for (Component component : all(root)) {
            if (component instanceof JLabel && text.equals(((JLabel) component).getText())) found.add((JLabel) component);
        }
        assertEquals("label '" + text + "'", 1, found.size());
        return found.get(0);
    }

    private File matrix() throws Exception {
        File csv = temp.newFile("counts.csv");
        Files.write(csv.toPath(), "gene,s1,s2,s3,s4\ng1,1,2,3,4\ng2,4,3,2,1\n".getBytes(StandardCharsets.UTF_8));
        return csv;
    }

    @Test
    public void resetClearsTheModelAndEveryTab() throws Exception {
        runOnEdt(() -> {
            DESeqAnalysisPanel panel = new DESeqAnalysisPanel();
            GUIDataModel model = panel.getDataModel();
            File csv = matrix();
            model.importCountMatrix(csv);
            SampleGroup a = new SampleGroup("A"), b = new SampleGroup("B");
            a.addSample("s1"); a.addSample("s2"); b.addSample("s3"); b.addSample("s4");
            model.addSampleGroup(a);
            model.addSampleGroup(b);
            model.addComparison(new ComparisonPair("A", "B"));
            JTabbedPane tabs = panel.getTabbedPane();
            for (int i = 1; i < 5; i++) tabs.setEnabledAt(i, true);
            tabs.setSelectedIndex(3);
            Container importTab = (Container) tabs.getComponentAt(0);
            JButton next = button(importTab, "Next: Group Samples");
            next.setEnabled(true);
            pathField(importTab).setText(csv.getAbsolutePath());

            panel.reset();

            assertNull(model.getCountMatrix());
            assertNull(model.getImport());
            assertEquals(0, model.getGroupCount());
            assertEquals(0, model.getComparisonCount());
            for (int i = 1; i < 5; i++) assertFalse("tab " + i, tabs.isEnabledAt(i));
            assertEquals(0, tabs.getSelectedIndex());
            assertFalse("Next must not lead anywhere without a matrix", next.isEnabled());
            assertEquals("", pathField(importTab).getText());
            assertNotNull(label(importTab, "No file selected"));
            next.doClick();   // a disabled button must not raise anything on the EDT
        });
    }

    @Test
    public void importTabShowsAMatrixLoadedFromConfiguration() throws Exception {
        File csv = matrix();
        File config = temp.newFile("wizard.json");
        String escaped = csv.getAbsolutePath().replace("\\", "\\\\");
        Files.write(config.toPath(), ("{\"version\":\"1.0\",\"countMatrixPath\":\"" + escaped + "\","
                + "\"groups\":[{\"name\":\"A\",\"samples\":[\"s1\",\"s2\"]}],\"comparisons\":[]}")
                .getBytes(StandardCharsets.UTF_8));
        runOnEdt(() -> {
            GUIDataModel model = new GUIDataModel();
            DataImportPanel panel = new DataImportPanel(model, null);
            model.loadConfiguration(config);
            panel.showImportedMatrix();
            assertEquals(csv.getAbsolutePath(), pathField(panel).getText());
            assertNotNull(label(panel, "Loaded: 2 genes × 4 samples"));
            assertTrue(button(panel, "Next: Group Samples").isEnabled());
        });
    }

    private interface EdtTask { void run() throws Exception; }

    private static void runOnEdt(EdtTask task) throws Exception {
        Exception[] failure = new Exception[1];
        SwingUtilities.invokeAndWait(() -> {
            try {
                task.run();
            } catch (Exception e) {
                failure[0] = e;
            }
        });
        if (failure[0] != null) throw failure[0];
    }
}
