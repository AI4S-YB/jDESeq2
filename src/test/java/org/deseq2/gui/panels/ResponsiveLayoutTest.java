package org.deseq2.gui.panels;

import org.deseq2.gui.models.ComparisonPair;
import org.deseq2.gui.models.GUIDataModel;
import org.deseq2.gui.models.SampleGroup;
import org.junit.Test;

import javax.swing.JButton;
import javax.swing.BorderFactory;
import javax.swing.JComboBox;
import javax.swing.JLabel;
import javax.swing.JPanel;
import javax.swing.JTable;
import javax.swing.JTextField;
import javax.swing.SwingUtilities;
import java.awt.BorderLayout;
import java.awt.Component;
import java.awt.Container;
import java.awt.FlowLayout;
import java.awt.Font;
import java.awt.Rectangle;
import java.lang.reflect.InvocationTargetException;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;

import static org.junit.Assert.*;

/** Regressions for the width-dependent height of the GUI's operation rows. */
public class ResponsiveLayoutTest {

    @Test
    public void operationRowGrowsAtWrapBoundaryAndRecoversWhenWidened() throws Exception {
        onEdt(() -> {
            JPanel row = ResponsivePanel.row(FlowLayout.RIGHT, 8, 6);
            JButton first = new JButton("Open Results Folder");
            JButton second = new JButton("Export Table to CSV");
            row.add(first);
            row.add(second);
            JPanel host = host(row);

            layoutAt(host, 900, 300);
            int singleRowHeight = row.getHeight();
            assertEquals("Wide rows should stay compact", first.getY(), second.getY());

            // Locate the real one-pixel transition without assuming a particular LAF's widths.
            int transition = -1;
            for (int width = 900; width >= 240; width--) {
                layoutAt(host, width, 300);
                assertContained(first, host);
                assertContained(second, host);
                assertNonOverlapping(first, second, host);
                if (first.getY() != second.getY()) {
                    transition = width;
                    break;
                }
            }
            assertTrue("Operation buttons should wrap at a narrower width", transition > 0);
            assertTrue("Wrapping must increase the parent's reserved height",
                    row.getHeight() > singleRowHeight);

            for (int width : new int[]{transition + 1, transition, transition - 1,
                    transition, transition + 1, 900}) {
                layoutAt(host, width, 300);
                assertContained(first, host);
                assertContained(second, host);
                assertNonOverlapping(first, second, host);
            }
            assertEquals("Widening must release the extra row height", singleRowHeight, row.getHeight());
            assertEquals(first.getY(), second.getY());
        });
    }

    @Test
    public void fieldShrinksWithoutLosingItsLabelOrNaturalFontHeight() throws Exception {
        onEdt(() -> {
            for (float fontSize : new float[]{12, 18, 24}) {
                JTextField editor = new JTextField("C:/analysis/output");
                editor.setFont(editor.getFont().deriveFont(fontSize));
                int naturalHeight = editor.getPreferredSize().height;
                JPanel row = ResponsivePanel.row(FlowLayout.LEFT);
                row.add(ResponsivePanel.field("Output directory:", editor, 400));
                JPanel host = host(row);

                layoutAt(host, 360, 300);
                JLabel label = label(host, "Output directory:");
                assertContained(editor, host);
                assertContained(label, host);
                assertTrue("The text field should give up width in a narrow row", editor.getWidth() < 400);
                assertTrue("Editor height must follow the current font and LAF",
                        editor.getHeight() >= naturalHeight);
                assertSharesRow(label, editor, host);

                layoutAt(host, 900, 300);
                assertContained(editor, host);
                assertTrue(editor.getHeight() >= naturalHeight);
            }
        });
    }

    @Test
    public void noteWrapsAndReturnsToItsOriginalHeight() throws Exception {
        onEdt(() -> {
            JLabel note = ResponsivePanel.note("Select two groups to compare. Results will show "
                    + "Treatment vs Control (fold change > 1 = upregulated in Treatment).");
            JPanel column = ResponsivePanel.column(5);
            column.add(note);
            JPanel host = host(column);

            int previousWideHeight = 0;
            for (float fontSize : new float[]{12, 24}) {
                note.setFont(note.getFont().deriveFont(fontSize));
                layoutAt(host, 900, 300);
                int wideHeight = column.getHeight();
                assertTrue("The note height should follow font changes", wideHeight > previousWideHeight);
                previousWideHeight = wideHeight;
                layoutAt(host, 280, 300);
                int narrowHeight = column.getHeight();
                assertTrue("The explanation must reserve more height when wrapping",
                        narrowHeight > wideHeight);
                assertContained(note, host);

                layoutAt(host, 900, 300);
                assertEquals("Wrapped labels must not retain stale heights", wideHeight, column.getHeight());
                assertContained(note, host);
                layoutAt(host, 280, 300);
                assertEquals("Repeated resizing must keep the same wrapped height",
                        narrowHeight, column.getHeight());
                assertContained(note, host);
            }
        });
    }

    @Test
    public void comparisonControlsRemainVisibleDuringResizeAtLargerFonts() throws Exception {
        onEdt(() -> {
            for (double scale : new double[]{1.0, 1.5, 2.0}) {
                ComparisonConfigPanel panel = new ComparisonConfigPanel(groups(), null);
                panel.refreshPanel();
                scaleFonts(panel, scale);
                JButton add = button(panel, "+ Add Comparison");
                JButton remove = button(panel, "Remove Selected");
                JButton next = button(panel, "Next: Run Analysis");
                JLabel treatmentLabel = label(panel, "Treatment (Test):");
                JLabel controlLabel = label(panel, "vs Control (Reference):");
                JComboBox<?> treatment = comboForLabel(panel, treatmentLabel);
                JComboBox<?> control = comboForLabel(panel, controlLabel);

                for (int width : new int[]{1280, 1024, 900}) {
                    layoutAt(panel, width, 900);
                    assertComparisonControls(panel, add, remove, next,
                            treatmentLabel, treatment, controlLabel, control);
                }
                for (int width = 1280; width >= 600; width -= 19) {
                    layoutAt(panel, width, 900);
                    assertComparisonControls(panel, add, remove, next,
                            treatmentLabel, treatment, controlLabel, control);
                }
                for (int width = 600; width <= 1280; width += 19) {
                    layoutAt(panel, width, 900);
                    assertComparisonControls(panel, add, remove, next,
                            treatmentLabel, treatment, controlLabel, control);
                }
            }
        });
    }

    @Test
    public void comparisonActionsKeepDirectionSelectionAndNextCallback() throws Exception {
        onEdt(() -> {
            GUIDataModel model = groups();
            AtomicInteger completions = new AtomicInteger();
            ComparisonConfigPanel panel = new ComparisonConfigPanel(model, completions::incrementAndGet);
            panel.refreshPanel();
            layoutAt(panel, 600, 900);
            JButton add = button(panel, "+ Add Comparison");
            JButton remove = button(panel, "Remove Selected");
            JButton next = button(panel, "Next: Run Analysis");
            JComboBox<?> treatment = comboForLabel(panel, label(panel, "Treatment (Test):"));
            JComboBox<?> control = comboForLabel(panel, label(panel, "vs Control (Reference):"));
            JTable table = components(panel, JTable.class).get(0);

            assertEquals("Only groups with samples belong in the choices", 2, control.getItemCount());
            assertFalse(next.isEnabled());
            assertFalse(remove.isEnabled());
            next.doClick(0);
            assertEquals(0, completions.get());

            treatment.setSelectedItem("Treated");
            control.setSelectedItem("Control");
            add.doClick(0);
            assertEquals(1, model.getComparisonCount());
            ComparisonPair pair = model.getComparisons().get(0);
            assertEquals("Control", pair.getControl());
            assertEquals("Treated", pair.getTreatment());
            assertEquals("Treated_vs_Control", pair.getComparisonName());
            assertEquals(1, table.getRowCount());
            assertEquals("Control", table.getValueAt(0, 1));
            assertEquals("Treated", table.getValueAt(0, 2));
            assertTrue(next.isEnabled());
            assertFalse(remove.isEnabled());

            next.doClick(0);
            assertEquals(1, completions.get());
            table.setRowSelectionInterval(0, 0);
            assertTrue(remove.isEnabled());
            remove.doClick(0);
            assertEquals(0, model.getComparisonCount());
            assertEquals(0, table.getRowCount());
            assertFalse(next.isEnabled());
            assertFalse(remove.isEnabled());
            next.doClick(0);
            assertEquals(1, completions.get());
        });
    }

    @Test
    public void resultsButtonsWrapWithoutBeingClipped() throws Exception {
        onEdt(() -> {
            ResultsPanel panel = new ResultsPanel(new GUIDataModel());
            scaleFonts(panel, 2.0);
            JButton open = button(panel, "Open Results Folder");
            List<JButton> actions = List.of(open, button(panel, "Open MA PDF"),
                    button(panel, "Export All to CSV"), button(panel, "Export Significant to CSV"));
            layoutAt(panel, 1280, 900);
            int wideHeight = open.getParent().getHeight();
            int narrowWidth = actions.stream().mapToInt(b -> b.getPreferredSize().width).max().getAsInt() + 60;
            layoutAt(panel, narrowWidth, 900);
            for (int i = 0; i < actions.size(); i++) {
                assertFalse(actions.get(i).isEnabled());
                assertContained(actions.get(i), panel);
                for (int j = 0; j < i; j++) assertNonOverlapping(actions.get(i), actions.get(j), panel);
            }
            assertTrue("The results action row must grow when the buttons wrap",
                    open.getParent().getHeight() > wideHeight);
            layoutAt(panel, 1280, 900);
            assertEquals(wideHeight, open.getParent().getHeight());
        });
    }

    @Test
    public void sidebarShrinksToKeepCreateGroupButtonAtItsNaturalSize() throws Exception {
        onEdt(() -> {
            for (float fontSize : new float[]{24, 28}) {
                JPanel panel = new JPanel(new BorderLayout(10, 10));
                panel.setBorder(BorderFactory.createEmptyBorder(20, 20, 20, 20));
                JPanel sidebar = ResponsivePanel.sidebar(250, 600);
                sidebar.setBorder(BorderFactory.createTitledBorder("Unassigned Samples"));
                JPanel center = new JPanel(new BorderLayout(5, 5));
                center.setBorder(BorderFactory.createTitledBorder("Sample Groups"));
                JPanel actions = ResponsivePanel.row(FlowLayout.LEFT);
                JButton create = new JButton("+ Create New Group");
                create.setFont(create.getFont().deriveFont(fontSize));
                actions.add(create);
                center.add(actions, BorderLayout.NORTH);
                panel.add(sidebar, BorderLayout.WEST);
                panel.add(center, BorderLayout.CENTER);

                layoutAt(panel, 1280, 900);
                assertEquals("Wide layouts should retain the sidebar's preferred width",
                        250, sidebar.getWidth());
                layoutAt(panel, 548, 900);
                assertTrue("The sidebar must give space to the action controls",
                        sidebar.getWidth() < 250);
                assertTrue("Buttons must reserve their native width so text remains complete",
                        create.getWidth() >= create.getPreferredSize().width);
                assertTrue("Buttons must retain their native height",
                        create.getHeight() >= create.getPreferredSize().height);
                assertContained(create, panel);
                assertNonOverlapping(sidebar, center, panel);
                layoutAt(panel, 1280, 900);
                assertEquals("Widening should restore the sidebar width", 250, sidebar.getWidth());
                assertContained(create, panel);
                assertNonOverlapping(sidebar, center, panel);
            }
        });
    }

    private static GUIDataModel groups() {
        GUIDataModel model = new GUIDataModel();
        SampleGroup control = new SampleGroup("Control");
        control.addSample("C1");
        control.addSample("C2");
        SampleGroup treatment = new SampleGroup("Treated");
        treatment.addSample("T1");
        treatment.addSample("T2");
        model.addSampleGroup(control);
        model.addSampleGroup(treatment);
        model.addSampleGroup(new SampleGroup("Empty"));
        return model;
    }

    private static void assertComparisonControls(JPanel panel, JButton add, JButton remove,
            JButton next, JLabel treatmentLabel, JComboBox<?> treatment,
            JLabel controlLabel, JComboBox<?> control) {
        for (Component component : new Component[]{add, remove, next, treatmentLabel,
                treatment, controlLabel, control}) {
            assertContained(component, panel);
        }
        assertSharesRow(treatmentLabel, treatment, panel);
        assertSharesRow(controlLabel, control, panel);
        assertNonOverlapping(treatment, control, panel);
        assertNonOverlapping(add, treatment, panel);
        assertNonOverlapping(add, control, panel);
        assertTrue("Dropdowns must retain their natural height",
                treatment.getHeight() >= treatment.getPreferredSize().height);
        assertTrue(control.getHeight() >= control.getPreferredSize().height);
    }

    private static JPanel host(Component north) {
        JPanel panel = new JPanel(new BorderLayout());
        panel.add(north, BorderLayout.NORTH);
        return panel;
    }

    private static void layoutAt(JPanel panel, int width, int height) {
        panel.setSize(width, height);
        // A detached headless component tree has no RepaintManager validation root.
        // Repeat top-down layout so children can report their new width-dependent height.
        for (int pass = 0; pass < 8; pass++) {
            layoutTree(panel);
        }
    }

    private static void layoutTree(Container parent) {
        parent.doLayout();
        for (Component child : parent.getComponents()) {
            if (child instanceof Container) {
                layoutTree((Container) child);
            }
        }
    }

    private static void assertContained(Component component, Container root) {
        assertTrue("Control must be visible: " + describe(component), component.isVisible());
        assertTrue("Control must have positive size: " + describe(component),
                component.getWidth() > 0 && component.getHeight() > 0);
        for (Container parent = component.getParent(); parent != null; parent = parent.getParent()) {
            Rectangle bounds = SwingUtilities.convertRectangle(component.getParent(),
                    component.getBounds(), parent);
            assertTrue("Control clipped by " + parent.getClass().getSimpleName() + ": "
                    + describe(component) + " " + bounds + " parent=" + parent.getSize(),
                    new Rectangle(0, 0, parent.getWidth(), parent.getHeight()).contains(bounds));
            if (parent == root) {
                return;
            }
        }
        fail("Control is not inside the tested root");
    }

    private static void assertSharesRow(Component first, Component second, Container root) {
        Rectangle a = relativeBounds(first, root);
        Rectangle b = relativeBounds(second, root);
        assertTrue("A field's label must remain alongside its editor", a.x + a.width <= b.x
                && a.y < b.y + b.height && b.y < a.y + a.height);
    }

    private static void assertNonOverlapping(Component first, Component second, Container root) {
        assertFalse("Controls must not overlap: " + describe(first) + " / " + describe(second),
                relativeBounds(first, root).intersects(relativeBounds(second, root)));
    }

    private static Rectangle relativeBounds(Component component, Container root) {
        return SwingUtilities.convertRectangle(component.getParent(), component.getBounds(), root);
    }

    private static void scaleFonts(Component component, double scale) {
        Font font = component.getFont();
        if (font != null) {
            component.setFont(font.deriveFont((float) (font.getSize2D() * scale)));
        }
        if (component instanceof Container) {
            for (Component child : ((Container) component).getComponents()) {
                scaleFonts(child, scale);
            }
        }
    }

    private static JLabel label(Container root, String text) {
        for (JLabel label : components(root, JLabel.class)) {
            if (text.equals(label.getText())) {
                return label;
            }
        }
        throw new AssertionError("Label not found: " + text);
    }

    private static JButton button(Container root, String text) {
        for (JButton button : components(root, JButton.class)) {
            if (text.equals(button.getText())) {
                return button;
            }
        }
        throw new AssertionError("Button not found: " + text);
    }

    private static JComboBox<?> comboForLabel(Container root, JLabel label) {
        if (label.getLabelFor() instanceof JComboBox) {
            return (JComboBox<?>) label.getLabelFor();
        }
        Container parent = label.getParent();
        while (parent != null && parent != root) {
            List<JComboBox> combos = components(parent, JComboBox.class);
            if (combos.size() == 1) {
                return combos.get(0);
            }
            parent = parent.getParent();
        }
        throw new AssertionError("Label and dropdown must be grouped: " + label.getText());
    }

    private static <T extends Component> List<T> components(Container root, Class<T> type) {
        List<T> matches = new ArrayList<>();
        for (Component child : root.getComponents()) {
            if (type.isInstance(child)) {
                matches.add(type.cast(child));
            }
            if (child instanceof Container) {
                matches.addAll(components((Container) child, type));
            }
        }
        return matches;
    }

    private static String describe(Component component) {
        return component instanceof JButton ? ((JButton) component).getText()
                : component instanceof JLabel ? ((JLabel) component).getText()
                : component.getClass().getSimpleName();
    }

    private static void onEdt(Runnable assertions) throws Exception {
        try {
            SwingUtilities.invokeAndWait(assertions);
        } catch (InvocationTargetException exception) {
            Throwable cause = exception.getCause();
            if (cause instanceof Error) {
                throw (Error) cause;
            }
            if (cause instanceof RuntimeException) {
                throw (RuntimeException) cause;
            }
            throw exception;
        }
    }
}
