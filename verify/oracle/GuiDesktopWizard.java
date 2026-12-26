package org.deseq2.gui.panels;

import org.deseq2.gui.DESeqGUI;

import javax.imageio.ImageIO;
import javax.swing.*;
import java.awt.*;
import java.awt.datatransfer.StringSelection;
import java.awt.event.InputEvent;
import java.awt.event.KeyEvent;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.Callable;
import java.util.function.Predicate;
import java.util.stream.Collectors;
import java.util.stream.Stream;

/**
 * Drive the real {@link DESeqGUI} wizard with OS-level mouse and keyboard events on a
 * non-headless display. Component introspection is used only to locate controls and to wait
 * for states; every activation is a java.awt.Robot event through the window system. The one
 * exception is scrolling a group into view, which uses scrollRectToVisible because a window
 * manager is not required to deliver wheel events from XTEST.
 *
 * <p>Usage: {@code GuiDesktopWizard DEMO_DIR OUT_DIR}. Writes result folders and screenshots
 * under OUT_DIR and prints one {@code DESKTOP step=N ok <description>} line per verified step.
 */
public final class GuiDesktopWizard {
    private static final int BUTTON1 = InputEvent.BUTTON1_DOWN_MASK;
    private static final long ANALYSIS_TIMEOUT_MS = 15 * 60 * 1000;

    private final Robot robot;
    private final Path demo, out;
    private DESeqGUI frame;
    private int step = 0, shot = 0;

    private GuiDesktopWizard(Path demo, Path out, Robot robot) throws IOException {
        this.demo = demo;
        this.out = out;
        this.robot = robot;
        Files.createDirectories(out.resolve("shots"));
    }

    public static void main(String[] args) throws Exception {
        if (GraphicsEnvironment.isHeadless()) {
            throw new IllegalStateException("The desktop wizard check needs a graphical display");
        }
        Robot robot = new Robot();
        try {
            new GuiDesktopWizard(Paths.get(args[0]), Paths.get(args[1]), robot).run();
        } catch (RuntimeException e) {
            System.out.println("DESKTOP_WIZARD_FAILED " + e.getMessage());
            e.printStackTrace(System.out);
            System.out.flush();
            System.exit(1);
        }
        System.exit(0);
    }

    private interface Check { boolean get() throws Exception; }

    // ==================== event and inspection helpers ====================

    /** Run on the event dispatch thread; safe to call again from inside such a task. */
    private static <T> T edt(Callable<T> task) {
        if (SwingUtilities.isEventDispatchThread()) return call(task);
        try {
            Object[] value = new Object[1];
            Exception[] failure = new Exception[1];
            SwingUtilities.invokeAndWait(() -> {
                try {
                    value[0] = task.call();
                } catch (Exception e) {
                    failure[0] = e;
                }
            });
            if (failure[0] != null) throw new IllegalStateException(failure[0]);
            @SuppressWarnings("unchecked") T result = (T) value[0];
            return result;
        } catch (RuntimeException e) {
            throw e;
        } catch (Exception e) {
            throw new IllegalStateException(e);
        }
    }

    private static <T> T call(Callable<T> task) {
        try {
            return task.call();
        } catch (RuntimeException e) {
            throw e;
        } catch (Exception e) {
            throw new IllegalStateException(e);
        }
    }

    private static void sleep(long ms) {
        try {
            Thread.sleep(ms);
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new IllegalStateException(e);
        }
    }

    private static void require(boolean condition, String message) {
        if (!condition) throw new IllegalStateException(message);
    }

    private static <T extends Component> List<T> components(Container root, Class<T> type, Predicate<T> match) {
        List<T> found = new ArrayList<>();
        collect(root, type, match, found);
        return found;
    }

    private static <T extends Component> void collect(Container root, Class<T> type, Predicate<T> match, List<T> found) {
        for (Component component : root.getComponents()) {
            if (type.isInstance(component) && match.test(type.cast(component))) found.add(type.cast(component));
            if (component instanceof Container) collect((Container) component, type, match, found);
        }
    }

    private static List<JDialog> dialogs() {
        return Arrays.stream(Window.getWindows()).filter(w -> w instanceof JDialog).map(w -> (JDialog) w)
                .filter(JDialog::isShowing).collect(Collectors.toList());
    }

    private static String message(JDialog dialog) {
        List<JOptionPane> panes = components(dialog, JOptionPane.class, p -> true);
        return panes.isEmpty() ? "" : String.valueOf(panes.get(0).getMessage()).replace('\n', ' ');
    }

    private JDialog findDialog(String title) {
        return edt(() -> dialogs().stream().filter(d -> title.equals(d.getTitle())).findFirst().orElse(null));
    }

    private String visibleDialogs() {
        return edt(() -> dialogs().stream().map(d -> d.getTitle() + ": " + message(d))
                .collect(Collectors.joining(" | ")));
    }

    private void await(String what, Check condition, long timeoutMs) {
        long end = System.currentTimeMillis() + timeoutMs;
        while (System.currentTimeMillis() < end) {
            try {
                if (edt(condition::get)) return;
            } catch (IllegalStateException e) {
                // A control that is not on screen yet is simply not ready.
            }
            sleep(50);
        }
        screenshot("timeout");
        throw new IllegalStateException("Timed out waiting for " + what + "; visible dialogs: " + visibleDialogs());
    }

    private static Point center(Component component) {
        Point location = component.getLocationOnScreen();
        return new Point(location.x + component.getWidth() / 2, location.y + component.getHeight() / 2);
    }

    /** The part of the component that is on screen and inside every ancestor viewport. */
    private static Rectangle visiblePart(Component component) {
        Rectangle visible = new Rectangle(component.getLocationOnScreen(), component.getSize());
        for (Container c = component.getParent(); c != null; c = c.getParent()) {
            if (c instanceof JViewport) {
                visible = visible.intersection(new Rectangle(c.getLocationOnScreen(), c.getSize()));
            }
        }
        return visible.intersection(new Rectangle(Toolkit.getDefaultToolkit().getScreenSize()));
    }

    /** Bring the component into the visible area of its scroll pane before pointing at it. */
    private void ensureVisible(Component component) {
        JScrollPane scroll = null;
        for (Container c = edt(component::getParent); c != null; c = c.getParent()) {
            if (c instanceof JScrollPane) scroll = (JScrollPane) c;
        }
        if (scroll == null) return;
        for (int attempt = 0; attempt < 40; attempt++) {
            boolean[] done = new boolean[1];
            final JScrollPane pane = scroll;
            edt(() -> {
                Rectangle visible = visiblePart(component);
                Rectangle bounds = new Rectangle(component.getLocationOnScreen(), component.getSize());
                done[0] = !visible.isEmpty() && visible.height >= Math.min(bounds.height, 60);
                if (!done[0]) {
                    // Ask the scroll pane's own view: an inner viewport would swallow the request.
                    JComponent view = (JComponent) pane.getViewport().getView();
                    view.scrollRectToVisible(SwingUtilities.convertRectangle(component, component.getBounds(), view));
                }
                return null;
            });
            if (done[0]) return;
            sleep(150);
        }
        Rectangle visible = edt(() -> visiblePart(component));
        Rectangle bounds = edt(() -> new Rectangle(component.getLocationOnScreen(), component.getSize()));
        throw new IllegalStateException("Component cannot be scrolled into view: visible " + visible + " bounds " + bounds);
    }

    private void clickAt(int x, int y) {
        robot.mouseMove(x, y);
        sleep(80);
        robot.mousePress(BUTTON1);
        sleep(60);
        robot.mouseRelease(BUTTON1);
        sleep(150);
    }

    private void click(Component component) {
        ensureVisible(component);
        Rectangle visible = edt(() -> visiblePart(component));
        clickAt(visible.x + visible.width / 2, visible.y + visible.height / 2);
    }

    private JButton button(Container root, String text) {
        List<JButton> found = edt(() -> components(root, JButton.class, b -> text.equals(b.getText())));
        require(found.size() == 1, "Expected one button '" + text + "' under "
                + root.getClass().getSimpleName() + ", found " + found.size());
        return found.get(0);
    }

    private void clickButton(Container root, String text) {
        JButton target = button(root, text);
        await("button '" + text + "' to be enabled", () -> target.isEnabled() && target.isShowing(), 15000);
        click(target);
    }

    private void key(int keyCode) {
        robot.keyPress(keyCode);
        robot.keyRelease(keyCode);
        sleep(120);
    }

    private void control(int keyCode) {
        robot.keyPress(KeyEvent.VK_CONTROL);
        robot.keyPress(keyCode);
        robot.keyRelease(keyCode);
        robot.keyRelease(KeyEvent.VK_CONTROL);
        sleep(150);
    }

    /** Replace the focused text through the system clipboard and the paste key. */
    private void paste(String text) {
        edt(() -> {
            Toolkit.getDefaultToolkit().getSystemClipboard().setContents(new StringSelection(text), null);
            return null;
        });
        control(KeyEvent.VK_V);
        sleep(150);
    }

    private void typeInto(JTextField field, String text) {
        // A window manager hands focus over asynchronously; type only into the focused field.
        for (int attempt = 0; ; attempt++) {
            click(field);
            long end = System.currentTimeMillis() + 2000;
            while (System.currentTimeMillis() < end && !edt(field::isFocusOwner)) sleep(50);
            if (edt(field::isFocusOwner)) break;
            require(attempt < 3, "Text field did not receive focus; dialogs: " + visibleDialogs());
        }
        control(KeyEvent.VK_A);
        paste(text);
        String actual = edt(field::getText);
        require(text.equals(actual), "Text field shows '" + actual + "' instead of '" + text + "'");
    }

    /** Click the named option of an option-pane dialog once and wait until it closes. */
    private void choose(JDialog dialog, String option) {
        JButton target = button(dialog, option);
        await("option '" + option + "' of '" + dialog.getTitle() + "'",
                () -> target.isEnabled() && target.isShowing(), 5000);
        click(target);
        await("dialog '" + dialog.getTitle() + "' to close", () -> !dialog.isShowing(), 5000);
        sleep(300);
    }

    private JDialog awaitDialog(String title, long timeoutMs) {
        await("dialog '" + title + "'", () -> findDialog(title) != null, timeoutMs);
        sleep(400);   // let a freshly mapped window settle before pointing at it
        return findDialog(title);
    }

    /** Require a dialog with this title and message text, then acknowledge it. */
    private void expectMessage(String title, String contained) {
        JDialog dialog = awaitDialog(title, 30000);
        String text = message(dialog);
        if (!text.contains(contained)) {
            screenshot("unexpected-" + title.replace(' ', '_'));
            throw new IllegalStateException("Dialog '" + title + "' said: " + text
                    + " (expected '" + contained + "')");
        }
        choose(dialog, "OK");
    }

    private List<JDialog> chooserDialogs() {
        return edt(() -> dialogs().stream()
                .filter(d -> !components(d, JFileChooser.class, c -> true).isEmpty()).collect(Collectors.toList()));
    }

    /** Type an absolute path into the visible file chooser and confirm it. */
    private void chooseFile(Path path) {
        await("file chooser", () -> !chooserDialogs().isEmpty(), 30000);
        sleep(400);
        JDialog dialog = chooserDialogs().get(0);
        JTextField field = edt(() -> components(dialog, JTextField.class, JTextField::isEditable).get(0));
        typeInto(field, path.toAbsolutePath().normalize().toString());
        key(KeyEvent.VK_ENTER);
        await("file chooser to close", () -> !dialog.isShowing(), 60000);
    }

    /** Pick a group with the popup's own keyboard navigation after clicking the combo box. */
    private void selectCombo(JComboBox<?> combo, String item) {
        int index = edt(() -> {
            for (int i = 0; i < combo.getItemCount(); i++) {
                if (item.equals(combo.getItemAt(i))) return i;
            }
            return -1;
        });
        require(index >= 0, "No choice '" + item + "' in the group list");
        click(combo);
        await("combo popup", () -> combo.isPopupVisible(), 5000);
        key(KeyEvent.VK_HOME);
        for (int i = 0; i < index; i++) key(KeyEvent.VK_DOWN);
        key(KeyEvent.VK_ENTER);
        await("combo selection '" + item + "'", () -> item.equals(combo.getSelectedItem())
                && !combo.isPopupVisible(), 5000);
    }

    private Point rowPoint(JList<?> list, int index) {
        ensureVisible(list);
        return edt(() -> {
            Rectangle cell = list.getCellBounds(index, index);
            Point location = list.getLocationOnScreen();
            return new Point(location.x + cell.x + Math.min(30, cell.width / 2),
                    location.y + cell.y + cell.height / 2);
        });
    }

    /** Press on a list row, move to the target and release: a native drag-and-drop gesture. */
    private void dragRowTo(JList<?> source, int index, Component target) {
        ensureVisible(target);
        Point from = rowPoint(source, index);
        Rectangle visible = edt(() -> visiblePart(target));
        Point to = new Point(visible.x + visible.width / 2, visible.y + visible.height / 2);
        robot.mouseMove(from.x, from.y);
        sleep(200);
        robot.mousePress(BUTTON1);
        sleep(200);
        for (int i = 1; i <= 15; i++) {
            robot.mouseMove(from.x + (to.x - from.x) * i / 15, from.y + (to.y - from.y) * i / 15);
            sleep(40);
        }
        sleep(400);
        robot.mouseRelease(BUTTON1);
        sleep(500);
    }

    private static List<String> elements(JList<?> list) {
        return edt(() -> {
            ListModel<?> model = list.getModel();
            List<String> items = new ArrayList<>();
            for (int i = 0; i < model.getSize(); i++) items.add(String.valueOf(model.getElementAt(i)));
            return items;
        });
    }

    private void step(String description) {
        step++;
        System.out.println("DESKTOP step=" + step + " ok " + description);
        System.out.flush();
    }

    private void screenshot(String name) {
        try {
            Rectangle screen = new Rectangle(Toolkit.getDefaultToolkit().getScreenSize());
            Path file = out.resolve("shots").resolve(String.format("%02d-%s.png", ++shot, name));
            ImageIO.write(robot.createScreenCapture(screen), "png", file.toFile());
        } catch (IOException | HeadlessException e) {
            throw new IllegalStateException(e);
        }
    }

    private static String read(Path file) throws IOException {
        return new String(Files.readAllBytes(file), StandardCharsets.UTF_8);
    }

    private static List<String[]> rows(Path file) throws IOException {
        return Arrays.stream(read(file).split("\r?\n")).filter(l -> !l.isBlank())
                .map(l -> l.split("\t", -1)).collect(Collectors.toList());
    }

    private static String json(String text) {
        return text.replace("\\", "\\\\").replace("\"", "\\\"");
    }

    private static long fileCount(Path directory) throws IOException {
        try (Stream<Path> entries = Files.list(directory)) {
            return entries.count();
        }
    }

    // ==================== wizard state ====================

    private void launch() {
        frame = edt(DESeqGUI::new);
        await("wizard window", () -> frame.isShowing() && selectedTab() == 0, 30000);
        require(tabEnabled(0) && !tabEnabled(1) && !tabEnabled(2) && !tabEnabled(3) && !tabEnabled(4),
                "Only the first tab may be enabled at start");
        sleep(500);
    }

    private JTabbedPane tabbedPane() {
        return components(frame, JTabbedPane.class, p -> true).get(0);
    }

    private int selectedTab() {
        return edt(() -> tabbedPane().getSelectedIndex());
    }

    private boolean tabEnabled(int index) {
        return edt(() -> tabbedPane().isEnabledAt(index));
    }

    private Container tab() {
        return edt(() -> {
            JTabbedPane pane = tabbedPane();
            return (Container) pane.getComponentAt(pane.getSelectedIndex());
        });
    }

    private void selectTab(int index) {
        await("tab " + index + " to be enabled", () -> tabbedPane().isEnabledAt(index), 5000);
        Point point = edt(() -> {
            JTabbedPane pane = tabbedPane();
            Rectangle bounds = pane.getUI().getTabBounds(pane, index);
            Point location = pane.getLocationOnScreen();
            return new Point(location.x + bounds.x + bounds.width / 2, location.y + bounds.y + bounds.height / 2);
        });
        clickAt(point.x, point.y);
        await("tab " + index + " to be selected", () -> selectedTab() == index, 5000);
        sleep(400);
    }

    private String status() {
        return edt(() -> {
            Container south = (Container) ((BorderLayout) frame.getContentPane().getLayout()).getLayoutComponent(BorderLayout.SOUTH);
            return components(south, JLabel.class, l -> true).get(0).getText();
        });
    }

    private void menuItem(String menu, String item) {
        JMenu target = edt(() -> components(frame.getJMenuBar(), JMenu.class, m -> menu.equals(m.getText())).get(0));
        click(target);
        await("menu '" + menu + "' to open", () -> target.isPopupMenuVisible(), 5000);
        JMenuItem entry = edt(() -> components(target.getPopupMenu(), JMenuItem.class,
                m -> item.equals(m.getText())).get(0));
        click(entry);
        sleep(200);
    }

    /** First list: unassigned samples. Further lists: the sample lists of the groups in order. */
    private List<JList<?>> groupingLists() {
        return edt(() -> components(tab(), JList.class, l -> true).stream().map(l -> (JList<?>) l)
                .collect(Collectors.toList()));
    }

    private JList<?> unassignedList() {
        return groupingLists().get(0);
    }

    private JList<?> groupList(int group) {
        return groupingLists().get(group + 1);
    }

    private JComboBox<?> groupCombo(int index) {
        return edt(() -> components(tab(), JComboBox.class, c -> true).get(index));
    }

    private int comparisonRows() {
        return edt(() -> components(tab(), JTable.class, t -> true).get(0).getRowCount());
    }

    /** The output directory field: the only editable text field outside the spinners. */
    private JTextField outputDirField() {
        return edt(() -> components(tab(), JTextField.class, f -> {
            for (Container c = f.getParent(); c != null; c = c.getParent()) {
                if (c instanceof JSpinner) return false;
            }
            return f.isEditable();
        }).get(0));
    }

    private JList<?> resultsList() {
        return edt(() -> components(tab(), JList.class, l -> true).get(0));
    }

    private List<String> analysisLabels() {
        return edt(() -> components(tab(), JLabel.class, l -> true).stream().map(JLabel::getText)
                .collect(Collectors.toList()));
    }

    private void createGroup(String name) {
        int before = groupingLists().size();
        clickButton(tab(), "+ Create New Group");
        JDialog input = awaitDialog("New Group", 5000);
        JTextField field = edt(() -> components(input, JTextField.class, JTextField::isEditable).get(0));
        // Enter commits the typed name; it does not depend on which control owns focus.
        typeInto(field, name);
        key(KeyEvent.VK_ENTER);
        await("input dialog to close", () -> !input.isShowing(), 10000);
        await("group panel '" + name + "'", () -> groupingLists().size() == before + 1, 5000);
    }

    private void dragSample(String sample, int group) {
        JList<?> source = unassignedList();
        int index = elements(source).indexOf(sample);
        require(index >= 0, "sample already assigned: " + sample);
        dragRowTo(source, index, groupList(group));
        await("drop of " + sample, () -> !elements(unassignedList()).contains(sample)
                && elements(groupList(group)).contains(sample), 5000);
    }

    /** Start the analysis into a folder, confirm it, and acknowledge the completion dialog. */
    private void runAnalysis(Path directory) {
        typeInto(outputDirField(), directory.toString());
        clickButton(tab(), "Start Analysis");
        JDialog confirm = awaitDialog("Confirm Analysis", 5000);
        require(message(confirm).contains("Comparisons: " + comparisonCount()), message(confirm));
        choose(confirm, "Yes");
        JDialog done = awaitCompletion();
        require(message(done).contains("Analysis completed successfully!"), message(done));
        choose(done, "OK");
    }

    private int comparisonCount() {
        return edt(() -> {
            JTabbedPane pane = tabbedPane();
            return components((Container) pane.getComponentAt(2), JTable.class, t -> true).get(0).getRowCount();
        });
    }

    private JDialog awaitCompletion() {
        long end = System.currentTimeMillis() + ANALYSIS_TIMEOUT_MS;
        while (System.currentTimeMillis() < end) {
            JDialog done = findDialog("Success");
            if (done != null) return done;
            JDialog error = findDialog("Error");
            if (error != null) throw new IllegalStateException("Analysis failed: " + message(error));
            sleep(200);
        }
        throw new IllegalStateException("Analysis did not finish; dialogs: " + visibleDialogs());
    }

    private void setSpinner(JSpinner spinner, String value) {
        JTextField editor = edt(() -> components(spinner, JTextField.class, f -> true).get(0));
        typeInto(editor, value);
        key(KeyEvent.VK_ENTER);
        double current = ((Number) edt(spinner::getValue)).doubleValue();
        require(current == Double.parseDouble(value), "spinner holds " + current + " instead of " + value);
    }

    // ==================== scenario ====================

    private void run() throws Exception {
        List<String[]> info = rows(demo.resolve("sample.info"));
        Map<String, List<String>> groups = new LinkedHashMap<>();
        for (String[] row : info) groups.computeIfAbsent(row[2], g -> new ArrayList<>()).add(row[0]);
        List<String[]> comparisons = rows(demo.resolve("comp.info"));
        Path matrix = demo.resolve("gene_count_matrix.csv");
        String[] header = read(matrix).split("\r?\n")[0].replace("\ufeff", "").split(",");
        List<String> samples = Arrays.asList(header).subList(1, header.length);
        int genes = (int) Arrays.stream(read(matrix).split("\r?\n")).filter(l -> !l.isBlank()).count() - 1;

        Path run1 = fresh("run-1"), cancelled = fresh("cancelled"), run2 = fresh("run-2"), run3 = fresh("run-3");
        Path exports = Files.createDirectories(out.resolve("exports"));
        Path config = out.resolve("wizard-config.json");
        Path badMatrix = out.resolve("bad-matrix.csv");
        Files.write(badMatrix, "gene,a,b\ng1,1,2\ng2,1,x\n".getBytes(StandardCharsets.UTF_8));
        String firstGroup = groups.keySet().iterator().next();
        Path broken = out.resolve("broken-config.json");
        Files.write(broken, ("{\"version\":\"1.0\",\"countMatrixPath\":\""
                + json(matrix.toAbsolutePath().normalize().toString()) + "\",\"groups\":[{\"name\":\"" + firstGroup
                + "\",\"samples\":[\"no-such-sample\"]}],\"comparisons\":[]}\n").getBytes(StandardCharsets.UTF_8));

        launch();
        screenshot("start");

        // Import through the Browse button and the file chooser.
        clickButton(tab(), "Browse...");
        chooseFile(matrix);
        expectMessage("Success", "File loaded successfully!");
        clickButton(tab(), "Next: Group Samples");
        await("grouping tab", () -> selectedTab() == 1, 5000);
        String imported = status();
        require(imported.equals("Loaded " + genes + " genes × " + samples.size() + " samples"), "status: " + imported);
        step("imported matrix through the file chooser: " + imported);

        // Groups: create each with the input dialog, then fill it with real drags.
        await("unassigned samples", () -> unassignedList().getModel().getSize() == samples.size(), 5000);
        require(elements(unassignedList()).equals(samples), "unassigned order");
        step("unassigned samples listed in matrix order: " + samples.size());
        int g = 0;
        for (Map.Entry<String, List<String>> entry : groups.entrySet()) {
            createGroup(entry.getKey());
            for (String sample : entry.getValue()) dragSample(sample, g);
            step("group " + entry.getKey() + " assembled by drag and drop: " + elements(groupList(g)));
            g++;
        }
        screenshot("groups");
        int groupCount = groups.size();
        String last = groups.keySet().stream().reduce((a, b) -> b).get();
        String[] firstPair = comparisons.get(0);

        // A second group with an existing name is refused.
        clickButton(tab(), "+ Create New Group");
        JDialog input = awaitDialog("New Group", 5000);
        JTextField nameField = edt(() -> components(input, JTextField.class, JTextField::isEditable).get(0));
        typeInto(nameField, firstGroup);
        // The warning opens while the input dialog is still on screen.
        key(KeyEvent.VK_ENTER);
        expectMessage("Duplicate Name", "already exists");
        await("input dialog to close", () -> !input.isShowing(), 5000);
        require(groupingLists().size() == groupCount + 1, "group count after duplicate name");
        step("dialog 'Duplicate Name': group not created");

        // Remove the last group with its own button: samples return, continuing asks first.
        Container panel = groupList(groupCount - 1).getParent();
        JButton remove = null;
        for (Container c = panel; remove == null && c != null; c = c.getParent()) {
            final Container scope = c;
            List<JButton> found = edt(() -> components(scope, JButton.class, b -> "✕".equals(b.getText())));
            if (found.size() == 1) remove = found.get(0);
        }
        require(remove != null, "remove button of the last group");
        final JButton removeButton = remove;
        await("remove button", () -> removeButton.isEnabled() && removeButton.isShowing(), 5000);
        click(removeButton);
        JDialog confirm = awaitDialog("Confirm", 5000);
        require(message(confirm).contains("Remove group '" + last + "'?"), message(confirm));
        choose(confirm, "Yes");
        await("group removed", () -> groupingLists().size() == groupCount, 5000);
        require(elements(unassignedList()).equals(groups.get(last)), "samples back in unassigned");
        step("group removed with its button; samples are unassigned again: " + groups.get(last).size());
        clickButton(tab(), "Next: Configure Comparisons");
        JDialog prompt = awaitDialog("Unassigned Samples", 5000);
        require(message(prompt).contains(groups.get(last).size() + " samples are still unassigned"), message(prompt));
        choose(prompt, "No");
        await("still on grouping tab", () -> selectedTab() == 1, 5000);
        step("unassigned samples need confirmation before continuing");
        createGroup(last);
        for (String sample : groups.get(last)) dragSample(sample, groupCount - 1);
        require(elements(groupList(groupCount - 1)).equals(groups.get(last)), "re-created group order");
        step("group " + last + " re-created by drag and drop: " + elements(groupList(groupCount - 1)));
        clickButton(tab(), "Next: Configure Comparisons");
        await("comparison tab", () -> selectedTab() == 2, 5000);

        // Comparisons: treatment and control chosen through the combo popups.
        int row = 0;
        for (String[] pair : comparisons) {
            selectCombo(groupCombo(0), pair[1]);
            selectCombo(groupCombo(1), pair[0]);
            clickButton(tab(), "+ Add Comparison");
            row++;
            int expected = row;
            await("comparison row " + expected, () -> comparisonRows() == expected, 5000);
            step("comparison " + pair[0] + " vs " + pair[1] + " added: row " + expected);
        }
        screenshot("comparisons");
        selectCombo(groupCombo(0), firstGroup);
        selectCombo(groupCombo(1), firstGroup);
        clickButton(tab(), "+ Add Comparison");
        expectMessage("Invalid Selection", "must be different");
        require(comparisonRows() == row, "rows after same-group comparison");
        step("dialog 'Invalid Selection': comparison of a group with itself refused");
        selectCombo(groupCombo(0), firstPair[1]);
        selectCombo(groupCombo(1), firstPair[0]);
        clickButton(tab(), "+ Add Comparison");
        expectMessage("Duplicate", "already exists");
        require(comparisonRows() == row, "rows after repeated comparison");
        step("dialog 'Duplicate': repeated comparison refused");
        clickButton(tab(), "Next: Run Analysis");
        await("analysis tab", () -> selectedTab() == 3, 5000);

        // Output folder through the directory chooser; an invalid folder is refused.
        clickButton(tab(), "Browse...");
        chooseFile(run1);
        await("output directory field", () -> outputDirField().getText().equals(run1.toString()), 5000);
        step("output directory chosen through the directory chooser");
        typeInto(outputDirField(), out.resolve("missing-directory").toString());
        clickButton(tab(), "Start Analysis");
        expectMessage("Error", "Invalid output directory!");
        step("dialog 'Error': invalid output directory refused");
        runAnalysis(run1);
        await("results tab", () -> selectedTab() == 4, 5000);
        step("analysis completed; results tab opened with " + resultsList().getModel().getSize() + " comparisons");

        // Export both tables of every comparison through save dialogs.
        JList<?> results = resultsList();
        int resultCount = results.getModel().getSize();
        require(resultCount == comparisons.size(), "result count " + resultCount);
        for (int i = 0; i < resultCount; i++) {
            Point cell = rowPoint(results, i);
            clickAt(cell.x, cell.y);
            String name = String.valueOf(results.getModel().getElementAt(i));
            clickButton(tab(), "Export All to CSV");
            chooseFile(exports.resolve(name + ".all.csv"));
            expectMessage("Success", "Table exported successfully!");
            clickButton(tab(), "Export Significant to CSV");
            chooseFile(exports.resolve(name + ".significant.csv"));
            expectMessage("Success", "Table exported successfully!");
            step("exported " + name + ": full and significant tables");
        }
        screenshot("results");

        // Save the configuration; an existing file is only replaced after confirmation.
        menuItem("File", "Save Configuration...");
        chooseFile(config);
        expectMessage("Success", "Configuration saved successfully!");
        byte[] saved = Files.readAllBytes(config);
        step("configuration saved through the File menu: " + config.getFileName());
        menuItem("File", "Save Configuration...");
        chooseFile(config);
        JDialog replace = awaitDialog("File Exists", 5000);
        choose(replace, "No");
        await("no dialog left", () -> dialogs().isEmpty(), 5000);
        require(Arrays.equals(saved, Files.readAllBytes(config)), "configuration replaced after No");
        step("existing configuration kept when replacement is declined");

        // Existing results are never overwritten.
        selectTab(3);
        typeInto(outputDirField(), run1.toString());
        clickButton(tab(), "Start Analysis");
        choose(awaitDialog("Confirm Analysis", 5000), "Yes");
        JDialog occupied = awaitFailure();
        require(message(occupied).contains("Output already exists"), message(occupied));
        choose(occupied, "OK");
        await("controls reset", () -> button(tab(), "Start Analysis").isEnabled(), 10000);
        require(fileCount(run1) == comparisons.size() * 3, "run-1 file count changed");
        step("dialog 'Error': existing results are not overwritten");

        // Cancel while fitting: nothing is published and no staging folder remains.
        typeInto(outputDirField(), cancelled.toString());
        clickButton(tab(), "Start Analysis");
        choose(awaitDialog("Confirm Analysis", 5000), "Yes");
        await("cancel button", () -> button(tab(), "Cancel").isEnabled(), 10000);
        sleep(300);
        clickButton(tab(), "Cancel");
        JDialog cancel = awaitDialog("Confirm", 5000);
        require(message(cancel).contains("Cancel running analysis?"), message(cancel));
        choose(cancel, "Yes");
        await("cancelled state", () -> analysisLabels().contains("Cancelled")
                && button(tab(), "Start Analysis").isEnabled(), ANALYSIS_TIMEOUT_MS);
        require(fileCount(cancelled) == 0, "cancelled folder is not empty");
        step("cancelled analysis published nothing and left no staging folder");

        // An invalid count matrix is refused and the loaded data stays.
        String before = status();
        selectTab(0);
        clickButton(tab(), "Browse...");
        chooseFile(badMatrix);
        expectMessage("Error", "Invalid count at line");
        require(status().equals(before), "status after invalid matrix: " + status());
        selectTab(1);
        require(groupingLists().size() == groupCount + 1, "groups after invalid matrix");
        step("dialog 'Error': invalid count matrix refused; loaded data kept");

        // Load the saved configuration into a fresh window; a broken one is refused first.
        String analysis = status();
        require(analysis.startsWith("Analysis complete"), "status after analysis: " + analysis);
        edt(() -> {
            frame.dispose();
            return null;
        });
        await("old window closed", () -> !frame.isShowing(), 5000);
        launch();
        menuItem("File", "Load Configuration...");
        chooseFile(broken);
        expectMessage("Error", "no-such-sample in group " + firstGroup);
        require(selectedTab() == 0 && !tabEnabled(1), "state after broken configuration");
        step("dialog 'Error': inconsistent configuration refused");
        menuItem("File", "Load Configuration...");
        chooseFile(config);
        expectMessage("Success", "Configuration loaded successfully!");
        await("grouping tab after load", () -> selectedTab() == 1 && tabEnabled(1) && !tabEnabled(2)
                && !tabEnabled(3) && !tabEnabled(4), 5000);
        String loaded = status();
        require(loaded.equals("Loaded configuration: " + genes + " genes × " + samples.size() + " samples, "
                + groups.size() + " sample groups, " + comparisons.size() + " comparisons"), "status: " + loaded);
        List<List<String>> shown = new ArrayList<>();
        for (int i = 0; i < groups.size(); i++) shown.add(elements(groupList(i)));
        require(shown.equals(new ArrayList<>(groups.values())), "groups after load: " + shown);
        selectTab(0);
        String pathField = edt(() -> components(tab(), JTextField.class, f -> !f.isEditable()).get(0).getText());
        require(pathField.equals(matrix.toAbsolutePath().normalize().toString()), "import panel path: " + pathField);
        selectTab(1);
        clickButton(tab(), "Next: Configure Comparisons");
        await("comparison tab", () -> selectedTab() == 2, 5000);
        require(comparisonRows() == comparisons.size(), "comparisons after load: " + comparisonRows());
        step("configuration loaded into a fresh window: " + loaded);
        screenshot("loaded");
        clickButton(tab(), "Next: Run Analysis");
        await("analysis tab", () -> selectedTab() == 3, 5000);
        runAnalysis(run2);
        await("results tab", () -> selectedTab() == 4, 5000);
        require(fileCount(run2) == comparisons.size() * 3, "run-2 file count");
        step("analysis after loading the configuration completed: " + fileCount(run2) + " files");

        // Thresholds typed into the spinners reach the engine.
        selectTab(3);
        List<JSpinner> spinners = edt(() -> components(tab(), JSpinner.class, s -> true));
        require(spinners.size() == 3, "spinner count " + spinners.size());
        setSpinner(spinners.get(1), "0.05");
        setSpinner(spinners.get(2), "0.5");
        runAnalysis(run3);
        await("results tab", () -> selectedTab() == 4, 5000);
        require(fileCount(run3) == comparisons.size() * 3, "run-3 file count");
        screenshot("thresholds");
        step("thresholds set through the spinners (padj 0.05, log2 fold change 0.5): " + fileCount(run3) + " files");
        System.out.println("DESKTOP_WIZARD_OK steps=" + step);
        System.out.flush();
        System.exit(0);
    }

    private JDialog awaitFailure() {
        long end = System.currentTimeMillis() + ANALYSIS_TIMEOUT_MS;
        while (System.currentTimeMillis() < end) {
            JDialog error = findDialog("Error");
            if (error != null) return error;
            JDialog done = findDialog("Success");
            if (done != null) throw new IllegalStateException("Analysis unexpectedly succeeded");
            sleep(200);
        }
        throw new IllegalStateException("Analysis did not fail; dialogs: " + visibleDialogs());
    }

    private Path fresh(String name) throws IOException {
        return Files.createDirectory(out.resolve(name));
    }
}
