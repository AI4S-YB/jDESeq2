package org.deseq2.gui.panels;

import org.deseq2.gui.models.*;

import javax.swing.*;
import javax.swing.table.*;
import java.awt.*;
import java.awt.Desktop;
import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;
import java.util.List;

/**
 * Panel for viewing and exporting analysis results
 */
public class ResultsPanel extends JPanel {

    private GUIDataModel dataModel;

    private JList<String> resultsList;
    private DefaultListModel<String> resultsListModel;
    private JTable resultsTable;
    private DefaultTableModel tableModel;
    private JTextArea summaryArea;
    private JButton exportButton;
    private JButton exportAllButton;
    private JButton openPlotButton;
    private JButton openFolderButton;

    public ResultsPanel(GUIDataModel dataModel) {
        this.dataModel = dataModel;

        setLayout(new BorderLayout(10, 10));
        setBorder(BorderFactory.createEmptyBorder(20, 20, 20, 20));

        createComponents();
        refreshResults();
    }

    private void createComponents() {
        // Left panel - results list
        JPanel leftPanel = new JPanel(new BorderLayout(5, 5));
        leftPanel.setBorder(BorderFactory.createTitledBorder("Comparisons"));
        leftPanel.setPreferredSize(new Dimension(250, 600));

        resultsListModel = new DefaultListModel<>();
        resultsList = new JList<>(resultsListModel);
        resultsList.setSelectionMode(ListSelectionModel.SINGLE_SELECTION);
        resultsList.addListSelectionListener(e -> {
            if (!e.getValueIsAdjusting()) {
                loadSelectedResult();
            }
        });

        JScrollPane listScroll = new JScrollPane(resultsList);
        leftPanel.add(listScroll, BorderLayout.CENTER);

        add(leftPanel, BorderLayout.WEST);

        // Center panel - results display
        JPanel centerPanel = new JPanel(new BorderLayout(5, 5));

        // Summary panel
        JPanel summaryPanel = new JPanel(new BorderLayout());
        summaryPanel.setBorder(BorderFactory.createTitledBorder("Summary Statistics"));
        summaryPanel.setPreferredSize(new Dimension(800, 120));

        summaryArea = new JTextArea(5, 60);
        summaryArea.setEditable(false);
        summaryArea.setFont(new Font("Monospaced", Font.PLAIN, 12));
        summaryPanel.add(new JScrollPane(summaryArea), BorderLayout.CENTER);

        centerPanel.add(summaryPanel, BorderLayout.NORTH);

        // Table panel
        JPanel tablePanel = new JPanel(new BorderLayout());
        tablePanel.setBorder(BorderFactory.createTitledBorder("Significant genes (preview: first 100)"));

        String[] columns = {"Gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"};
        tableModel = new DefaultTableModel(columns, 0) {
            @Override
            public boolean isCellEditable(int row, int column) {
                return false;
            }
        };

        resultsTable = new JTable(tableModel);
        resultsTable.setAutoCreateRowSorter(true);
        // Columns follow their content; a wide table scrolls instead of showing "…" in a number.
        resultsTable.setAutoResizeMode(JTable.AUTO_RESIZE_OFF);
        NumberCell numbers = new NumberCell();
        TableCellRenderer header = resultsTable.getTableHeader().getDefaultRenderer();
        for (int column = 0; column < columns.length; column++) {
            if (column > 0) {
                resultsTable.getColumnModel().getColumn(column).setCellRenderer(numbers);
                // A header click orders numbers by value; text cells would sort letter by letter.
                ((DefaultRowSorter<?, ?>) resultsTable.getRowSorter()).setComparator(column, ResultsPanel::compareCells);
            }
            String note = COLUMN_NOTES[column];
            resultsTable.getColumnModel().getColumn(column).setHeaderRenderer((t, value, selected, focus, row, col) -> {
                Component component = header.getTableCellRendererComponent(t, value, selected, focus, row, col);
                if (component instanceof JComponent) {
                    ((JComponent) component).setToolTipText(note);
                }
                return component;
            });
        }

        JScrollPane tableScroll = new JScrollPane(resultsTable);
        tablePanel.add(tableScroll, BorderLayout.CENTER);

        centerPanel.add(tablePanel, BorderLayout.CENTER);

        add(centerPanel, BorderLayout.CENTER);

        // Bottom panel - action buttons
        JPanel bottomPanel = ResponsivePanel.row(FlowLayout.RIGHT);

        openFolderButton = new JButton("Open Results Folder");
        openFolderButton.setEnabled(false);
        openFolderButton.addActionListener(e -> openResultsFolder());
        bottomPanel.add(openFolderButton);

        openPlotButton = new JButton("Open MA PDF");
        openPlotButton.setEnabled(false);
        openPlotButton.addActionListener(e -> openPlot());
        bottomPanel.add(openPlotButton);

        exportAllButton = new JButton("Export All to CSV");
        exportAllButton.setEnabled(false);
        exportAllButton.addActionListener(e -> exportTable(false));
        bottomPanel.add(exportAllButton);

        exportButton = new JButton("Export Significant to CSV");
        exportButton.setEnabled(false);
        exportButton.addActionListener(e -> exportTable(true));
        bottomPanel.add(exportButton);

        add(bottomPanel, BorderLayout.SOUTH);
    }

    public void refreshResults() {
        resultsListModel.clear();

        Set<String> resultNames = dataModel.getResultNames();
        for (String name : resultNames) {
            resultsListModel.addElement(name);
        }

        if (resultsListModel.getSize() == 0) {
            openFolderButton.setEnabled(false);
            openPlotButton.setEnabled(false);
            exportAllButton.setEnabled(false);
            exportButton.setEnabled(false);
            summaryArea.setText("No results available. Please run analysis first.");
            tableModel.setRowCount(0);
        } else {
            resultsList.setSelectedIndex(0);
        }
    }

    private void loadSelectedResult() {
        String selected = resultsList.getSelectedValue();
        if (selected == null) {
            System.err.println("ResultsPanel: No result selected");
            return;
        }

        System.out.println("ResultsPanel: Loading result: " + selected);

        AnalysisResult result = dataModel.getResult(selected);
        if (result == null) {
            System.err.println("ResultsPanel: Result not found in data model: " + selected);
            return;
        }

        System.out.println("ResultsPanel: Result found, summary: " + result.getSummary());
        System.out.println("ResultsPanel: All results file: " +
            (result.getAllResultsFile() != null ? result.getAllResultsFile().getAbsolutePath() : "null"));
        System.out.println("ResultsPanel: Filtered results file: " +
            (result.getFilteredResultsFile() != null ? result.getFilteredResultsFile().getAbsolutePath() : "null"));

        // Update summary
        summaryArea.setText(result.getSummary());

        // Load top 100 results
        loadResultsTable(result.getFilteredResultsFile());

        // Enable buttons
        openFolderButton.setEnabled(result.getAllResultsFile() != null &&
                                     result.getAllResultsFile().exists());
        openPlotButton.setEnabled(result.getMaPlotFile() != null && result.getMaPlotFile().isFile());
        exportAllButton.setEnabled(result.getAllResultsFile() != null && result.getAllResultsFile().isFile());
        exportButton.setEnabled(result.getFilteredResultsFile() != null && result.getFilteredResultsFile().isFile());
    }

    private void loadResultsTable(File file) {
        tableModel.setRowCount(0);

        if (file == null) {
            System.err.println("ResultsPanel: File is null");
            return;
        }

        if (!file.exists()) {
            System.err.println("ResultsPanel: File does not exist: " + file.getAbsolutePath());
            JOptionPane.showMessageDialog(this,
                "Result file not found:\n" + file.getAbsolutePath(),
                "File Not Found", JOptionPane.WARNING_MESSAGE);
            return;
        }

        System.out.println("ResultsPanel: Loading results from: " + file.getAbsolutePath());

        try (BufferedReader br = Files.newBufferedReader(file.toPath())) {
            String line = br.readLine(); // Skip header
            System.out.println("ResultsPanel: Header: " + line);

            int count = 0;
            while ((line = br.readLine()) != null && count < 100) {
                String[] parts = line.split("\t");
                int columns = tableModel.getColumnCount();
                if (parts.length == columns) {
                    // Not parts.clone(): a String[] cannot hold the numbers put in below.
                    Object[] row = Arrays.copyOf(parts, parts.length, Object[].class);
                    for (int column = 1; column < columns; column++) {
                        row[column] = previewCell(parts[column]);
                    }
                    tableModel.addRow(row);
                    count++;
                } else {
                    System.err.println("ResultsPanel: Skipping line with " + parts.length + " columns: " + line);
                }
            }
            System.out.println("ResultsPanel: Loaded " + count + " rows");
            fitColumns(resultsTable);
        } catch (IOException e) {
            System.err.println("ResultsPanel: IO Error - " + e.getMessage());
            e.printStackTrace();
            JOptionPane.showMessageDialog(this,
                "Error loading results: " + e.getMessage(),
                "Error", JOptionPane.ERROR_MESSAGE);
        }
    }

    private void openResultsFolder() {
        String selected = resultsList.getSelectedValue();
        if (selected == null) return;

        AnalysisResult result = dataModel.getResult(selected);
        if (result == null || result.getAllResultsFile() == null) return;

        File folder = result.getAllResultsFile().getParentFile();

        try {
            if (Desktop.isDesktopSupported()) {
                Desktop.getDesktop().open(folder);
            } else {
                JOptionPane.showMessageDialog(this,
                    "Results are in:\n" + folder.getAbsolutePath(),
                    "Results Location", JOptionPane.INFORMATION_MESSAGE);
            }
        } catch (IOException e) {
            JOptionPane.showMessageDialog(this,
                "Could not open folder:\n" + e.getMessage(),
                "Error", JOptionPane.ERROR_MESSAGE);
        }
    }

    private void openPlot() {
        AnalysisResult result = dataModel.getResult(resultsList.getSelectedValue());
        if (result == null || result.getMaPlotFile() == null) return;
        try {
            if (Desktop.isDesktopSupported() && Desktop.getDesktop().isSupported(Desktop.Action.OPEN)) {
                Desktop.getDesktop().open(result.getMaPlotFile());
            } else {
                JOptionPane.showMessageDialog(this, result.getMaPlotFile().getAbsolutePath());
            }
        } catch (IOException e) {
            JOptionPane.showMessageDialog(this, "Could not open plot: " + e.getMessage(),
                    "Error", JOptionPane.ERROR_MESSAGE);
        }
    }

    private void exportTable(boolean significant) {
        AnalysisResult result = dataModel.getResult(resultsList.getSelectedValue());
        if (result == null) return;
        File source = significant ? result.getFilteredResultsFile() : result.getAllResultsFile();
        JFileChooser chooser = new JFileChooser();
        chooser.setDialogTitle("Export results to a new CSV");
        chooser.setSelectedFile(new File(source.getName().replace(".xls", ".csv")));
        if (chooser.showSaveDialog(this) != JFileChooser.APPROVE_OPTION) return;
        try {
            exportCsv(source.toPath(), chooser.getSelectedFile().toPath());
            JOptionPane.showMessageDialog(this, "Table exported successfully!", "Success",
                    JOptionPane.INFORMATION_MESSAGE);
        } catch (IOException e) {
            JOptionPane.showMessageDialog(this, "Error exporting table: " + e.getMessage(),
                    "Error", JOptionPane.ERROR_MESSAGE);
        }
    }

    /** What each preview column means, shown as the tool tip of its header. */
    static final String[] COLUMN_NOTES = {
        "Gene identifier exactly as written in the count matrix",
        "Mean of the normalized counts over all samples",
        "log2 fold change, Treatment vs Control; positive means higher in Treatment",
        "Standard error of the log2 fold change",
        "Wald test p-value; NA when the gene was not tested",
        "Benjamini-Hochberg adjusted p-value (false discovery rate); NA when the gene was not tested"};

    /** A number when the token is one; NA, empty and malformed tokens stay as written. */
    static Object previewCell(String token) {
        if (token == null || token.isEmpty() || "NA".equals(token)) return token;
        try {
            double value = Double.parseDouble(token);
            return Double.isFinite(value) ? (Object) value : token;
        } catch (NumberFormatException e) {
            return token;
        }
    }

    /** What a preview cell shows: five significant digits for numbers, other cells as they are. */
    static String previewText(Object cell) {
        return cell instanceof Double ? fiveDigits((Double) cell) : String.valueOf(cell);
    }

    /** Five significant digits without trailing zeros, as R prints them: 0.1251, 10323, 1.658e-11, 0. */
    static String fiveDigits(double value) {
        String text = String.format(Locale.ROOT, "%.5g", value);
        int exponent = text.indexOf('e');
        String mantissa = exponent < 0 ? text : text.substring(0, exponent);
        int end = mantissa.length();
        // Java's "%g" keeps the zeros that C and R drop; a bare "10320" has none to drop.
        if (mantissa.indexOf('.') >= 0) {
            while (end > 0 && mantissa.charAt(end - 1) == '0') end--;
            if (end > 0 && mantissa.charAt(end - 1) == '.') end--;
        }
        return mantissa.substring(0, end) + (exponent < 0 ? "" : text.substring(exponent));
    }

    /** Numbers by value; NA and anything unreadable follow every number of the column. */
    static int compareCells(Object a, Object b) {
        if (a instanceof Double && b instanceof Double) return ((Double) a).compareTo((Double) b);
        return a instanceof Double ? -1 : b instanceof Double ? 1 : a.toString().compareTo(b.toString());
    }

    /** Size every column to its widest shown cell; no number is ever cut to "…". */
    static void fitColumns(JTable table) {
        FontMetrics metrics = table.getFontMetrics(table.getFont());
        for (int column = 0; column < table.getColumnCount(); column++) {
            int width = metrics.stringWidth(table.getColumnName(column));
            for (int row = 0; row < table.getRowCount(); row++) {
                width = Math.max(width, metrics.stringWidth(previewText(table.getValueAt(row, column))));
            }
            table.getColumnModel().getColumn(column).setPreferredWidth(Math.min(width + 24, 360));
        }
    }

    /** Right aligned, so that numbers of one column line up on their digits. */
    private static final class NumberCell extends DefaultTableCellRenderer {
        NumberCell() {
            setHorizontalAlignment(SwingConstants.RIGHT);
        }

        @Override
        protected void setValue(Object value) {
            super.setValue(previewText(value));
        }
    }

    // Never export the 100-row presentation model. Keep every original
    // numeric token, including exponent notation and the NA marker.
    static void exportCsv(Path source, Path target) throws IOException {
        try (BufferedReader in = Files.newBufferedReader(source);
             BufferedWriter out = Files.newBufferedWriter(target, StandardOpenOption.CREATE_NEW)) {
            for (String line; (line = in.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 6) throw new IOException("Malformed result table: " + source);
                for (int i = 0; i < fields.length; i++) {
                    if (i != 0) out.write(',');
                    String field = fields[i];
                    if (field.contains(",") || field.contains("\"")) {
                        out.write('"');
                        out.write(field.replace("\"", "\"\""));
                        out.write('"');
                    } else {
                        out.write(field);
                    }
                }
                out.write('\n');
            }
        }
    }
}
