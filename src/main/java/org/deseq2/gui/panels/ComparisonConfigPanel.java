package org.deseq2.gui.panels;

import org.deseq2.gui.models.*;

import javax.swing.*;
import javax.swing.table.*;
import java.awt.*;
import java.util.List;

/**
 * Panel for configuring pairwise comparisons between sample groups
 */
public class ComparisonConfigPanel extends JPanel {

    private GUIDataModel dataModel;
    private Runnable onCompleteCallback;

    private JComboBox<String> controlComboBox;
    private JComboBox<String> treatmentComboBox;
    private JButton addButton;
    private JTable comparisonsTable;
    private DefaultTableModel tableModel;
    private JButton removeButton;
    private JButton nextButton;

    public ComparisonConfigPanel(GUIDataModel dataModel, Runnable onCompleteCallback) {
        this.dataModel = dataModel;
        this.onCompleteCallback = onCompleteCallback;

        setLayout(new BorderLayout(10, 10));
        setBorder(BorderFactory.createEmptyBorder(20, 20, 20, 20));

        createComponents();
        // Don't refresh here - will be refreshed when tab is shown
    }

    /**
     * Public method to refresh panel when shown
     */
    public void refreshPanel() {
        refresh();
    }

    private void createComponents() {
        // Top panel - comparison configuration
        JPanel topPanel = ResponsivePanel.column(0);
        topPanel.setBorder(BorderFactory.createTitledBorder("Configure New Comparison"));

        // Info label
        JLabel infoLabel = ResponsivePanel.note(
            "Select two groups to compare. Results will show Treatment vs Control (fold change &gt; 1 = upregulated in Treatment).");
        infoLabel.setBorder(BorderFactory.createEmptyBorder(5, 5, 10, 5));
        topPanel.add(infoLabel);

        // Selection panel
        JPanel selectionPanel = ResponsivePanel.row(FlowLayout.LEFT, 10, 5);

        treatmentComboBox = new JComboBox<>();
        treatmentComboBox.setToolTipText("The group tested for higher expression: a fold change above 1 means upregulated here");
        selectionPanel.add(ResponsivePanel.field("Treatment (Test):", treatmentComboBox, 200));

        controlComboBox = new JComboBox<>();
        controlComboBox.setToolTipText("The reference group (denominator of the fold change)");
        selectionPanel.add(ResponsivePanel.field("vs Control (Reference):", controlComboBox, 200));

        addButton = new JButton("+ Add Comparison");
        addButton.addActionListener(e -> addComparison());
        selectionPanel.add(addButton);

        topPanel.add(selectionPanel);

        add(topPanel, BorderLayout.NORTH);

        // Center panel - comparisons table
        JPanel centerPanel = new JPanel(new BorderLayout(5, 5));
        centerPanel.setBorder(BorderFactory.createTitledBorder("Configured Comparisons"));

        // Create table
        String[] columns = {"#", "Control", "Treatment", "Comparison Name"};
        tableModel = new DefaultTableModel(columns, 0) {
            @Override
            public boolean isCellEditable(int row, int column) {
                return false;
            }
        };

        comparisonsTable = new ComparisonTable(tableModel, 40, 150, 150, 250);
        comparisonsTable.setSelectionMode(ListSelectionModel.SINGLE_SELECTION);
        DefaultTableCellRenderer ordinal = new DefaultTableCellRenderer();
        ordinal.setHorizontalAlignment(SwingConstants.CENTER);
        comparisonsTable.getColumnModel().getColumn(0).setCellRenderer(ordinal);
        comparisonsTable.setToolTipText("Treatment_vs_Control; the name is the prefix of every result file of the comparison");

        JScrollPane scrollPane = new JScrollPane(comparisonsTable);
        scrollPane.setPreferredSize(new Dimension(700, 300));
        centerPanel.add(scrollPane, BorderLayout.CENTER);

        // Remove button
        JPanel removePanel = ResponsivePanel.row(FlowLayout.LEFT);
        removeButton = new JButton("Remove Selected");
        removeButton.setEnabled(false);
        removeButton.addActionListener(e -> removeComparison());
        removePanel.add(removeButton);

        comparisonsTable.getSelectionModel().addListSelectionListener(e -> {
            removeButton.setEnabled(comparisonsTable.getSelectedRow() >= 0);
        });

        centerPanel.add(removePanel, BorderLayout.SOUTH);

        add(centerPanel, BorderLayout.CENTER);

        // Bottom panel - next button
        JPanel bottomPanel = ResponsivePanel.row(FlowLayout.RIGHT);
        nextButton = new JButton("Next: Run Analysis");
        nextButton.setEnabled(false);
        nextButton.setFont(new Font("SansSerif", Font.BOLD, 14));
        nextButton.addActionListener(e -> onNext());
        bottomPanel.add(nextButton);

        add(bottomPanel, BorderLayout.SOUTH);
    }

    private void addComparison() {
        String control = (String) controlComboBox.getSelectedItem();
        String treatment = (String) treatmentComboBox.getSelectedItem();

        if (control == null || treatment == null) {
            JOptionPane.showMessageDialog(this,
                "Please select both control and treatment groups.",
                "Invalid Selection", JOptionPane.WARNING_MESSAGE);
            return;
        }

        if (control.equals(treatment)) {
            JOptionPane.showMessageDialog(this,
                "Control and treatment groups must be different!",
                "Invalid Selection", JOptionPane.WARNING_MESSAGE);
            return;
        }

        // Check for duplicate
        ComparisonPair newComparison = new ComparisonPair(control, treatment);
        for (ComparisonPair existing : dataModel.getComparisons()) {
            if (existing.equals(newComparison)) {
                JOptionPane.showMessageDialog(this,
                    "This comparison already exists!",
                    "Duplicate", JOptionPane.WARNING_MESSAGE);
                return;
            }
        }

        // Add to data model
        dataModel.addComparison(newComparison);

        // Update table
        refreshTable();
        updateNextButton();
    }

    private void removeComparison() {
        int selectedRow = comparisonsTable.getSelectedRow();
        if (selectedRow < 0) return;

        List<ComparisonPair> comparisons = dataModel.getComparisons();
        if (selectedRow < comparisons.size()) {
            ComparisonPair toRemove = comparisons.get(selectedRow);
            dataModel.removeComparison(toRemove);
            refreshTable();
            updateNextButton();
        }
    }

    private void refreshTable() {
        // Clear table
        tableModel.setRowCount(0);

        // Add comparisons
        List<ComparisonPair> comparisons = dataModel.getComparisons();
        for (int i = 0; i < comparisons.size(); i++) {
            ComparisonPair comp = comparisons.get(i);
            tableModel.addRow(new Object[]{
                i + 1,
                comp.getControl(),
                comp.getTreatment(),
                comp.getComparisonName()
            });
        }
        ((ComparisonTable) comparisonsTable).fitContent(1, 2);
    }

    private void updateNextButton() {
        nextButton.setEnabled(dataModel.getComparisonCount() > 0);
    }

    private void onNext() {
        if (onCompleteCallback != null) {
            onCompleteCallback.run();
        }
    }

    public void refresh() {
        // Refresh group dropdowns
        controlComboBox.removeAllItems();
        treatmentComboBox.removeAllItems();

        for (SampleGroup group : dataModel.getSampleGroups()) {
            if (group.getSampleCount() > 0) {
                controlComboBox.addItem(group.getName());
                treatmentComboBox.addItem(group.getName());
            }
        }

        // Refresh table
        refreshTable();
        updateNextButton();
    }

    /**
     * The comparisons table: the row number and the two group columns keep their widths
     * and the name column takes the rest. JTable spreads spare width over every column
     * whatever the auto-resize mode says (that mode only governs dragging a header),
     * so this table distributes the width itself.
     */
    private static final class ComparisonTable extends JTable {
        private static final int MIN_GROUP_WIDTH = 150;
        private static final int MAX_GROUP_WIDTH = 360;

        private int[] widths;
        private int spare;

        ComparisonTable(TableModel model, int... widths) {
            super(model);
            this.widths = widths.clone();
            setAutoResizeMode(AUTO_RESIZE_OFF);
            // The widths are computed here; dragging a header would only snap back.
            getTableHeader().setResizingAllowed(false);
            apply();
        }

        /** Give the given columns the width of their widest text, within [150, 360]. */
        void fitContent(int... columns) {
            FontMetrics metrics = getFontMetrics(getFont());
            boolean changed = false;
            for (int column : columns) {
                int width = metrics.stringWidth(getColumnName(column));
                for (int row = 0; row < getRowCount(); row++) {
                    width = Math.max(width, metrics.stringWidth(String.valueOf(getValueAt(row, column))));
                }
                int fitted = Math.min(Math.max(width + 24, MIN_GROUP_WIDTH), MAX_GROUP_WIDTH);
                if (widths[column] != fitted) {
                    widths[column] = fitted;
                    changed = true;
                }
            }
            if (changed) {
                apply();
                revalidate();
                repaint();
            }
        }

        private int total() {
            int total = 0;
            for (int width : widths) total += width;
            return total;
        }

        /** The viewport is filled once it is at least as wide as the columns; narrower, the table scrolls. */
        private boolean fillsViewport() {
            return getParent() != null && getParent().getWidth() >= total();
        }

        @Override
        public boolean getScrollableTracksViewportWidth() {
            return fillsViewport();
        }

        /** {@code super} keeps the row height; the width is the viewport's or the columns', never the current widths'. */
        @Override
        public Dimension getPreferredSize() {
            Dimension size = super.getPreferredSize();
            size.width = fillsViewport() ? getParent().getWidth() : total();
            return size;
        }

        @Override
        public void doLayout() {
            spare = Math.max(0, getWidth() - total());
            apply();
            super.doLayout();
        }

        private void apply() {
            for (int column = 0; column < widths.length; column++) {
                int width = widths[column] + (column == widths.length - 1 ? spare : 0);
                TableColumn tableColumn = getColumnModel().getColumn(column);
                if (tableColumn.getPreferredWidth() != width) tableColumn.setPreferredWidth(width);
            }
        }
    }
}
