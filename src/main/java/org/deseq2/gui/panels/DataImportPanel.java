package org.deseq2.gui.panels;

import org.deseq2.gui.models.*;
import org.deseq2.data.CountMatrixInput;

import javax.swing.*;
import javax.swing.table.*;
import java.awt.*;
import java.awt.datatransfer.*;
import java.awt.dnd.*;
import java.io.*;
import java.util.List;

/**
 * Panel for importing count matrix data
 */
public class DataImportPanel extends JPanel {

    private GUIDataModel dataModel;
    private Runnable onCompleteCallback;

    private JTextField filePathField;
    private JTable previewTable;
    private JLabel statsLabel;
    private JButton selectButton;
    private JButton nextButton;

    public DataImportPanel(GUIDataModel dataModel, Runnable onCompleteCallback) {
        this.dataModel = dataModel;
        this.onCompleteCallback = onCompleteCallback;

        setLayout(new BorderLayout(10, 10));
        setBorder(BorderFactory.createEmptyBorder(20, 20, 20, 20));

        createComponents();
    }

    private void createComponents() {
        // Top panel - file selection
        JPanel topPanel = ResponsivePanel.column(5);
        topPanel.setBorder(BorderFactory.createTitledBorder("Select Count Matrix File"));

        JPanel filePanel = ResponsivePanel.row(FlowLayout.LEFT);
        filePathField = new JTextField();
        filePathField.setEditable(false);

        // Enable drag-and-drop for file path field
        setupDragAndDrop(filePathField);

        selectButton = new JButton("Browse...");
        selectButton.addActionListener(e -> selectFile());

        filePanel.add(ResponsivePanel.field("File:", filePathField, 400));
        filePanel.add(selectButton);

        // Add hint label
        JLabel hintLabel = ResponsivePanel.note("Drag and drop a CSV or TSV. Decimal counts are rounded up; invalid counts stop the import.");
        hintLabel.setFont(hintLabel.getFont().deriveFont(Font.ITALIC, 11f));
        hintLabel.setForeground(Color.GRAY);
        topPanel.add(filePanel);
        topPanel.add(hintLabel);

        // Stats panel
        statsLabel = new JLabel("No file selected");
        statsLabel.setFont(new Font("SansSerif", Font.BOLD, 12));
        topPanel.add(statsLabel);

        add(topPanel, BorderLayout.NORTH);

        // Center panel - data preview
        JPanel centerPanel = new JPanel(new BorderLayout());
        centerPanel.setBorder(BorderFactory.createTitledBorder("Data Preview (first 10 rows)"));

        previewTable = new JTable();
        previewTable.setAutoResizeMode(JTable.AUTO_RESIZE_OFF);
        previewTable.setEnabled(false);

        JScrollPane scrollPane = new JScrollPane(previewTable);
        scrollPane.setPreferredSize(new Dimension(800, 400));
        centerPanel.add(scrollPane, BorderLayout.CENTER);

        add(centerPanel, BorderLayout.CENTER);

        // Bottom panel - next button
        JPanel bottomPanel = ResponsivePanel.row(FlowLayout.RIGHT);
        nextButton = new JButton("Next: Group Samples");
        nextButton.setEnabled(false);
        nextButton.setFont(new Font("SansSerif", Font.BOLD, 14));
        nextButton.addActionListener(e -> onNext());
        bottomPanel.add(nextButton);

        add(bottomPanel, BorderLayout.SOUTH);
    }

    public void selectFile() {
        JFileChooser chooser = new JFileChooser();
        chooser.setDialogTitle("Select Count Matrix File");
        chooser.setFileFilter(new javax.swing.filechooser.FileFilter() {
            public boolean accept(File f) {
                return true; // Accept all files
            }
            public String getDescription() {
                return "All Files (*.*)";
            }
        });

        if (chooser.showOpenDialog(this) == JFileChooser.APPROVE_OPTION) {
            File file = chooser.getSelectedFile();
            loadFile(file);
        }
    }

    private void loadFile(File file) {
        try {
            int groupsBefore = dataModel.getGroupCount();
            CountMatrixInput input = dataModel.importCountMatrix(file);
            showImportedMatrix();

            String baseMessage = "File loaded successfully!\n" +
                "Genes: " + dataModel.getGeneCount() + "\n" +
                "Samples: " + dataModel.getSampleCount() + "\n" +
                "Preview displays original input values.";

            if (input.roundedValues > 0) baseMessage += "\nCounts rounded up: " + input.roundedValues;
            if (groupsBefore > 0 && dataModel.getGroupCount() < groupsBefore) {
                baseMessage += "\nGroups made for the previous matrix were removed.";
            }
            JOptionPane.showMessageDialog(this, baseMessage, "Success", JOptionPane.INFORMATION_MESSAGE);

        } catch (Exception ex) {
            JOptionPane.showMessageDialog(this,
                "Error loading file: " + ex.getMessage(),
                "Error", JOptionPane.ERROR_MESSAGE);
            ex.printStackTrace();
        }
    }

    /** Show the matrix the model currently holds: after an import or a loaded configuration. */
    public void showImportedMatrix() {
        CountMatrixData countData = dataModel.getCountMatrix();
        CountMatrixInput input = dataModel.getImport();
        if (countData == null || input == null) return;
        filePathField.setText(countData.getFilePath());
        String[] previewColumns = new String[input.samples.size() + 1];
        previewColumns[0] = "Gene ID";
        for (int i = 0; i < input.samples.size(); i++) previewColumns[i + 1] = input.samples.get(i);
        updatePreview(previewColumns, input.preview);
        updateStats(countData);
        nextButton.setEnabled(true);
    }

    /** Return the tab to its initial state after the data model was cleared. */
    public void resetView() {
        filePathField.setText("");
        previewTable.setModel(new DefaultTableModel());
        statsLabel.setText("No file selected");
        nextButton.setEnabled(false);
    }

    private void updatePreview(String[] columns, Object[][] data) {
        previewTable.setModel(new DefaultTableModel(data, columns) {
            @Override
            public boolean isCellEditable(int row, int column) {
                return false;
            }
        });

        // Set column widths
        previewTable.getColumnModel().getColumn(0).setPreferredWidth(120);
        for (int i = 1; i < columns.length; i++) {
            previewTable.getColumnModel().getColumn(i).setPreferredWidth(80);
        }
    }

    private void updateStats(CountMatrixData countData) {
        statsLabel.setText(String.format(
            "Loaded: %d genes × %d samples",
            countData.getGeneIds().size(),
            countData.getSampleIds().size()
        ));
    }

    private void onNext() {
        if (onCompleteCallback != null) {
            onCompleteCallback.run();
        }
    }

    /**
     * Setup drag-and-drop support for the text field
     */
    private void setupDragAndDrop(JTextField textField) {
        if (GraphicsEnvironment.isHeadless()) {
            return;
        }
        new DropTarget(textField, new DropTargetAdapter() {
            @Override
            public void drop(DropTargetDropEvent dtde) {
                try {
                    dtde.acceptDrop(DnDConstants.ACTION_COPY);

                    Transferable transferable = dtde.getTransferable();

                    if (transferable.isDataFlavorSupported(DataFlavor.javaFileListFlavor)) {
                        @SuppressWarnings("unchecked")
                        java.util.List<File> files = (java.util.List<File>)
                            transferable.getTransferData(DataFlavor.javaFileListFlavor);

                        if (!files.isEmpty()) {
                            File file = files.get(0);

                                // Load the file
                                loadFile(file);
                                dtde.dropComplete(true);
                        }
                    } else {
                        dtde.dropComplete(false);
                    }
                } catch (Exception ex) {
                    dtde.dropComplete(false);
                    JOptionPane.showMessageDialog(DataImportPanel.this,
                        "Error processing dropped file: " + ex.getMessage(),
                        "Drop Error",
                        JOptionPane.ERROR_MESSAGE);
                    ex.printStackTrace();
                }
            }

            @Override
            public void dragEnter(DropTargetDragEvent dtde) {
                // Visual feedback when dragging over
                textField.setBackground(new Color(230, 240, 255));
            }

            @Override
            public void dragExit(DropTargetEvent dte) {
                // Restore original background
                textField.setBackground(Color.WHITE);
            }
        });
    }
}
