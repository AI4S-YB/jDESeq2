package org.deseq2.gui.panels;

import org.deseq2.DiffAnalysis;
import org.deseq2.gui.models.*;
import org.deseq2.gui.api.DiffAnalysisAPI;

import javax.swing.*;
import java.awt.*;
import java.awt.datatransfer.*;
import java.awt.dnd.*;
import java.io.File;
import java.util.List;

/**
 * Panel for executing differential expression analysis
 * Uses SwingWorker for background execution with progress reporting
 */
public class AnalysisPanel extends JPanel {

    private GUIDataModel dataModel;
    private Runnable onCompleteCallback;

    // Parameter controls
    private JSpinner rowSumSpinner;
    private JSpinner padjSpinner;
    private JSpinner log2FCSpinner;
    private JTextField outputDirField;
    private JButton browseButton;

    // Execution controls
    private JButton startButton;
    private JButton cancelButton;
    private JProgressBar progressBar;
    private JTextArea logArea;
    private JLabel statusLabel;

    // Worker
    private AnalysisWorker worker;

    public AnalysisPanel(GUIDataModel dataModel, Runnable onCompleteCallback) {
        this.dataModel = dataModel;
        this.onCompleteCallback = onCompleteCallback;

        setLayout(new BorderLayout(10, 10));
        setBorder(BorderFactory.createEmptyBorder(20, 20, 20, 20));

        createComponents();
    }

    private void createComponents() {
        // Top panel - parameters
        JPanel topPanel = ResponsivePanel.column(0);
        topPanel.setBorder(BorderFactory.createTitledBorder("Analysis Parameters"));

        // Row sum filter
        JPanel rowSumPanel = ResponsivePanel.row(FlowLayout.LEFT);
        rowSumSpinner = new JSpinner(new SpinnerNumberModel(10, 0, 1000, 1));
        rowSumPanel.add(ResponsivePanel.field("Minimum row sum (gene filter):", rowSumSpinner, 100));
        rowSumPanel.add(ResponsivePanel.note("(genes with rowSum ≤ this value will be filtered out)"));
        topPanel.add(rowSumPanel);

        // padj threshold
        JPanel padjPanel = ResponsivePanel.row(FlowLayout.LEFT);
        padjSpinner = new JSpinner(new SpinnerNumberModel(0.01, 0.001, 0.5, 0.01));
        padjPanel.add(ResponsivePanel.field("Adjusted p-value threshold:", padjSpinner, 100));
        padjPanel.add(ResponsivePanel.note("(for filtering significant genes)"));
        topPanel.add(padjPanel);

        // log2FC threshold
        JPanel log2FCPanel = ResponsivePanel.row(FlowLayout.LEFT);
        log2FCSpinner = new JSpinner(new SpinnerNumberModel(1.0, 0.0, 10.0, 0.5));
        log2FCPanel.add(ResponsivePanel.field("Log2 fold change threshold:", log2FCSpinner, 100));
        log2FCPanel.add(ResponsivePanel.note("(for filtering significant genes)"));
        topPanel.add(log2FCPanel);

        // Output directory
        JPanel outputPanel = ResponsivePanel.row(FlowLayout.LEFT);
        outputDirField = new JTextField(30);
        outputDirField.setText(System.getProperty("user.dir"));

        // Add drag-and-drop support for output directory
        setupOutputDirDragAndDrop(outputDirField);

        outputPanel.add(ResponsivePanel.field("Output directory:", outputDirField, 300));

        browseButton = new JButton("Browse...");
        browseButton.addActionListener(e -> selectOutputDirectory());
        outputPanel.add(browseButton);

        // Add hint label for drag-and-drop
        JLabel hintLabel = ResponsivePanel.note("(Drag directory or file here)");
        hintLabel.setForeground(Color.GRAY);
        outputPanel.add(hintLabel);
        topPanel.add(outputPanel);

        add(topPanel, BorderLayout.NORTH);

        // Center panel - progress and log
        JPanel centerPanel = new JPanel(new BorderLayout(5, 5));

        // Progress panel
        JPanel progressPanel = new JPanel(new BorderLayout(5, 5));
        progressPanel.setBorder(BorderFactory.createTitledBorder("Progress"));

        progressBar = new JProgressBar(0, 100);
        progressBar.setStringPainted(true);
        progressPanel.add(progressBar, BorderLayout.CENTER);

        statusLabel = new JLabel("Ready to start analysis");
        statusLabel.setBorder(BorderFactory.createEmptyBorder(5, 5, 5, 5));
        progressPanel.add(statusLabel, BorderLayout.SOUTH);

        centerPanel.add(progressPanel, BorderLayout.NORTH);

        // Log panel
        JPanel logPanel = new JPanel(new BorderLayout());
        logPanel.setBorder(BorderFactory.createTitledBorder("Analysis Log"));

        logArea = new JTextArea(15, 60);
        logArea.setEditable(false);
        logArea.setFont(new Font("Monospaced", Font.PLAIN, 11));
        JScrollPane logScroll = new JScrollPane(logArea);
        logScroll.setVerticalScrollBarPolicy(JScrollPane.VERTICAL_SCROLLBAR_ALWAYS);
        logPanel.add(logScroll, BorderLayout.CENTER);

        centerPanel.add(logPanel, BorderLayout.CENTER);

        add(centerPanel, BorderLayout.CENTER);

        // Bottom panel - control buttons
        JPanel bottomPanel = ResponsivePanel.row(FlowLayout.RIGHT);

        startButton = new JButton("Start Analysis");
        startButton.setFont(new Font("SansSerif", Font.BOLD, 14));
        startButton.addActionListener(e -> startAnalysis());
        bottomPanel.add(startButton);

        cancelButton = new JButton("Cancel");
        cancelButton.setEnabled(false);
        cancelButton.addActionListener(e -> cancelAnalysis());
        bottomPanel.add(cancelButton);

        add(bottomPanel, BorderLayout.SOUTH);
    }

    private void selectOutputDirectory() {
        JFileChooser chooser = new JFileChooser();
        chooser.setFileSelectionMode(JFileChooser.DIRECTORIES_ONLY);
        chooser.setCurrentDirectory(new File(outputDirField.getText()));

        if (chooser.showOpenDialog(this) == JFileChooser.APPROVE_OPTION) {
            outputDirField.setText(chooser.getSelectedFile().getAbsolutePath());
        }
    }

    /**
     * Setup drag-and-drop support for output directory field
     * Accepts both directories and files (if file, uses parent directory)
     */
    private void setupOutputDirDragAndDrop(JTextField textField) {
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
                        List<File> files = (List<File>)
                            transferable.getTransferData(DataFlavor.javaFileListFlavor);

                        if (!files.isEmpty()) {
                            File droppedFile = files.get(0);

                            // If it's a file, get its parent directory
                            File targetDir;
                            if (droppedFile.isDirectory()) {
                                targetDir = droppedFile;
                            } else {
                                targetDir = droppedFile.getParentFile();
                            }

                            if (targetDir != null && targetDir.isDirectory()) {
                                textField.setText(targetDir.getAbsolutePath());
                                textField.setBackground(Color.WHITE);
                                dtde.dropComplete(true);
                            } else {
                                dtde.dropComplete(false);
                                JOptionPane.showMessageDialog(AnalysisPanel.this,
                                    "Invalid directory path.",
                                    "Invalid Drop", JOptionPane.WARNING_MESSAGE);
                            }
                        } else {
                            dtde.dropComplete(false);
                        }
                    } else {
                        dtde.dropComplete(false);
                    }
                } catch (Exception ex) {
                    dtde.dropComplete(false);
                    JOptionPane.showMessageDialog(AnalysisPanel.this,
                        "Error processing dropped file: " + ex.getMessage(),
                        "Drop Error", JOptionPane.ERROR_MESSAGE);
                }
            }

            @Override
            public void dragEnter(DropTargetDragEvent dtde) {
                textField.setBackground(new Color(230, 240, 255)); // Light blue
            }

            @Override
            public void dragExit(DropTargetEvent dte) {
                textField.setBackground(Color.WHITE);
            }
        });
    }

    private void startAnalysis() {
        // Validate
        if (!dataModel.hasCountMatrix()) {
            JOptionPane.showMessageDialog(this,
                "No count matrix loaded!",
                "Error", JOptionPane.ERROR_MESSAGE);
            return;
        }

        if (dataModel.getGroupCount() < 2) {
            JOptionPane.showMessageDialog(this,
                "Need at least 2 sample groups!",
                "Error", JOptionPane.ERROR_MESSAGE);
            return;
        }

        if (dataModel.getComparisonCount() == 0) {
            JOptionPane.showMessageDialog(this,
                "No comparisons configured!",
                "Error", JOptionPane.ERROR_MESSAGE);
            return;
        }

        File outputDir = new File(outputDirField.getText());
        if (!outputDir.exists() || !outputDir.isDirectory()) {
            JOptionPane.showMessageDialog(this,
                "Invalid output directory!",
                "Error", JOptionPane.ERROR_MESSAGE);
            return;
        }

        // Confirm
        int result = JOptionPane.showConfirmDialog(this,
            String.format("Start analysis?\n\n" +
                "Samples: %d\n" +
                "Genes: %d\n" +
                "Groups: %d\n" +
                "Comparisons: %d\n\n" +
                "This may take several minutes.",
                dataModel.getSampleCount(),
                dataModel.getGeneCount(),
                dataModel.getGroupCount(),
                dataModel.getComparisonCount()),
            "Confirm Analysis",
            JOptionPane.YES_NO_OPTION);

        if (result != JOptionPane.YES_OPTION) {
            return;
        }

        // Disable controls
        startButton.setEnabled(false);
        cancelButton.setEnabled(true);
        browseButton.setEnabled(false);
        rowSumSpinner.setEnabled(false);
        padjSpinner.setEnabled(false);
        log2FCSpinner.setEnabled(false);

        // Clear log
        logArea.setText("");
        progressBar.setValue(0);

        // Start worker
        DiffAnalysis.Thresholds thresholds = new DiffAnalysis.Thresholds(
                ((Number) rowSumSpinner.getValue()).intValue(),
                ((Number) padjSpinner.getValue()).doubleValue(),
                ((Number) log2FCSpinner.getValue()).doubleValue());
        worker = new AnalysisWorker(outputDir, true, thresholds);
        worker.execute();
    }

    private void cancelAnalysis() {
        if (worker != null && !worker.isDone()) {
            int result = JOptionPane.showConfirmDialog(this,
                "Cancel running analysis?",
                "Confirm", JOptionPane.YES_NO_OPTION);

            if (result == JOptionPane.YES_OPTION) {
                worker.requestCancel();
                cancelButton.setEnabled(false);
                appendLog("Cancellation requested\n");
                statusLabel.setText("Cancelling...");
            }
        }
    }

    private void resetControls() {
        startButton.setEnabled(true);
        cancelButton.setEnabled(false);
        browseButton.setEnabled(true);
        rowSumSpinner.setEnabled(true);
        padjSpinner.setEnabled(true);
        log2FCSpinner.setEnabled(true);
    }

    private void appendLog(String message) {
        logArea.append(message);
        logArea.setCaretPosition(logArea.getDocument().getLength());
    }

    /**
     * SwingWorker for background analysis
     */
    private class AnalysisWorker extends SwingWorker<List<AnalysisResult>, String> {
        private final File outputDir;
        private final boolean refAtFirst;
        private final DiffAnalysis.Thresholds thresholds;
        private volatile DiffAnalysisAPI api;
        private volatile boolean cancelRequested;

        void requestCancel() {
            cancelRequested = true;
            DiffAnalysisAPI current = api;
            if (current != null) current.cancel();
        }

        public AnalysisWorker(File outputDir, boolean refAtFirst, DiffAnalysis.Thresholds thresholds) {
            this.outputDir = outputDir;
            this.refAtFirst = refAtFirst;
            this.thresholds = thresholds;
        }

        @Override
        protected List<AnalysisResult> doInBackground() throws Exception {
            final List<AnalysisResult>[] resultsHolder = new List[]{null};
            final Exception[] errorHolder = new Exception[]{null};

            api = new DiffAnalysisAPI(new DiffAnalysisAPI.ProgressCallback() {
                @Override
                public void onProgress(int percentage, String message) {
                    if (cancelRequested && percentage < 100) api.cancel();
                    setProgress(percentage);
                    publish("Progress: " + message);
                }

                @Override
                public void onLog(String message) {
                    publish(message);
                }

                @Override
                public void onComplete(List<AnalysisResult> results) {
                    resultsHolder[0] = results;
                }

                @Override
                public void onError(Exception e) {
                    errorHolder[0] = e;
                }
            });

            try {
                api.runAnalysis(
                    dataModel.getCountMatrix(),
                    dataModel.getSampleGroups(),
                    dataModel.getComparisons(),
                    outputDir,
                    refAtFirst,
                    thresholds
                );

                if (errorHolder[0] != null) {
                    throw errorHolder[0];
                }

                return resultsHolder[0];

            } catch (java.util.concurrent.CancellationException e) {
                return null;
            } catch (Exception e) {
                publish("ERROR: " + e.getMessage());
                throw e;
            }
        }

        @Override
        protected void process(List<String> chunks) {
            for (String message : chunks) {
                appendLog(message + "\n");
                if (message.startsWith("Progress:")) {
                    statusLabel.setText(message);
                }
            }
        }

        @Override
        protected void done() {
            try {
                if (!isCancelled()) {
                    List<AnalysisResult> results = get();

                    if (results == null && cancelRequested) {
                        appendLog("Analysis cancelled. No results were published.\n");
                        statusLabel.setText("Cancelled");
                    } else if (results != null && !results.isEmpty()) {
                        // Store results in data model
                        for (AnalysisResult result : results) {
                            dataModel.addResult(result.getComparisonName(), result);
                        }

                        progressBar.setValue(100);
                        statusLabel.setText("Analysis complete!");
                        appendLog("\n=== Analysis Complete ===\n");
                        appendLog(String.format("Generated %d files (two tables and one MA PDF per comparison)\n",
                                results.size() * 3));

                        JOptionPane.showMessageDialog(AnalysisPanel.this,
                            String.format("Analysis completed successfully!\n\n" +
                                "Results saved to:\n%s\n\n" +
                                "Click 'Next' to view results.",
                                outputDir.getAbsolutePath()),
                            "Success",
                            JOptionPane.INFORMATION_MESSAGE);

                        // Trigger callback
                        if (onCompleteCallback != null) {
                            onCompleteCallback.run();
                        }
                    }
                }
            } catch (Exception e) {
                appendLog("\nERROR: " + e.getMessage() + "\n");
                statusLabel.setText("Error!");

                JOptionPane.showMessageDialog(AnalysisPanel.this,
                    "Analysis failed:\n" + e.getMessage(),
                    "Error",
                    JOptionPane.ERROR_MESSAGE);
            } finally {
                resetControls();
            }
        }
    }
}
