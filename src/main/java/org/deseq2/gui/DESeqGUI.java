package org.deseq2.gui;

import org.deseq2.CliOptions;
import org.deseq2.gui.panels.*;
import org.deseq2.gui.models.*;

import javax.swing.*;
import java.awt.*;
import java.awt.event.*;
import java.io.File;
import java.util.List;

/**
 * Main GUI window for DESeq2 differential expression analysis
 *
 * Provides a user-friendly interface for:
 * - Importing count matrix data
 * - Grouping samples
 * - Configuring comparisons
 * - Running analysis
 * - Viewing results
 *
 * @version 1.0
 * @since 2025-10-07
 */
public class DESeqGUI extends JFrame {

    private static final String TITLE = "DESeq2 Differential Expression Analysis";
    private static final String VERSION = "v" + java.util.Objects.toString(
            DESeqGUI.class.getPackage().getImplementationVersion(), "development");

    // Shared data model
    private final GUIDataModel dataModel;

    // Main panels
    private DataImportPanel dataImportPanel;
    private SampleGroupingPanel sampleGroupingPanel;
    private ComparisonConfigPanel comparisonConfigPanel;
    private AnalysisPanel analysisPanel;
    private ResultsPanel resultsPanel;

    // UI components
    private JTabbedPane tabbedPane;
    private JLabel statusLabel;
    private JMenuBar menuBar;

    /**
     * Constructor - initialize the GUI
     */
    public DESeqGUI() {
        super(TITLE + " - " + VERSION);

        // Initialize data model
        this.dataModel = new GUIDataModel();

        // Setup window
        setupWindow();

        // Create menu bar
        createMenuBar();

        // Create main content
        createMainContent();

        // Create status bar
        createStatusBar();

        // Show window
        setVisible(true);
    }

    /**
     * Setup main window properties
     */
    private void setupWindow() {
        setDefaultCloseOperation(JFrame.EXIT_ON_CLOSE);
        setSize(1200, 800);
        setLocationRelativeTo(null); // Center on screen
        setLayout(new BorderLayout(10, 10));

        // Set look and feel to system default
        try {
            UIManager.setLookAndFeel(UIManager.getSystemLookAndFeelClassName());
        } catch (Exception e) {
            e.printStackTrace();
        }
    }

    /**
     * Create menu bar
     */
    private void createMenuBar() {
        menuBar = new JMenuBar();

        // File menu
        JMenu fileMenu = new JMenu("File");
        fileMenu.setMnemonic(KeyEvent.VK_F);

        JMenuItem openItem = new JMenuItem("Open Count Matrix...");
        openItem.setAccelerator(KeyStroke.getKeyStroke(KeyEvent.VK_O, InputEvent.CTRL_DOWN_MASK));
        openItem.addActionListener(e -> dataImportPanel.selectFile());
        fileMenu.add(openItem);

        JMenuItem saveConfigItem = new JMenuItem("Save Configuration...");
        saveConfigItem.setAccelerator(KeyStroke.getKeyStroke(KeyEvent.VK_S, InputEvent.CTRL_DOWN_MASK));
        saveConfigItem.addActionListener(e -> saveConfiguration());
        fileMenu.add(saveConfigItem);

        JMenuItem loadConfigItem = new JMenuItem("Load Configuration...");
        loadConfigItem.addActionListener(e -> loadConfiguration());
        fileMenu.add(loadConfigItem);

        fileMenu.addSeparator();

        JMenuItem exitItem = new JMenuItem("Exit");
        exitItem.setAccelerator(KeyStroke.getKeyStroke(KeyEvent.VK_Q, InputEvent.CTRL_DOWN_MASK));
        exitItem.addActionListener(e -> System.exit(0));
        fileMenu.add(exitItem);

        // Edit menu
        JMenu editMenu = new JMenu("Edit");
        editMenu.setMnemonic(KeyEvent.VK_E);

        JMenuItem clearGroupsItem = new JMenuItem("Clear All Groups");
        clearGroupsItem.addActionListener(e -> clearAllGroups());
        editMenu.add(clearGroupsItem);

        JMenuItem clearComparisonsItem = new JMenuItem("Clear All Comparisons");
        clearComparisonsItem.addActionListener(e -> clearAllComparisons());
        editMenu.add(clearComparisonsItem);

        // Help menu
        JMenu helpMenu = new JMenu("Help");
        helpMenu.setMnemonic(KeyEvent.VK_H);

        JMenuItem aboutItem = new JMenuItem("About");
        aboutItem.addActionListener(e -> showAbout());
        helpMenu.add(aboutItem);

        JMenuItem userGuideItem = new JMenuItem("User Guide");
        userGuideItem.setAccelerator(KeyStroke.getKeyStroke(KeyEvent.VK_F1, 0));
        userGuideItem.addActionListener(e -> showUserGuide());
        helpMenu.add(userGuideItem);

        // Add menus to menu bar
        menuBar.add(fileMenu);
        menuBar.add(editMenu);
        menuBar.add(helpMenu);

        setJMenuBar(menuBar);
    }

    /**
     * Create main content area with tabbed pane
     */
    private void createMainContent() {
        // Create tabbed pane
        tabbedPane = new JTabbedPane(JTabbedPane.LEFT);
        tabbedPane.setFont(new Font("SansSerif", Font.PLAIN, 14));

        // Create panels
        dataImportPanel = new DataImportPanel(dataModel, this::onDataImported);
        sampleGroupingPanel = new SampleGroupingPanel(dataModel, this::onGroupingComplete);
        comparisonConfigPanel = new ComparisonConfigPanel(dataModel, this::onComparisonConfigComplete);
        analysisPanel = new AnalysisPanel(dataModel, this::onAnalysisComplete);
        resultsPanel = new ResultsPanel(dataModel);

        // Add panels to tabbed pane
        tabbedPane.addTab("1. Import Data", createIcon("folder"), dataImportPanel, "Import count matrix");
        tabbedPane.addTab("2. Group Samples", createIcon("group"), sampleGroupingPanel, "Group samples by condition");
        tabbedPane.addTab("3. Configure Comparisons", createIcon("compare"), comparisonConfigPanel, "Set up pairwise comparisons");
        tabbedPane.addTab("4. Run Analysis", createIcon("play"), analysisPanel, "Execute differential expression analysis");
        tabbedPane.addTab("5. View Results", createIcon("results"), resultsPanel, "View and export results");

        // Initially disable later tabs
        tabbedPane.setEnabledAt(1, false);
        tabbedPane.setEnabledAt(2, false);
        tabbedPane.setEnabledAt(3, false);
        tabbedPane.setEnabledAt(4, false);

        // Add tab change listener to refresh panels when shown
        tabbedPane.addChangeListener(e -> {
            int selectedIndex = tabbedPane.getSelectedIndex();
            switch (selectedIndex) {
                case 1: // Sample Grouping
                    sampleGroupingPanel.refreshPanel();
                    break;
                case 2: // Comparison Config
                    comparisonConfigPanel.refreshPanel();
                    break;
                case 4: // Results
                    resultsPanel.refreshResults();
                    break;
            }
        });

        // Add to window
        add(tabbedPane, BorderLayout.CENTER);
    }

    /**
     * Create status bar
     */
    private void createStatusBar() {
        JPanel statusBar = new JPanel(new BorderLayout());
        statusBar.setBorder(BorderFactory.createEmptyBorder(5, 10, 5, 10));
        statusBar.setBackground(new Color(240, 240, 240));

        statusLabel = new JLabel("Ready - Please import a count matrix to begin");
        statusLabel.setFont(new Font("SansSerif", Font.PLAIN, 12));
        statusBar.add(statusLabel, BorderLayout.WEST);

        add(statusBar, BorderLayout.SOUTH);
    }

    /**
     * Update status bar text
     */
    public void updateStatus(String message) {
        statusLabel.setText(message);
    }

    /**
     * Create icon (placeholder for now)
     */
    private Icon createIcon(String name) {
        // For now, return null - can add icons later
        return null;
    }

    // ==================== Callback Methods ====================

    /**
     * Called when data import is complete
     */
    private void onDataImported() {
        tabbedPane.setEnabledAt(1, true);
        // Groups and comparisons are confirmed again for the matrix just imported.
        tabbedPane.setEnabledAt(2, false);
        tabbedPane.setEnabledAt(3, false);
        tabbedPane.setEnabledAt(4, false);
        tabbedPane.setSelectedIndex(1);
        updateStatus(String.format("Loaded %d genes × %d samples",
            dataModel.getGeneCount(), dataModel.getSampleCount()));
    }

    /**
     * Called when sample grouping is complete
     */
    private void onGroupingComplete() {
        tabbedPane.setEnabledAt(2, true);
        tabbedPane.setSelectedIndex(2);
        updateStatus(String.format("Created %d sample groups. Now choose which groups to compare",
            dataModel.getGroupCount()));
    }

    /**
     * Called when comparison configuration is complete
     */
    private void onComparisonConfigComplete() {
        tabbedPane.setEnabledAt(3, true);
        tabbedPane.setSelectedIndex(3);
        updateStatus(String.format("Configured %d comparisons. Ready to run the analysis",
            dataModel.getComparisonCount()));
    }

    /**
     * Called when analysis is complete
     */
    private void onAnalysisComplete() {
        tabbedPane.setEnabledAt(4, true);
        tabbedPane.setSelectedIndex(4);
        updateStatus("Analysis complete - View results in Results tab");
    }

    // ==================== Menu Actions ====================

    /**
     * Save current configuration to file
     */
    private void saveConfiguration() {
        JFileChooser chooser = new JFileChooser();
        chooser.setDialogTitle("Save Configuration");
        chooser.setSelectedFile(new java.io.File("deseq2_config.json"));

        if (chooser.showSaveDialog(this) == JFileChooser.APPROVE_OPTION) {
            File selected = chooser.getSelectedFile();
            if (selected.exists()
                    && JOptionPane.showConfirmDialog(this,
                        "Replace the existing configuration?\n" + selected.getName(),
                        "File Exists", JOptionPane.YES_NO_OPTION) != JOptionPane.YES_OPTION) {
                return;
            }
            try {
                dataModel.saveConfiguration(selected);
                JOptionPane.showMessageDialog(this,
                    "Configuration saved successfully!",
                    "Success", JOptionPane.INFORMATION_MESSAGE);
            } catch (Exception ex) {
                JOptionPane.showMessageDialog(this,
                    "Error saving configuration: " + ex.getMessage(),
                    "Error", JOptionPane.ERROR_MESSAGE);
            }
        }
    }

    /**
     * Load configuration from file
     */
    private void loadConfiguration() {
        JFileChooser chooser = new JFileChooser();
        chooser.setDialogTitle("Load Configuration");

        if (chooser.showOpenDialog(this) == JFileChooser.APPROVE_OPTION) {
            try {
                dataModel.loadConfiguration(chooser.getSelectedFile());

                // Show the loaded matrix. Groups and comparisons are confirmed
                // again with each panel's Next button, exactly as after an import.
                dataImportPanel.showImportedMatrix();
                resultsPanel.refreshResults();
                tabbedPane.setEnabledAt(1, true);
                tabbedPane.setEnabledAt(2, false);
                tabbedPane.setEnabledAt(3, false);
                tabbedPane.setEnabledAt(4, false);
                tabbedPane.setSelectedIndex(1);
                sampleGroupingPanel.refreshPanel();
                updateStatus(String.format("Loaded configuration: %d genes × %d samples, %d sample groups, %d comparisons",
                    dataModel.getGeneCount(), dataModel.getSampleCount(),
                    dataModel.getGroupCount(), dataModel.getComparisonCount()));

                JOptionPane.showMessageDialog(this,
                    "Configuration loaded successfully!",
                    "Success", JOptionPane.INFORMATION_MESSAGE);

            } catch (Exception ex) {
                JOptionPane.showMessageDialog(this,
                    "Error loading configuration: " + ex.getMessage(),
                    "Error", JOptionPane.ERROR_MESSAGE);
            }
        }
    }

    /**
     * Clear all sample groups
     */
    private void clearAllGroups() {
        int result = JOptionPane.showConfirmDialog(this,
            "Are you sure you want to clear all sample groups?",
            "Confirm", JOptionPane.YES_NO_OPTION);

        if (result == JOptionPane.YES_OPTION) {
            dataModel.clearAllGroups();
            sampleGroupingPanel.refresh();
            updateStatus("All groups cleared");
        }
    }

    /**
     * Clear all comparisons
     */
    private void clearAllComparisons() {
        int result = JOptionPane.showConfirmDialog(this,
            "Are you sure you want to clear all comparisons?",
            "Confirm", JOptionPane.YES_NO_OPTION);

        if (result == JOptionPane.YES_OPTION) {
            dataModel.clearAllComparisons();
            comparisonConfigPanel.refresh();
            updateStatus("All comparisons cleared");
        }
    }

    /**
     * Show about dialog
     */
    private void showAbout() {
        String message = String.format(
            "<html><h2>%s</h2>" +
            "<p>Version: %s</p>" +
            "<p>A user-friendly graphical interface for differential expression analysis</p>" +
            "<p>Based on DESeq2 methodology</p>" +
            "<br>" +
            "<p><b>Features:</b></p>" +
            "<ul>" +
            "<li>Import count matrix data</li>" +
            "<li>Interactive sample grouping</li>" +
            "<li>Flexible comparison configuration</li>" +
            "<li>Real-time analysis progress</li>" +
            "<li>Result visualization and export</li>" +
            "</ul>" +
            "<br>" +
            "<p>© 2025 DESeq2 Java Project</p>" +
            "</html>",
            TITLE, VERSION
        );

        JOptionPane.showMessageDialog(this, message, "About", JOptionPane.INFORMATION_MESSAGE);
    }

    /**
     * Show user guide
     */
    private void showUserGuide() {
        String guide = String.format(
            "<html><h2>Quick Start Guide</h2>" +
            "<ol>" +
            "<li><b>Import Data:</b> Select your count matrix file (CSV or TSV format)</li>" +
            "<li><b>Group Samples:</b> Drag samples to create groups (e.g., Control, Treated)</li>" +
            "<li><b>Configure Comparisons:</b> Select two groups to compare</li>" +
            "<li><b>Run Analysis:</b> Adjust parameters and click 'Start Analysis'</li>" +
            "<li><b>View Results:</b> Browse results, filter by significance, and export</li>" +
            "</ol>" +
            "<br>" +
            "<h3>Tips:</h3>" +
            "<ul>" +
            "<li>Use Ctrl+O to quickly open a file</li>" +
            "<li>Save your configuration with Ctrl+S</li>" +
            "<li>Each sample must belong to exactly one group</li>" +
            "<li>You can configure multiple comparisons</li>" +
            "</ul>" +
            "</html>"
        );

        JOptionPane.showMessageDialog(this, guide, "User Guide", JOptionPane.INFORMATION_MESSAGE);
    }

    /**
     * Main entry point
     */
    public static void main(String[] args) {
        if (args.length == 1 && "--help".equals(args[0])) {
            System.out.println(TITLE + " " + VERSION + " (Swing GUI)");
            System.out.println("Run without arguments on a graphical desktop to start the wizard.");
            System.out.println("The only -Ddeseq2.* option read here is deseq2.pdf.epoch=UTC_SECONDS (PDF timestamp); any other is refused.");
            return;
        }
        // The wizard runs the original script's fixed test: an analysis option
        // given on the command line would be ignored, so it is refused instead.
        List<String> bad = CliOptions.unsupported("deseq2.pdf.epoch");
        if (!bad.isEmpty()) {
            String message = CliOptions.message("DESeqGUI", bad, "deseq2.pdf.epoch");
            if (java.awt.GraphicsEnvironment.isHeadless()) {
                throw new IllegalArgumentException(message);
            }
            JOptionPane.showMessageDialog(null, message, "Unsupported option", JOptionPane.ERROR_MESSAGE);
            System.exit(1);
        }
        if (java.awt.GraphicsEnvironment.isHeadless()) {
            throw new IllegalStateException("The Swing GUI requires a graphical desktop. Use java -jar for the CLI.");
        }
        // Run on Event Dispatch Thread
        SwingUtilities.invokeLater(() -> {
            new DESeqGUI();
        });
    }
}
