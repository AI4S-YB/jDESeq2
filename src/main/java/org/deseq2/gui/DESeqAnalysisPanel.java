package org.deseq2.gui;

import org.deseq2.gui.panels.*;
import org.deseq2.gui.models.*;

import javax.swing.*;
import java.awt.*;

/**
 * Reusable JPanel component for DESeq2 differential expression analysis
 *
 * This panel can be embedded into other Java applications as a component.
 * It provides the complete DESeq2 analysis workflow:
 * - Import count matrix data
 * - Group samples by conditions
 * - Configure pairwise comparisons
 * - Run analysis
 * - View and export results
 *
 * <h3>Usage Example:</h3>
 * <pre>
 * // Create the panel
 * DESeqAnalysisPanel deseqPanel = new DESeqAnalysisPanel();
 *
 * // Add to your application
 * JFrame myFrame = new JFrame("My Application");
 * myFrame.add(deseqPanel, BorderLayout.CENTER);
 * myFrame.setSize(1200, 800);
 * myFrame.setVisible(true);
 *
 * // Optional: Get data model for programmatic access
 * GUIDataModel dataModel = deseqPanel.getDataModel();
 * </pre>
 *
 * <h3>Integration Points:</h3>
 * <ul>
 * <li><b>Status Updates</b>: Use setStatusListener() to receive status messages</li>
 * <li><b>Progress Tracking</b>: Use setProgressListener() to monitor analysis progress</li>
 * <li><b>Data Access</b>: Use getDataModel() to access imported data and results</li>
 * </ul>
 *
 * @version 1.1.3
 * @since 2025-10-07
 */
public class DESeqAnalysisPanel extends JPanel {

    private static final String VERSION = "v1.1.3";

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
    private JPanel statusBar;

    // Optional status listener for parent application
    private StatusListener statusListener;

    /**
     * Constructor - initialize the analysis panel
     */
    public DESeqAnalysisPanel() {
        // Initialize data model
        this.dataModel = new GUIDataModel();

        // Setup panel
        setLayout(new BorderLayout(10, 10));

        // Create main content
        createMainContent();

        // Create status bar
        createStatusBar();
    }

    /**
     * Create main content area with tabbed pane
     */
    private void createMainContent() {
        // Create tabbed pane
        tabbedPane = new JTabbedPane(JTabbedPane.LEFT);
        tabbedPane.setFont(new Font("SansSerif", Font.PLAIN, 14));

        // Create panels with callbacks
        dataImportPanel = new DataImportPanel(dataModel, this::onDataImported);
        sampleGroupingPanel = new SampleGroupingPanel(dataModel, this::onGroupingComplete);
        comparisonConfigPanel = new ComparisonConfigPanel(dataModel, this::onComparisonConfigComplete);
        analysisPanel = new AnalysisPanel(dataModel, this::onAnalysisComplete);
        resultsPanel = new ResultsPanel(dataModel);

        // Add panels to tabbed pane
        tabbedPane.addTab("1. Import Data", dataImportPanel);
        tabbedPane.setToolTipTextAt(0, "Import count matrix");

        tabbedPane.addTab("2. Group Samples", sampleGroupingPanel);
        tabbedPane.setToolTipTextAt(1, "Group samples by condition");

        tabbedPane.addTab("3. Configure Comparisons", comparisonConfigPanel);
        tabbedPane.setToolTipTextAt(2, "Set up pairwise comparisons");

        tabbedPane.addTab("4. Run Analysis", analysisPanel);
        tabbedPane.setToolTipTextAt(3, "Execute differential expression analysis");

        tabbedPane.addTab("5. View Results", resultsPanel);
        tabbedPane.setToolTipTextAt(4, "View and export results");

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

        // Add to panel
        add(tabbedPane, BorderLayout.CENTER);
    }

    /**
     * Create status bar
     */
    private void createStatusBar() {
        statusBar = new JPanel(new BorderLayout());
        statusBar.setBorder(BorderFactory.createEmptyBorder(5, 10, 5, 10));
        statusBar.setBackground(new Color(240, 240, 240));

        statusLabel = new JLabel("Ready - Please import a count matrix to begin");
        statusLabel.setFont(new Font("SansSerif", Font.PLAIN, 12));
        statusBar.add(statusLabel, BorderLayout.WEST);

        add(statusBar, BorderLayout.SOUTH);
    }

    // ==================== Callbacks ====================

    /**
     * Called when data is imported
     */
    private void onDataImported() {
        tabbedPane.setEnabledAt(1, true);
        // Groups and comparisons are confirmed again for the matrix just imported.
        tabbedPane.setEnabledAt(2, false);
        tabbedPane.setEnabledAt(3, false);
        tabbedPane.setEnabledAt(4, false);
        tabbedPane.setSelectedIndex(1);
        updateStatus("Data imported successfully - " + dataModel.getSampleCount() + " samples loaded");
    }

    /**
     * Called when sample grouping is complete
     */
    private void onGroupingComplete() {
        tabbedPane.setEnabledAt(2, true);
        tabbedPane.setSelectedIndex(2);
        updateStatus("Sample grouping complete - " + dataModel.getSampleGroups().size() + " groups defined");
    }

    /**
     * Called when comparison configuration is complete
     */
    private void onComparisonConfigComplete() {
        tabbedPane.setEnabledAt(3, true);
        tabbedPane.setSelectedIndex(3);
        updateStatus("Comparison configuration complete - " + dataModel.getComparisons().size() + " comparisons defined");
    }

    /**
     * Called when analysis is complete
     */
    private void onAnalysisComplete() {
        tabbedPane.setEnabledAt(4, true);
        tabbedPane.setSelectedIndex(4);
        updateStatus("Analysis complete - " + dataModel.getResultNames().size() + " results available");
    }

    // ==================== Public API ====================

    /**
     * Get the underlying data model
     * This allows parent applications to programmatically access data and results
     *
     * @return The GUIDataModel instance
     */
    public GUIDataModel getDataModel() {
        return dataModel;
    }

    /**
     * Get the version string
     *
     * @return Version string (e.g., "v1.1.3")
     */
    public String getVersion() {
        return VERSION;
    }

    /**
     * Update status message
     *
     * @param message The status message to display
     */
    public void updateStatus(String message) {
        statusLabel.setText(message);

        // Notify listener if registered
        if (statusListener != null) {
            statusListener.onStatusUpdate(message);
        }
    }

    /**
     * Set a status listener to receive status updates
     *
     * @param listener The StatusListener implementation
     */
    public void setStatusListener(StatusListener listener) {
        this.statusListener = listener;
    }

    /**
     * Show or hide the status bar
     *
     * @param visible true to show, false to hide
     */
    public void setStatusBarVisible(boolean visible) {
        statusBar.setVisible(visible);
    }

    /**
     * Get the tabbed pane component
     * Allows parent applications to customize tab appearance or add listeners
     *
     * @return The JTabbedPane instance
     */
    public JTabbedPane getTabbedPane() {
        return tabbedPane;
    }

    /**
     * Programmatically switch to a specific tab
     *
     * @param tabIndex Tab index (0-4)
     * @throws IllegalArgumentException if tabIndex is out of range
     */
    public void selectTab(int tabIndex) {
        if (tabIndex < 0 || tabIndex >= tabbedPane.getTabCount()) {
            throw new IllegalArgumentException("Tab index out of range: " + tabIndex);
        }
        if (tabbedPane.isEnabledAt(tabIndex)) {
            tabbedPane.setSelectedIndex(tabIndex);
        }
    }

    /**
     * Reset the panel to initial state
     * Clears all data and returns to the first tab
     */
    public void reset() {
        // Clear data model
        dataModel.clearAll();

        // Every tab returns to its initial state
        dataImportPanel.resetView();
        resultsPanel.refreshResults();
        tabbedPane.setSelectedIndex(0);
        tabbedPane.setEnabledAt(1, false);
        tabbedPane.setEnabledAt(2, false);
        tabbedPane.setEnabledAt(3, false);
        tabbedPane.setEnabledAt(4, false);

        // Update status
        updateStatus("Ready - Please import a count matrix to begin");
    }

    // ==================== Inner Interfaces ====================

    /**
     * Interface for receiving status updates from the panel
     */
    public interface StatusListener {
        /**
         * Called when the status message is updated
         *
         * @param message The new status message
         */
        void onStatusUpdate(String message);
    }
}
