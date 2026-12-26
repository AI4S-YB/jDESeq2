package examples;

import org.deseq2.gui.DESeqAnalysisPanel;
import org.deseq2.gui.models.GUIDataModel;

import javax.swing.*;
import java.awt.*;

/**
 * Example demonstrating how to embed DESeqAnalysisPanel into another Java application
 *
 * This example shows:
 * 1. Basic embedding in a JFrame
 * 2. Status listener integration
 * 3. Programmatic access to data model
 * 4. Tab navigation
 */
public class EmbeddedPanelExample {

    public static void main(String[] args) {
        // Set look and feel
        try {
            UIManager.setLookAndFeel(UIManager.getSystemLookAndFeelClassName());
        } catch (Exception e) {
            e.printStackTrace();
        }

        // Run on EDT
        SwingUtilities.invokeLater(() -> {
            createAndShowGUI();
        });
    }

    private static void createAndShowGUI() {
        // Create main frame
        JFrame frame = new JFrame("My Application - DESeq2 Analysis Module");
        frame.setDefaultCloseOperation(JFrame.EXIT_ON_CLOSE);
        frame.setSize(1200, 800);
        frame.setLocationRelativeTo(null);

        // Create the DESeq2 analysis panel
        DESeqAnalysisPanel deseqPanel = new DESeqAnalysisPanel();

        // Optional: Register a status listener to receive updates
        deseqPanel.setStatusListener(new DESeqAnalysisPanel.StatusListener() {
            @Override
            public void onStatusUpdate(String message) {
                System.out.println("[STATUS] " + message);
                // You can also update your own UI components here
            }
        });

        // Create a wrapper panel with title
        JPanel mainPanel = new JPanel(new BorderLayout());

        // Add a title bar
        JLabel titleLabel = new JLabel("DESeq2 Differential Expression Analysis - " + deseqPanel.getVersion());
        titleLabel.setFont(new Font("SansSerif", Font.BOLD, 16));
        titleLabel.setBorder(BorderFactory.createEmptyBorder(10, 10, 10, 10));
        titleLabel.setHorizontalAlignment(SwingConstants.CENTER);
        titleLabel.setOpaque(true);
        titleLabel.setBackground(new Color(70, 130, 180));
        titleLabel.setForeground(Color.WHITE);
        mainPanel.add(titleLabel, BorderLayout.NORTH);

        // Add the DESeq2 analysis panel
        mainPanel.add(deseqPanel, BorderLayout.CENTER);

        // Add control buttons at the bottom (optional)
        JPanel buttonPanel = createButtonPanel(deseqPanel);
        mainPanel.add(buttonPanel, BorderLayout.SOUTH);

        // Add to frame
        frame.add(mainPanel);

        // Show the window
        frame.setVisible(true);

        System.out.println("Application started successfully!");
        System.out.println("DESeq2 Analysis Panel Version: " + deseqPanel.getVersion());
    }

    /**
     * Create a button panel with controls for the DESeq panel
     */
    private static JPanel createButtonPanel(DESeqAnalysisPanel deseqPanel) {
        JPanel panel = new JPanel(new FlowLayout(FlowLayout.LEFT));
        panel.setBorder(BorderFactory.createEmptyBorder(5, 5, 5, 5));

        // Reset button
        JButton resetButton = new JButton("Reset Analysis");
        resetButton.addActionListener(e -> {
            int confirm = JOptionPane.showConfirmDialog(
                panel,
                "Are you sure you want to reset? All data will be cleared.",
                "Confirm Reset",
                JOptionPane.YES_NO_OPTION
            );
            if (confirm == JOptionPane.YES_OPTION) {
                deseqPanel.reset();
                JOptionPane.showMessageDialog(panel, "Analysis reset successfully!");
            }
        });
        panel.add(resetButton);

        // Show data model info button
        JButton infoButton = new JButton("Show Data Model Info");
        infoButton.addActionListener(e -> {
            GUIDataModel model = deseqPanel.getDataModel();
            StringBuilder info = new StringBuilder();
            info.append("Data Model Information:\n\n");

            if (model.hasCountMatrix()) {
                info.append("Count Matrix:\n");
                info.append("  - Genes: ").append(model.getCountMatrix().getGeneIds().size()).append("\n");
                info.append("  - Samples: ").append(model.getCountMatrix().getSampleIds().size()).append("\n\n");
            } else {
                info.append("No count matrix loaded\n\n");
            }

            info.append("Sample Groups: ").append(model.getSampleGroups().size()).append("\n");
            info.append("Comparisons: ").append(model.getComparisons().size()).append("\n");
            info.append("Results: ").append(model.getResultNames().size()).append("\n");

            JOptionPane.showMessageDialog(panel, info.toString(), "Data Model Info", JOptionPane.INFORMATION_MESSAGE);
        });
        panel.add(infoButton);

        // Export all results button (example of programmatic access)
        JButton exportButton = new JButton("Export All Results");
        exportButton.addActionListener(e -> {
            GUIDataModel model = deseqPanel.getDataModel();
            if (model.getResultNames().isEmpty()) {
                JOptionPane.showMessageDialog(panel, "No results available to export.");
                return;
            }

            // Example: Just show result names
            StringBuilder results = new StringBuilder();
            results.append("Available Results:\n\n");
            for (String name : model.getResultNames()) {
                results.append("- ").append(name).append("\n");
            }

            JOptionPane.showMessageDialog(panel, results.toString(), "Results Available", JOptionPane.INFORMATION_MESSAGE);
        });
        panel.add(exportButton);

        return panel;
    }
}
