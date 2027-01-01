package org.deseq2.gui.panels;

import org.deseq2.gui.models.*;

import javax.swing.*;
import javax.swing.border.*;
import java.awt.*;
import java.awt.datatransfer.*;
import java.awt.dnd.*;
import java.util.*;
import java.util.List;

/**
 * Panel for grouping samples into conditions
 * Supports drag-and-drop and visual group management
 */
public class SampleGroupingPanel extends JPanel {

    private GUIDataModel dataModel;
    private Runnable onCompleteCallback;

    private JList<String> unassignedList;
    private DefaultListModel<String> unassignedListModel;
    private JPanel groupsPanel;
    private JButton createGroupButton;
    private JButton nextButton;
    private List<GroupPanel> groupPanels;

    public SampleGroupingPanel(GUIDataModel dataModel, Runnable onCompleteCallback) {
        this.dataModel = dataModel;
        this.onCompleteCallback = onCompleteCallback;
        this.groupPanels = new ArrayList<>();

        setLayout(new BorderLayout(10, 10));
        setBorder(BorderFactory.createEmptyBorder(20, 20, 20, 20));

        createComponents();
        // Don't refresh here - will be refreshed when tab is shown
    }

    /**
     * Public method to refresh panel when shown
     * Calls the existing refresh() method
     */
    public void refreshPanel() {
        refresh();
    }

    private void createComponents() {
        // Left panel - unassigned samples
        JPanel leftPanel = ResponsivePanel.sidebar(250, 600);
        leftPanel.setBorder(BorderFactory.createTitledBorder("Unassigned Samples"));

        unassignedListModel = new DefaultListModel<>();
        unassignedList = new JList<>(unassignedListModel);
        unassignedList.setSelectionMode(ListSelectionModel.MULTIPLE_INTERVAL_SELECTION);
        if (!GraphicsEnvironment.isHeadless()) {
            unassignedList.setDragEnabled(true);
            unassignedList.setTransferHandler(new SampleTransferHandler(null));
        }

        JScrollPane unassignedScroll = new JScrollPane(unassignedList);
        leftPanel.add(unassignedScroll, BorderLayout.CENTER);

        JLabel instruction = new JLabel("<html><i>Drag samples to groups →</i></html>");
        instruction.setBorder(BorderFactory.createEmptyBorder(5, 5, 5, 5));
        leftPanel.add(instruction, BorderLayout.SOUTH);

        add(leftPanel, BorderLayout.WEST);

        // Center panel - groups
        JPanel centerPanel = new JPanel(new BorderLayout(5, 5));
        centerPanel.setBorder(BorderFactory.createTitledBorder("Sample Groups"));

        // Groups container with scroll
        groupsPanel = new JPanel();
        groupsPanel.setLayout(new BoxLayout(groupsPanel, BoxLayout.Y_AXIS));
        groupsPanel.setBackground(Color.WHITE);

        JScrollPane groupsScroll = new JScrollPane(groupsPanel);
        groupsScroll.setVerticalScrollBarPolicy(JScrollPane.VERTICAL_SCROLLBAR_ALWAYS);
        centerPanel.add(groupsScroll, BorderLayout.CENTER);

        // Control buttons
        JPanel controlPanel = ResponsivePanel.row(FlowLayout.LEFT);
        createGroupButton = new JButton("+ Create New Group");
        createGroupButton.addActionListener(e -> createNewGroup());
        controlPanel.add(createGroupButton);

        centerPanel.add(controlPanel, BorderLayout.NORTH);

        add(centerPanel, BorderLayout.CENTER);

        // Bottom panel - next button
        JPanel bottomPanel = ResponsivePanel.row(FlowLayout.RIGHT);
        nextButton = new JButton("Next: Configure Comparisons");
        nextButton.setEnabled(false);
        nextButton.setFont(new Font("SansSerif", Font.BOLD, 14));
        nextButton.addActionListener(e -> onNext());
        bottomPanel.add(nextButton);

        add(bottomPanel, BorderLayout.SOUTH);
    }

    private void createNewGroup() {
        String groupName = JOptionPane.showInputDialog(this,
            "Enter group name:",
            "New Group",
            JOptionPane.PLAIN_MESSAGE);

        if (groupName != null && !groupName.trim().isEmpty()) {
            groupName = groupName.trim();

            // Check for duplicate names
            if (dataModel.getGroupByName(groupName) != null) {
                JOptionPane.showMessageDialog(this,
                    "A group with this name already exists!",
                    "Duplicate Name", JOptionPane.WARNING_MESSAGE);
                return;
            }

            // Create new group
            SampleGroup group = new SampleGroup(groupName);
            dataModel.addSampleGroup(group);

            // Create UI panel for this group
            GroupPanel groupPanel = new GroupPanel(group);
            groupPanels.add(groupPanel);
            groupsPanel.add(groupPanel);
            groupsPanel.add(Box.createVerticalStrut(10));

            groupsPanel.revalidate();
            groupsPanel.repaint();

            updateNextButton();
        }
    }

    private void removeGroup(GroupPanel groupPanel) {
        int result = JOptionPane.showConfirmDialog(this,
            "Remove group '" + groupPanel.group.getName() + "'?\nSamples will return to unassigned list.",
            "Confirm", JOptionPane.YES_NO_OPTION);

        if (result == JOptionPane.YES_OPTION) {
            dataModel.removeSampleGroup(groupPanel.group);
            groupPanels.remove(groupPanel);
            groupsPanel.remove(groupPanel);
            groupsPanel.revalidate();
            groupsPanel.repaint();

            refreshUnassignedList();
            updateNextButton();
        }
    }

    public void refreshUnassignedList() {
        unassignedListModel.clear();
        List<String> unassigned = dataModel.getUnassignedSamples();
        for (String sample : unassigned) {
            unassignedListModel.addElement(sample);
        }
    }

    private void updateNextButton() {
        // Enable next if we have at least 2 groups with samples
        long groupsWithSamples = dataModel.getSampleGroups().stream()
            .filter(g -> g.getSampleCount() > 0)
            .count();
        nextButton.setEnabled(groupsWithSamples >= 2);
    }

    private void onNext() {
        // Validate: all samples should be assigned
        if (dataModel.getUnassignedSamples().size() > 0) {
            int result = JOptionPane.showConfirmDialog(this,
                dataModel.getUnassignedSamples().size() + " samples are still unassigned.\nContinue anyway?",
                "Unassigned Samples", JOptionPane.YES_NO_OPTION);
            if (result != JOptionPane.YES_OPTION) {
                return;
            }
        }

        if (onCompleteCallback != null) {
            onCompleteCallback.run();
        }
    }

    public void refresh() {
        // Rebuild group panels
        groupsPanel.removeAll();
        groupPanels.clear();

        for (SampleGroup group : dataModel.getSampleGroups()) {
            GroupPanel groupPanel = new GroupPanel(group);
            groupPanels.add(groupPanel);
            groupsPanel.add(groupPanel);
            groupsPanel.add(Box.createVerticalStrut(10));
        }

        refreshUnassignedList();
        updateNextButton();

        groupsPanel.revalidate();
        groupsPanel.repaint();
    }

    /**
     * Panel representing a single group
     */
    private class GroupPanel extends JPanel {
        private SampleGroup group;
        private DefaultListModel<String> listModel;
        private JList<String> sampleList;

        public GroupPanel(SampleGroup group) {
            this.group = group;

            setLayout(new BorderLayout(5, 5));
            setMaximumSize(new Dimension(Integer.MAX_VALUE, 200));
            setPreferredSize(new Dimension(600, 150));

            // Title with color and controls
            JPanel titlePanel = new JPanel(new BorderLayout());
            titlePanel.setBackground(group.getColor());
            titlePanel.setBorder(BorderFactory.createEmptyBorder(5, 10, 5, 10));

            JLabel titleLabel = new JLabel(group.getName());
            titleLabel.setFont(new Font("SansSerif", Font.BOLD, 14));
            titlePanel.add(titleLabel, BorderLayout.WEST);

            JButton removeButton = new JButton("✕");
            removeButton.setFont(new Font("SansSerif", Font.BOLD, 12));
            removeButton.setMargin(new Insets(2, 8, 2, 8));
            removeButton.addActionListener(e -> removeGroup(this));
            titlePanel.add(removeButton, BorderLayout.EAST);

            add(titlePanel, BorderLayout.NORTH);

            // Sample list with drop target
            listModel = new DefaultListModel<>();
            for (String sample : group.getSamples()) {
                listModel.addElement(sample);
            }

            sampleList = new JList<>(listModel);
            sampleList.setSelectionMode(ListSelectionModel.MULTIPLE_INTERVAL_SELECTION);
            if (!GraphicsEnvironment.isHeadless()) {
                sampleList.setDragEnabled(true);
                sampleList.setTransferHandler(new SampleTransferHandler(this));
                new DropTarget(sampleList, new SampleDropTargetListener(this));
            }

            JScrollPane scrollPane = new JScrollPane(sampleList);
            add(scrollPane, BorderLayout.CENTER);

            // Count label
            JLabel countLabel = new JLabel(group.getSampleCount() + " samples");
            countLabel.setBorder(BorderFactory.createEmptyBorder(2, 5, 2, 5));
            add(countLabel, BorderLayout.SOUTH);

            setBorder(BorderFactory.createLineBorder(group.getColor(), 2));
        }

        public void addSample(String sampleId) {
            if (!group.containsSample(sampleId)) {
                group.addSample(sampleId);
                listModel.addElement(sampleId);
                refreshUnassignedList();
                updateNextButton();
                updateCount();
            }
        }

        public void removeSample(String sampleId) {
            group.removeSample(sampleId);
            listModel.removeElement(sampleId);
            refreshUnassignedList();
            updateNextButton();
            updateCount();
        }

        private void updateCount() {
            Component[] components = getComponents();
            for (Component comp : components) {
                if (comp instanceof JLabel && comp.getParent() == this) {
                    JLabel label = (JLabel) comp;
                    if (label.getText().contains("samples")) {
                        label.setText(group.getSampleCount() + " samples");
                    }
                }
            }
        }
    }

    /**
     * Transfer handler for drag-and-drop
     */
    private class SampleTransferHandler extends TransferHandler {
        private GroupPanel groupPanel;

        public SampleTransferHandler(GroupPanel groupPanel) {
            this.groupPanel = groupPanel;
        }

        @Override
        public int getSourceActions(JComponent c) {
            return MOVE;
        }

        @Override
        protected Transferable createTransferable(JComponent c) {
            if (c instanceof JList) {
                JList<?> list = (JList<?>) c;
                List<?> selected = list.getSelectedValuesList();
                if (selected.isEmpty()) return null;

                StringBuilder sb = new StringBuilder();
                for (Object item : selected) {
                    if (sb.length() > 0) sb.append("\n");
                    sb.append(item.toString());
                }
                return new StringSelection(sb.toString());
            }
            return null;
        }

        @Override
        protected void exportDone(JComponent source, Transferable data, int action) {
            if (action == MOVE && groupPanel != null) {
                // Remove from source group
                JList<?> list = (JList<?>) source;
                List<?> selected = list.getSelectedValuesList();
                for (Object item : selected) {
                    groupPanel.removeSample(item.toString());
                }
            }
        }
    }

    /**
     * Drop target listener
     */
    private class SampleDropTargetListener extends DropTargetAdapter {
        private GroupPanel groupPanel;

        public SampleDropTargetListener(GroupPanel groupPanel) {
            this.groupPanel = groupPanel;
        }

        @Override
        public void drop(DropTargetDropEvent dtde) {
            try {
                dtde.acceptDrop(DnDConstants.ACTION_MOVE);
                Transferable transferable = dtde.getTransferable();
                String data = (String) transferable.getTransferData(DataFlavor.stringFlavor);

                String[] samples = data.split("\n");
                for (String sample : samples) {
                    // Remove from any existing group first
                    for (SampleGroup grp : dataModel.getSampleGroups()) {
                        if (grp.containsSample(sample)) {
                            grp.removeSample(sample);
                        }
                    }
                    // Add to this group
                    groupPanel.addSample(sample);
                }

                dtde.dropComplete(true);

                // Refresh all group panels
                for (GroupPanel gp : groupPanels) {
                    gp.listModel.clear();
                    for (String s : gp.group.getSamples()) {
                        gp.listModel.addElement(s);
                    }
                    gp.updateCount();
                }

            } catch (Exception ex) {
                ex.printStackTrace();
                dtde.dropComplete(false);
            }
        }
    }
}
