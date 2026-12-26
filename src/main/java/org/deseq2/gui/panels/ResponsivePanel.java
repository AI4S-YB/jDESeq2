package org.deseq2.gui.panels;

import javax.swing.*;
import javax.swing.plaf.basic.BasicHTML;
import javax.swing.text.View;
import java.awt.*;
import java.util.ArrayList;
import java.util.List;

/** Width-aware rows and columns used by the workflow's controls. */
final class ResponsivePanel extends JPanel {
    private enum Mode { ROW, COLUMN, FIELD }

    private final Mode mode;
    private final int alignment;
    private final int hgap;
    private final int vgap;
    private int editorWidth;

    private ResponsivePanel(Mode mode, int alignment, int hgap, int vgap) {
        this.mode = mode;
        this.alignment = alignment;
        this.hgap = hgap;
        this.vgap = vgap;
        setLayout(new LayoutManager() {
            public void addLayoutComponent(String name, Component component) { }
            public void removeLayoutComponent(Component component) { }
            public Dimension preferredLayoutSize(Container parent) {
                return measure(preferredWidth(), false);
            }
            public Dimension minimumLayoutSize(Container parent) {
                return measure(minimumWidth(), false);
            }
            public void layoutContainer(Container parent) {
                measure(getWidth(), true);
            }
        });
    }

    static ResponsivePanel row(int alignment) {
        return row(alignment, 5, 5);
    }

    static ResponsivePanel row(int alignment, int hgap, int vgap) {
        return new ResponsivePanel(Mode.ROW, alignment, hgap, vgap);
    }

    static ResponsivePanel column(int gap) {
        return new ResponsivePanel(Mode.COLUMN, FlowLayout.LEFT, 0, gap);
    }

    static JPanel sidebar(int preferredWidth, int preferredHeight) {
        return new JPanel(new BorderLayout(5, 5)) {
            @Override
            public Dimension getPreferredSize() {
                int width = preferredWidth;
                Container parent = getParent();
                if (parent != null && parent.getLayout() instanceof BorderLayout && parent.getWidth() > 0) {
                    BorderLayout layout = (BorderLayout) parent.getLayout();
                    Component center = layout.getLayoutComponent(BorderLayout.CENTER);
                    if (center != null) {
                        Insets insets = parent.getInsets();
                        int remaining = parent.getWidth() - insets.left - insets.right
                            - layout.getHgap() - center.getMinimumSize().width;
                        width = Math.max(0, Math.min(width, remaining));
                    }
                }
                return new Dimension(width, preferredHeight);
            }
        };
    }

    static ResponsivePanel field(String label, JComponent editor, int preferredEditorWidth) {
        ResponsivePanel panel = new ResponsivePanel(Mode.FIELD, FlowLayout.LEFT, 5, 5);
        panel.editorWidth = preferredEditorWidth;
        JLabel fieldLabel = new JLabel(label);
        fieldLabel.setLabelFor(editor);
        panel.add(fieldLabel);
        panel.add(editor);
        return panel;
    }

    static JLabel note(String text) {
        return new JLabel("<html><i>" + text + "</i></html>");
    }

    @Override
    public void setBounds(int x, int y, int width, int height) {
        boolean widthChanged = width != getWidth();
        super.setBounds(x, y, width, height);
        if (widthChanged) {
            // Also update ordinary BorderLayout/BoxLayout ancestors after a resize.
            revalidate();
        }
    }

    private int preferredWidth() {
        Container parent = getParent();
        if (parent != null && parent.getLayout() instanceof BorderLayout) {
            Object constraint = ((BorderLayout) parent.getLayout()).getConstraints(this);
            if (BorderLayout.NORTH.equals(constraint) || BorderLayout.SOUTH.equals(constraint)) {
                Insets insets = parent.getInsets();
                int width = parent.getWidth() - insets.left - insets.right;
                if (width > 0) return width;
            }
        }
        return getWidth() > 0 ? getWidth() : Integer.MAX_VALUE;
    }

    private int minimumWidth() {
        Insets insets = getInsets();
        int width = 0;
        for (Component child : getComponents()) {
            if (child.isVisible()) {
                int childWidth = child instanceof ResponsivePanel
                    ? ((ResponsivePanel) child).minimumWidth() : child.getMinimumSize().width;
                width = Math.max(width, childWidth);
            }
        }
        return width + insets.left + insets.right + (mode == Mode.ROW ? hgap * 2 : 0);
    }

    private Dimension measure(int width, boolean layout) {
        Insets insets = getInsets();
        int horizontalPadding = mode == Mode.ROW ? hgap * 2 : 0;
        int available = Math.max(1, width - insets.left - insets.right - horizontalPadding);
        if (mode == Mode.FIELD) return measureField(available, insets, layout);

        int x = 0;
        int y = mode == Mode.ROW ? vgap : 0;
        int rowHeight = 0;
        int usedWidth = 0;
        List<Component> row = new ArrayList<>();
        List<Dimension> sizes = new ArrayList<>();
        for (Component child : getComponents()) {
            if (!child.isVisible()) continue;
            Dimension size = sizeForWidth(child, available);
            if (mode == Mode.COLUMN) {
                if (!row.isEmpty()) y += vgap;
                if (layout) child.setBounds(insets.left, insets.top + y, available, size.height);
                y += size.height;
                usedWidth = Math.max(usedWidth, size.width);
                row.add(child);
            } else {
                if (!row.isEmpty() && x + hgap + size.width > available) {
                    if (layout) placeRow(row, sizes, insets, available, y, x, rowHeight);
                    usedWidth = Math.max(usedWidth, x);
                    y += rowHeight + vgap;
                    row.clear();
                    sizes.clear();
                    x = 0;
                    rowHeight = 0;
                }
                if (!row.isEmpty()) x += hgap;
                row.add(child);
                sizes.add(size);
                x += size.width;
                rowHeight = Math.max(rowHeight, size.height);
            }
        }
        if (mode == Mode.ROW) {
            if (layout) placeRow(row, sizes, insets, available, y, x, rowHeight);
            usedWidth = Math.max(usedWidth, x);
            y += rowHeight + vgap;
        }
        return new Dimension(usedWidth + insets.left + insets.right + horizontalPadding,
            y + insets.top + insets.bottom);
    }

    private Dimension measureField(int available, Insets insets, boolean layout) {
        Component label = getComponent(0);
        Component editor = getComponent(1);
        Dimension labelSize = label.getPreferredSize();
        Dimension editorSize = editor.getPreferredSize();
        int preferred = editorWidth;
        // A field can shrink before its label moves above it.
        int minimumEditor = Math.min(preferred, Math.max(60, editor.getMinimumSize().width));
        boolean stacked = labelSize.width + hgap + minimumEditor > available;
        int width = Math.min(preferred, Math.max(1,
            available - (stacked ? 0 : labelSize.width + hgap)));
        int height = stacked ? labelSize.height + vgap + editorSize.height
            : Math.max(labelSize.height, editorSize.height);
        if (layout) {
            label.setBounds(insets.left, insets.top + (stacked ? 0 : (height - labelSize.height) / 2),
                Math.min(labelSize.width, available), labelSize.height);
            editor.setBounds(insets.left + (stacked ? 0 : labelSize.width + hgap),
                insets.top + (stacked ? labelSize.height + vgap : (height - editorSize.height) / 2),
                width, editorSize.height);
        }
        return new Dimension((stacked ? Math.max(Math.min(labelSize.width, available), width)
            : labelSize.width + hgap + width) + insets.left + insets.right,
            height + insets.top + insets.bottom);
    }

    private void placeRow(List<Component> row, List<Dimension> sizes, Insets insets,
                          int available, int y, int width, int height) {
        int offset = alignment == FlowLayout.RIGHT ? available - width
            : alignment == FlowLayout.CENTER ? (available - width) / 2 : 0;
        int x = insets.left + hgap + Math.max(0, offset);
        for (int i = 0; i < row.size(); i++) {
            Dimension size = sizes.get(i);
            row.get(i).setBounds(x, insets.top + y + (height - size.height) / 2,
                size.width, size.height);
            x += size.width + hgap;
        }
    }

    private static Dimension sizeForWidth(Component child, int width) {
        if (child instanceof ResponsivePanel) return ((ResponsivePanel) child).measure(width, false);
        Dimension preferred = child.getPreferredSize();
        if (child instanceof JLabel) {
            JLabel label = (JLabel) child;
            View html = (View) label.getClientProperty(BasicHTML.propertyKey);
            if (html != null) {
                Insets insets = label.getInsets();
                // The renderer's preferred width is its last allocated width;
                // its child keeps the intrinsic width when a window grows again.
                int intrinsicWidth = (int) Math.ceil(html.getView(0).getPreferredSpan(View.X_AXIS));
                int labelWidth = Math.min(width, intrinsicWidth + insets.left + insets.right);
                html.setSize(Math.max(1, labelWidth - insets.left - insets.right), 0);
                return new Dimension(labelWidth,
                    (int) Math.ceil(html.getPreferredSpan(View.Y_AXIS)) + insets.top + insets.bottom);
            }
        }
        return new Dimension(Math.min(width, preferred.width), preferred.height);
    }
}
