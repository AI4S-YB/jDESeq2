package org.deseq2.analysis;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Instant;
import java.time.ZoneOffset;
import java.time.format.DateTimeFormatter;
import java.util.Arrays;
import java.util.Locale;
import java.util.zip.DeflaterOutputStream;

/**
 * The single-page, 7-inch, sRGB pdf() device used by DiffAnalysis.r.
 * Implements the DESeq2 1.34.0 / geneplotter plotMA recipe and the corresponding
 * R 4.1.2 graphics engine symbols and devPS.c byte protocol (R Core Team and
 * R Foundation, GPL-2.0-or-later). Not a general R graphics device.
 */
public strictfp final class RMaPdf {
    private static final double LINE = 1.2 * 12;
    // mapPlotRegion converts mar (lines) to figure coordinates. Decimal
    // literals such as 59.04 lose two ulps here, changing extreme circles.
    private static final double LEFT = 4.1 * (LINE / 504) * 504;
    private static final double RIGHT = (1.0 - 2.1 * (LINE / 504)) * 504;
    private static final double BOTTOM = 5.1 * (LINE / 504) * 504;
    private static final double TOP = (1.0 - 4.1 * (LINE / 504)) * 504;
    private static final double RADIUS = 0.375 * (LINE * 0.5 * 0.45);
    private static final String CLIP = "Q q 59.04 73.44 414.72 371.52 re W n\n";
    private static final String SOLID = "[] 0 d\n1 J\n1 j\n10.00 M\n";
    private static final String BLACK = "0.000 0.000 0.000";
    private static final String GREY = "0.600 0.600 0.600";
    private static final String BLUE = "0.000 0.000 1.000";
    private static final DateTimeFormatter PDF_DATE = DateTimeFormatter.ofPattern("uuuuMMddHHmmss", Locale.ROOT)
            .withZone(ZoneOffset.UTC);

    private final RPlotFont.Fonts fonts;
    private final StringBuilder page = new StringBuilder();
    private String fill, stroke;

    private RMaPdf(RPlotFont.Fonts fonts) {
        this.fonts = fonts;
    }

    /** Input order is the assay order, before order(res$padj). */
    public static void write(Path file, String comparison, double[] means, double[] lfc, double[] padj)
            throws IOException {
        String epoch = System.getProperty("deseq2.pdf.epoch");
        Instant time = epoch == null ? Instant.now() : Instant.ofEpochSecond(Long.parseLong(epoch));
        write(file, comparison, means, lfc, padj, time);
    }

    static void write(Path file, String comparison, double[] means, double[] lfc, double[] padj, Instant time)
            throws IOException {
        if (time.getEpochSecond() < 0 || time.getEpochSecond() > 253402300799L) {
            throw new IllegalArgumentException("PDF epoch must be Unix seconds in 1970..9999");
        }
        RMaPdf device = new RMaPdf(new RPlotFont.Fonts());
        device.draw(comparison, means, lfc, padj);
        Files.write(file, device.pdf(time));
    }

    private void draw(String comparison, double[] means, double[] lfc, double[] padj) {
        if (means.length != lfc.length || means.length != padj.length) {
            throw new IllegalArgumentException("MA plot columns have different lengths");
        }
        double[] abs = new double[means.length];
        int n = 0;
        double min = Double.POSITIVE_INFINITY, max = 0;
        for (int i = 0; i < means.length; i++) {
            if (!(means[i] > 0) || !Double.isFinite(means[i])) continue;
            min = Math.min(min, means[i]);
            max = Math.max(max, means[i]);
            if (Double.isFinite(lfc[i])) abs[n++] = Math.abs(lfc[i]);
        }
        if (n == 0) throw new IllegalArgumentException("No finite data for MA plot");
        // In the original R script ylim is an argument to paste0, NOT plotMA.
        double limit = IndependentFiltering.quantileType7(Arrays.copyOf(abs, n), new double[]{0.99})[0] * 1.1;
        RPlotAxis x = new RPlotAxis(min, max, true, LEFT, RIGHT);
        RPlotAxis y = new RPlotAxis(-limit, limit, false, BOTTOM, TOP);
        page.append("1 J 1 j q\n").append(CLIP);
        for (int i = 0; i < means.length; i++) {
            if (!(means[i] > 0) || !Double.isFinite(means[i]) || Double.isNaN(lfc[i])) continue;
            double cx = x.device(means[i]);
            double cy = y.device(Math.max(-limit, Math.min(limit, lfc[i])));
            String colour = padj[i] < 0.1 ? BLUE : GREY;
            if (Math.abs(lfc[i]) > limit) triangle(cx, cy, lfc[i] > limit, colour);
            else circle(cx, cy, colour);
        }
        page.append("Q q\n/sRGB CS\n").append(BLACK).append(" SCN\n0.75 w\n").append(SOLID);
        fill = null;
        axis(x, true);
        axis(y, false);
        page.append("59.04 73.44 m\n473.76 73.44 l\n473.76 444.96 l\n59.04 444.96 l\nh S\nQ q\n");
        fill = null;
        // C_title starts at adj=0.5 in normalized plot coordinates, not
        // at the average of the two already rounded device coordinates.
        double centre = x.titlePosition(504 * (LEFT / 504 + 0.5 * (RIGHT / 504 - LEFT / 504)));
        double title = (TOP + 504) / 2 - 14 * 0.718 / 2;
        String main = RPlotFont.latin1(comparison) + "_MAplot";
        text(main + "-10", centre, title + LINE / 2, false, true);
        text(main + "10", centre, title - LINE / 2, false, true);
        text("mean of normalized counts", centre, BOTTOM - 3.8 * LINE, false, false);
        text("log fold change", LEFT - 3.2 * LINE, (BOTTOM + TOP) / 2, true, false);
        page.append(CLIP).append("/sRGB CS\n0.400 0.400 0.400 SCN\n3.00 w\n").append(SOLID);
        line(LEFT, y.device(0), RIGHT, y.device(0));
        page.append("Q\n");
    }

    private void setFill(String colour) {
        if (fill == null) page.append("/sRGB cs\n");
        if (!colour.equals(fill)) page.append(colour).append(" scn\n");
        fill = colour;
    }

    private void circle(double x, double y, String colour) {
        setFill(colour);
        // devPS.c PDF_Circle uses 0.55*r, not the usual Bezier kappa.
        double r = RADIUS, s = 0.55 * r;
        page.append("  "); pair(x - r, y); page.append(" m\n");
        curve(x - r, y + s, x - s, y + r, x, y + r);
        curve(x + s, y + r, x + r, y + s, x + r, y);
        curve(x + r, y - s, x + s, y - r, x, y - r);
        curve(x - s, y - r, x - r, y - s, x - r, y);
        page.append("f\n");
    }

    private void curve(double x1, double y1, double x2, double y2, double x3, double y3) {
        page.append("  "); pair(x1, y1); page.append(' '); pair(x2, y2);
        page.append(' '); pair(x3, y3); page.append(" c\n");
    }

    private void triangle(double x, double y, boolean up, String colour) {
        if (stroke == null) page.append("/sRGB CS\n");
        if (!colour.equals(stroke)) page.append(colour).append(" SCN\n");
        if (stroke == null) page.append("0.75 w\n").append(SOLID);
        stroke = colour;
        double halfWidth = RADIUS * 1.34677368708859836060;
        double height = (up ? RADIUS : -RADIUS) * 1.55512030155621416073;
        pair(x, y + height); page.append(" m\n");
        pair(x + halfWidth, y - height / 2); page.append(" l\n");
        pair(x - halfWidth, y - height / 2); page.append(" l\nh S\n");
    }

    private void axis(RPlotAxis axis, boolean horizontal) {
        double[] ticks = axis.ticks;
        double start = axis.device(Math.max(axis.low, ticks[0]));
        double end = axis.device(Math.min(axis.high, ticks[ticks.length - 1]));
        if (horizontal) line(start, BOTTOM, end, BOTTOM);
        else line(LEFT, start, LEFT, end);
        for (double value : ticks) {
            if (value < axis.low || value > axis.high) continue;
            double pos = axis.device(value);
            if (horizontal) line(pos, BOTTOM, pos, BOTTOM - LINE / 2);
            else line(LEFT, pos, LEFT - LINE / 2, pos);
        }
        String[] labels = RWriteTable.formatVector(ticks, 7, 0);
        double last = -504, gap = fonts.regular.width("m");
        for (int i = 0; i < ticks.length; i++) {
            if (ticks[i] <= axis.low || ticks[i] >= axis.high) continue;
            String label = labels[i].trim();
            double pos = axis.device(ticks[i]);
            double half = fonts.regular.width(label) / 2;
            if (pos - half - last < gap) continue;
            if (horizontal) text(label, pos, BOTTOM - 1.8 * LINE, false, false);
            else text(label, LEFT - 1.2 * LINE, pos, true, false);
            last = pos + half;
        }
    }

    private void text(String value, double x, double y, boolean vertical, boolean bold) {
        RPlotFont font = bold ? fonts.bold : fonts.regular;
        double half = font.width(value) / 2;
        page.append("BT\n");
        setFill(BLACK);
        if (bold) page.append("/F3 1 Tf 14.00 0.00 0.00 14.00 ");
        else if (vertical) page.append("/F2 1 Tf 0.00 12.00 -12.00 0.00 ");
        else page.append("/F2 1 Tf 12.00 0.00 0.00 12.00 ");
        pair(vertical ? x : x - half, vertical ? y - half : y);
        page.append(" Tm ");
        font.show(page, value);
        page.append("ET\n");
    }

    private void line(double x1, double y1, double x2, double y2) {
        pair(x1, y1); page.append(" m "); pair(x2, y2); page.append(" l S\n");
    }

    private void pair(double x, double y) {
        decimal(x);
        page.append(' ');
        decimal(y);
    }

    // fprintf("%.2f") rounds the original binary64 value to nearest even.
    // Only a product landing on the half-cent boundary needs exact arithmetic.
    private void decimal(double value) {
        if (value < 0) page.append('-');
        double scaled = Math.abs(value) * 100;
        long cents = (long) scaled;
        if (scaled - cents == 0.5) {
            cents = new BigDecimal(Math.abs(value)).movePointRight(2).setScale(0, RoundingMode.HALF_EVEN).longValueExact();
        } else if (scaled - cents > 0.5) {
            cents++;
        }
        page.append(cents / 100).append('.');
        if (cents % 100 < 10) page.append('0');
        page.append(cents % 100);
    }

    private final ByteArrayOutputStream document = new ByteArrayOutputStream();
    private final int[] offsets = new int[12];

    private void append(String s) {
        document.writeBytes(s.getBytes(StandardCharsets.ISO_8859_1));
    }

    private void object(int number, String content) {
        offsets[number] = document.size();
        append(number + " 0 obj\n" + content);
    }

    private byte[] pdf(Instant time) throws IOException {
        ByteArrayOutputStream content = new ByteArrayOutputStream();
        try (DeflaterOutputStream deflate = new DeflaterOutputStream(content)) {
            deflate.write(page.toString().getBytes(StandardCharsets.ISO_8859_1));
        }
        // Preserve devPS.c's object order, binary marker, Info fields and xref.
        // Producer/Creator are the required wire values of the reference profile.
        String date = PDF_DATE.format(time);
        append("%PDF-1.4\n%\u0081\u00e2\u0081\u00e3\u0081\u00cf\u0081\u00d3\\r\n");
        object(1, "<<\n/CreationDate (D:" + date + ")\n/ModDate (D:" + date + ")\n"
                + "/Title (R Graphics Output)\n/Producer (R 4.1.2)\n/Creator (R)\n>>\nendobj\n");
        object(2, "<< /Type /Catalog /Pages 3 0 R >>\nendobj\n");
        object(7, "<< /Type /Page /Parent 3 0 R /Contents 8 0 R /Resources 4 0 R >>\nendobj\n");
        object(8, "<<\n/Length " + content.size() + " /Filter /FlateDecode\n>>\nstream\n");
        content.writeTo(document);
        append("endstream\nendobj\n");
        object(3, "<< /Type /Pages /Kids [ 7 0 R ] /Count 1 /MediaBox [0 0 504 504] >>\nendobj\n");
        object(4, "<<\n/ProcSet [/PDF /Text]\n/Font <</F2 10 0 R /F3 11 0 R >>\n"
                + "/ExtGState << >>\n/ColorSpace << /sRGB 5 0 R >>\n>>\nendobj\n");
        object(5, "[/ICCBased 6 0 R]\nendobj\n");
        object(6, "");
        document.writeBytes(fonts.profile);
        append("endobj\n");
        object(9, "<<\n/Type /Encoding /BaseEncoding /WinAnsiEncoding\n/Differences [ 45/minus 96/quoteleft\n"
                + "144/dotlessi /grave /acute /circumflex /tilde /macron /breve /dotaccent\n"
                + "/dieresis /.notdef /ring /cedilla /.notdef /hungarumlaut /ogonek /caron /space]\n>>\nendobj\n");
        object(10, "<< /Type /Font /Subtype /Type1 /Name /F2 /BaseFont /Helvetica\n/Encoding 9 0 R >>\nendobj\n");
        object(11, "<< /Type /Font /Subtype /Type1 /Name /F3 /BaseFont /Helvetica-Bold\n/Encoding 9 0 R >>\nendobj\n");
        int xref = document.size();
        append("xref\n0 12\n0000000000 65535 f \n");
        for (int i = 1; i < offsets.length; i++) append(String.format(Locale.ROOT, "%010d 00000 n \n", offsets[i]));
        append("trailer\n<< /Size 12 /Info 1 0 R /Root 2 0 R >>\nstartxref\n" + xref + "\n%%EOF\n");
        return document.toByteArray();
    }
}
