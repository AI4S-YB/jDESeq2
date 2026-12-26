package org.deseq2.analysis;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.Map;

/** R's pdf() Type 1 metrics. The PDF references the Base 14 fonts; it does not embed them. */
final class RPlotFont {
    private final int[] widths = new int[256];
    private final short[][] kern = new short[256][256];
    private final int size;

    private RPlotFont(String file, int size) throws IOException {
        this.size = size;
        // The device uses its re-encoded glyph names, not the AFM character
        // codes (notably code 45 is minus rather than hyphen).
        Map<String, Integer> codes = new HashMap<>();
        try (BufferedReader reader = reader("ISOLatin1.enc")) {
            int code = 0;
            for (String line; (line = reader.readLine()) != null;) {
                if (line.startsWith("%") || line.startsWith("/ISOLatin1Encoding")) continue;
                for (String token : line.split("\\s+")) {
                    if (token.startsWith("/")) codes.putIfAbsent(token.substring(1), code++);
                }
            }
            if (code != 256) throw new IOException("Invalid MA plot encoding table");
        }
        try (BufferedReader reader = reader(file)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.startsWith("C ")) {
                    String[] parts = line.split("\\s+", 9);
                    Integer code = codes.get(parts[7]);
                    if (code != null) widths[code] = Integer.parseInt(parts[4]);
                } else if (line.startsWith("KPX ")) {
                    String[] parts = line.split("\\s+");
                    Integer a = codes.get(parts[1]), b = codes.get(parts[2]);
                    if (a != null && b != null) kern[a][b] = Short.parseShort(parts[3]);
                }
            }
        }
        widths[160] = widths[32];
        if (widths['0'] != 556 || widths['-'] != 584) throw new IOException("Invalid MA font: " + file);
    }

    static InputStream resource(String name) throws IOException {
        InputStream in = RPlotFont.class.getResourceAsStream("pdf/" + name);
        if (in == null) throw new IOException("Missing MA plot resource: " + name);
        return in;
    }

    private static BufferedReader reader(String name) throws IOException {
        return new BufferedReader(new InputStreamReader(resource(name), StandardCharsets.ISO_8859_1));
    }

    static final class Fonts {
        final RPlotFont regular = new RPlotFont("Helvetica.afm", 12);
        final RPlotFont bold = new RPlotFont("Helvetica-Bold.afm", 14);
        final byte[] profile;

        Fonts() throws IOException {
            try (InputStream in = resource("srgb.flate")) {
                profile = in.readAllBytes();
            }
        }
    }

    // devPS.c mbcsToSbcs replaces each unrepresentable UTF-8 byte by a dot.
    static String latin1(String text) {
        StringBuilder out = new StringBuilder(text.length());
        for (int i = 0; i < text.length();) {
            int code = text.codePointAt(i);
            if (code <= 255) out.append((char) code);
            else out.append(code <= 0x7ff ? ".." : code <= 0xffff ? "..." : "....");
            i += Character.charCount(code);
        }
        return out.toString();
    }

    double width(String text) {
        int units = 0;
        for (int i = 0; i < text.length(); i++) {
            char code = text.charAt(i);
            units += widths[code];
            if (i + 1 < text.length()) units += kern[code][text.charAt(i + 1)];
        }
        return (0.001 * units) * size;
    }

    /** Write a string, or a TJ array if the device uses pair kerning. */
    void show(StringBuilder out, String text) {
        int start = out.length();
        out.append('(');
        boolean kerning = false;
        for (int i = 0; i < text.length(); i++) {
            char ch = text.charAt(i);
            if (ch == '(' || ch == ')' || ch == '\\') out.append('\\');
            if (ch == '\n') out.append("\\n");
            else out.append(ch);
            if (i + 1 < text.length()) {
                int adjust = kern[ch][text.charAt(i + 1)];
                if (adjust != 0) {
                    kerning = true;
                    out.append(") ").append(-adjust).append(" (");
                }
            }
        }
        if (kerning) out.insert(start, '[');
        out.append(kerning ? ")] TJ\n" : ") Tj\n");
    }
}
