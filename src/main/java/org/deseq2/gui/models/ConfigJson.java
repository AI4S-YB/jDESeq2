package org.deseq2.gui.models;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.charset.CharacterCodingException;
import java.nio.charset.CodingErrorAction;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Strict reader for the wizard's own configuration files.
 *
 * <p>Accepts one JSON object: objects, arrays, strings, numbers, booleans and null. It rejects
 * trailing commas, duplicate keys, comments, trailing content, non-UTF-8 bytes and files larger
 * than {@link #MAX_BYTES}. Unknown keys are left to the caller.
 */
public final class ConfigJson {
    public static final int MAX_BYTES = 1 << 20;
    private static final int MAX_DEPTH = 32;

    private final String text;
    private int pos;

    private ConfigJson(String text) {
        this.text = text;
    }

    /** Read a UTF-8 JSON object; any problem raises an {@link IOException}. */
    public static Map<String, Object> readObject(Path file) throws IOException {
        long size = Files.size(file);
        if (size > MAX_BYTES) throw new IOException("Configuration is larger than " + MAX_BYTES + " bytes");
        String text;
        try {
            text = StandardCharsets.UTF_8.newDecoder()
                    .onMalformedInput(CodingErrorAction.REPORT)
                    .onUnmappableCharacter(CodingErrorAction.REPORT)
                    .decode(ByteBuffer.wrap(Files.readAllBytes(file))).toString();
        } catch (CharacterCodingException e) {
            throw new IOException("Configuration is not valid UTF-8 text");
        }
        if (text.startsWith("\ufeff")) text = text.substring(1);
        ConfigJson parser = new ConfigJson(text);
        Object value = parser.value(0);
        parser.whitespace();
        if (parser.pos != text.length()) throw parser.error("trailing content");
        if (!(value instanceof Map)) throw parser.error("top level must be an object");
        @SuppressWarnings("unchecked")
        Map<String, Object> object = (Map<String, Object>) value;
        return object;
    }

    private Object value(int depth) throws IOException {
        if (depth > MAX_DEPTH) throw error("nesting deeper than " + MAX_DEPTH);
        whitespace();
        if (pos >= text.length()) throw error("unexpected end of input");
        char c = text.charAt(pos);
        switch (c) {
            case '{': return object(depth);
            case '[': return array(depth);
            case '"': return string();
            case 't': return literal("true", Boolean.TRUE);
            case 'f': return literal("false", Boolean.FALSE);
            case 'n': return literal("null", null);
            default:
                if (c == '-' || (c >= '0' && c <= '9')) return number();
                throw error("unexpected character '" + c + "'");
        }
    }

    private Map<String, Object> object(int depth) throws IOException {
        Map<String, Object> members = new LinkedHashMap<>();
        pos++; // '{'
        whitespace();
        if (peek() == '}') {
            pos++;
            return members;
        }
        while (true) {
            whitespace();
            if (peek() != '"') throw error("expected a quoted key");
            String key = string();
            whitespace();
            if (peek() != ':') throw error("expected ':' after key \"" + key + "\"");
            pos++;
            if (members.containsKey(key)) throw error("duplicate key \"" + key + "\"");
            members.put(key, value(depth + 1));
            whitespace();
            char c = peek();
            if (c == ',') {
                pos++;
            } else if (c == '}') {
                pos++;
                return members;
            } else {
                throw error("expected ',' or '}'");
            }
        }
    }

    private List<Object> array(int depth) throws IOException {
        List<Object> items = new ArrayList<>();
        pos++; // '['
        whitespace();
        if (peek() == ']') {
            pos++;
            return items;
        }
        while (true) {
            items.add(value(depth + 1));
            whitespace();
            char c = peek();
            if (c == ',') {
                pos++;
            } else if (c == ']') {
                pos++;
                return items;
            } else {
                throw error("expected ',' or ']'");
            }
        }
    }

    private String string() throws IOException {
        pos++; // opening quote
        StringBuilder out = new StringBuilder();
        while (true) {
            if (pos >= text.length()) throw error("unterminated string");
            char c = text.charAt(pos++);
            if (c == '"') return out.toString();
            if (c < 0x20) throw error("control character inside a string");
            if (c != '\\') {
                out.append(c);
                continue;
            }
            if (pos >= text.length()) throw error("unterminated escape");
            char e = text.charAt(pos++);
            switch (e) {
                case '"': out.append('"'); break;
                case '\\': out.append('\\'); break;
                case '/': out.append('/'); break;
                case 'b': out.append('\b'); break;
                case 'f': out.append('\f'); break;
                case 'n': out.append('\n'); break;
                case 'r': out.append('\r'); break;
                case 't': out.append('\t'); break;
                case 'u':
                    if (pos + 4 > text.length()) throw error("short \\u escape");
                    int code = 0;
                    for (int i = 0; i < 4; i++) {
                        int digit = Character.digit(text.charAt(pos++), 16);
                        if (digit < 0) throw error("invalid \\u escape");
                        code = (code << 4) | digit;
                    }
                    out.append((char) code);
                    break;
                default: throw error("invalid escape '\\" + e + "'");
            }
        }
    }

    private Object literal(String word, Object result) throws IOException {
        if (!text.startsWith(word, pos)) throw error("invalid literal");
        pos += word.length();
        return result;
    }

    private Object number() throws IOException {
        int start = pos;
        if (peek() == '-') pos++;
        if (peek() == '0') {
            pos++;
        } else if (peek() >= '1' && peek() <= '9') {
            while (peek() >= '0' && peek() <= '9') pos++;
        } else {
            throw error("invalid number");
        }
        boolean integral = true;
        if (peek() == '.') {
            integral = false;
            pos++;
            if (peek() < '0' || peek() > '9') throw error("invalid number");
            while (peek() >= '0' && peek() <= '9') pos++;
        }
        if (peek() == 'e' || peek() == 'E') {
            integral = false;
            pos++;
            if (peek() == '+' || peek() == '-') pos++;
            if (peek() < '0' || peek() > '9') throw error("invalid number");
            while (peek() >= '0' && peek() <= '9') pos++;
        }
        String token = text.substring(start, pos);
        double value;
        if (integral) {
            try {
                return Long.parseLong(token);
            } catch (NumberFormatException ignored) {
                value = Double.parseDouble(token);
            }
        } else {
            value = Double.parseDouble(token);
        }
        if (!Double.isFinite(value)) throw error("number out of range");
        return value;
    }

    private void whitespace() {
        while (pos < text.length()) {
            char c = text.charAt(pos);
            if (c != ' ' && c != '\t' && c != '\n' && c != '\r') return;
            pos++;
        }
    }

    private char peek() throws IOException {
        if (pos >= text.length()) throw error("unexpected end of input");
        return text.charAt(pos);
    }

    private IOException error(String message) {
        return new IOException("Invalid configuration: " + message + " at character " + (pos + 1));
    }
}
