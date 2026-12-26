package org.deseq2.exceptions;

/**
 * Custom exception for DESeq2 analysis errors.
 * Provides context about which stage of analysis failed and for which gene.
 */
public class DESeq2Exception extends RuntimeException {
    private final String geneId;
    private final String stage;

    public DESeq2Exception(String message) {
        super(message);
        this.geneId = null;
        this.stage = null;
    }

    public DESeq2Exception(String message, String geneId, String stage) {
        super(formatMessage(message, geneId, stage));
        this.geneId = geneId;
        this.stage = stage;
    }

    public DESeq2Exception(String message, Throwable cause) {
        super(message, cause);
        this.geneId = null;
        this.stage = null;
    }

    public DESeq2Exception(String message, String geneId, String stage, Throwable cause) {
        super(formatMessage(message, geneId, stage), cause);
        this.geneId = geneId;
        this.stage = stage;
    }

    private static String formatMessage(String message, String geneId, String stage) {
        if (geneId != null && stage != null) {
            return String.format("[%s] Gene %s: %s", stage, geneId, message);
        } else if (stage != null) {
            return String.format("[%s] %s", stage, message);
        } else {
            return message;
        }
    }

    public String getGeneId() {
        return geneId;
    }

    public String getStage() {
        return stage;
    }
}
