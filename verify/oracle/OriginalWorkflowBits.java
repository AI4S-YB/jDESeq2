package org.deseq2;

import java.io.BufferedOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.List;

/** Test-only tap on the production write.table input, linked against the supplied JAR. */
public final class OriginalWorkflowBits extends DiffAnalysis {
    private final Path bits;

    private OriginalWorkflowBits(Path bits) {
        this.bits = bits;
    }

    @Override void writeTable(Path file, List<ResultRow> rows) throws IOException {
        Path path = bits.resolve(file.getFileName() + ".bits");
        try (DataOutputStream out = new DataOutputStream(new BufferedOutputStream(
                Files.newOutputStream(path, StandardOpenOption.CREATE_NEW)))) {
            out.writeBytes("DA01");
            out.writeInt(rows.size());
            for (ResultRow row : rows) {
                byte[] gene = row.gene.getBytes(StandardCharsets.UTF_8);
                out.writeInt(gene.length);
                out.write(gene);
            }
            // R writeBin(as.double(...)) per numeric column. Avoid writeDouble,
            // which would canonicalize and lose the NA_real_ payload.
            for (ResultRow r : rows) out.writeLong(Double.doubleToRawLongBits(r.baseMean));
            for (ResultRow r : rows) out.writeLong(Double.doubleToRawLongBits(r.log2FoldChange));
            for (ResultRow r : rows) out.writeLong(Double.doubleToRawLongBits(r.lfcSE));
            for (ResultRow r : rows) out.writeLong(Double.doubleToRawLongBits(r.pvalue));
            for (ResultRow r : rows) out.writeLong(Double.doubleToRawLongBits(r.padj));
        }
        super.writeTable(file, rows);
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 6) throw new IllegalArgumentException("counts sample.info comp.info comma refAtFirst bits-dir");
        new OriginalWorkflowBits(Path.of(args[5])).runAnalysis(args[0], args[1], args[2],
                Boolean.parseBoolean(args[3]) ? "," : "\t", Boolean.parseBoolean(args[4]));
    }
}
