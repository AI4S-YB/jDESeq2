package org.deseq2;

import java.io.BufferedOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.List;

/** Test-only observer of the production shrink arrays, compiled against the candidate JAR. */
public final class ExtendedShrinkBits extends DESeqAnalysis {
    private final Path csvDir;
    private final Path bitsDir;

    private ExtendedShrinkBits(Path csvDir, Path bitsDir) {
        this.csvDir = csvDir.toAbsolutePath().normalize();
        this.bitsDir = bitsDir;
    }

    private static void writeLabel(DataOutputStream out, String label) throws IOException {
        byte[] bytes = label.getBytes(StandardCharsets.UTF_8);
        out.writeInt(bytes.length);
        out.write(bytes);
    }

    @Override void observeShrink(String prefix, String method, List<String> genes,
                                 double[] lfc, double[] se) throws IOException {
        Path base = Path.of(prefix).toAbsolutePath().normalize();
        if (!csvDir.equals(base.getParent()) || !method.equals(System.getProperty("deseq2.shrink"))
                || Files.exists(Path.of(prefix + "_shrink.csv"))) {
            throw new IOException("Unexpected or late shrink observation: " + method + " " + prefix);
        }
        if (genes.isEmpty() || lfc.length != genes.size() || se.length != genes.size()) {
            throw new IOException("Inconsistent shrink rows: " + prefix);
        }
        String comparison = base.getFileName().toString();
        Path file = bitsDir.resolve(comparison + ".bits");
        try (DataOutputStream out = new DataOutputStream(new BufferedOutputStream(
                Files.newOutputStream(file, StandardOpenOption.CREATE_NEW)))) {
            out.writeBytes("ES01");
            out.writeInt(genes.size());
            writeLabel(out, method);
            writeLabel(out, comparison);
            for (String gene : genes) writeLabel(out, gene);
            // Same row-major LFC/SE order as the R oracle. writeDouble would erase NA payloads.
            for (int i = 0; i < genes.size(); i++) {
                out.writeLong(Double.doubleToRawLongBits(lfc[i]));
                out.writeLong(Double.doubleToRawLongBits(se[i]));
            }
        }
    }

    public static void main(String[] args) throws IOException {
        if (args.length != 3) throw new IllegalArgumentException("counts.csv csv-dir bits-dir");
        new ExtendedShrinkBits(Path.of(args[1]), Path.of(args[2])).run(new String[]{args[0], args[1]});
    }
}
