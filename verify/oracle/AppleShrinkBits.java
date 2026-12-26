package org.deseq2;

import java.io.BufferedOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.List;

/** ES01 observer for the three-argument DESeqAnalysis sample-info entry point. */
public final class AppleShrinkBits extends DESeqAnalysis {
    private final Path csvDir;
    private final Path bitsDir;

    private AppleShrinkBits(Path csvDir, Path bitsDir) {
        this.csvDir = csvDir.toAbsolutePath().normalize();
        this.bitsDir = bitsDir;
    }

    private static void label(DataOutputStream out, String text) throws IOException {
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8);
        out.writeInt(bytes.length);
        out.write(bytes);
    }

    @Override void observeShrink(String prefix, String method, List<String> genes,
                                 double[] lfc, double[] se) throws IOException {
        Path base = Path.of(prefix).toAbsolutePath().normalize();
        String comparison = base.getFileName().toString();
        if (!csvDir.equals(base.getParent()) || !"KID_vs_BLO".equals(comparison)
                || !method.equals(System.getProperty("deseq2.shrink"))
                || Files.exists(Path.of(prefix + "_shrink.csv")) || genes.isEmpty()
                || lfc.length != genes.size() || se.length != genes.size()) {
            throw new IOException("Unexpected shrink observation: " + method + " " + prefix);
        }
        Path file = bitsDir.resolve(comparison + ".bits");
        try (DataOutputStream out = new DataOutputStream(new BufferedOutputStream(
                Files.newOutputStream(file, StandardOpenOption.CREATE_NEW)))) {
            out.writeBytes("ES01");
            out.writeInt(genes.size());
            label(out, method);
            label(out, comparison);
            for (String gene : genes) label(out, gene);
            for (int i = 0; i < genes.size(); i++) {
                out.writeLong(Double.doubleToRawLongBits(lfc[i]));
                out.writeLong(Double.doubleToRawLongBits(se[i]));
            }
        }
    }

    public static void main(String[] args) throws IOException {
        if (args.length != 4) throw new IllegalArgumentException("counts.csv csv-dir sample_info.csv bits-dir");
        new AppleShrinkBits(Path.of(args[1]), Path.of(args[3])).run(new String[]{args[0], args[1], args[2]});
    }
}
