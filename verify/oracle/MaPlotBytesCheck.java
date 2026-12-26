import java.io.DataInputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;
import org.deseq2.analysis.RMaPdf;

/** Compare unmodified R device bytes with the production MA writer. */
public final class MaPlotBytesCheck {
    private static final List<String> CASES = List.of("mixed", "flat", "tiny", "narrow", "symbols", "wide",
                                                     "missing", "nonlatin");

    public static void main(String[] args) throws Exception {
        if (args.length != 2) throw new IllegalArgumentException("expected REFERENCE NEW_OUTPUT");
        Path reference = Path.of(args[0]);
        Path output = Files.createDirectory(Path.of(args[1]));
        try (var paths = Files.list(reference)) {
            var names = paths.map(p -> p.getFileName().toString()).collect(Collectors.toSet());
            for (String name : CASES) {
                if (!names.remove(name + ".bits") || !names.remove(name + ".pdf")) {
                    throw new IOException("Missing MA fixture: " + name);
                }
            }
            if (!names.isEmpty()) throw new IOException("Unexpected MA fixtures: " + names);
        }
        int mismatches = 0;
        for (String name : CASES) {
            Path generated = output.resolve(name + ".pdf");
            try (DataInputStream in = new DataInputStream(Files.newInputStream(reference.resolve(name + ".bits")))) {
                int bytes = in.readInt();
                int n = in.readInt();
                if (bytes < 1 || bytes > 4096 || n < 1 || n > 1000000) throw new IOException("Bad size: " + name);
                String title = new String(in.readNBytes(bytes), StandardCharsets.UTF_8);
                double[][] data = new double[3][n];
                for (double[] column : data) {
                    for (int i = 0; i < n; i++) column[i] = in.readDouble();
                }
                if (in.read() != -1) throw new IOException("Trailing data: " + name);
                RMaPdf.write(generated, title, data[0], data[1], data[2]);
            }
            byte[] r = Files.readAllBytes(reference.resolve(name + ".pdf"));
            byte[] j = Files.readAllBytes(generated);
            int at = Arrays.mismatch(r, j);
            System.out.printf("MA %s R=%d Java=%d first_difference=%d%n", name, r.length, j.length, at);
            if (r.length == 0 || at >= 0) mismatches++;
        }
        if (mismatches > 0) throw new AssertionError("MA mismatched files: " + mismatches);
        System.out.println("MA BYTE PASS cases=" + CASES.size());
    }
}
