import java.io.InputStream;
import java.net.URL;
import java.nio.file.Files;
import java.nio.file.Path;
import org.deseq2.math.GlibcLog;

/** Packaging regression probe; no source/classes directory may supply the table. */
public final class GlibcLogResourceProbe {
    public static void main(String[] args) throws Exception {
        Path fallback = Path.of("src/main/java/org/deseq2/math/glibc_log_data.bin");
        if (Files.exists(fallback)) {
            throw new AssertionError("Probe cwd exposes the source-tree fallback");
        }
        URL resource = GlibcLog.class.getResource("glibc_log_data.bin");
        if (resource == null || !"jar".equals(resource.getProtocol())) {
            throw new AssertionError("glibc table is not supplied by the JAR: " + resource);
        }
        try (InputStream input = resource.openStream()) {
            if (input.readAllBytes().length != 4240) {
                throw new AssertionError("Packaged glibc table has the wrong length");
            }
        }
        for (double x : new double[] {0.5, 1.0, 2.0, 10.0}) {
            double result = GlibcLog.log(x);
            double expected = StrictMath.log(x);
            if (!Double.isFinite(result) || Math.abs(result - expected) > Math.ulp(expected)) {
                throw new AssertionError("Packaged GlibcLog failed for " + x + ": " + result);
            }
        }
        System.out.println("JAR RESOURCE PASS: " + resource + "; cwd=" + Path.of("").toAbsolutePath());
    }
}
