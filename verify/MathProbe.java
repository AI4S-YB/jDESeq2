import org.deseq2.math.RMath;
import org.deseq2.math.RSpecial;

/**
 * Verification probe: reads "func arg..." lines (hex float args), prints
 * Double.toHexString results. Run with -Ddeseq2.glibcexp=1 so the gated
 * glibc-semantic paths engage.
 */
public class MathProbe {
    public static void main(String[] args) throws Exception {
        java.io.BufferedReader br = new java.io.BufferedReader(
                new java.io.InputStreamReader(System.in, "UTF-8"));
        StringBuilder out = new StringBuilder(1 << 20);
        String line;
        while ((line = br.readLine()) != null) {
            line = line.trim();
            if (line.isEmpty()) {
                continue;
            }
            String[] t = line.split("[ \\t]+");
            double r;
            switch (t[0]) {
                case "log1p":
                    r = RMath.glog1p(Double.parseDouble(t[1]));
                    break;
                case "stirlerr":
                    r = RSpecial.stirlerr(Double.parseDouble(t[1]));
                    break;
                case "bd0":
                    r = RSpecial.bd0(Double.parseDouble(t[1]), Double.parseDouble(t[2]));
                    break;
                case "lgamma1p":
                    r = RSpecial.lgamma1p(Double.parseDouble(t[1]));
                    break;
                case "dnb":
                    r = RSpecial.dnbinomMu(Double.parseDouble(t[1]),
                            Double.parseDouble(t[2]), Double.parseDouble(t[3]));
                    break;
                case "log":
                    r = RMath.glog(Double.parseDouble(t[1]));
                    break;
                default:
                    continue;
            }
            out.append(Double.toHexString(r)).append('\n');
        }
        System.out.print(out);
    }
}
