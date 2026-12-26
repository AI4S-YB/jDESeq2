import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.deseq2.analysis.FitBetaCore;
import org.deseq2.analysis.FitDispCore;
import org.deseq2.analysis.NegativeBinomialGLM;
import org.deseq2.math.RMath;

/** Consume the complete little-endian R wrapper captures. No prefix mode or NaN folding. */
public final class StageBits {
    // Independent shape/setting schedule for synthetic.R, including its repeated setting.
    private static final int[] N = {12,12,12,12,12,12,12,12,24,6,3,4,3,2,1,10,7,40,5,16,100,8,20,30,9,15};
    private static final int[] P = {1,2,3,4,5,6,7,8,8,2,2,4,3,2,1,2,2,5,1,6,12,2,4,7,6,4};
    private static final int[] PRIOR = {0,1,0,1,0,1,1,0,1,1}, CR = {1,1,0,0,1,1,1,1,0,1};
    private static final double[] SQ = {1,.25,1,.25,1,.25,1,1,.05,.25};
    private static final Map<String,Long> totals = new LinkedHashMap<>();
    private static final List<String> eligible = new ArrayList<>();
    private final Path file;
    private final ByteBuffer buf;
    private int gene, record;
    private String group;

    private StageBits(String path) throws IOException {
        file = Path.of(path);
        buf = ByteBuffer.wrap(Files.readAllBytes(file)).order(ByteOrder.LITTLE_ENDIAN);
    }

    private void require(boolean ok, String why) {
        if (!ok) throw new IllegalArgumentException(file + " offset=" + buf.position() + " " + why);
    }

    private void header(int... expected) {
        for (int value : expected) require(buf.getInt() == value, "unexpected header or record count");
    }

    private double[] vector(int size) {
        double[] v = new double[size];
        for (int i = 0; i < size; i++) {
            v[i] = buf.getDouble();
            require(Double.isFinite(v[i]), "nonfinite input");
        }
        return v;
    }

    private int count(double v) {
        require(v >= 0 && v == (int)v, "non-integer count");
        return (int)v;
    }

    private void check(String field, double ref, double got) {
        long r = Double.doubleToRawLongBits(ref), j = Double.doubleToRawLongBits(got);
        if (r != j) throw new AssertionError(String.format(
            "MISMATCH %s record=%d gene=%d %s ref=%016x got=%016x", file, record, gene, field, r, j));
        totals.merge(group + "/" + field, 1L, Long::sum);
    }

    private void compare(String field, double[] got, int size) {
        require(got != null && got.length == size, "result shape " + field);
        for (double v : got) check(field, buf.getDouble(), v);
    }

    private double[][] columns(int n, int p) {
        double[][] cols = new double[p][];
        for (int j = 0; j < p; j++) cols[j] = vector(n);
        return cols;
    }

    private void beta(int rows, int n, int p) {
        group = "beta";
        header(rows,n,p,1,100);
        require(buf.remaining() == 8L*(n*(long)p + p + 2 + rows*(3L*n + 3L*p + 5)), "beta length");
        double[][] cols = columns(n,p);
        FitDispCore.Design design = new FitDispCore.Design(cols,n);
        Array2DRowRealMatrix x = new Array2DRowRealMatrix(n,p);
        for (int j = 0; j < p; j++) x.setColumn(j,cols[j]);
        double[] lambda = vector(p);
        double log2 = RMath.glog(2.0), tol = buf.getDouble(), minMu = buf.getDouble();
        for (double v : lambda) require(v == 1e-6/(log2*log2), "lambda");
        require(tol == 1e-8 && minMu == .5, "beta settings");
        for (gene = 0; gene < rows; gene++) {
            int[] y = new int[n];
            for (int k = 0; k < n; k++) y[k] = count(buf.getDouble());
            double[] nf = vector(n);
            for (double v : nf) require(v > 0, "normalization factor");
            double alpha = buf.getDouble();
            require(alpha > 0 && Double.isFinite(alpha), "dispersion");
            double[] init = vector(p);
            double[] ols = NegativeBinomialGLM.createOLSInitialBeta(y,nf,x);
            require(ols.length == p, "OLS shape");
            for (int j = 0; j < p; j++) check("OLS_start",init[j],ols[j]);
            FitBetaCore.Result b = FitBetaCore.fitBeta(y,nf,design,alpha,init,lambda,tol,100,minMu);
            compare("beta_mat",b.beta,p);
            compare("beta_var_mat",b.betaVar,p);
            compare("hat_diagonals",b.hatDiagonals,n);
            check("deviance",buf.getDouble(),b.deviance);
            check("iter",buf.getDouble(),b.iter);
            check("contrast_num",buf.getDouble(),b.contrastNum);
            check("contrast_denom",buf.getDouble(),b.contrastDenom);
            // Independently enumerate DESeq2's rowsForOptim from the bit-checked results.
            boolean fallback = b.iter >= 100;
            for (int j = 0; j < p; j++) fallback |= Double.isNaN(b.beta[j]) || b.betaVar[j] <= 0;
            if (fallback) eligible.add(file.getFileName() + "#" + (gene+1) + "\t" + n + "\t" + p);
        }
        require(!buf.hasRemaining(), "trailing bytes");
    }

    private final class Design {
        final int n, rows;
        final FitDispCore.Design x;
        final double[] mu, y, la, pm;

        Design(int n, int p, int rows) {
            this.n = n;
            this.rows = rows;
            header(n,p,rows);
            x = new FitDispCore.Design(columns(n,p),n);
            mu = vector(n*rows); y = vector(n*rows); la = vector(rows); pm = vector(rows);
            for (double v : mu) require(v > 0, "nonpositive mu");
        }

        int[] counts() {
            int[] v = new int[n];
            for (int k = 0; k < n; k++) v[k] = count(y[gene+k*rows]);
            return v;
        }

        double[] means() {
            double[] v = new double[n];
            for (int k = 0; k < n; k++) v[k] = mu[gene+k*rows];
            return v;
        }
    }

    private void dispersion(String mode, int rows, int n, int p, int prior, double variance) {
        boolean synthetic = mode.equals("synthetic"), grid = mode.equals("grid");
        require(synthetic || grid || mode.equals("disp"), "mode");
        Design[] designs = new Design[synthetic ? 26 : 1];
        header(designs.length);
        for (int i = 0; i < designs.length; i++) {
            designs[i] = synthetic ? new Design(N[i],P[i],160) : new Design(n,p,rows);
        }
        int nr = synthetic ? 260 : grid ? 0 : 1;
        header(nr);
        group = synthetic ? "synthetic_disp" : "real_disp";
        for (record = 0; record < nr; record++) {
            int id = synthetic ? record/10 : 0, s = record%10;
            int up = synthetic ? PRIOR[s] : prior, cr = synthetic ? CR[s] : 1;
            int maxit = synthetic && s < 4 ? 0 : 100;
            header(id,up,cr,maxit);
            double kappa = buf.getDouble(), tol = buf.getDouble(), minLog = buf.getDouble(), sq = buf.getDouble();
            require(kappa == 1 && tol == 1e-6 && minLog == RMath.glog(1e-8/10)
                    && sq > 0 && sq == (synthetic ? SQ[s] : variance), "dispersion settings");
            Design z = designs[id];
            double[] la = vector(z.rows), pm = vector(z.rows);
            if (synthetic && s == 9) require(Arrays.equals(la,pm), "jittered start");
            else require(Arrays.equals(la,z.la) && Arrays.equals(pm,z.pm), "design starts");
            for (gene = 0; gene < z.rows; gene++) {
                FitDispCore.FitResult v = FitDispCore.fitDisp(z.counts(),z.means(),z.x,la[gene],pm[gene],
                        sq,minLog,kappa,tol,maxit,up==1,cr==1);
                check("initial_lp",buf.getDouble(),v.initialLp);
                check("initial_dlp",buf.getDouble(),v.initialDlp);
                check("last_lp",buf.getDouble(),v.lastLp);
                check("last_dlp",buf.getDouble(),v.lastDlp);
                check("log_alpha",buf.getDouble(),v.logAlpha);
                check("last_change",buf.getDouble(),v.lastChange);
                buf.getDouble(); // last_d2lp has no counterpart in FitResult.
                check("iter",buf.getInt(),v.iter);
                check("iter_accept",buf.getInt(),v.iterAccept);
            }
        }
        int ngr = synthetic ? 104 : grid ? 1 : 0;
        header(ngr);
        group = synthetic ? "synthetic_grid" : "real_grid";
        for (record = 0; record < ngr; record++) {
            int id = synthetic ? record/4 : 0, up = synthetic ? record%2 : prior;
            header(id,up);
            double sq = buf.getDouble();
            require(sq > 0 && sq == (synthetic ? (record%4 < 2 ? 1 : .25) : variance), "grid settings");
            Design z = designs[id];
            for (gene = 0; gene < z.rows; gene++) {
                double la = FitDispCore.fitDispGrid(z.counts(),z.means(),z.x,z.pm[gene],sq,up==1,true);
                check("exp_log_alpha",buf.getDouble(),RMath.gexp(la));
            }
        }
        require(!buf.hasRemaining(), "trailing bytes");
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 2) throw new IllegalArgumentException("Expected mode and capture path");
        switch (args[0]) {
            case "synthetic": new StageBits(args[1]).dispersion("synthetic",0,0,0,0,0); break;
            case "beta-control": new StageBits(args[1]).beta(66,6,2); break;
            case "corpus":
                // The runner pins both the complete R invocation manifest and per-field totals.
                List<String> lines = Files.readAllLines(Path.of(args[1]));
                if (lines.size() != 373) throw new IllegalArgumentException("Incomplete invocation inventory");
                for (String line : lines.subList(1,lines.size())) {
                    String[] f = line.split("\t",-1);
                    StageBits reader = new StageBits(f[0]);
                    int rows = Integer.parseInt(f[3]), n = Integer.parseInt(f[4]), p = Integer.parseInt(f[5]);
                    if (f[2].equals("beta")) reader.beta(rows,n,p);
                    else reader.dispersion(f[2],rows,n,p,Integer.parseInt(f[6]),Double.parseDouble(f[11]));
                }
                if (eligible.size() != 297) throw new AssertionError("Unexpected fallback set");
                Files.write(Path.of("eligible.tsv"),eligible,StandardOpenOption.CREATE_NEW);
                break;
            default: throw new IllegalArgumentException("Unknown mode");
        }
        totals.forEach((name,count) -> System.out.printf("FIELD %s %d%n",name,count));
    }
}
