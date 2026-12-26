import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.lang.reflect.Method;
import java.util.Arrays;
import java.util.regex.Pattern;
import org.deseq2.analysis.FitBetaCore;
import org.deseq2.analysis.FitDispCore;
import org.deseq2.analysis.LRTTest;
import org.deseq2.math.Lbfgsb;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.analysis.NegativeBinomialGLM;
import org.deseq2.analysis.NegativeBinomialGLM.GLMResult;
import org.deseq2.math.ArmaLapack;
import org.deseq2.math.RMath;

/** Raw-bit tests against freshly exported, installed DESeq2 optim results.
 * No expected value comes from a Java baseline, text marker or tolerance.
 */
public final class OptimBits {
    private static List<String> fallback;
    private static final Map<String, int[]> totals = new LinkedHashMap<>();
    private static int failures;
    private static int cases;
    private static int postCases;
    private static int fullCases;
    private static int ordinaryCases;
    private static final double LN2 = RMath.glog(2.0);
    private static final double LOG2E = 1.0 / LN2;

    private static final Method POST = method("applyOptimResult", int[].class,
            RealMatrix.class, double[].class, double.class, double[].class,
            double[].class, GLMResult.class);
    private static final Method REFIT = method("refineNonConvergedWithOptim", int[].class,
            RealMatrix.class, double[].class, double.class, double[].class,
            double[].class, double[].class, GLMResult.class);
    private static final Method WEIGHTS = method("optimWeights", double[].class, double.class);
    private static final Method XTWX = method("computeXtWX", RealMatrix.class, double[].class);

    private static Method method(String name, Class<?>... types) {
        try {
            Method m = NegativeBinomialGLM.class.getDeclaredMethod(name, types);
            m.setAccessible(true);
            return m;
        } catch (ReflectiveOperationException e) {
            throw new ExceptionInInitializerError(e);
        }
    }

    private static double[] doubles(Map<String,String[]> data, String key) {
        String[] s = data.get(key);
        if (s == null) throw new IllegalArgumentException("Missing oracle record " + key);
        double[] v = new double[s.length];
        for (int i = 0; i < s.length; i++) {
            v[i] = Double.longBitsToDouble(Long.parseUnsignedLong(s[i],16));
        }
        return v;
    }

    private static int integer(Map<String,String[]> data, String key) {
        return Integer.parseInt(data.get(key)[0]);
    }

    private static double[][] matrix(double[] columnMajor, int n, int p) {
        if (columnMajor.length != n*p) throw new IllegalArgumentException("Matrix length");
        double[][] out = new double[n][p];
        for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) {
            out[i][j] = columnMajor[j*n+i];
        }
        return out;
    }

    private static double[] flatten(double[][] a) {
        double[] v = new double[a.length*a[0].length];
        int at = 0;
        for (int j = 0; j < a[0].length; j++) for (int i = 0; i < a.length; i++) {
            v[at++] = a[i][j];
        }
        return v;
    }

    private static void check(String group, String label, double[] want, double[] got) {
        int[] t = totals.computeIfAbsent(group,k -> new int[2]);
        if (got == null || got.length != want.length) {
            t[0]++; t[1]++; failures++;
            System.err.println("MISMATCH " + group + " " + label + " missing/wrong shape");
            return;
        }
        for (int i = 0; i < want.length; i++) {
            t[0]++;
            if (Double.doubleToRawLongBits(want[i]) != Double.doubleToRawLongBits(got[i])) {
                t[1]++; failures++;
                if (failures <= 32) {
                    System.err.printf("MISMATCH %s %s[%d] R=%016x Java=%016x (%a / %a)%n",
                            group,label,i,Double.doubleToRawLongBits(want[i]),
                            Double.doubleToRawLongBits(got[i]),want[i],got[i]);
                }
            }
        }
    }

    private static void condition(String group, String label, boolean ok) {
        check(group,label,new double[]{1},new double[]{ok ? 1 : 0});
    }

    private static GLMResult prior(int n, int p, Map<String,String[]> d) {
        GLMResult r = new GLMResult(p,n);
        r.beta = doubles(d,"IRLS_BETA");
        r.hatDiagonals = doubles(d,"IRLS_HAT");
        r.iterations = integer(d,"IRLS_ITER");
        r.converged = integer(d,"IRLS_CONV") == 1;
        return r;
    }

    private static void output(String group, String label, Map<String,String[]> d,
                               GLMResult r, boolean optim) {
        double[] b = doubles(d,"BETA_LOG2");
        double[] se = doubles(d,"SE_LOG2");
        if (optim) {
            check(group+"/betaLog2",label,b,r.betaLog2);
            check(group+"/betaSELog2",label,se,r.betaSELog2);
            double[] betaNat = b.clone();
            for (int i = 0; i < b.length; i++) betaNat[i] *= LN2;
            check(group+"/betaNat",label,betaNat,r.beta);
            double[] fromNat = r.betaSE.clone();
            for (int i = 0; i < fromNat.length; i++) fromNat[i] *= LOG2E;
            check(group+"/seNatCompatibility",label,se,fromNat);
            check(group+"/sigma",label,doubles(d,"SIGMA"),flatten(r.betaCovariance));
            check(group+"/deviance",label,doubles(d,"DEVIANCE"),new double[]{r.deviance});
        } else {
            condition(group+"/nullNativeLog2",label,r.betaLog2 == null && r.betaSELog2 == null);
            double[] fromNat = r.beta.clone();
            double[] seNat = r.betaSE.clone();
            for (int i = 0; i < fromNat.length; i++) {
                fromNat[i] *= LOG2E; seNat[i] *= LOG2E;
            }
            check(group+"/betaIRLS",label,b,fromNat);
            check(group+"/seIRLS",label,se,seNat);
        }
        check(group+"/muRaw",label,doubles(d,"MU_RAW"),r.muRaw);
        check(group+"/mu",label,doubles(d,"MU"),r.mu);
        check(group+"/hats",label,doubles(d,"IRLS_HAT"),r.hatDiagonals);
        condition(group+"/iterations",label,r.iterations == integer(d,"IRLS_ITER"));
    }

    private static void run(Map<String,String[]> d) throws Exception {
        shape(d);
        int before = failures;
        String[] meta = d.get("CASE");
        String label = meta[0];
        int n = Integer.parseInt(meta[1]), p = Integer.parseInt(meta[2]);
        boolean full = "1".equals(meta[3]), optim = "1".equals(meta[4]);
        int[] k = new int[n];
        for (int i = 0; i < n; i++) k[i] = Integer.parseInt(d.get("COUNTS")[i]);
        RealMatrix x = new Array2DRowRealMatrix(matrix(doubles(d,"X"),n,p),false);
        double[] nf = doubles(d,"NF"), lambda = doubles(d,"LAMBDA");
        double alpha = doubles(d,"ALPHA")[0];
        double[] lambdaNat = new double[p];
        for (int j = 0; j < p; j++) lambdaNat[j] = lambda[j]/(LN2*LN2);
        check("boundary/lambdaNat",label,doubles(d,"LAMBDA_NAT"),lambdaNat);
        check("boundary/OLS",label,doubles(d,"INIT"),
                NegativeBinomialGLM.createOLSInitialBeta(k,nf,x));
        checkIrls(k,x,nf,alpha,lambdaNat,label,d);
        if (optim) {
            postCases++;
            double[] w = (double[]) WEIGHTS.invoke(null,doubles(d,"MU"),alpha);
            check("post/weights",label,doubles(d,"W"),w);
            double[][] xtwx = ((RealMatrix) XTWX.invoke(null,x,w)).getData();
            check("post/xtwx",label,doubles(d,"XTWX"),flatten(xtwx));
            for (int j = 0; j < p; j++) xtwx[j][j] += lambdaNat[j];
            check("post/inverse",label,doubles(d,"INV"),flatten(ArmaLapack.dgesvInverse(xtwx)));
            GLMResult post = prior(n,p,d);
            double[] hats = post.hatDiagonals;
            boolean conv = post.converged;
            POST.invoke(null,k,x,nf,alpha,doubles(d,"BETA_LOG2"),lambdaNat,post);
            output("post",label,d,post,true);
            condition("post/preserveState",label,post.converged == conv && hats == post.hatDiagonals);

            GLMResult refit = prior(n,p,d);
            hats = refit.hatDiagonals;
            realRefit(k,x,nf,alpha,lambda,lambdaNat,refit,label,d);
            output("endpoint",label,d,refit,true);
            condition("endpoint/conv",label,refit.converged == (integer(d,"CONV") == 1));
            condition("endpoint/hatsIdentity",label,hats == refit.hatDiagonals);
        } else {
            ordinaryCases++;
        }
        if (full) {
            fullCases++;
            GLMResult fit = NegativeBinomialGLM.fitGLM(k,x,nf,alpha,doubles(d,"INIT"),lambda);
            output("full",label,d,fit,optim);
            Method ll=LRTTest.class.getDeclaredMethod("logLikelihood",int[].class,GLMResult.class,double.class);
            ll.setAccessible(true);
            check("full/minus2logLike",label,doubles(d,"DEVIANCE"),new double[]{-2.0*(double)ll.invoke(null,k,fit,alpha)});
            condition("full/conv",label,fit.converged == (integer(d,"CONV") == 1));
        }
        cases++;
        System.out.printf("CASE %s post=%s full=%s mismatches=%d%n",label,optim,full,failures-before);
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 2 || !(args[0].equals("edge") || args[0].equals("fallback"))) {
            throw new IllegalArgumentException("Expected edge|fallback and oracle file");
        }
        if (args[0].equals("fallback")) {
            fallback = Files.readAllLines(Path.of("eligible.tsv"),StandardCharsets.UTF_8);
            verify(fallback.size() == 297, "fallback inventory");
        }
        List<String> lines = Files.readAllLines(Path.of(args[1]),StandardCharsets.UTF_8);
        Map<String,String[]> data = null;
        verify(!lines.isEmpty() && lines.get(0).equals(
                "# OPTIM_ENDPOINT_V1; raw IEEE754 hex; matrices column-major"),"header");
        for (String line : lines.subList(1, lines.size())) {
            verify(!line.startsWith("#")&&!line.trim().isEmpty(),"unexpected blank/comment");
            String[] tokens = line.trim().split(" +");
            String key = tokens[0];
            if (key.equals("CASE")) {
                if (data != null) throw new IllegalArgumentException("Unclosed case");
                data = new LinkedHashMap<>();
            }
            if (data == null) throw new IllegalArgumentException("Record outside case");
            if (data.put(key,Arrays.copyOfRange(tokens,1,tokens.length)) != null) {
                throw new IllegalArgumentException("Duplicate record " + key);
            }
            if (key.equals("END")) { run(data); data = null; }
        }
        if (data != null) throw new IllegalArgumentException("Truncated oracle");
        boolean complete = fallback == null
                ? cases == 26 && postCases == 25 && fullCases == 17 && ordinaryCases == 1 && fg == 552 && evals == 2814
                : cases == 297 && postCases == 297 && fullCases == 297 && ordinaryCases == 0 && fg == 7091 && evals == 35683;
        condition("coverage","cases",complete);
        System.out.printf("INTERMEDIATE production_FG=%d replay_evaluations=%d FD_probes=%d%n",fg,evals,evals-fg);
        for (Map.Entry<String,int[]> e : totals.entrySet()) {
            System.out.printf("CHECK %-30s values=%d mismatches=%d%n",e.getKey(),e.getValue()[0],e.getValue()[1]);
        }
        System.out.printf("OPTIM_CHECK cases=%d post=%d full=%d ordinary=%d mismatches=%d%n",
                cases,postCases,fullCases,ordinaryCases,failures);
        if (failures != 0) throw new AssertionError("Optim oracle mismatches: " + failures);
    }

    // Require each fixed edge case exactly once and in driver order.
    private static final String[] LABELS = {
        "sparse_peaks/J15_vs_J21/SP0000","sparse_peaks/J15_vs_J21/SP0007","sparse_peaks/J15_vs_J21/SP0021",
        "sparse_peaks/T15_vs_T21/SP0003","sparse_peaks/T15_vs_T21/SP0007","sparse_peaks/J15_vs_T15/SP0005",
        "sparse_peaks/J15_vs_T15/SP0007","sparse_peaks/J15_vs_T15/SP0021","sparse_peaks/J21_vs_T21/SP0003",
        "sparse_peaks/J21_vs_T21/SP0021","litchi_real/J15_vs_J21/LITCHI017857","litchi_real/J15_vs_J21/LITCHI010347",
        "litchi_real/T15_vs_T21/LITCHI006514","litchi_real/T15_vs_T21/LITCHI014856","litchi_real/J15_vs_T15/LITCHI017857",
        "litchi_real/J21_vs_T21/LITCHI025017","litchi_real/J21_vs_T21/LITCHI024989",
        "dense_p1","dense_p3","dense_p5","dense_p8","start_at_upper","start_at_lower","start_nan","endpoint_lower_bound","endpoint_upper_bound"};
    private static final Pattern HEX = Pattern.compile("[0-9a-f]{16}");

    private static void verify(boolean ok, String reason) {
        if (!ok) throw new IllegalArgumentException(reason);
    }

    private static void shape(Map<String,String[]> d) {
        String[] meta = d.get("CASE");
        boolean full = fallback != null || cases < 17, optim = fallback != null || cases > 0;
        int n, p;
        verify(meta.length == 5,"case header");
        if (fallback == null) {
            verify(cases < LABELS.length && LABELS[cases].equals(meta[0]), "label or coverage");
            boolean dense = cases >= 17 && cases < 21;
            p = dense ? new int[]{1,3,5,8}[cases-17] : 2;
            n = dense ? p + 5 : 6;
        } else {
            String[] row = fallback.get(cases).split("\t");
            verify(row[0].equals(meta[0]), "wrong fallback row");
            n = Integer.parseInt(row[1]);
            p = Integer.parseInt(row[2]);
        }
        verify(meta[1].equals(""+n) && meta[2].equals(""+p) && meta[3].equals(full ? "1" : "0")
                && meta[4].equals(optim ? "1" : "0"), "case shape/flags");
        String expected = "CASE COUNTS X NF ALPHA LAMBDA LAMBDA_NAT INIT IRLS_BETA IRLS_HAT "
                + "IRLS_ITER IRLS_CONV BETA_LOG2 SE_LOG2 MU_RAW MU DEVIANCE CONV"
                + (optim ? " NEVAL EVAL_P_F START VALUE OPTIM_CONV OPTIM_COUNTS W XTWX INV SIGMA" : "") + " END";
        verify(expected.equals(String.join(" ",d.keySet())), "key schema");
        verify(d.get("END").length == 1 && d.get("END")[0].equals(meta[0]), "END label");
        int ne = optim ? integer(d,"NEVAL") : 0;
        if (optim) verify(ne > 0 && ne <= 10000 && ne % (2*p+1) == 0, "eval count");
        for (Map.Entry<String,String[]> e : d.entrySet()) {
            String key = e.getKey();
            int size = 1;
            boolean hex = true;
            switch (key) {
                case "CASE": case "END": continue;
                case "COUNTS": size = n; hex = false; break;
                case "X": size = n*p; break;
                case "IRLS_HAT": case "NF": case "MU_RAW": case "MU": case "W": size = n; break;
                case "LAMBDA": case "LAMBDA_NAT": case "INIT": case "IRLS_BETA":
                case "BETA_LOG2": case "SE_LOG2": case "START": size = p; break;
                case "XTWX": case "INV": case "SIGMA": size = p*p; break;
                case "OPTIM_COUNTS": size = 2; hex = false; break;
                case "IRLS_ITER": case "NEVAL": case "OPTIM_CONV": hex = false; break;
                case "IRLS_CONV": case "CONV":
                    verify(integer(d,key) == 0 || integer(d,key) == 1, "boolean " + key);
                    hex = false; break;
                case "EVAL_P_F": size = (p+1)*ne; break;
                default: break; // scalar binary64; keys already checked above
            }
            verify(e.getValue().length == size, "shape " + key);
            for (String value : e.getValue()) {
                verify(hex ? HEX.matcher(value).matches() : Integer.parseInt(value) >= 0, "value " + key);
            }
        }
    }
    // javac puts the captured locals first: (alpha, numSamples, numCoef, x, nf,
    // counts, wts, sdLog2) then the point itself. wts is the observation-weights
    // capture; the unweighted refit replayed here runs with wts == null.
    private static final Method OBJECTIVE=method("lambda$refineNonConvergedWithOptim$0",double.class,int.class,int.class,
            RealMatrix.class,double[].class,int[].class,double[].class,double[].class,double[].class);
    private static int fg=0,evals=0;
    private static void realRefit(int[] k,RealMatrix x,double[] nf,double a,double[] lambda,double[] lambdaNat,
                                  GLMResult refit,String label,Map<String,String[]> d)throws Exception {
        // Observe the JAR's unmodified real REFIT path via its existing lossless hex trace.
        ByteArrayOutputStream sink=new ByteArrayOutputStream();PrintStream orig=System.err;
        String prev=System.getProperty("lbfgsb.evaltrace");
        try(PrintStream capture=new PrintStream(sink,true,"UTF-8")){
            System.setErr(capture);System.setProperty("lbfgsb.evaltrace","true");
            REFIT.invoke(null,k,x,nf,a,refit.beta.clone(),lambda,lambdaNat,refit);
        }finally{
            System.setErr(orig);
            if(prev==null)System.clearProperty("lbfgsb.evaltrace");else System.setProperty("lbfgsb.evaltrace",prev);
        }
        int p=lambda.length,n=k.length,ne=integer(d,"NEVAL"),stride=1+2*p;
        double[] ref=doubles(d,"EVAL_P_F"),start=doubles(d,"START");
        String[] lines=sink.toString("UTF-8").split("\\R");
        verify(lines.length==ne/stride,"production FG count "+label);
        for(int t=0;t<lines.length;t++){
            String[] data=lines[t].trim().split(" +");
            verify(data.length==p+3&&data[0].equals("EVAL")&&data[1].startsWith("f=")&&data[2].equals("p="),"hex trace");
            int pos=t*stride*(p+1);double[] got=new double[p];for(int j=0;j<p;j++)got[j]=Double.parseDouble(data[j+3]);
            check("production/FG_p",label,Arrays.copyOfRange(ref,pos,pos+p),got);
            check("production/FG_f",label,new double[]{ref[pos+p]},new double[]{Double.parseDouble(data[1].substring(2))});
            if(t==0){
                double[] projected=start.clone();for(int j=0;j<p;j++)projected[j]=Math.max(-30,Math.min(30,start[j]));
                check("production/startProjected",label,projected,got);
            }
        }
        double[] predicted=doubles(d,"IRLS_BETA");boolean stable=true;
        for(int j=0;j<p;j++){predicted[j]*=LOG2E;if(!(Math.abs(predicted[j])<30))stable=false;}
        if(!stable)predicted=NegativeBinomialGLM.createOLSInitialBeta(k,nf,x);
        check("boundary/startPolicy",label,start,predicted);
        // Additional standalone replay: JAR's exact private lambda, bounded solver and all FD probes.
        double[] sd=new double[p],lo=new double[p],hi=new double[p];
        for(int j=0;j<p;j++){sd[j]=Math.sqrt(1/lambda[j]);lo[j]=-30;hi[j]=30;}
        int[] at={0};
        Lbfgsb.Result o=Lbfgsb.optimLbfgsb(start,lo,hi,u->{
            double val;
            try{val=(double)OBJECTIVE.invoke(null,a,n,p,x,nf,k,null,sd,u);}catch(Exception e){throw new IllegalStateException(e);}
            int it=at[0]++;verify(it<ne,"too many probes");int pos=it*(p+1);
            String key=it%stride==0?"replay/FG":"replay/FD";
            check(key+"_p",label,Arrays.copyOfRange(ref,pos,pos+p),Arrays.copyOfRange(u,1,p+1));
            check(key+"_f",label,new double[]{ref[pos+p]},new double[]{val});
            return val;
        },5,100);
        verify(at[0]==ne,"incomplete probe trajectory");
        check("replay/par",label,doubles(d,"BETA_LOG2"),o.par);
        check("replay/value",label,doubles(d,"VALUE"),new double[]{o.fmin});
        condition("replay/optimConv",label,integer(d,"OPTIM_CONV")==o.fail);
        String[] rcount=d.get("OPTIM_COUNTS");condition("replay/fncount",label,Integer.parseInt(rcount[0])==o.fncount);
        condition("replay/grcountEqualFn",label,Integer.parseInt(rcount[1])==o.fncount);
        fg+=lines.length;evals+=ne;
        System.out.printf("TRACE %s productionFG=%d replay_total=%d FD=%d fail=%d fncount=%d fmin=%016x%n",label,lines.length,ne,ne-lines.length,o.fail,o.fncount,Double.doubleToRawLongBits(o.fmin));
    }
    static void checkIrls(int[] k,RealMatrix x,double[] nf,double a,double[] ln,String label,Map<String,String[]> d){
        FitBetaCore.Result r=FitBetaCore.fitBeta(k,nf,
            new FitDispCore.Design(x.transpose().getData(),k.length),a,doubles(d,"INIT"),ln,1e-8,100,.5);
        if(fallback != null || cases < 21) check("pre/IRLS_beta",label,doubles(d,"IRLS_BETA"),r.beta);
        else {
            double v=cases==23?Double.NaN:(cases==21||cases==25?30.0:-30.0)/LOG2E;
            check("boundary/injectedBeta",label,doubles(d,"IRLS_BETA"),new double[]{v,0});
        }
        check("pre/IRLS_hats",label,doubles(d,"IRLS_HAT"),r.hatDiagonals);
        condition("pre/IRLS_iter",label,integer(d,"IRLS_ITER")==r.iter);
        condition("pre/IRLS_conv",label,(integer(d,"IRLS_CONV")==1)==(r.iter<100));
    }
}
