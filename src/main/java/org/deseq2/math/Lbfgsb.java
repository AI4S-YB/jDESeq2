package org.deseq2.math;

/**
 * Line-by-line Java port of R 4.1.2 src/appl/lbfgsb.c (setulb/mainlb/active/
 * bmv/cauchy/cmprlb/errclb/formk/formt/freev/hpsolb/lnsrlb/matupd/projgr/
 * subsm/dcsrch/dcstep) with the LINPACK dtrsl/dpofa helpers, and the driver
 * loop from R's appl/optim.c lbfgsb() including optim's bounds-aware
 * central-difference gradient (fmingr usebounds branch, ndeps = 1e-3).
 *
 * Every statement keeps the original operation order; arrays are allocated
 * with +1 slack and indexed 1-based exactly like the C after its pointer
 * adjustments. The persistent "static" locals of mainlb/dcsrch are instance
 * fields; the task-string resumption protocol is preserved (the driver
 * re-enters setulb with task in {FG_START, FG_LN, NEW_X} until
 * CONVERGENCE/WARN/ERROR).
 */
public final class Lbfgsb {

    private Lbfgsb() {
    }

    /** Objective callback: x is 1-based (index 0 unused). */
    public interface Objective {
        double value(double[] x);
    }

    public static class Result {
        public double[] par;
        public double fmin;
        public int fail;
        public int fncount;
        public String msg;
    }

    // ---- vector helpers (offsets are 0-based array offsets) ----------

    private static double ddot(double[] x, double[] y, int n, int offx, int offy) {
        double s = 0.0;
        for (int i = 0; i < n; i++) {
            s += x[offx + i] * y[offy + i];
        }
        return s;
    }

    private static void dcopy(double[] src, double[] dst, int n, int offS, int offD) {
        for (int i = 0; i < n; i++) {
            dst[offD + i] = src[offS + i];
        }
    }

    private static void daxpy(double[] x, double[] y, int n, double a, int offX, int offY) {
        for (int i = 0; i < n; i++) {
            y[offY + i] += a * x[offX + i];
        }
    }

    private static void dscal(double[] x, int n, double a, int off) {
        for (int i = 0; i < n; i++) {
            x[off + i] = a * x[off + i];
        }
    }

    // ---- LINPACK dtrsl / dpofa ---------------------------------------

    /** LINPACK dtrsl. t element (i,j) at t[i + j*ldt] (1-based i, j). */
    private static int dtrslRaw(double[] t, int ldt, int n, double[] b, int job) {
        int info = 0;
        for (info = 1; info <= n; info++) {
            if (t[info + info * ldt] == 0.0) {
                return info;
            }
        }
        info = 0;
        int kase = 1;
        if (job % 10 != 0) kase = 2;
        if ((job % 100) / 10 != 0) kase += 2;
        switch (kase) {
            case 1: { // t*x=b, t lower triangular
                b[1] = b[1] / t[1 + 1 * ldt];
                if (n >= 2) {
                    for (int j = 2; j <= n; j++) {
                        double temp = -b[j - 1];
                        for (int i = 0; i < n - j + 1; i++) {
                            b[j + i] += temp * t[(j + i) + (j - 1) * ldt];
                        }
                        b[j] = b[j] / t[j + j * ldt];
                    }
                }
                break;
            }
            case 2: { // t*x=b, t upper triangular
                b[n] = b[n] / t[n + n * ldt];
                if (n >= 2) {
                    for (int jj = 2; jj <= n; jj++) {
                        int j = n - jj + 1;
                        double temp = -b[j + 1];
                        for (int i = 0; i < j; i++) {
                            b[1 + i] += temp * t[(1 + i) + (j + 1) * ldt];
                        }
                        b[j] = b[j] / t[j + j * ldt];
                    }
                }
                break;
            }
            case 3: { // trans(t)*x=b, t lower triangular
                b[n] = b[n] / t[n + n * ldt];
                if (n >= 2) {
                    for (int jj = 2; jj <= n; jj++) {
                        int j = n - jj + 1;
                        double s = 0.0;
                        for (int i = 0; i < jj - 1; i++) {
                            s += t[(j + 1 + i) + j * ldt] * b[j + 1 + i];
                        }
                        b[j] -= s;
                        b[j] = b[j] / t[j + j * ldt];
                    }
                }
                break;
            }
            case 4: { // trans(t)*x=b, t upper triangular
                b[1] = b[1] / t[1 + 1 * ldt];
                if (n >= 2) {
                    for (int j = 2; j <= n; j++) {
                        double s = 0.0;
                        for (int i = 0; i < j - 1; i++) {
                            s += t[(1 + i) + j * ldt] * b[1 + i];
                        }
                        b[j] -= s;
                        b[j] = b[j] / t[j + j * ldt];
                    }
                }
                break;
            }
            default:
                break;
        }
        return info;
    }

    /** dtrsl on the segment b[bOff1 .. bOff1+n-1] (bOff1 is 1-based). */
    private static int dtrslSeg(double[] t, int ldt, int n, double[] b, int bOff1, int job) {
        double[] sub = new double[n + 1];
        for (int i = 1; i <= n; i++) {
            sub[i] = b[bOff1 + i - 1];
        }
        int info = dtrslRaw(t, ldt, n, sub, job);
        for (int i = 1; i <= n; i++) {
            b[bOff1 + i - 1] = sub[i];
        }
        return info;
    }

    /** LINPACK dpofa on a(1..n,1..n) with element (i,j) at a[i + j*lda]. */
    private static int dpofaRaw(double[] a, int lda, int n) {
        int info = 0;
        for (int j = 1; j <= n; j++) {
            info = j;
            double s = 0.0;
            int jm1 = j - 1;
            if (jm1 >= 1) {
                for (int k = 1; k <= jm1; k++) {
                    double t = a[k + j * lda] - ddot(a, a, k - 1, k * lda + 1, j * lda + 1);
                    t = t / a[k + k * lda];
                    a[k + j * lda] = t;
                    s += t * t;
                }
            }
            s = a[j + j * lda] - s;
            if (s <= 0.) {
                return info;
            }
            a[j + j * lda] = StrictMath.sqrt(s);
        }
        return 0;
    }

    // ---- driver (R appl/optim.c lbfgsb() + fmingr usebounds FD) ------

    public static Result optimLbfgsb(double[] start, double[] lower, double[] upper,
                                     Objective fn, int mm, int maxit) {
        int n = start.length;
        Result res = new Result();
        double factr = 1e7, pgtol = 0.0;
        if (n == 0) {
            res.par = new double[0];
            res.fmin = fn.value(new double[1]);
            res.fail = 0;
            res.fncount = 1;
            res.msg = "NOTHING TO DO";
            return res;
        }
        double[] x = new double[n + 1];
        double[] l = new double[n + 1], u = new double[n + 1];
        int[] nbd = new int[n + 1];
        double[] g = new double[n + 1];
        for (int i = 1; i <= n; i++) {
            x[i] = start[i - 1];
            l[i] = lower[i - 1];
            u[i] = upper[i - 1];
            // R optim.c (lbfgsb): 0 free, 1 lower only, 2 both, 3 upper only
            if (Double.isInfinite(l[i])) {
                nbd[i] = Double.isInfinite(u[i]) ? 0 : 3;
            } else {
                nbd[i] = Double.isInfinite(u[i]) ? 1 : 2;
            }
        }
        // mainlb work arrays (disjoint segments of C's wa, kept separate)
        double[] ws = new double[(n + 1) * (mm + 1)];
        double[] wy = new double[(n + 1) * (mm + 1)];
        double[] sy = new double[(mm + 1) * (mm + 1)];
        double[] ss = new double[(mm + 1) * (mm + 1)];
        double[] wt = new double[(mm + 1) * (mm + 1)];
        double[] wn = new double[(2 * mm + 1) * (2 * mm + 1)];
        double[] snd = new double[(2 * mm + 1) * (2 * mm + 1)];
        double[] z = new double[n + 1], r = new double[n + 1];
        double[] d = new double[n + 1], t = new double[n + 1];
        double[] wa0 = new double[2 * mm + 1];       // cauchy p / cmprlb p
        double[] wa1 = new double[2 * mm + 1];       // cauchy c / cmprlb v
        double[] wa2 = new double[2 * mm + 1];       // cauchy wbp
        double[] wa3 = new double[2 * mm + 1];       // cauchy v
        int[] indx = new int[n + 1], iwhere = new int[n + 1], indx2 = new int[n + 1];

        char[] task = new char[60];
        setTask(task, "START");
        int[] isave = new int[44];
        double[] fH = new double[1];
        int iter = 0;
        int fail = 0;
        Lbfgsb st = new Lbfgsb();
        while (true) {
            st.setulb(n, mm, x, l, u, nbd, fH, g, factr, pgtol,
                    ws, wy, sy, ss, wt, wn, snd, z, r, d, t,
                    wa0, wa1, wa2, wa3, indx, iwhere, indx2, task, isave);
            String ts = taskStr(task);
            if (Boolean.getBoolean("lbfgsb.trace")) {
                StringBuilder xs = new StringBuilder();
                for (int i = 1; i <= n; i++) {
                    xs.append(String.format(" %.17g", x[i]));
                }
                System.err.println("LBFGSB task=" + ts + " f=" + fH[0]
                        + " x=" + xs);
            }
            if (ts.startsWith("FG")) {
                fH[0] = fn.value(x);
                if (Boolean.getBoolean("lbfgsb.evaltrace")) {
                    StringBuilder xs2 = new StringBuilder();
                    for (int i = 1; i <= n; i++) {
                        xs2.append(" ").append(Double.toHexString(x[i]));
                    }
                    System.err.println("EVAL f=" + Double.toHexString(fH[0])
                            + " p=" + xs2);
                }
                if (!Double.isFinite(fH[0])) {
                    throw new IllegalStateException("L-BFGS-B needs finite values of 'fn'");
                }
                st.fmingr(n, x, g, fn, l, u);
            } else if (ts.startsWith("NEW_X")) {
                iter++;
                if (Boolean.getBoolean("lbfgsb.dump")) {
                    System.err.println("ACCX it=" + iter + " f=" + Double.toHexString(fH[0])
                            + " x[1]=" + Double.toHexString(x[1]) + " x[2]=" + Double.toHexString(x[2])
                            + " x[3]=" + Double.toHexString(x[3]));
                }
                if (iter > maxit) {
                    fail = 1;
                    break;
                }
            } else if (ts.startsWith("WARN")) {
                fail = 51;
                break;
            } else if (ts.startsWith("CONV")) {
                break;
            } else if (ts.startsWith("ERROR")) {
                fail = 52;
                break;
            } else {
                fail = 52;
                break;
            }
        }
        res.par = new double[n];
        for (int i = 1; i <= n; i++) {
            res.par[i - 1] = x[i];
        }
        res.fmin = fH[0];
        res.fncount = isave[12];
        res.fail = fail;
        res.msg = taskStr(task);
        return res;
    }

    private static void fmingr(int n, double[] p, double[] df, Objective fn,
                               double[] l, double[] u) {
        // optim.c fmingr, usebounds branch: bounds-aware central differences
        double[] xx = new double[n + 1];
        for (int i = 1; i <= n; i++) {
            xx[i] = p[i]; // R: x starts as p; only x[i] varies per probe
        }
        double eps = 1e-3;
        for (int i = 1; i <= n; i++) {
            double epsused = eps, e = eps;
            double tmp = p[i] + e;
            if (tmp > u[i]) {
                tmp = u[i];
                epsused = tmp - p[i];
            }
            xx[i] = tmp;
            double val1 = fn.value(xx);
            tmp = p[i] - e;
            if (tmp < l[i]) {
                tmp = l[i];
                e = p[i] - tmp;
            }
            xx[i] = tmp;
            double val2 = fn.value(xx);
            df[i] = (val1 - val2) / (epsused + e);
            if (!Double.isFinite(df[i])) {
                throw new IllegalStateException("non-finite finite-difference value [" + i + "]");
            }
            xx[i] = p[i];
        }
    }

    // ---- task-string helpers -----------------------------------------

    private static void setTask(char[] task, String s) {
        for (int i = 0; i < task.length; i++) {
            task[i] = i < s.length() ? s.charAt(i) : '\0';
        }
    }

    private static String taskStr(char[] task) {
        int e = 0;
        while (e < task.length && task[e] != '\0') {
            e++;
        }
        return new String(task, 0, e);
    }

    private static boolean taskIs(char[] task, String prefix) {
        return taskStr(task).startsWith(prefix);
    }

    // ---- mainlb persistent state (C static locals) --------------------

    private boolean prjctd, cnstnd, boxed, updatd;
    private int nintol, iback, nskip, head, col, itail, iter, iupdat,
            nint, nfgv, info, ifun, iword, nfree, nact, ileave, nenter;
    private double theta, fold, tol, dnorm, epsmch, gd, stpmx, sbgnrm,
            stp, gdold, dtd;
    private double xstep;
    // dcsrch persistent state
    private int dcStage;
    private boolean dcBrackt;
    private double dcGinit, dcGtest, dcGx, dcGy, dcFinit, dcFx, dcFy,
            dcStx, dcSty, dcStmin, dcStmax, dcWidth, dcWidth1;

    // scratch views of the C wa segments (indices 1-based within each)
    private double[] cauchyP, cauchyC, cauchyWbp, cauchyV;
    private double[] cmprV; // = cauchyC slot per C (wa[(m<<1)+1]); kept distinct

    private void setulb(int n, int m, double x[], double l[], double u[], int nbd[],
                        double[] f, double[] g, double factr, double pgtol,
                        double[] ws, double[] wy, double[] sy, double[] ss,
                        double[] wt, double[] wn, double[] snd, double[] z,
                        double[] r, double[] d, double[] t,
                        double[] waP, double[] waC, double[] waWbp, double[] waV,
                        int[] indx, int[] iwhere, int[] indx2, char[] task, int[] isave) {
        mainlb(n, m, x, l, u, nbd, f, g, factr, pgtol,
                ws, wy, sy, ss, wt, wn, snd, z, r, d, t,
                waP, waC, waWbp, waV, indx, iwhere, indx2, task, isave);
        // C mainlb saves isave[13-1] = nfgv at its L1000 exit (every return)
        isave[12] = nfgv;
    }

    // ------------------------------------------------------------------
    // mainlb (with the FG/NEW_X resumption protocol inlined)
    // ------------------------------------------------------------------

    private void mainlb(int n, int m, double[] x, double[] l, double[] u, int[] nbd,
                        double[] f, double[] g, double factr, double pgtol,
                        double[] ws, double[] wy, double[] sy, double[] ss,
                        double[] wt, double[] wn, double[] snd, double[] z,
                        double[] r, double[] d, double[] t,
                        double[] waP, double[] waC, double[] waWbp, double[] waV,
                        int[] indx, int[] iwhere, int[] indx2, char[] task, int[] isave) {
        int wsDim1 = n, wyDim1 = n, syDim1 = m, ssDim1 = m, wtDim1 = m;
        int wnDim1 = 2 * m, sndDim1 = 2 * m;
        cauchyP = waP;
        cauchyC = waC;
        cauchyWbp = waWbp;
        cauchyV = waV;
        cmprV = waC;

        if (taskIs(task, "START")) {
            epsmch = 2.220446049250313e-16;
            fold = 0.;
            dnorm = 0.;
            gd = 0.;
            sbgnrm = 0.;
            stp = 0.;
            xstep = 0.;
            stpmx = 0.;
            gdold = 0.;
            dtd = 0.;
            col = 0;
            head = 1;
            theta = 1.;
            iupdat = 0;
            updatd = false;
            iback = 0;
            itail = 0;
            ifun = 0;
            iword = 0;
            nact = 0;
            ileave = 0;
            nenter = 0;
            iter = 0;
            nfgv = 0;
            nint = 0;
            nintol = 0;
            nskip = 0;
            nfree = n;
            tol = factr * epsmch;
            info = 0;
            errclb(n, m, factr, l, u, nbd, task);
            if (taskIs(task, "ERROR")) {
                return;
            }
            active(n, l, u, nbd, x, iwhere);
            // Compute f0 and g0: return to the driver; reenter at L111
            // with task FG_ST (C: strcpy(task,"FG_START"); goto L1000;)
            setTask(task, "FG_START");
            return;
        } else {
            if (taskIs(task, "FG_LN")) {
                // resume at L666 (line search)
                int disp = lb666(n, m, x, l, u, nbd, f, g, pgtol,
                        ws, wy, sy, ss, wt, wn, snd, z, r, d, t,
                        waP, waC, waWbp, waV, indx, iwhere, indx2, task, isave,
                        wsDim1, wyDim1, syDim1, ssDim1, wtDim1, wnDim1, sndDim1);
                if (disp == DISP_RETURN) {
                    return;
                }
                // disp == DISP_LOOP -> continue the main loop
                mainLoop(n, m, x, l, u, nbd, f, g, pgtol,
                        ws, wy, sy, ss, wt, wn, snd, z, r, d, t,
                        waP, waC, waWbp, waV, indx, iwhere, indx2, task, isave,
                        wsDim1, wyDim1, syDim1, ssDim1, wtDim1, wnDim1, sndDim1);
                return;
            }
            if (taskIs(task, "NEW_X")) {
                int disp = lb777(n, m, x, l, u, nbd, f, g, pgtol,
                        ws, wy, sy, ss, wt, wn, snd, z, r, d, t,
                        waP, waC, waWbp, waV, indx, iwhere, indx2, task, isave,
                        wsDim1, wyDim1, syDim1, ssDim1, wtDim1, wnDim1, sndDim1);
                if (disp == DISP_RETURN) {
                    return;
                }
                mainLoop(n, m, x, l, u, nbd, f, g, pgtol,
                        ws, wy, sy, ss, wt, wn, snd, z, r, d, t,
                        waP, waC, waWbp, waV, indx, iwhere, indx2, task, isave,
                        wsDim1, wyDim1, syDim1, ssDim1, wtDim1, wnDim1, sndDim1);
                return;
            }
            if (taskIs(task, "STOP")) {
                dcopy(t, x, n, 1, 1);
                dcopy(r, g, n, 1, 1);
                return;
            }
            // FG_START falls through to L111
        }
        // L111:
        nfgv = 1;
        projgr(n, l, u, nbd, x, g);
        if (sbgnrm <= pgtol) {
            setTask(task, "CONVERGENCE: NORM OF PROJECTED GRADIENT <= PGTOL");
            return;
        }
        mainLoop(n, m, x, l, u, nbd, f, g, pgtol,
                ws, wy, sy, ss, wt, wn, snd, z, r, d, t,
                waP, waC, waWbp, waV, indx, iwhere, indx2, task, isave,
                wsDim1, wyDim1, syDim1, ssDim1, wtDim1, wnDim1, sndDim1);
    }

    private static final int DISP_RETURN = 0;
    private static final int DISP_LOOP = 1;

    private int mainLoop(int n, int m, double[] x, double[] l, double[] u, int[] nbd,
                         double[] f, double[] g, double pgtol,
                         double[] ws, double[] wy, double[] sy, double[] ss,
                         double[] wt, double[] wn, double[] snd, double[] z,
                         double[] r, double[] d, double[] t,
                         double[] waP, double[] waC, double[] waWbp, double[] waV,
                         int[] indx, int[] iwhere, int[] indx2, char[] task, int[] isave,
                         int wsDim1, int wyDim1, int syDim1, int ssDim1,
                         int wtDim1, int wnDim1, int sndDim1) {
        while (true) {
            // L222:
            iword = -1;
            boolean wrk;
            boolean skipCauchy = (!cnstnd && col > 0);
            if (skipCauchy) {
                dcopy(x, z, n, 1, 1);
                wrk = updatd;
                nint = 0;
            } else {
                // Compute the Generalized Cauchy Point (GCP).
                int[] infoH = {info};
                int[] nintH = {nint};
                double[] sbgH = {sbgnrm};
                cauchy(n, x, l, u, nbd, g, indx2, iwhere, t, d, z, m,
                        wy, ws, sy, wt, theta, col, head,
                        cauchyP, cauchyC, cauchyWbp, cauchyV, nintH, sbgH, infoH, epsmch,
                        wsDim1, wyDim1, syDim1, wtDim1);
                nint = nintH[0];
                sbgnrm = sbgH[0];
                info = infoH[0];
                if (info != 0) {
                    info = 0; col = 0; head = 1; theta = 1.; iupdat = 0; updatd = false;
                    continue;
                }
                nintol += nint;
                boolean[] wrkH = new boolean[1];
                int[] nenterH = {nenter}, ileaveH = {ileave}, nfreeH = {nfree},
                        iterH = {iter};
                freev(n, nfreeH, indx, nenterH, ileaveH, indx2, iwhere,
                        wrkH, new boolean[]{updatd}, new boolean[]{cnstnd}, iterH);
                nenter = nenterH[0]; ileave = ileaveH[0]; nfree = nfreeH[0];
                iter = iterH[0];
                wrk = wrkH[0];
                nact = n - nfree;
                if (Boolean.getBoolean("lbfgsb.dump")) {
                    System.err.println("JAVA_FREEV nenter=" + nenter + " ileave=" + ileave + " nfree=" + nfree);
                }
            }
            // L333:
            if (nfree == 0 || col == 0) {
                // goto L555
            } else {
                // Subspace minimization.
                if (wrk) {
                    int[] infoH = {info};
                    formk(n, nfree, indx, nenter, ileave, indx2, iupdat, updatd,
                            wn, snd, m, ws, wy, sy, theta, col, head, infoH,
                            wnDim1, sndDim1, wsDim1, wyDim1, syDim1);
                    info = infoH[0];
                    if (info != 0) {
                        info = 0; col = 0; head = 1; theta = 1.; iupdat = 0; updatd = false;
                        continue;
                    }
                }
                int[] infoH = {info};
                cmprlb(n, m, x, g, ws, wy, sy, wt, z, r, cauchyC, cauchyP,
                        indx, theta, col, head, nfree, cnstnd, infoH,
                        wsDim1, wyDim1, syDim1, wtDim1);
                info = infoH[0];
                if (info == 0) {
                    int[] infoH2 = {info};
                    int[] iwordH = {iword};
                    subsm(n, m, nfree, indx, l, u, nbd, z, r, ws, wy, theta,
                            col, head, iwordH, cauchyP /* wv scratch: C uses wa[1] */,
                            wn, infoH2, wyDim1, wnDim1);
                    iword = iwordH[0];
                    info = infoH2[0];
                }
                // L444:
                if (info != 0) {
                    info = 0; col = 0; head = 1; theta = 1.; iupdat = 0; updatd = false;
                    continue;
                }
            }
            // L555: generate the search direction d := z - x
            if (Boolean.getBoolean("lbfgsb.trace")) {
                StringBuilder zs = new StringBuilder();
                for (int i = 1; i <= n; i++) {
                    zs.append(String.format(" %.6g", z[i]));
                }
                System.err.println("  L555 z (GCP)=" + zs + " col=" + col
                        + " nfree=" + nfree);
            }
            for (int i = 1; i <= n; i++) {
                d[i] = z[i] - x[i];
            }
            // L666: line search
            int disp = lb666(n, m, x, l, u, nbd, f, g, pgtol,
                    ws, wy, sy, ss, wt, wn, snd, z, r, d, t,
                    waP, waC, waWbp, waV, indx, iwhere, indx2, task, isave,
                    wsDim1, wyDim1, syDim1, ssDim1, wtDim1, wnDim1, sndDim1);
            if (disp == DISP_RETURN) {
                return DISP_RETURN;
            }
            // disp == DISP_LOOP (RESTART_FROM_LNSRCH) -> continue L222
        }
    }

    /** L666 block. Returns DISP_RETURN (task = FG_LN / NEW_X / ERROR) or
     *  DISP_LOOP (RESTART_FROM_LNSRCH). */
    private int lb666(int n, int m, double[] x, double[] l, double[] u, int[] nbd,
                      double[] f, double[] g, double pgtol,
                      double[] ws, double[] wy, double[] sy, double[] ss,
                      double[] wt, double[] wn, double[] snd, double[] z,
                      double[] r, double[] d, double[] t,
                      double[] waP, double[] waC, double[] waWbp, double[] waV,
                      int[] indx, int[] iwhere, int[] indx2, char[] task, int[] isave,
                      int wsDim1, int wyDim1, int syDim1, int ssDim1,
                      int wtDim1, int wnDim1, int sndDim1) {
        if (Boolean.getBoolean("lbfgsb.trace")) {
            StringBuilder zs = new StringBuilder();
            for (int i = 1; i <= n; i++) {
                zs.append(String.format(" %.6g", z[i]));
            }
            System.err.println("  LB666-entry z (post-subsm Newton pt)=" + zs);
        }
        int[] infoH = {info};
        int[] iterH = {iter}, ifunH = {ifun}, ibackH = {iback}, nfgvH = {nfgv};
        double[] stpH = {stp}, dnormH = {dnorm}, dtdH = {dtd}, xstepH = {xstep},
                stpmxH = {stpmx}, foldH = {fold}, gdH = {gd}, gdoldH = {gdold};
        double[] fH = {f[0]};
        char[] csave = new char[60];
        lnsrlb(n, l, u, nbd, x, fH, foldH, gdH, gdoldH, g, d, r, t, z,
                stpH, dnormH, dtdH, xstepH, stpmxH, iterH, ifunH, ibackH, nfgvH,
                infoH, task, boxed, cnstnd, csave);
        iter = iterH[0]; ifun = ifunH[0]; iback = ibackH[0]; nfgv = nfgvH[0];
        stp = stpH[0]; dnorm = dnormH[0]; dtd = dtdH[0]; xstep = xstepH[0];
        stpmx = stpmxH[0]; fold = foldH[0]; gd = gdH[0]; gdold = gdoldH[0];
        info = infoH[0];
        f[0] = fH[0];
        if (info != 0 || iback >= 20) {
            dcopy(t, x, n, 1, 1);
            dcopy(r, g, n, 1, 1);
            f[0] = fold;
            if (col == 0) {
                if (info == 0) {
                    info = -9;
                    --nfgv;
                    --ifun;
                    --iback;
                }
                setTask(task, "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH");
                ++iter;
                return DISP_RETURN;
            } else {
                if (info == 0) {
                    --nfgv;
                }
                info = 0; col = 0; head = 1; theta = 1.; iupdat = 0; updatd = false;
                setTask(task, "RESTART_FROM_LNSRCH");
                return DISP_LOOP;
            }
        } else if (taskIs(task, "FG_LN")) {
            return DISP_RETURN;
        } else {
            ++iter;
            projgr(n, l, u, nbd, x, g);
            setTask(task, "NEW_X");
            return DISP_RETURN;
        }
    }

    /** L777 block (termination tests + BFGS update). Returns DISP_RETURN
     *  (CONVERGENCE) or DISP_LOOP (continue the main loop). */
    private int lb777(int n, int m, double[] x, double[] l, double[] u, int[] nbd,
                      double[] f, double[] g, double pgtol,
                      double[] ws, double[] wy, double[] sy, double[] ss,
                      double[] wt, double[] wn, double[] snd, double[] z,
                      double[] r, double[] d, double[] t,
                      double[] waP, double[] waC, double[] waWbp, double[] waV,
                      int[] indx, int[] iwhere, int[] indx2, char[] task, int[] isave,
                      int wsDim1, int wyDim1, int syDim1, int ssDim1,
                      int wtDim1, int wnDim1, int sndDim1) {
        if (sbgnrm <= pgtol) {
            setTask(task, "CONVERGENCE: NORM OF PROJECTED GRADIENT <= PGTOL");
            return DISP_RETURN;
        }
        double ddum = Math.max(Math.max(Math.abs(fold), Math.abs(f[0])), 1.);
        if (fold - f[0] <= tol * ddum) {
            setTask(task, "CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH");
            if (iback >= 10) {
                info = -5;
            }
            return DISP_RETURN;
        }
        for (int i = 1; i <= n; i++) {
            r[i] = g[i] - r[i];
        }
        double rr = ddot(r, r, n, 1, 1);
        double dr;
        if (stp == 1.) {
            dr = gd - gdold;
            ddum = -gdold;
        } else {
            dr = (gd - gdold) * stp;
            dscal(d, n, stp, 1);
            ddum = -gdold * stp;
        }
        if (dr <= epsmch * ddum) {
            ++nskip;
            updatd = false;
            return DISP_LOOP; // L888 -> continue L222
        }
        updatd = true;
        ++iupdat;
        int[] itailH = {itail}, iupdatH = {iupdat}, colH = {col}, headH = {head};
        double[] thetaH = {theta};
        matupd(n, m, ws, wy, sy, ss, d, r, itailH, iupdatH, colH, headH,
                thetaH, rr, dr, stp, dtd, wyDim1, syDim1, ssDim1);
        itail = itailH[0]; iupdat = iupdatH[0]; col = colH[0]; head = headH[0];
        theta = thetaH[0];
        int[] infoH = {info};
        formt(m, wt, sy, ss, col, theta, infoH, syDim1, ssDim1, wtDim1);
        info = infoH[0];
        if (info != 0) {
            info = 0; col = 0; head = 1; theta = 1.; iupdat = 0; updatd = false;
        }
        return DISP_LOOP; // L888 -> continue L222
    }

    // ------------------------------------------------------------------
    // active
    // ------------------------------------------------------------------

    private void active(int n, double[] l, double[] u, int[] nbd, double[] x,
                        int[] iwhere) {
        prjctd = false;
        cnstnd = false;
        boxed = true;
        for (int i = 1; i <= n; i++) {
            if (nbd[i] > 0) {
                if (nbd[i] <= 2 && x[i] <= l[i]) {
                    if (x[i] < l[i]) {
                        prjctd = true;
                        x[i] = l[i];
                    }
                } else if (nbd[i] >= 2 && x[i] >= u[i]) {
                    if (x[i] > u[i]) {
                        prjctd = true;
                        x[i] = u[i];
                    }
                }
            }
        }
        for (int i = 1; i <= n; i++) {
            if (nbd[i] != 2) {
                boxed = false;
            }
            if (nbd[i] == 0) {
                iwhere[i] = -1;
            } else {
                cnstnd = true;
                if (nbd[i] == 2 && u[i] - l[i] <= 0.) {
                    iwhere[i] = 3;
                } else {
                    iwhere[i] = 0;
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // bmv
    // ------------------------------------------------------------------

    private int bmv(int m, double[] sy, double[] wt, int col, double[] v, double[] p) {
        if (col == 0) {
            return 0;
        }
        int Col = col;
        p[col + 1] = v[col + 1];
        for (int i = 2; i <= Col; i++) {
            int i2 = col + i;
            double sum = 0.;
            for (int k = 1; k <= i - 1; k++) {
                sum += sy[i + k * m] * v[k] / sy[k + k * m];
            }
            p[i2] = v[i2] + sum;
        }
        int info = dtrslSeg(wt, m, col, p, col + 1, 11);
        if (info != 0) {
            return info;
        }
        for (int i = 1; i <= Col; i++) {
            p[i] = v[i] / StrictMath.sqrt(sy[i + i * m]);
        }
        info = dtrslSeg(wt, m, col, p, col + 1, 1);
        if (info != 0) {
            return info;
        }
        for (int i = 1; i <= Col; i++) {
            p[i] = -p[i] / StrictMath.sqrt(sy[i + i * m]);
        }
        for (int i = 1; i <= Col; i++) {
            double sum = 0.;
            for (int k = i + 1; k <= Col; k++) {
                sum += sy[k + i * m] * p[col + k] / sy[i + i * m];
            }
            p[i] += sum;
        }
        return info;
    }

    // ------------------------------------------------------------------
    // cauchy
    // ------------------------------------------------------------------

    private void cauchy(int n, double[] x, double[] l, double[] u, int[] nbd,
                        double[] g, int[] iorder, int[] iwhere, double[] t,
                        double[] d, double[] xcp, int m,
                        double[] wy, double[] ws, double[] sy, double[] wt,
                        double theta, int col, int head,
                        double[] p, double[] c, double[] wbp, double[] v,
                        int[] nintH, double[] sbgnrmH, int[] infoH, double epsmch,
                        int wsDim1, int wyDim1, int syDim1, int wtDim1) {
        double bkmin, dibp = 0, dibp2, zibp = 0, neggi, tsum;
        double f1, f2, f2Org, dt, tj, tj0, tl = 0.0, tu = 0.0, dtm, wmc, wmp, wmw;
        int ibp = 0, iterC;
        boolean bnded;
        int nfree, nleft, nbreak, ibkmin = 0, pointr;
        boolean xlower, xupper;

        if (sbgnrmH[0] <= 0.) {
            dcopy(x, xcp, n, 1, 1);
            return;
        }
        bnded = true;
        nfree = n + 1;
        nbreak = 0;
        bkmin = 0.;
        int col2 = col << 1;
        f1 = 0.;
        for (int i = 1; i <= col2; i++) {
            p[i] = 0.;
        }
        for (int i = 1; i <= n; i++) {
            neggi = -g[i];
            if (iwhere[i] != 3 && iwhere[i] != -1) {
                if (nbd[i] <= 2) {
                    tl = x[i] - l[i];
                }
                if (nbd[i] >= 2) {
                    tu = u[i] - x[i];
                }
                xlower = nbd[i] <= 2 && tl <= 0.;
                xupper = nbd[i] >= 2 && tu <= 0.;
                iwhere[i] = 0;
                if (xlower) {
                    if (neggi <= 0.) {
                        iwhere[i] = 1;
                    }
                } else if (xupper) {
                    if (neggi >= 0.) {
                        iwhere[i] = 2;
                    }
                } else {
                    if (Math.abs(neggi) <= 0.) {
                        iwhere[i] = -3;
                    }
                }
            }
            pointr = head;
            if (iwhere[i] != 0 && iwhere[i] != -1) {
                d[i] = 0.;
            } else {
                d[i] = neggi;
                f1 -= neggi * neggi;
                for (int j = 1; j <= col; j++) {
                    p[j] += wy[i + pointr * wyDim1] * neggi;
                    p[col + j] += ws[i + pointr * wsDim1] * neggi;
                    pointr = pointr % m + 1;
                }
                if (nbd[i] <= 2 && nbd[i] != 0 && neggi < 0.) {
                    ++nbreak;
                    iorder[nbreak] = i;
                    t[nbreak] = tl / (-neggi);
                    if (nbreak == 1 || t[nbreak] < bkmin) {
                        bkmin = t[nbreak];
                        ibkmin = nbreak;
                    }
                } else if (nbd[i] >= 2 && neggi > 0.) {
                    ++nbreak;
                    iorder[nbreak] = i;
                    t[nbreak] = tu / neggi;
                    if (nbreak == 1 || t[nbreak] < bkmin) {
                        bkmin = t[nbreak];
                        ibkmin = nbreak;
                    }
                } else {
                    --nfree;
                    iorder[nfree] = i;
                    if (Math.abs(neggi) > 0.) {
                        bnded = false;
                    }
                }
            }
        }
        if (theta != 1.) {
            dscal(p, col, theta, col + 1);
        }
        dcopy(x, xcp, n, 1, 1);
        if (nbreak == 0 && nfree == n + 1) {
            return;
        }
        for (int j = 1; j <= col2; j++) {
            c[j] = 0.;
        }
        f2 = -theta * f1;
        f2Org = f2;
        if (col > 0) {
            infoH[0] = bmv(m, sy, wt, col, p, v);
            if (infoH[0] != 0) {
                return;
            }
            f2 -= ddot(v, p, col2, 1, 1);
        }
        dtm = -f1 / f2;
        tsum = 0.;
        nintH[0] = 1;

        if (nbreak == 0) {
            // goto L888
        } else {
            nleft = nbreak;
            iterC = 1;
            tj = 0.;
            boolean brk = false;
            boolean to999 = false;
            while (!brk && !to999) {
                tj0 = tj;
                if (iterC == 1) {
                    tj = bkmin;
                    ibp = iorder[ibkmin];
                } else {
                    if (iterC == 2) {
                        if (ibkmin != nbreak) {
                            t[ibkmin] = t[nbreak];
                            iorder[ibkmin] = iorder[nbreak];
                        }
                    }
                    hpsolb(nleft, t, iorder, iterC - 2);
                    tj = t[nleft];
                    ibp = iorder[nleft];
                }
                dt = tj - tj0;
                if (Boolean.getBoolean("lbfgsb.trace")) {
                    System.err.printf("  CAUCHY piece %d f1=%.6g f2=%.6g dt=%.6g dtm=%.6g fixVar=%d dibp=%.6g%n",
                            nintH[0], f1, f2, dt, dtm, ibp, d[ibp]);
                    StringBuilder tt2 = new StringBuilder("    t/iorder:");
                    for (int q = 1; q <= nbreak; q++) {
                        tt2.append(String.format(" %.6g/%d", t[q], iorder[q]));
                    }
                    System.err.println(tt2);
                }
                if (dtm < dt) {
                    brk = true; // goto L888
                    break;
                }
                tsum += dt;
                --nleft;
                ++iterC;
                dibp = d[ibp];
                d[ibp] = 0.;
                if (dibp > 0.) {
                    zibp = u[ibp] - x[ibp];
                    xcp[ibp] = u[ibp];
                    iwhere[ibp] = 2;
                } else {
                    zibp = l[ibp] - x[ibp];
                    xcp[ibp] = l[ibp];
                    iwhere[ibp] = 1;
                }
                if (nleft == 0 && nbreak == n) {
                    dtm = dt;
                    to999 = true; // goto L999
                    break;
                }
                ++nintH[0];
                dibp2 = dibp * dibp;
                f1 += dt * f2 + dibp2 - theta * dibp * zibp;
                f2 -= theta * dibp2;
                if (col > 0) {
                    daxpy(p, c, col2, dt, 1, 1);
                    pointr = head;
                    for (int j = 1; j <= col; j++) {
                        wbp[j] = wy[ibp + pointr * wyDim1];
                        wbp[col + j] = theta * ws[ibp + pointr * wsDim1];
                        pointr = pointr % m + 1;
                    }
                    infoH[0] = bmv(m, sy, wt, col, wbp, v);
                    if (infoH[0] != 0) {
                        return;
                    }
                    wmc = ddot(c, v, col2, 1, 1);
                    wmp = ddot(p, v, col2, 1, 1);
                    wmw = ddot(wbp, v, col2, 1, 1);
                    daxpy(wbp, p, col2, -dibp, 1, 1);
                    f1 += dibp * wmc;
                    f2 += (2. * dibp * wmp - dibp2 * wmw);
                }
                if (f2 < epsmch * f2Org) {
                    f2 = epsmch * f2Org;
                }
                if (nleft > 0) {
                    dtm = -f1 / f2;
                    // continue L777
                } else if (bnded) {
                    f1 = 0.;
                    f2 = 0.;
                    dtm = 0.;
                    brk = true;
                } else {
                    dtm = -f1 / f2;
                    brk = true;
                }
            }
            if (to999) {
                // L999: update c = c + dtm*p only
                if (Boolean.getBoolean("lbfgsb.trace")) {
                    System.err.printf("  CAUCHY exit via L999: xcp2=%.17g u2-ish d2=%.6g tsum=%.6g%n",
                            xcp[2], d[2], tsum);
                }
                if (col > 0) {
                    daxpy(p, c, col2, dtm, 1, 1);
                }
                return;
            }
        }
        // L888:
        if (dtm <= 0.) {
            dtm = 0.;
        }
        tsum += dtm;
        daxpy(d, xcp, n, tsum, 1, 1);
        if (Boolean.getBoolean("lbfgsb.dump")) {
            StringBuilder s1 = new StringBuilder();
            for (int q = 1; q <= n; q++) s1.append(' ').append(Double.toHexString(xcp[q]));
            System.err.println("JAVA_CAUCHY_XCP" + s1);
        }
        if (Boolean.getBoolean("lbfgsb.trace")) {
            System.err.printf("  CAUCHY exit via L888: xcp2=%.17g d2=%.6g tsum=%.6g%n",
                    xcp[2], d[2], tsum);
        }
        if (col > 0) {
            daxpy(p, c, col2, dtm, 1, 1);
        }
    }

    // ------------------------------------------------------------------
    // cmprlb
    // ------------------------------------------------------------------

    private void cmprlb(int n, int m, double[] x, double[] g,
                        double[] ws, double[] wy, double[] sy, double[] wt,
                        double[] z, double[] r, double[] c, double[] p,
                        int[] indx, double theta, int col, int head,
                        int nfree, boolean cnstnd, int[] infoH,
                        int wsDim1, int wyDim1, int syDim1, int wtDim1) {
        if (!cnstnd && col > 0) {
            for (int i = 1; i <= n; i++) {
                r[i] = -g[i];
            }
        } else {
            int nF = nfree;
            for (int i = 1; i <= nF; i++) {
                int k = indx[i];
                r[i] = -theta * (z[k] - x[k]) - g[k];
            }
            // bmv(m, sy, wt, col, &wa[(m<<1)+1] (=c slot), &wa[1] (=p slot))
            infoH[0] = bmv(m, sy, wt, col, c, p);
            if (infoH[0] != 0) {
                infoH[0] = -8;
                return;
            }
            int pointr = head;
            for (int j = 1; j <= col; j++) {
                double a1 = p[j];
                double a2 = theta * p[col + j];
                for (int i = 1; i <= nF; i++) {
                    int k = indx[i];
                    r[i] += wy[k + pointr * wyDim1] * a1
                            + ws[k + pointr * wsDim1] * a2;
                }
                pointr = pointr % m + 1;
            }
        }
        if (Boolean.getBoolean("lbfgsb.dump")) {
            StringBuilder s1 = new StringBuilder();
            for (int q = 1; q <= nfree; q++) s1.append(' ').append(Double.toHexString(r[q]));
            System.err.println("JAVA_CMPRLB_R" + s1);
        }
    }

    // ------------------------------------------------------------------
    // errclb
    // ------------------------------------------------------------------

    private void errclb(int n, int m, double factr, double[] l, double[] u,
                        int[] nbd, char[] task) {
        if (n <= 0) {
            setTask(task, "ERROR: N .LE. 0");
        }
        if (m <= 0) {
            setTask(task, "ERROR: M .LE. 0");
        }
        if (factr < 0.) {
            setTask(task, "ERROR: FACTR .LT. 0");
        }
        for (int i = 1; i <= n; i++) {
            if (nbd[i] < 0 || nbd[i] > 3) {
                setTask(task, "ERROR: INVALID NBD");
                info = -6;
            }
            if (nbd[i] == 2) {
                if (l[i] > u[i]) {
                    setTask(task, "ERROR: NO FEASIBLE SOLUTION");
                    info = -7;
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // formk
    // ------------------------------------------------------------------

    private void formk(int n, int nsub, int[] ind, int nenter, int ileave,
                       int[] indx2, int iupdat, boolean updatd, double[] wn,
                       double[] wn1, int m, double[] ws, double[] wy, double[] sy,
                       double theta, int col, int head, int[] infoH,
                       int wnDim1, int sndDim1, int wsDim1, int wyDim1, int syDim1) {
        int info = infoH[0];
        int upcl;
        double temp1, temp2, temp3, temp4;
        int ipntr, jpntr, k1, m2, dbegin, is, js, iy, pbegin, is1, js1, col2;
        int wn1Dim1 = wnDim1;
        if (Boolean.getBoolean("lbfgsb.dump")) {
            StringBuilder s1 = new StringBuilder();
            for (int a2 = 1; a2 <= 2*m; a2++) {
                for (int b2 = 1; b2 <= 2*m; b2++) {
                    s1.append(' ').append(Double.toHexString(wn1[a2 + b2 * wn1Dim1]));
                }
            }
            System.err.println("JAVA_WN1_IN" + s1 + " col=" + col + " head=" + head
                    + " theta=" + Double.toHexString(theta) + " nenter=" + nenter
                    + " ileave=" + ileave + " nsub=" + nsub);
        }

        if (updatd) {
            if (iupdat > m) {
                for (int jy = 1; jy <= m - 1; jy++) {
                    js = m + jy;
                    int i2 = m - jy;
                    for (int i = 0; i < i2; i++) {
                        wn1[(jy + i) + jy * wn1Dim1] =
                                wn1[(jy + 1 + i) + (jy + 1) * wn1Dim1];
                    }
                    for (int i = 0; i < i2; i++) {
                        wn1[(js + i) + js * wn1Dim1] =
                                wn1[(js + 1 + i) + (js + 1) * wn1Dim1];
                    }
                    int i3 = m - 1;
                    for (int i = 0; i < i3; i++) {
                        wn1[(m + 1 + i) + jy * wn1Dim1] =
                                wn1[(m + 2 + i) + (jy + 1) * wn1Dim1];
                    }
                }
            }
            pbegin = 1;
            int pend = nsub;
            dbegin = nsub + 1;
            int dend = n;
            iy = col;
            is = m + col;
            ipntr = head + col - 1;
            if (ipntr > m) {
                ipntr -= m;
            }
            jpntr = head;
            for (int jy = 1; jy <= col; jy++) {
                js = m + jy;
                temp1 = 0.;
                temp2 = 0.;
                temp3 = 0.;
                for (int k = pbegin; k <= pend; k++) {
                    k1 = ind[k];
                    temp1 += wy[k1 + ipntr * wyDim1] * wy[k1 + jpntr * wyDim1];
                }
                for (int k = dbegin; k <= dend; k++) {
                    k1 = ind[k];
                    temp2 += ws[k1 + ipntr * wsDim1] * ws[k1 + jpntr * wsDim1];
                    temp3 += ws[k1 + ipntr * wsDim1] * wy[k1 + jpntr * wyDim1];
                }
                wn1[iy + jy * wn1Dim1] = temp1;
                wn1[is + js * wn1Dim1] = temp2;
                wn1[is + jy * wn1Dim1] = temp3;
                jpntr = jpntr % m + 1;
            }
            int jy = col;
            jpntr = head + col - 1;
            if (jpntr > m) {
                jpntr -= m;
            }
            ipntr = head;
            for (int i = 1; i <= col; i++) {
                is = m + i;
                temp3 = 0.;
                for (int k = pbegin; k <= pend; k++) {
                    k1 = ind[k];
                    temp3 += ws[k1 + ipntr * wsDim1] * wy[k1 + jpntr * wyDim1];
                }
                ipntr = ipntr % m + 1;
                wn1[is + jy * wn1Dim1] = temp3;
            }
            upcl = col - 1;
        } else {
            upcl = col;
        }
        ipntr = head;
        for (iy = 1; iy <= upcl; iy++) {
            is = m + iy;
            jpntr = head;
            for (int jy = 1; jy <= iy; jy++) {
                js = m + jy;
                temp1 = 0.;
                temp2 = 0.;
                temp3 = 0.;
                temp4 = 0.;
                for (int k = 1; k <= nenter; k++) {
                    k1 = indx2[k];
                    temp1 += wy[k1 + ipntr * wyDim1] * wy[k1 + jpntr * wyDim1];
                    temp2 += ws[k1 + ipntr * wsDim1] * ws[k1 + jpntr * wsDim1];
                }
                for (int k = ileave; k <= n; k++) {
                    k1 = indx2[k];
                    temp3 += wy[k1 + ipntr * wyDim1] * wy[k1 + jpntr * wyDim1];
                    temp4 += ws[k1 + ipntr * wsDim1] * ws[k1 + jpntr * wsDim1];
                }
                wn1[iy + jy * wn1Dim1] = wn1[iy + jy * wn1Dim1] + temp1 - temp3;
                wn1[is + js * wn1Dim1] = wn1[is + js * wn1Dim1] - temp2 + temp4;
                jpntr = jpntr % m + 1;
            }
            ipntr = ipntr % m + 1;
        }
        ipntr = head;
        for (is = m + 1; is <= m + upcl; is++) {
            jpntr = head;
            for (int jy = 1; jy <= upcl; jy++) {
                temp1 = 0.;
                temp3 = 0.;
                for (int k = 1; k <= nenter; k++) {
                    k1 = indx2[k];
                    temp1 += ws[k1 + ipntr * wsDim1] * wy[k1 + jpntr * wyDim1];
                }
                for (int k = ileave; k <= n; k++) {
                    k1 = indx2[k];
                    temp3 += ws[k1 + ipntr * wsDim1] * wy[k1 + jpntr * wyDim1];
                }
                if (is <= jy + m) {
                    wn1[is + jy * wn1Dim1] += temp1 - temp3;
                } else {
                    wn1[is + jy * wn1Dim1] += -temp1 + temp3;
                }
                jpntr = jpntr % m + 1;
            }
            ipntr = ipntr % m + 1;
        }
        if (Boolean.getBoolean("lbfgsb.dump")) {
            System.err.println("JAVA_PRE_ASM wn1_23=" + Double.toHexString(wn1[2 + 3 * wn1Dim1])
                    + " wn12=" + Double.toHexString(wn[1 + 2 * wnDim1])
                    + " wn13=" + Double.toHexString(wn[1 + 3 * wnDim1])
                    + " wn23=" + Double.toHexString(wn[2 + 3 * wnDim1])
                    + " theta=" + Double.toHexString(theta) + " col=" + col);
        }
        m2 = m << 1;
        for (iy = 1; iy <= col; iy++) {
            is = col + iy;
            is1 = m + iy;
            for (int jy = 1; jy <= iy; jy++) {
                js = col + jy;
                js1 = m + jy;
                wn[jy + iy * wnDim1] = wn1[iy + jy * wn1Dim1] / theta;
                wn[js + is * wnDim1] = wn1[is1 + js1 * wn1Dim1] * theta;
            }
            for (int jy = 1; jy <= iy - 1; jy++) {
                wn[jy + is * wnDim1] = -wn1[is1 + jy * wn1Dim1];
            }
            for (int jy = iy; jy <= col; jy++) {
                wn[jy + is * wnDim1] = wn1[is1 + jy * wn1Dim1];
            }
            wn[iy + iy * wnDim1] += sy[iy + iy * syDim1];
        }
        if (Boolean.getBoolean("lbfgsb.dump")) {
            StringBuilder sa = new StringBuilder();
            int cc = col << 1;
            for (int a = 1; a <= cc; a++) {
                for (int b2 = a; b2 <= cc; b2++) {
                    sa.append(' ').append(Double.toHexString(wn[a + b2 * wnDim1]));
                }
            }
            StringBuilder syd = new StringBuilder();
            for (int a = 1; a <= col; a++) {
                syd.append(' ').append(Double.toHexString(sy[a + a * syDim1]));
            }
            System.err.println("JAVA_WN_ASM" + sa + " SYD" + syd + " col=" + col);
        }
        info = dpofaRaw(wn, m2, col);
        if (info != 0) {
            infoH[0] = -1;
            return;
        }
        col2 = col << 1;
        for (int js2 = col + 1; js2 <= col2; js2++) {
            info = dtrslSeg(wn, m2, col, wn, js2 * wnDim1 + 1, 11);
        }
        for (int is2 = col + 1; is2 <= col2; is2++) {
            for (int js2 = is2; js2 <= col2; js2++) {
                wn[is2 + js2 * wnDim1] +=
                        ddot(wn, wn, col, is2 * wnDim1 + 1, js2 * wnDim1 + 1);
            }
        }
        // dpofa on the (col+1..col+col, col+1..col+col) block of wn
        // C: dpofa(&wn[col+1 + (col+1)*wn_dim1], &m2, col, info) — the
        // block's (1,1) sits at logical (col+1, col+1).
        info = dpofaShifted(wn, m2, col, col + 1, col + 1);
        if (info != 0) {
            infoH[0] = -2;
            return;
        }
        if (Boolean.getBoolean("lbfgsb.dump")) {
            StringBuilder s1 = new StringBuilder();
            int c2 = col << 1;
            for (int a = 1; a <= c2; a++) {
                for (int b2 = a; b2 <= c2; b2++) {
                    s1.append(' ').append(Double.toHexString(wn[a + b2 * wnDim1]));
                }
            }
            System.err.println("JAVA_FORMK_WN_UPPER" + s1);
        }
        infoH[0] = info;
    }

    /** dpofa on the n×n block whose (1,1) element is at logical (r0,c0). */
    private int dpofaShifted(double[] a, int lda, int n, int r0, int c0) {
        double[] sub = new double[(n + 2) * (lda + 2)];
        for (int j = 1; j <= n; j++) {
            for (int i = 1; i <= n; i++) {
                sub[i + j * lda] = a[(r0 + i - 1) + (c0 + j - 1) * lda];
            }
        }
        int inf = dpofaRaw(sub, lda, n);
        for (int j = 1; j <= n; j++) {
            for (int i = 1; i <= n; i++) {
                a[(r0 + i - 1) + (c0 + j - 1) * lda] = sub[i + j * lda];
            }
        }
        return inf;
    }

    // ------------------------------------------------------------------
    // formt
    // ------------------------------------------------------------------

    private void formt(int m, double[] wt, double[] sy, double[] ss,
                       int col, double theta, int[] infoH,
                       int syDim1, int ssDim1, int wtDim1) {
        double ddum;
        int k, k1;
        for (int j = 1; j <= col; j++) {
            wt[1 + j * wtDim1] = theta * ss[1 + j * ssDim1];
        }
        for (int i = 2; i <= col; i++) {
            for (int j = i; j <= col; j++) {
                k1 = Math.min(i, j) - 1;
                ddum = 0.;
                for (k = 1; k <= k1; k++) {
                    ddum += sy[i + k * syDim1] * sy[j + k * syDim1]
                            / sy[k + k * syDim1];
                }
                wt[i + j * wtDim1] = ddum + theta * ss[i + j * ssDim1];
            }
        }
        int info = dpofaRaw(wt, m, col);
        if (info != 0) {
            info = -3;
        }
        infoH[0] = info;
    }

    // ------------------------------------------------------------------
    // freev
    // ------------------------------------------------------------------

    private void freev(int n, int[] nfreeH, int[] indx, int[] nenterH, int[] ileaveH,
                       int[] indx2, int[] iwhere, boolean[] wrkH, boolean[] updatdH,
                       boolean[] cnstndH, int[] iterH) {
        int nfree = nfreeH[0];
        int nenter = nenterH[0];
        int ileave = ileaveH[0];
        boolean updatd = updatdH[0];
        boolean cnstnd = cnstndH[0];
        int iter = iterH[0];
        int iact, k;
        nenter = 0;
        ileave = n + 1;
        if (iter > 0 && cnstnd) {
            for (int i = 1; i <= nfree; i++) {
                k = indx[i];
                if (iwhere[k] > 0) {
                    --ileave;
                    indx2[ileave] = k;
                }
            }
            for (int i = nfree + 1; i <= n; i++) {
                k = indx[i];
                if (iwhere[k] <= 0) {
                    ++nenter;
                    indx2[nenter] = k;
                }
            }
        }
        wrkH[0] = ileave < n + 1 || nenter > 0 || updatd;
        nfree = 0;
        iact = n + 1;
        for (int i = 1; i <= n; i++) {
            if (iwhere[i] <= 0) {
                ++nfree;
                indx[nfree] = i;
            } else {
                --iact;
                indx[iact] = i;
            }
        }
        nfreeH[0] = nfree;
        nenterH[0] = nenter;
        ileaveH[0] = ileave;
    }

    // ------------------------------------------------------------------
    // hpsolb
    // ------------------------------------------------------------------

    private static void hpsolb(int n, double[] t, int[] iorder, int iheap) {
        double ddum;
        int i, j, indxin, indxou;
        double out;
        if (iheap == 0) {
            for (int k = 2; k <= n; k++) {
                ddum = t[k];
                indxin = iorder[k];
                i = k;
                while (i > 1) {
                    j = i / 2;
                    if (ddum < t[j]) {
                        t[i] = t[j];
                        iorder[i] = iorder[j];
                        i = j;
                    } else {
                        break;
                    }
                }
                t[i] = ddum;
                iorder[i] = indxin;
            }
        }
        if (n > 1) {
            i = 1;
            out = t[1];
            indxou = iorder[1];
            ddum = t[n];
            indxin = iorder[n];
            while (true) {
                j = i + i;
                if (j <= n - 1) {
                    if (t[j + 1] < t[j]) {
                        ++j;
                    }
                    if (t[j] < ddum) {
                        t[i] = t[j];
                        iorder[i] = iorder[j];
                        i = j;
                        continue;
                    }
                }
                t[i] = ddum;
                iorder[i] = indxin;
                break;
            }
            t[n] = out;
            iorder[n] = indxou;
        }
    }

    // ------------------------------------------------------------------
    // lnsrlb
    // ------------------------------------------------------------------

    private void lnsrlb(int n, double[] l, double[] u, int[] nbd, double[] x,
                        double[] fH, double[] foldH, double[] gdH, double[] gdoldH,
                        double[] g, double[] d, double[] r, double[] t, double[] z,
                        double[] stpH, double[] dnormH, double[] dtdH,
                        double[] xstepH, double[] stpmxH, int[] iterH, int[] ifunH,
                        int[] ibackH, int[] nfgvH, int[] infoH, char[] task,
                        boolean boxed, boolean cnstnd, char[] csave) {
        final double stpmin = 0.;
        final double ftol = .001;
        final double gtol = .9;
        final double xtol = .1;
        double a1, a2;

        if (taskIs(task, "FG_LN")) {
            // goto L556
        } else {
            dtdH[0] = ddot(d, d, n, 1, 1);
            dnormH[0] = StrictMath.sqrt(dtdH[0]);
            stpmxH[0] = 1e10;
            if (cnstnd) {
                if (iterH[0] == 0) {
                    stpmxH[0] = 1.;
                } else {
                    for (int i = 1; i <= n; i++) {
                        a1 = d[i];
                        if (nbd[i] != 0) {
                            if (a1 < 0. && nbd[i] <= 2) {
                                a2 = l[i] - x[i];
                                if (a2 >= 0.) {
                                    stpmxH[0] = 0.;
                                } else if (a1 * stpmxH[0] < a2) {
                                    stpmxH[0] = a2 / a1;
                                }
                            } else if (a1 > 0. && nbd[i] >= 2) {
                                a2 = u[i] - x[i];
                                if (a2 <= 0.) {
                                    stpmxH[0] = 0.;
                                } else if (a1 * stpmxH[0] > a2) {
                                    stpmxH[0] = a2 / a1;
                                }
                            }
                        }
                    }
                }
            }
            if (iterH[0] == 0 && !boxed) {
                stpH[0] = Math.min(1. / dnormH[0], stpmxH[0]);
            } else {
                stpH[0] = 1.;
            }
            dcopy(x, t, n, 1, 1);
            dcopy(g, r, n, 1, 1);
            foldH[0] = fH[0];
            ifunH[0] = 0;
            ibackH[0] = 0;
            setTask(csave, "START");
        }
        // L556:
        gdH[0] = ddot(g, d, n, 1, 1);
        if (ifunH[0] == 0) {
            gdoldH[0] = gdH[0];
            if (gdH[0] >= 0.) {
                infoH[0] = -4;
                return;
            }
        }
        dcsrch(fH, gdH, stpH, ftol, gtol, xtol, stpmin, stpmxH[0], csave);
        xstepH[0] = stpH[0] * dnormH[0];
        String cs = taskStr(csave);
        if (Boolean.getBoolean("lbfgsb.trace")) {
            StringBuilder xs3 = new StringBuilder();
            StringBuilder ds3 = new StringBuilder();
            StringBuilder ts3 = new StringBuilder();
            for (int i = 1; i <= n; i++) {
                xs3.append(String.format(" %.6g", x[i]));
                ds3.append(String.format(" %.6g", d[i]));
                ts3.append(String.format(" %.6g", t[i]));
            }
            System.err.println("  LNSRLB-after x=" + xs3);
            System.err.println("               d=" + ds3);
            System.err.println("               t=" + ts3 + " stp=" + stpH[0]
                    + " csave=" + cs);
        }
        if (Boolean.getBoolean("lbfgsb.trace")) {
            System.err.println("  LNSRLB ifun=" + ifunH[0] + " stp=" + stpH[0]
                    + " f=" + fH[0] + " gd=" + gdH[0] + " csave=" + cs
                    + " info=" + infoH[0]);
        }
        if (!cs.startsWith("CONV") && !cs.startsWith("WARN")) {
            setTask(task, "FG_LNSRCH");
            ++ifunH[0];
            ++nfgvH[0];
            ibackH[0] = ifunH[0] - 1;
            if (stpH[0] == 1.) {
                dcopy(z, x, n, 1, 1);
            } else {
                for (int i = 1; i <= n; i++) {
                    x[i] = stpH[0] * d[i] + t[i];
                }
            }
        } else {
            setTask(task, "NEW_X");
        }
    }

    // ------------------------------------------------------------------
    // dcsrch / dcstep
    // ------------------------------------------------------------------

    private void dcsrch(double[] fH, double[] gH, double[] stpH,
                        double ftol, double gtol, double xtol,
                        double stpmin, double stpmax, char[] task) {
        double fp = fH[0], gp = gH[0], stp = stpH[0];
        double ftest, fm, gm, fxm, fym, gxm, gym;

        if (taskIs(task, "START")) {
            if (stp < stpmin) setTask(task, "ERROR: STP .LT. STPMIN");
            if (stp > stpmax) setTask(task, "ERROR: STP .GT. STPMAX");
            if (gp >= 0.) setTask(task, "ERROR: INITIAL G .GE. ZERO");
            if (ftol < 0.) setTask(task, "ERROR: FTOL .LT. ZERO");
            if (gtol < 0.) setTask(task, "ERROR: GTOL .LT. ZERO");
            if (xtol < 0.) setTask(task, "ERROR: XTOL .LT. ZERO");
            if (stpmin < 0.) setTask(task, "ERROR: STPMIN .LT. ZERO");
            if (stpmax < stpmin) setTask(task, "ERROR: STPMAX .LT. STPMIN");
            if (taskIs(task, "ERROR")) {
                fH[0] = fp; gH[0] = gp; stpH[0] = stp;
                return;
            }
            dcBrackt = false;
            dcStage = 1;
            dcFinit = fp;
            dcGinit = gp;
            dcGtest = ftol * dcGinit;
            dcWidth = stpmax - stpmin;
            dcWidth1 = dcWidth / .5;
            dcStx = 0.; dcFx = dcFinit; dcGx = dcGinit;
            dcSty = 0.; dcFy = dcFinit; dcGy = dcGinit;
            dcStmin = 0.;
            dcStmax = stp + stp * 4.;
            setTask(task, "FG");
            fH[0] = fp; gH[0] = gp; stpH[0] = stp;
            return;
        }
        ftest = dcFinit + stp * dcGtest;
        if (dcStage == 1 && fp <= ftest && gp >= 0.) {
            dcStage = 2;
        }
        if (dcBrackt && (stp <= dcStmin || stp >= dcStmax)) {
            setTask(task, "WARNING: ROUNDING ERRORS PREVENT PROGRESS");
        }
        if (dcBrackt && dcStmax - dcStmin <= xtol * dcStmax) {
            setTask(task, "WARNING: XTOL TEST SATISFIED");
        }
        if (stp == stpmax && fp <= ftest && gp <= dcGtest) {
            setTask(task, "WARNING: STP = STPMAX");
        }
        if (stp == stpmin && (fp > ftest || gp >= dcGtest)) {
            setTask(task, "WARNING: STP = STPMIN");
        }
        if (fp <= ftest && Math.abs(gp) <= gtol * (-dcGinit)) {
            setTask(task, "CONVERGENCE");
        }
        String tt = taskStr(task);
        if (tt.startsWith("WARN") || tt.startsWith("CONV")) {
            fH[0] = fp; gH[0] = gp; stpH[0] = stp;
            return;
        }
        if (dcStage == 1 && fp <= dcFx && fp > ftest) {
            fm = fp - stp * dcGtest;
            fxm = dcFx - dcStx * dcGtest;
            fym = dcFy - dcSty * dcGtest;
            gm = gp - dcGtest;
            gxm = dcGx - dcGtest;
            gym = dcGy - dcGtest;
            double[] stxH = {dcStx}, fxmH = {fxm}, gxmH = {gxm};
            double[] styH = {dcSty}, fymH = {fym}, gymH = {gym};
            double[] stp2 = {stp}, fm2 = {fm}, gm2 = {gm};
            boolean[] brackt2 = {dcBrackt};
            double[] smin2 = {dcStmin}, smax2 = {dcStmax};
            dcstep(stxH, fxmH, gxmH, styH, fymH, gymH, stp2, fm2, gm2,
                    brackt2, smin2, smax2);
            dcStx = stxH[0]; dcSty = styH[0];
            dcStmin = smin2[0]; dcStmax = smax2[0];
            dcBrackt = brackt2[0];
            dcFx = fxmH[0] + dcStx * dcGtest;
            dcFy = fymH[0] + dcSty * dcGtest;
            dcGx = gxmH[0] + dcGtest;
            dcGy = gymH[0] + dcGtest;
            stp = stp2[0];
        } else {
            double[] stxH = {dcStx}, fxH = {dcFx}, gxH = {dcGx};
            double[] styH = {dcSty}, fyH = {dcFy}, gyH = {dcGy};
            double[] stp2 = {stp}, fp2 = {fp}, gp2 = {gp};
            boolean[] brackt2 = {dcBrackt};
            double[] smin2 = {dcStmin}, smax2 = {dcStmax};
            dcstep(stxH, fxH, gxH, styH, fyH, gyH, stp2, fp2, gp2,
                    brackt2, smin2, smax2);
            dcStx = stxH[0]; dcFx = fxH[0]; dcGx = gxH[0];
            dcSty = styH[0]; dcFy = fyH[0]; dcGy = gyH[0];
            dcBrackt = brackt2[0];
            dcStmin = smin2[0]; dcStmax = smax2[0];
            stp = stp2[0];
            fp = fp2[0]; gp = gp2[0];
        }
        if (dcBrackt) {
            if (Math.abs(dcSty - dcStx) >= dcWidth1 * .66) {
                stp = dcStx + (dcSty - dcStx) * .5;
            }
            dcWidth1 = dcWidth;
            dcWidth = Math.abs(dcSty - dcStx);
        }
        if (dcBrackt) {
            dcStmin = Math.min(dcStx, dcSty);
            dcStmax = Math.max(dcStx, dcSty);
        } else {
            dcStmin = stp + (stp - dcStx) * 1.1;
            dcStmax = stp + (stp - dcStx) * 4.;
        }
        if (stp < stpmin) {
            stp = stpmin;
        }
        if (stp > stpmax) {
            stp = stpmax;
        }
        if ((dcBrackt && (stp <= dcStmin || stp >= dcStmax))
                || (dcBrackt && (dcStmax - dcStmin <= xtol * dcStmax))) {
            stp = dcStx;
        }
        setTask(task, "FG");
        fH[0] = fp; gH[0] = gp; stpH[0] = stp;
    }

    private static void dcstep(double[] stxH, double[] fxH, double[] dxH,
                               double[] styH, double[] fyH, double[] dyH,
                               double[] stpH, double[] fpH, double[] dpH,
                               boolean[] bracktH, double[] stpminH, double[] stpmaxH) {
        double stx = stxH[0], fx = fxH[0], dx = dxH[0];
        double sty = styH[0], fy = fyH[0], dy = dyH[0];
        double stp = stpH[0], fp = fpH[0], dp = dpH[0];
        double stpmin = stpminH[0], stpmax = stpmaxH[0];
        boolean brackt = bracktH[0];
        double sgnd, stpc = 0, stpf, stpq, p, q, gamm, r, s, th;

        sgnd = dp * (dx / Math.abs(dx));
        if (fp > fx) {
            th = (fx - fp) * 3. / (stp - stx) + dx + dp;
            s = Math.max(Math.abs(th), Math.max(Math.abs(dx), Math.abs(dp)));
            double d1 = th / s;
            gamm = s * StrictMath.sqrt(d1 * d1 - dx / s * (dp / s));
            if (stp < stx) {
                gamm = -gamm;
            }
            p = gamm - dx + th;
            q = gamm - dx + gamm + dp;
            r = p / q;
            stpc = stx + r * (stp - stx);
            stpq = stx + dx / ((fx - fp) / (stp - stx) + dx) / 2. * (stp - stx);
            if (Math.abs(stpc - stx) < Math.abs(stpq - stx)) {
                stpf = stpc;
            } else {
                stpf = stpc + (stpq - stpc) / 2.;
            }
            brackt = true;
        } else if (sgnd < 0.) {
            th = (fx - fp) * 3. / (stp - stx) + dx + dp;
            s = Math.max(Math.abs(th), Math.max(Math.abs(dx), Math.abs(dp)));
            double d1 = th / s;
            gamm = s * StrictMath.sqrt(d1 * d1 - dx / s * (dp / s));
            if (stp > stx) {
                gamm = -gamm;
            }
            p = gamm - dp + th;
            q = gamm - dp + gamm + dx;
            r = p / q;
            stpc = stp + r * (stx - stp);
            stpq = stp + dp / (dp - dx) * (stx - stp);
            if (Math.abs(stpc - stp) > Math.abs(stpq - stp)) {
                stpf = stpc;
            } else {
                stpf = stpq;
            }
            brackt = true;
        } else if (Math.abs(dp) < Math.abs(dx)) {
            th = (fx - fp) * 3. / (stp - stx) + dx + dp;
            s = Math.max(Math.abs(th), Math.max(Math.abs(dx), Math.abs(dp)));
            double d1 = th / s;
            d1 = d1 * d1 - dx / s * (dp / s);
            gamm = d1 < 0 ? 0. : s * StrictMath.sqrt(d1);
            if (stp > stx) {
                gamm = -gamm;
            }
            p = gamm - dp + th;
            q = gamm + (dx - dp) + gamm;
            r = p / q;
            if (r < 0. && gamm != 0.) {
                stpc = stp + r * (stx - stp);
            } else if (stp > stx) {
                stpc = stpmax;
            } else {
                stpc = stpmin;
            }
            stpq = stp + dp / (dp - dx) * (stx - stp);
            if (brackt) {
                if (Math.abs(stpc - stp) < Math.abs(stpq - stp)) {
                    stpf = stpc;
                } else {
                    stpf = stpq;
                }
                double d2 = stp + (sty - stp) * .66;
                if (stp > stx) {
                    stpf = Math.min(d2, stpf);
                } else {
                    stpf = Math.max(d2, stpf);
                }
            } else {
                if (Math.abs(stpc - stp) > Math.abs(stpq - stp)) {
                    stpf = stpc;
                } else {
                    stpf = stpq;
                }
                stpf = Math.min(stpmax, stpf);
                stpf = Math.max(stpmin, stpf);
            }
        } else {
            if (brackt) {
                th = (fp - fy) * 3. / (sty - stp) + dy + dp;
                s = Math.max(Math.abs(th), Math.max(Math.abs(dy), Math.abs(dp)));
                double d1 = th / s;
                gamm = s * StrictMath.sqrt(d1 * d1 - dy / s * (dp / s));
                if (stp > sty) {
                    gamm = -gamm;
                }
                p = gamm - dp + th;
                q = gamm - dp + gamm + dy;
                r = p / q;
                stpc = stp + r * (sty - stp);
                stpf = stpc;
            } else if (stp > stx) {
                stpf = stpmax;
            } else {
                stpf = stpmin;
            }
        }
        if (fp > fx) {
            sty = stp;
            fy = fp;
            dy = dp;
        } else {
            if (sgnd < 0.) {
                sty = stx;
                fy = fx;
                dy = dx;
            }
            stx = stp;
            fx = fp;
            dx = dp;
        }
        stp = stpf;
        stxH[0] = stx; fxH[0] = fx; dxH[0] = dx;
        styH[0] = sty; fyH[0] = fy; dyH[0] = dy;
        stpH[0] = stp; fpH[0] = fp; dpH[0] = dp;
        bracktH[0] = brackt;
    }

    // ------------------------------------------------------------------
    // matupd
    // ------------------------------------------------------------------

    private void matupd(int n, int m, double[] ws, double[] wy, double[] sy,
                        double[] ss, double[] d, double[] r, int[] itailH,
                        int[] iupdatH, int[] colH, int[] headH, double[] thetaH,
                        double rr, double dr, double stp, double dtd,
                        int wyDim1, int syDim1, int ssDim1) {
        int col = colH[0], head = headH[0], itail = itailH[0], iupdat = iupdatH[0];
        double theta = thetaH[0];
        int pointr;
        if (iupdat <= m) {
            col = iupdat;
            itail = (head + iupdat - 2) % m + 1;
        } else {
            itail = itail % m + 1;
            head = head % m + 1;
        }
        // ws Column itail: ws(1..n, itail) — dcopy(n, d, 1, &ws[itail*dim+1], 1)
        // C: dcopy(n, d, 1, &ws[itail*ws_dim1 + 1], 1) — column itail base
        dcopy(d, ws, n, 1, itail * wyDim1 + 1);
        dcopy(r, wy, n, 1, itail * wyDim1 + 1);
        theta = rr / dr;
        if (iupdat > m) {
            for (int j = 1; j <= col - 1; j++) {
                for (int i = 1; i <= j; i++) {
                    ss[i + j * ssDim1] = ss[i + 1 + (j + 1) * ssDim1];
                }
                for (int i = j; i <= col - 1; i++) {
                    sy[i + j * syDim1] = sy[i + 1 + (j + 1) * syDim1];
                }
            }
        }
        pointr = head;
        for (int j = 1; j <= col - 1; j++) {
            double s = 0.0;
            for (int i = 0; i < n; i++) {
                s += d[1 + i] * wy[pointr * wyDim1 + 1 + i];
            }
            sy[col + j * syDim1] = s;
            s = 0.0;
            for (int i = 0; i < n; i++) {
                s += ws[pointr * wyDim1 + 1 + i] * d[1 + i];
            }
            ss[j + col * ssDim1] = s;
            pointr = pointr % m + 1;
        }
        if (stp == 1.) {
            ss[col + col * ssDim1] = dtd;
        } else {
            ss[col + col * ssDim1] = stp * stp * dtd;
        }
        sy[col + col * syDim1] = dr;
        colH[0] = col; headH[0] = head; itailH[0] = itail; thetaH[0] = theta;
    }

    // ------------------------------------------------------------------
    // projgr
    // ------------------------------------------------------------------

    private void projgr(int n, double[] l, double[] u, int[] nbd, double[] x,
                        double[] g) {
        double gi;
        sbgnrm = 0.;
        for (int i = 0; i < n; i++) {
            gi = g[i + 1];
            if (nbd[i + 1] != 0) {
                if (gi < 0.) {
                    if (nbd[i + 1] >= 2) {
                        if (gi < (x[i + 1] - u[i + 1])) {
                            gi = x[i + 1] - u[i + 1];
                        }
                    }
                } else {
                    if (nbd[i + 1] <= 2) {
                        if (gi > (x[i + 1] - l[i + 1])) {
                            gi = x[i + 1] - l[i + 1];
                        }
                    }
                }
            }
            if (sbgnrm < Math.abs(gi)) {
                sbgnrm = Math.abs(gi);
            }
        }
    }

    // ------------------------------------------------------------------
    // subsm
    // ------------------------------------------------------------------

    private void subsm(int n, int m, int nsub, int[] ind,
                       double[] l, double[] u, int[] nbd, double[] x,
                       double[] d, double[] ws, double[] wy, double theta,
                       int col, int head, int[] iwordH, double[] wv,
                       double[] wn, int[] infoH, int wyDim1, int wnDim1) {
        double alpha, dk, temp1, temp2;
        int k, m2, js, pointr, ibd = 0, col2, ns;
        int info = infoH[0];
        int iword = iwordH[0];
        ns = nsub;
        if (ns <= 0) {
            return;
        }
        pointr = head;
        for (int i = 1; i <= col; i++) {
            temp1 = 0.;
            temp2 = 0.;
            for (int j = 1; j <= ns; j++) {
                k = ind[j];
                temp1 += wy[k + pointr * wyDim1] * d[j];
                temp2 += ws[k + pointr * wyDim1] * d[j];
            }
            wv[i] = temp1;
            wv[col + i] = theta * temp2;
            pointr = pointr % m + 1;
        }
        m2 = m << 1;
        col2 = col << 1;
        info = dtrslSeg(wn, m2, col2, wv, 1, 11);
        if (info != 0) {
            infoH[0] = info; iwordH[0] = iword;
            return;
        }
        for (int i = 1; i <= col; i++) {
            wv[i] = -wv[i];
        }
        info = dtrslSeg(wn, m2, col2, wv, 1, 1);
        if (info != 0) {
            infoH[0] = info; iwordH[0] = iword;
            return;
        }
        pointr = head;
        for (int jy = 1; jy <= col; jy++) {
            js = col + jy;
            for (int i = 1; i <= ns; i++) {
                k = ind[i];
                d[i] += (wy[k + pointr * wyDim1] * wv[jy] / theta
                        + ws[k + pointr * wyDim1] * wv[js]);
            }
            pointr = pointr % m + 1;
        }
        for (int i = 1; i <= ns; i++) {
            d[i] /= theta;
        }
        alpha = 1.;
        temp1 = alpha;
        for (int i = 1; i <= ns; i++) {
            k = ind[i];
            dk = d[i];
            if (nbd[k] != 0) {
                if (dk < 0. && nbd[k] <= 2) {
                    temp2 = l[k] - x[k];
                    if (temp2 >= 0.) {
                        temp1 = 0.;
                    } else if (dk * alpha < temp2) {
                        temp1 = temp2 / dk;
                    }
                } else if (dk > 0. && nbd[k] >= 2) {
                    temp2 = u[k] - x[k];
                    if (temp2 <= 0.) {
                        temp1 = 0.;
                    } else if (dk * alpha > temp2) {
                        temp1 = temp2 / dk;
                    }
                }
                if (temp1 < alpha) {
                    alpha = temp1;
                    ibd = i;
                }
            }
        }
        if (alpha < 1.) {
            dk = d[ibd];
            k = ind[ibd];
            if (dk > 0.) {
                x[k] = u[k];
                d[ibd] = 0.;
            } else if (dk < 0.) {
                x[k] = l[k];
                d[ibd] = 0.;
            }
        }
        for (int i = 1; i <= ns; i++) {
            x[ind[i]] += alpha * d[i];
        }
        iword = (alpha < 1.) ? 1 : 0;
        if (Boolean.getBoolean("lbfgsb.dump")) {
            StringBuilder s1 = new StringBuilder();
            for (int q = 1; q <= ns; q++) s1.append(' ').append(Double.toHexString(d[q]));
            StringBuilder s2 = new StringBuilder();
            for (int q = 1; q <= n; q++) s2.append(' ').append(Double.toHexString(x[q]));
            System.err.println("JAVA_SUBSM_D" + s1);
            System.err.println("JAVA_SUBSM_X" + s2);
        }
        infoH[0] = info; iwordH[0] = iword;
    }
}
