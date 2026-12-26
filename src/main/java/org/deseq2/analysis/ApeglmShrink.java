package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.math.ArmaLapack;
import org.deseq2.math.GlibcExp;
import org.deseq2.math.GlibcLog;
import org.deseq2.math.GlibcLog1p;
import org.deseq2.math.X87Sum;

/**
 * DESeq2 1.34 lfcShrink(type="apeglm", apeAdapt=TRUE, apeMethod="nbinomCR").
 * Adaptation consumes the unshrunken MLE and SE, in natural-log units.
 *
 * <p>The numerical procedure matters, not just the posterior's argmin:
 * apeglm 1.16 uses two scaled L-BFGS fits, retains the FIRST fit, and refits
 * it with R's BFGS if the starts disagree or the Hessian gives nonpositive
 * variances. R optimHess takes CENTRAL differences of the analytic gradient
 * with ndeps=0.001. Replacing that by forward differences or an analytic
 * Hessian changes the reported SD, particularly when prior.scale=0.001.
 *
 * <p>Optimizer settings follow the installed RcppNumerical 0.7/LBFGSpp
 * Nocedal-Wright line search (memory 6, past 1, eps_f=eps_g=1e-8).
 * The fallback and root stopping rules follow R 4.1.2 vmmin and R_zeroin2.
 */
/*
 * The L-BFGS and Nocedal-Wright routines below are Java adaptations of LBFGSpp.
 * Copyright (C) 2016-2026 Yixuan Qiu <yixuan.qiu@cos.name>
 * Copyright (C) 2016-2026 Dirk Toewe <DirkToewe@GoogleMail.com>
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
 * of the Software, and to permit persons to whom the Software is furnished to do
 * so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */
public final class ApeglmShrink {
    private ApeglmShrink() { }

    /** apeglm::priorVar, including stats::uniroot's default stopping rule. */
    public static double priorVar(double[] lfcLn, double[] seLn) {
        if (lfcLn.length != seLn.length) {
            throw new IllegalArgumentException("MLE and SE lengths differ");
        }
        java.util.function.DoubleUnaryOperator objective = a -> {
            double[] numerator = new double[lfcLn.length];
            double[] denominator = new double[lfcLn.length];
            for (int i = 0; i < lfcLn.length; i++) {
                // R removes rows on is.na(mle[,1]), not on is.na(mle[,2]).
                if (Double.isNaN(lfcLn[i])) continue;
                double d = seLn[i] * seLn[i];
                double s = lfcLn[i] * lfcLn[i];
                double ad = a + d;
                double weight = 1.0 / (2.0 * (ad * ad));
                numerator[i] = (s - d) * weight;
                denominator[i] = weight;
            }
            return X87Sum.sum(numerator) / X87Sum.sum(denominator) - a;
        };
        double a = 0.001 * 0.001, b = 20.0 * 20.0;
        double fa = objective.applyAsDouble(a);
        if (fa < 0.0 || fa == 0.0) return a;
        double fb = objective.applyAsDouble(b);
        if (!Double.isFinite(fa) || !Double.isFinite(fb) || fa * fb > 0.0) {
            throw new IllegalArgumentException("apeglm prior variance root is not bracketed");
        }
        if (fb == 0.0) return b;
        double c = a, fc = fa;
        // .Machine$double.eps^0.25. Solving to machine precision instead is
        // NOT equivalent to R's estimator, even if it finds a better root.
        final double tolerance = 0x1.0p-13;
        for (int iteration = 0; iteration <= 1000; iteration++) {
            double previousStep = b - a;
            if (Math.abs(fc) < Math.abs(fb)) {
                a = b; b = c; c = a;
                fa = fb; fb = fc; fc = fa;
            }
            double actualTolerance = 2.0 * Math.ulp(1.0) * Math.abs(b) + tolerance / 2.0;
            double step = (c - b) / 2.0;
            if (Math.abs(step) <= actualTolerance || fb == 0.0) return b;
            if (Math.abs(previousStep) >= actualTolerance && Math.abs(fa) > Math.abs(fb)) {
                double cb = c - b, q, numerator;
                if (a == c) {
                    double t = fb / fa;
                    numerator = cb * t;
                    q = 1.0 - t;
                } else {
                    q = fa / fc;
                    double t1 = fb / fc, t2 = fb / fa;
                    numerator = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1.0));
                    q = (q - 1.0) * (t1 - 1.0) * (t2 - 1.0);
                }
                if (numerator > 0.0) q = -q;
                else numerator = -numerator;
                if (numerator < 0.75 * cb * q - Math.abs(actualTolerance * q) / 2.0
                        && numerator < Math.abs(previousStep * q / 2.0)) {
                    step = numerator / q;
                }
            }
            if (Math.abs(step) < actualTolerance) {
                step = step > 0.0 ? actualTolerance : -actualTolerance;
            }
            a = b; fa = fb;
            b += step; fb = objective.applyAsDouble(b);
            if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {
                c = a; fc = fa;
            }
        }
        throw new IllegalStateException("apeglm prior variance root did not converge");
    }

    public static class ApeResult {
        public double lfc;
        public double lfcSE;
    }

    /** Shrink a coefficient of an unweighted NB model with size-factor offsets. */
    public static ApeResult shrink(int[] counts, RealMatrix design,
                                   double[] sizeFactors, double alpha,
                                   int coef, double priorScale) {
        ApeResult result = new ApeResult();
        boolean nonzero = false;
        for (int count : counts) nonzero |= count != 0;
        if (!nonzero) {
            // apeglm restores NA rows before DESeq2 multiplies both fields by log2(e).
            result.lfc = org.deseq2.math.RDpq.QUIET_NA_REAL;
            result.lfcSE = org.deseq2.math.RDpq.QUIET_NA_REAL;
            return result;
        }
        Posterior posterior = new Posterior(counts, design, sizeFactors, alpha, coef, priorScale);
        Fit first = lbfgs(posterior, 1.0);
        Fit second = lbfgs(posterior, -1.0);
        double delta = 0.0;
        for (int j = 0; j < first.beta.length; j++) {
            delta = Math.max(delta, Math.abs(first.beta[j] - second.beta[j]));
        }
        double[] beta = first.beta;
        double[] variances = null;
        if (first.converged && delta <= 0.01) {
            variances = variances(posterior.hessian(beta));
        }
        if (!positive(variances)) {
            beta = bfgs(posterior, beta);
            variances = variances(posterior.hessian(beta));
        }
        final double log2e = 1.0 / StrictMath.log(2.0);
        result.lfc = beta[coef] * log2e;
        // An unusable covariance after the retry leaves fit$sd missing, even
        // for a nonzero gene. The log2(e) conversion quiets R's NA payload.
        result.lfcSE = positive(variances) ? StrictMath.sqrt(variances[coef]) * log2e
                : org.deseq2.math.RDpq.QUIET_NA_REAL;
        return result;
    }

    private static boolean positive(double[] values) {
        if (values == null) return false;
        for (double v : values) if (!(v > 0.0) || !Double.isFinite(v)) return false;
        return true;
    }

    private static double[] variances(double[][] hessian) {
        // apeglm stores the log-posterior Hessian and uses -solve(H).
        // R solve.default solves against the identity with LAPACK DGESV.
        int p = hessian.length;
        double[][] logHessian = new double[p][p];
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) logHessian[i][j] = -hessian[i][j];
        }
        double[][] inverse = ArmaLapack.dgesvInverse(logHessian);
        if (inverse == null) return null;
        double[] result = new double[p];
        for (int i = 0; i < p; i++) result[i] = -inverse[i][i];
        return result;
    }

    private static final class Posterior {
        final int[] counts;
        final double[][] design;
        final double[] offset;
        final double[] packetResidual;
        final double size, s2, cnst;
        final int p, coef;

        Posterior(int[] counts, RealMatrix design, double[] sf, double alpha, int coef, double scale) {
            this.counts = counts;
            this.design = design.getData();
            this.p = design.getColumnDimension();
            this.coef = coef;
            this.size = 1.0 / alpha;
            this.s2 = scale * scale;
            offset = new double[sf.length];
            packetResidual = new double[counts.length];
            for (int i = 0; i < sf.length; i++) offset[i] = GlibcLog.log(sf[i]);
            cnst = Math.max(1.0, evaluate(new double[p], new double[p], false));
        }

        /** R nbinomFn/Gr, or C++'s scaled kernel for the L-BFGS stage. */
        double evaluate(double[] beta, double[] gradient, boolean scaled) {
            java.util.Arrays.fill(gradient, 0.0);
            double[] terms = new double[counts.length];
            for (int i = 0; i < counts.length; i++) {
                double xb = 0.0;
                for (int j = 0; j < p; j++) xb += design[i][j] * beta[j];
                double eta = xb + offset[i];
                // Eigen evaluates full packets with pexp, leaving any scalar
                // tail (and the R vmmin/optimHess calls) on libm exp.
                double ex = scaled && i < (counts.length & ~1)
                        ? ApeglmEigenMath.expPacketLane(eta) : GlibcExp.exp(eta);
                double a = counts[i] + size, b = size + ex;
                terms[i] = counts[i] * xb - a * GlibcLog.log(b);
                // Eigen's kernel multiplies by b.inverse(); R uses division.
                double residual = counts[i] - (scaled ? a * ex * (1.0 / b) : a * ex / b);
                if (scaled) {
                    packetResidual[i] = residual;
                } else {
                    for (int j = 0; j < p; j++) gradient[j] -= design[i][j] * residual;
                }
            }
            if (scaled) {
                ApeglmEigenMath.negativeTransposeProduct(design, packetResidual, gradient);
            }
            double prior = 0.0;
            for (int j = 0; j < p; j++) {
                double priorGradient;
                if (j == coef) {
                    prior += GlibcLog1p.log1p(beta[j] * beta[j] / s2);
                    priorGradient = 2.0 * beta[j] / (s2 + beta[j] * beta[j]);
                } else {
                    prior += beta[j] * beta[j] / (2.0 * 225.0);
                    priorGradient = beta[j] / 225.0;
                }
                gradient[j] = scaled ? gradient[j] / cnst + priorGradient / cnst
                        : gradient[j] + priorGradient;
            }
            double sum = scaled ? eigenSum(terms) : X87Sum.sum(terms);
            return scaled ? -sum / cnst + prior / cnst + 10.0 : -sum + prior;
        }

        double[][] hessian(double[] beta) {
            double[][] h = new double[p][p];
            double[] point = beta.clone(), plus = new double[p], minus = new double[p];
            for (int j = 0; j < p; j++) {
                // Preserve optimhess's +eps, -2*eps, +eps arithmetic too.
                point[j] += 0.001;
                evaluate(point, plus, false);
                point[j] -= 2.0 * 0.001;
                evaluate(point, minus, false);
                for (int i = 0; i < p; i++) h[j][i] = (plus[i] - minus[i]) / (2.0 * 0.001);
                point[j] += 0.001;
            }
            for (int i = 0; i < p; i++) {
                for (int j = i + 1; j < p; j++) {
                    double average = 0.5 * (h[i][j] + h[j][i]);
                    h[i][j] = average;
                    h[j][i] = average;
                }
            }
            return h;
        }
    }

    // Eigen's SSE2 reduction of a contiguous dynamic double vector.
    private static double eigenSum(double[] values) {
        int size = values.length, aligned = size - size % 2;
        if (aligned == 0) return values[0];
        double a0 = values[0], a1 = values[1];
        int i = 2;
        if (aligned >= 4) {
            double b0 = values[2], b1 = values[3];
            for (i = 4; i + 3 < aligned; i += 4) {
                a0 += values[i]; a1 += values[i + 1];
                b0 += values[i + 2]; b1 += values[i + 3];
            }
            a0 += b0; a1 += b1;
        }
        for (; i < aligned; i += 2) { a0 += values[i]; a1 += values[i + 1]; }
        double sum = a0 + a1;
        for (; i < size; i++) sum += values[i];
        return sum;
    }

    private static double dot(double[] a, double[] b) {
        double[] products = new double[a.length];
        for (int i = 0; i < a.length; i++) products[i] = a[i] * b[i];
        return eigenSum(products);
    }

    private static double norm(double[] a) { return StrictMath.sqrt(dot(a, a)); }

    private static final class Fit {
        double[] beta, gradient;
        double value;
        boolean converged = true;
        Fit(double[] beta, double[] gradient, double value) {
            this.beta = beta; this.gradient = gradient; this.value = value;
        }
    }

    /** L-BFGS with the Nocedal-Wright strong Wolfe search used by RcppNumerical. */
    private static Fit lbfgs(Posterior posterior, double sign) {
        int n = posterior.p;
        double[] beta = new double[n], gradient = new double[n];
        for (int j = 0; j < n; j++) beta[j] = (j % 2 == 0 ? 0.1 : -0.1) * sign;
        Fit fit = new Fit(beta, gradient, posterior.evaluate(beta, gradient, true));
        if (norm(gradient) <= 1e-8 || norm(gradient) <= 1e-8 * norm(beta)) return fit;
        double[] direction = new double[n];
        for (int j = 0; j < n; j++) direction[j] = -gradient[j];
        double step = 1.0 / norm(direction);
        double[][] s = new double[6][n], y = new double[6][n];
        double[] ys = new double[6], alpha = new double[6];
        int pointer = 0, history = 0;
        double theta = 1.0;
        for (int iteration = 1; iteration <= 300; iteration++) {
            double[] previous = fit.beta.clone(), oldGradient = fit.gradient.clone();
            double oldValue = fit.value;
            if (!lineSearch(posterior, fit, direction, step)) {
                fit.converged = false;
                return fit;
            }
            double gradientNorm = norm(fit.gradient);
            if (gradientNorm <= 1e-8 || gradientNorm <= 1e-8 * norm(fit.beta)
                    || Math.abs(oldValue - fit.value) <= 1e-8 * Math.max(1.0,
                            Math.max(Math.abs(oldValue), Math.abs(fit.value)))) return fit;
            if (iteration == 300) return fit; // RcppNumerical reports status 0 at maxit.
            double[] change = new double[n], gradientChange = new double[n];
            for (int j = 0; j < n; j++) {
                change[j] = fit.beta[j] - previous[j];
                gradientChange[j] = fit.gradient[j] - oldGradient[j];
            }
            double sy = dot(change, gradientChange), yy = dot(gradientChange, gradientChange);
            if (sy > Math.ulp(1.0) * yy) {
                s[pointer] = change; y[pointer] = gradientChange; ys[pointer] = sy;
                theta = yy / sy;
                pointer = (pointer + 1) % 6;
                history = Math.min(6, history + 1);
            }
            for (int j = 0; j < n; j++) direction[j] = -fit.gradient[j];
            int index = pointer;
            for (int i = 0; i < history; i++) {
                index = (index + 5) % 6;
                alpha[index] = dot(s[index], direction) / ys[index];
                for (int j = 0; j < n; j++) direction[j] -= alpha[index] * y[index][j];
            }
            for (int j = 0; j < n; j++) direction[j] /= theta;
            for (int i = 0; i < history; i++) {
                double correction = dot(y[index], direction) / ys[index];
                for (int j = 0; j < n; j++) direction[j] += (alpha[index] - correction) * s[index][j];
                index = (index + 1) % 6;
            }
            step = 1.0;
        }
        return fit;
    }

    private static void trial(Posterior posterior, Fit fit, double[] base, double[] direction, double step) {
        for (int j = 0; j < base.length; j++) fit.beta[j] = base[j] + step * direction[j];
        fit.value = posterior.evaluate(fit.beta, fit.gradient, true);
    }

    private static boolean lineSearch(Posterior posterior, Fit fit, double[] direction, double step) {
        double initialValue = fit.value, initialDerivative = dot(fit.gradient, direction);
        if (!(step > 0.0) || initialDerivative > 0.0) return false;
        double[] base = fit.beta.clone(), lowBeta = base.clone(), lowGradient = fit.gradient.clone();
        double decrease = 1e-4 * initialDerivative, curvature = -0.9 * initialDerivative;
        double low = 0.0, lowValue = initialValue, lowDerivative = initialDerivative;
        double high, highValue;
        int iteration = 0;
        for (;;) {
            trial(posterior, fit, base, direction, step);
            double derivative = dot(fit.gradient, direction);
            if (fit.value - initialValue > step * decrease || (low > 0.0 && fit.value >= lowValue)) {
                high = step; highValue = fit.value;
                break;
            }
            if (Math.abs(derivative) <= curvature) return true;
            high = low; highValue = lowValue;
            low = step; lowValue = fit.value; lowDerivative = derivative;
            lowBeta = fit.beta.clone(); lowGradient = fit.gradient.clone();
            if (derivative >= 0.0) break;
            if (++iteration >= 100) return true;
            step *= 2.0;
        }
        for (;;) {
            double difference = highValue - lowValue, distance = high - low;
            double middle = (high + low) / 2.0;
            step = (difference * low - middle * distance * lowDerivative)
                    / (difference - distance * lowDerivative);
            if (!Double.isFinite(step) || step <= Math.min(low, high) || step >= Math.max(low, high)
                    || Math.min(Math.abs(step - low), Math.abs(step - high)) < 0.01 * Math.abs(distance)) {
                step = middle;
            }
            trial(posterior, fit, base, direction, step);
            double derivative = dot(fit.gradient, direction);
            if (fit.value - initialValue > step * decrease || fit.value >= lowValue) {
                if (step == high) return false;
                high = step; highValue = fit.value;
            } else {
                if (Math.abs(derivative) <= curvature) return true;
                if (derivative * (high - low) >= 0.0) {
                    high = low; highValue = lowValue;
                }
                if (step == low) return false;
                low = step; lowValue = fit.value; lowDerivative = derivative;
                lowBeta = fit.beta.clone(); lowGradient = fit.gradient.clone();
            }
            if (++iteration >= 100) {
                if (low <= 0.0) return false;
                fit.beta = lowBeta; fit.gradient = lowGradient; fit.value = lowValue;
                return true;
            }
        }
    }

    /** R optim(method="BFGS") fallback, including the fixed additive shift. */
    private static double[] bfgs(Posterior posterior, double[] initial) {
        int n = initial.length;
        double[] beta = initial.clone(), gradient = new double[n];
        double shift = -posterior.evaluate(beta, gradient, false) - 1.0;
        double f = posterior.evaluate(beta, gradient, false) + shift, minimum = f;
        double[][] inverse = new double[n][n]; // R stores the lower triangle.
        int gradientCount = 1, lastRestart = 1, iteration = 1, count;
        final double relativeTolerance = 0x1.0p-26;
        do {
            if (lastRestart == gradientCount) {
                for (int i = 0; i < n; i++) {
                    java.util.Arrays.fill(inverse[i], 0.0);
                    inverse[i][i] = 1.0;
                }
            }
            double[] old = beta.clone(), changeGradient = gradient.clone(), direction = new double[n];
            double projection = 0.0;
            for (int i = 0; i < n; i++) {
                double value = 0.0;
                for (int j = 0; j <= i; j++) value -= inverse[i][j] * gradient[j];
                for (int j = i + 1; j < n; j++) value -= inverse[j][i] * gradient[j];
                direction[i] = value;
                projection += value * gradient[i];
            }
            if (projection < 0.0) {
                double step = 1.0;
                boolean accepted = false;
                do {
                    count = 0;
                    for (int i = 0; i < n; i++) {
                        beta[i] = old[i] + step * direction[i];
                        if (10.0 + old[i] == 10.0 + beta[i]) count++;
                    }
                    if (count < n) {
                        f = posterior.evaluate(beta, new double[n], false) + shift;
                        accepted = Double.isFinite(f) && f <= minimum + projection * step * 0.0001;
                        if (!accepted) step *= 0.2;
                    }
                } while (count != n && !accepted);
                if (!(Math.abs(f - minimum) > relativeTolerance * (Math.abs(minimum) + relativeTolerance))) {
                    count = n;
                    minimum = f;
                }
                if (count < n) {
                    minimum = f;
                    posterior.evaluate(beta, gradient, false);
                    gradientCount++; iteration++;
                    double d1 = 0.0;
                    for (int i = 0; i < n; i++) {
                        direction[i] *= step;
                        changeGradient[i] = gradient[i] - changeGradient[i];
                        d1 += direction[i] * changeGradient[i];
                    }
                    if (d1 > 0.0) {
                        double d2 = 0.0;
                        for (int i = 0; i < n; i++) {
                            double value = 0.0;
                            for (int j = 0; j <= i; j++) value += inverse[i][j] * changeGradient[j];
                            for (int j = i + 1; j < n; j++) value += inverse[j][i] * changeGradient[j];
                            old[i] = value;
                            d2 += value * changeGradient[i];
                        }
                        d2 = 1.0 + d2 / d1;
                        for (int i = 0; i < n; i++) {
                            for (int j = 0; j <= i; j++) {
                                inverse[i][j] += (d2 * direction[i] * direction[j]
                                        - old[i] * direction[j] - direction[i] * old[j]) / d1;
                            }
                        }
                    } else lastRestart = gradientCount;
                } else if (lastRestart < gradientCount) {
                    count = 0;
                    lastRestart = gradientCount;
                }
            } else {
                count = 0;
                if (lastRestart == gradientCount) count = n;
                else lastRestart = gradientCount;
            }
            if (iteration >= 100) break;
            if (gradientCount - lastRestart > 2 * n) lastRestart = gradientCount;
        } while (count != n || lastRestart != gradientCount);
        return beta;
    }
}
