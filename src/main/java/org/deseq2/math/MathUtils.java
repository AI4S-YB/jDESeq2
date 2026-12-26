package org.deseq2.math;

import org.apache.commons.math3.special.Gamma;

/**
 * Mathematical utility functions for DESeq2.
 * Provides special functions like lgamma, digamma, and statistical utilities.
 */
public class MathUtils {

    /**
     * Natural logarithm of the gamma function.
     * Equivalent to R's lgamma() or C's lgamma().
     *
     * Delegates to the bit-exact port of R's lgammafn (RSpecial) so the
     * dispersion path agrees with R's C++ at the ULP level (see
     * verify/work/rspecial_r.R validation).
     *
     * @param x input value
     * @return log(gamma(x))
     */
    public static double lgamma(double x) {
        return RSpecial.lgammafn(x);
    }

    /**
     * Digamma function (derivative of log gamma).
     * Equivalent to R's digamma() or C's digamma().
     *
     * Delegates to the bit-exact port of R's dpsifn-based digamma (RSpecial).
     *
     * @param x input value
     * @return psi(x) = d/dx[log(gamma(x))]
     */
    public static double digamma(double x) {
        return RSpecial.digamma(x);
    }

    /**
     * Computes log(1 + exp(x)) in a numerically stable way.
     *
     * @param x input value
     * @return log(1 + exp(x))
     */
    public static double log1pexp(double x) {
        if (x <= -37.0) {
            return Math.exp(x);
        } else if (x <= 18.0) {
            return Math.log1p(Math.exp(x));
        } else if (x <= 33.3) {
            return x + Math.exp(-x);
        } else {
            return x;
        }
    }

    /**
     * Computes the median of an array.
     *
     * @param values input array
     * @return median value
     */
    public static double median(double[] values) {
        if (values == null || values.length == 0) {
            throw new IllegalArgumentException("Array cannot be null or empty");
        }

        double[] sorted = values.clone();
        java.util.Arrays.sort(sorted);

        int n = sorted.length;
        if (n % 2 == 0) {
            return (sorted[n/2 - 1] + sorted[n/2]) / 2.0;
        } else {
            return sorted[n/2];
        }
    }

    /**
     * Computes the geometric mean of an array.
     *
     * @param values input array
     * @return geometric mean
     */
    public static double geometricMean(double[] values) {
        if (values == null || values.length == 0) {
            throw new IllegalArgumentException("Array cannot be null or empty");
        }

        double logSum = 0.0;
        int count = 0;

        for (double value : values) {
            if (value > 0) {
                logSum += Math.log(value);
                count++;
            }
        }

        if (count == 0) {
            return 0.0;
        }

        return Math.exp(logSum / count);
    }

    /**
     * Computes the mean absolute deviation (MAD).
     *
     * @param values input array
     * @return MAD
     */
    public static double mad(double[] values) {
        if (values == null || values.length == 0) {
            throw new IllegalArgumentException("Array cannot be null or empty");
        }

        double med = median(values);
        double[] deviations = new double[values.length];

        for (int i = 0; i < values.length; i++) {
            deviations[i] = Math.abs(values[i] - med);
        }

        return median(deviations);
    }

    /**
     * Trimmed mean calculation.
     *
     * @param values input array
     * @param trim proportion to trim from each end (0 to 0.5)
     * @return trimmed mean
     */
    public static double trimmedMean(double[] values, double trim) {
        if (values == null || values.length == 0) {
            throw new IllegalArgumentException("Array cannot be null or empty");
        }
        if (trim < 0 || trim >= 0.5) {
            throw new IllegalArgumentException("Trim must be between 0 and 0.5");
        }

        double[] sorted = values.clone();
        java.util.Arrays.sort(sorted);

        int n = sorted.length;
        int lowerTrim = (int) Math.floor(n * trim);
        int upperTrim = n - lowerTrim;

        double sum = 0.0;
        int count = 0;

        for (int i = lowerTrim; i < upperTrim; i++) {
            sum += sorted[i];
            count++;
        }

        return sum / count;
    }

    /**
     * Check if a value is finite (not NaN or infinite).
     *
     * @param x value to check
     * @return true if finite
     */
    public static boolean isFinite(double x) {
        return !Double.isNaN(x) && !Double.isInfinite(x);
    }

    /**
     * Safe division that returns 0 if denominator is 0.
     *
     * @param numerator numerator
     * @param denominator denominator
     * @return numerator/denominator or 0 if denominator is 0
     */
    public static double safeDivide(double numerator, double denominator) {
        return denominator == 0 ? 0.0 : numerator / denominator;
    }
}
