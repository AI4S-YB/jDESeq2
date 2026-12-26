package org.deseq2.math;

import org.apache.commons.math3.special.Gamma;

/**
 * Negative binomial distribution functions for DESeq2.
 * Provides log-likelihood and related calculations.
 */
public class NegativeBinomial {

    /**
     * Log-likelihood of negative binomial distribution.
     *
     * NB parameterization: mean = mu, variance = mu + alpha * mu^2
     * where alpha is the dispersion parameter.
     *
     * @param y observed count
     * @param mu expected mean
     * @param alpha dispersion parameter
     * @return log-likelihood
     */
    public static double logLikelihood(int y, double mu, double alpha) {
        if (alpha <= 0) {
            throw new IllegalArgumentException("Dispersion alpha must be positive");
        }
        if (mu <= 0) {
            throw new IllegalArgumentException("Mean mu must be positive");
        }

        double alphaInv = 1.0 / alpha;

        // Negative binomial log-likelihood (DESeq2 parameterization)
        // Match R's exact formula from DESeq2.cpp line 53-55:
        // ll = lgamma(y + 1/alpha) - lgamma(1/alpha) - y*log(mu + 1/alpha) - (1/alpha)*log(1 + mu*alpha)
        //
        // NOTE: R omits constant terms (-lgamma(y+1) + y*log(mu)) that don't affect optimization
        // We match R exactly to ensure identical numerical behavior

        // Gated forensic variant: R's dnbinom_mu(x, sz, mu, lg=1) verbatim —
        // the x==0 / x<1e-10*sz special cases and the dbinom_raw core
        // (stirlerr + bd0 + log1p), NOT the textbook lgamma form. The
        // deviance feeds conv_test whose crossing selects the IRLS stopping
        // iteration, and the LRT log-likelihood.
        if (RMath.GLIBC_EXP) {
            return org.deseq2.math.RSpecial.dnbinomMu(y, alphaInv, mu);
        }

        double loglik = MathUtils.lgamma(y + alphaInv)
                      - MathUtils.lgamma(alphaInv)
                      - y * Math.log(mu + alphaInv)
                      - alphaInv * Math.log(1.0 + mu * alpha);

        return loglik;
    }

    /**
     * Log-likelihood for a vector of counts with same mu and alpha.
     *
     * @param counts observed counts
     * @param mu expected mean for all observations
     * @param alpha dispersion parameter
     * @return sum of log-likelihoods
     */
    public static double logLikelihood(int[] counts, double mu, double alpha) {
        double ll = 0.0;
        for (int y : counts) {
            ll += logLikelihood(y, mu, alpha);
        }
        return ll;
    }

    /**
     * Log-likelihood for counts with different means but same alpha.
     *
     * @param counts observed counts
     * @param mu expected means (one per count)
     * @param alpha dispersion parameter
     * @return sum of log-likelihoods
     */
    public static double logLikelihood(int[] counts, double[] mu, double alpha) {
        if (counts.length != mu.length) {
            throw new IllegalArgumentException("Counts and mu must have same length");
        }

        double ll = 0.0;
        for (int i = 0; i < counts.length; i++) {
            ll += logLikelihood(counts[i], mu[i], alpha);
        }
        return ll;
    }

    /**
     * Log-likelihood with weights.
     *
     * @param counts observed counts
     * @param mu expected means
     * @param alpha dispersion parameter
     * @param weights observation weights
     * @return weighted sum of log-likelihoods
     */
    public static double logLikelihoodWeighted(int[] counts, double[] mu,
                                               double alpha, double[] weights) {
        if (counts.length != mu.length || counts.length != weights.length) {
            throw new IllegalArgumentException("Arrays must have same length");
        }

        double ll = 0.0;
        for (int i = 0; i < counts.length; i++) {
            ll += weights[i] * logLikelihood(counts[i], mu[i], alpha);
        }
        return ll;
    }

    /**
     * Derivative of log-likelihood with respect to mu.
     *
     * d/dmu[ll] = d/dmu[y*log(mu) - y*log(mu + 1/alpha) - (1/alpha)*log(1 + mu*alpha)]
     *           = y/mu - y/(mu + 1/alpha) - 1/(1 + mu*alpha)
     *
     * @param y observed count
     * @param mu expected mean
     * @param alpha dispersion parameter
     * @return d(log-likelihood)/d(mu)
     */
    public static double dLogLikelihoodDMu(int y, double mu, double alpha) {
        double alphaInv = 1.0 / alpha;
        return y / mu - y / (mu + alphaInv) - 1.0 / (1.0 + mu * alpha);
    }

    /**
     * Derivative of log-likelihood with respect to alpha.
     *
     * @param y observed count
     * @param mu expected mean
     * @param alpha dispersion parameter
     * @return d(log-likelihood)/d(alpha)
     */
    public static double dLogLikelihoodDAlpha(int y, double mu, double alpha) {
        double alphaInv = 1.0 / alpha;
        double alphaSq = alpha * alpha;

        // d/dalpha = (1/alpha^2) * [digamma(1/alpha) + log(1 + mu*alpha)
        //            - mu*alpha/(1 + mu*alpha) - digamma(y + 1/alpha)
        //            + y/(mu + 1/alpha)]

        double term1 = MathUtils.digamma(alphaInv);
        double term2 = Math.log(1.0 + mu * alpha);
        double term3 = -mu * alpha / (1.0 + mu * alpha);
        double term4 = -MathUtils.digamma(y + alphaInv);
        double term5 = y / (mu + alphaInv);

        return (1.0 / alphaSq) * (term1 + term2 + term3 + term4 + term5);
    }

    /**
     * Variance of negative binomial distribution.
     *
     * @param mu mean
     * @param alpha dispersion
     * @return variance = mu + alpha * mu^2
     */
    public static double variance(double mu, double alpha) {
        return mu + alpha * mu * mu;
    }

    /**
     * Converts dispersion to the "size" parameter in alternative NB parameterization.
     * size = 1/alpha
     *
     * @param alpha dispersion parameter
     * @return size parameter
     */
    public static double alphaToSize(double alpha) {
        return 1.0 / alpha;
    }

    /**
     * Converts size to dispersion parameter.
     * alpha = 1/size
     *
     * @param size size parameter
     * @return dispersion parameter
     */
    public static double sizeToAlpha(double size) {
        return 1.0 / size;
    }
}
