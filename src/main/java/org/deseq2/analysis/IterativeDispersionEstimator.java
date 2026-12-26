package org.deseq2.analysis;

import org.apache.commons.math3.linear.RealMatrix;
import org.deseq2.data.DESeqDataSet;

/**
 * Iterative dispersion estimation with GLM fitting.
 * Alternates between GLM fitting and dispersion estimation until convergence.
 */
public class IterativeDispersionEstimator {

    private static final int DEFAULT_NITER = 2; // Number of iterations
    private static final double INITIAL_ALPHA = 0.1;
    private static final double MIN_DISP = 1e-8; // Minimum dispersion (matches R default)
    private static final double MAX_DISP = 10.0; // Maximum dispersion (matches R default)

    /**
     * Estimates dispersions using iterative GLM-dispersion optimization.
     *
     * @param dds DESeqDataSet
     * @param designMatrix design matrix
     * @param niter number of iterations
     * @return GLM results from final iteration
     */
    public static NegativeBinomialGLM.GLMResult[] estimateDispersionsIterative(
            DESeqDataSet dds, RealMatrix designMatrix, int niter) {

        int numGenes = dds.getNumGenes();
        int numSamples = dds.getNumSamples();
        int numCoef = designMatrix.getColumnDimension();
        double[] sizeFactors = dds.getSizeFactors();

        // Initialize alpha for all genes
        double[] alphas = new double[numGenes];
        for (int i = 0; i < numGenes; i++) {
            alphas[i] = INITIAL_ALPHA;
        }

        NegativeBinomialGLM.GLMResult[] glmResults = new NegativeBinomialGLM.GLMResult[numGenes];

        // Track iteration counts for convergence detection (matching R)
        int[] dispIter = new int[numGenes];

        // Iterate: GLM fitting -> dispersion estimation
        for (int iter = 0; iter < niter; iter++) {
            System.out.println("Iteration " + (iter + 1) + "/" + niter + "...");

            // Step 1: Fit GLM with current dispersions
            int converged = 0;
            for (int i = 0; i < numGenes; i++) {
                int[] geneCounts = dds.getCounts().getGeneCounts(i);
                double[] betaInit = NegativeBinomialGLM.createInitialBetaFromCounts(
                    geneCounts, sizeFactors, numCoef);
                double[] lambda = NegativeBinomialGLM.createRidgePenalty(numCoef);

                glmResults[i] = NegativeBinomialGLM.fitGLM(geneCounts, designMatrix,
                                                           sizeFactors, alphas[i],
                                                           betaInit, lambda);
                if (glmResults[i].converged) {
                    converged++;
                }
            }
            System.out.println("  GLM: " + converged + "/" + numGenes + " genes converged");

            // Step 2: Estimate dispersions with GLM-fitted mu (using Cox-Reid adjustment)
            double[] dispGeneEst = new double[numGenes];
            for (int i = 0; i < numGenes; i++) {
                int[] counts = dds.getCounts().getGeneCounts(i);
                double[] mu = glmResults[i].mu;

                double initialLogAlpha = StrictMath.log(alphas[i]);
                // Enable Cox-Reid adjustment and get iteration count
                DispersionEstimator.DispersionResult result =
                    DispersionEstimator.fitDispersionWithIter(counts, mu,
                                                             initialLogAlpha,
                                                             0.0, 1.0, false,
                                                             designMatrix, true);
                double newAlpha = StrictMath.exp(result.logAlpha);
                dispIter[i] = result.iterations;

                // Ensure positive and finite
                if (!Double.isFinite(newAlpha) || newAlpha <= 0) {
                    newAlpha = MIN_DISP;
                }

                // Clamp to [minDisp, maxDisp] immediately (like R does)
                newAlpha = Math.max(MIN_DISP, Math.min(newAlpha, MAX_DISP));

                dispGeneEst[i] = newAlpha;
                alphas[i] = newAlpha; // Update for next iteration
            }

            // Store in dataset
            dds.setDispersionGeneEst(dispGeneEst);

            System.out.println("  Dispersion: mean = " + String.format("%.6f",
                mean(dispGeneEst)));
        }

        // Apply convergence detection matching R's logic
        // R code: DESeq2/R/core.R line 840
        // dispGeneEstConv <- dispIter < maxit & !(dispIter == 1)
        double[] dispGeneEst = dds.getDispersionGeneEst();
        int numNonConverged = 0;
        int numToRefit = 0;

        for (int i = 0; i < numGenes; i++) {
            // Gene converged if: iter < maxit AND iter != 1
            boolean converged = (dispIter[i] < 100) && (dispIter[i] != 1);

            if (!converged) {
                numNonConverged++;

                // R applies grid search for non-converged genes with disp > minDisp*10
                // R code: DESeq2/R/core.R lines 842-852
                if (dispGeneEst[i] > MIN_DISP * 10) {
                    numToRefit++;
                }
            }
        }

        System.out.println("  Convergence: " + (numGenes - numNonConverged) + "/" + numGenes +
                         " genes converged");
        if (numToRefit > 0) {
            System.out.println("  Applying grid search for " + numToRefit + " non-converged genes...");

            // Apply grid search fallback
            int gridSearchCount = 0;
            for (int i = 0; i < numGenes; i++) {
                boolean converged = (dispIter[i] < 100) && (dispIter[i] != 1);

                if (!converged && dispGeneEst[i] > MIN_DISP * 10) {
                    // Use grid search for this gene
                    int[] counts = dds.getCounts().getGeneCounts(i);
                    double[] mu = glmResults[i].mu;

                    double logAlphaGrid = DispersionEstimator.fitDispersionGrid(
                        counts, mu, 0.0, 1.0, false, designMatrix, true);

                    double alphaGrid = StrictMath.exp(logAlphaGrid);

                    // Clamp to [minDisp, maxDisp]
                    alphaGrid = Math.max(MIN_DISP, Math.min(alphaGrid, MAX_DISP));

                    // Debug: print for problematic genes (gene13, gene39, gene44, gene47)
                    if (i == 12 || i == 38 || i == 43 || i == 46) {
                        System.out.printf("    gene%d: line_search=%.10f grid_search=%.10f (iter=%d)\n",
                                        i+1, dispGeneEst[i], alphaGrid, dispIter[i]);
                    }

                    dispGeneEst[i] = alphaGrid;
                    gridSearchCount++;
                }
            }
            System.out.println("  Grid search applied to " + gridSearchCount + " genes");
            System.out.println("  Grid search complete");
        }

        // Apply final clamping to match R: pmin(pmax(dispGeneEst, minDisp), maxDisp)
        // R code: DESeq2/R/core.R line 855
        for (int i = 0; i < numGenes; i++) {
            dispGeneEst[i] = Math.max(MIN_DISP, Math.min(dispGeneEst[i], MAX_DISP));
        }

        dds.setDispersionGeneEst(dispGeneEst);

        return glmResults;
    }

    /**
     * Estimates dispersions using default 2 iterations.
     */
    public static NegativeBinomialGLM.GLMResult[] estimateDispersionsIterative(
            DESeqDataSet dds, RealMatrix designMatrix) {
        return estimateDispersionsIterative(dds, designMatrix, DEFAULT_NITER);
    }

    /**
     * Helper to compute mean of an array.
     */
    private static double mean(double[] values) {
        double sum = 0.0;
        int count = 0;
        for (double v : values) {
            if (Double.isFinite(v)) {
                sum += v;
                count++;
            }
        }
        return count > 0 ? sum / count : 0.0;
    }
}
