package org.deseq2.analysis;

import static org.deseq2.analysis.RCompatWriter.numericCell;
import static org.deseq2.analysis.RCompatWriter.textCell;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

/** Full data layers for the unshrunk MA and dispersion plots, not rendered graphics. */
public final class Plots {
    private Plots() { }

    /** plotMA(returnData=TRUE) gives isDE=false for a missing adjusted p-value. */
    public static void writePlotMA(String path, List<String> geneNames,
                                   DESeqResults results, double alpha) throws IOException {
        try (BufferedWriter out = Files.newBufferedWriter(Path.of(path))) {
            out.write("gene,baseMean,log2FoldChange,lfcSE,stat,pvalue,padj,significant(alpha=" + alpha + ")\n");
            double[][] columns = {results.getBaseMean(), results.getLog2FoldChange(), results.getLfcSE(),
                    results.getWaldStatistic(), results.getPvalue(), results.getPadj()};
            for (int i = 0; i < geneNames.size(); i++) {
                out.write(textCell(geneNames.get(i)));
                for (double[] column : columns) out.write(',' + numericCell(column[i]));
                out.write(results.getPadj()[i] < alpha ? ",true\n" : ",false\n");
            }
        }
    }

    /** All-zero rows are absent from the fitted dispersion data, including the logical flag. */
    public static void writePlotDispEsts(String path, List<String> geneNames,
                                         double[] baseMean, double[] dispGeneEst,
                                         double[] dispFit, double[] dispMAP,
                                         boolean[] dispOutlier) throws IOException {
        try (BufferedWriter out = Files.newBufferedWriter(Path.of(path))) {
            out.write("gene,baseMean,dispGeneEst,dispFit,dispMAP,dispOutlier\n");
            for (int i = 0; i < geneNames.size(); i++) {
                out.write(textCell(geneNames.get(i)) + ',' + numericCell(baseMean[i]));
                if (baseMean[i] == 0) {
                    out.write(",NA,NA,NA,NA\n");
                } else {
                    out.write(',' + numericCell(dispGeneEst[i]) + ',' + numericCell(dispFit[i]) + ',' + numericCell(dispMAP[i]));
                    out.write(dispOutlier[i] ? ",true\n" : ",false\n");
                }
            }
        }
    }
}
