package org.deseq2.strict;

import org.deseq2.analysis.DesignMatrix;
import org.deseq2.analysis.DispersionEstimator;
import org.deseq2.analysis.DispersionInitializer;
import org.deseq2.analysis.SizeFactorEstimator;
import org.deseq2.data.ColData;
import org.deseq2.data.CountMatrix;
import org.deseq2.data.DESeqDataSet;
import org.deseq2.math.X87Sum;
import org.junit.Test;

/**
 * Golden vectors for the whole estimateDispersionsGeneEst stage
 * (verify/oracle/geneest_bits_oracle.R runs the real DESeq2 function on the
 * corpus counts of the J15_vs_J21 comparison): size factors and every
 * gene-wise dispersion estimate, bit for bit.
 */
public class GeneEstStageGoldenTest {

    private static DESeqDataSet run(int[][] counts) {
        int genes = counts.length;
        java.util.List<String> names = new java.util.ArrayList<String>();
        java.util.List<String> samples = new java.util.ArrayList<String>();
        for (int i = 0; i < genes; i++) {
            names.add("g" + i);
        }
        for (int j = 0; j < counts[0].length; j++) {
            samples.add("s" + j);
        }
        CountMatrix cm = new CountMatrix(counts, names, samples);
        ColData colData = new ColData(samples);
        java.util.List<String> conditions = new java.util.ArrayList<String>();
        for (int j = 0; j < counts[0].length / 2; j++) {
            conditions.add("control");
        }
        for (int j = 0; j < counts[0].length / 2; j++) {
            conditions.add("treated");
        }
        colData.addFactor("condition", conditions);
        DESeqDataSet dds = new DESeqDataSet(cm, colData, "~condition");
        SizeFactorEstimator.estimateSizeFactors(dds);
        return dds;
    }

    /** corpus case tiny_rand: 50 genes */
    @Test
    public void geneEst_tinyrand() {
        int[][] counts = {
            {20, 24, 11, 12, 4, 21},
            {3, 14, 12, 21, 0, 25},
            {24, 3, 16, 22, 19, 33},
            {21, 6, 0, 14, 13, 29},
            {7, 11, 0, 16, 27, 29},
            {12, 16, 20, 15, 23, 6},
            {22, 15, 14, 18, 11, 2},
            {8, 18, 17, 25, 20, 25},
            {17, 6, 4, 5, 12, 3},
            {10, 9, 29, 11, 14, 33},
            {23, 23, 16, 17, 29, 6},
            {8, 37, 8, 41, 30, 15},
            {7, 29, 28, 17, 10, 9},
            {10, 24, 15, 14, 19, 20},
            {8, 3, 30, 7, 7, 6},
            {4, 21, 11, 16, 17, 2},
            {31, 24, 12, 21, 19, 22},
            {2, 23, 35, 18, 15, 31},
            {28, 15, 3, 4, 7, 6},
            {14, 12, 25, 27, 5, 24},
            {12, 6, 25, 15, 12, 16},
            {5, 21, 7, 7, 2, 5},
            {7, 26, 21, 21, 31, 22},
            {14, 11, 18, 26, 6, 17},
            {20, 16, 19, 25, 23, 18},
            {15, 28, 17, 36, 17, 21},
            {0, 26, 9, 4, 21, 34},
            {16, 38, 12, 24, 7, 27},
            {22, 23, 22, 8, 29, 22},
            {5, 3, 4, 10, 11, 16},
            {28, 9, 5, 37, 22, 27},
            {16, 22, 18, 7, 10, 8},
            {21, 15, 26, 11, 0, 26},
            {10, 9, 4, 24, 25, 16},
            {17, 26, 24, 18, 19, 11},
            {2, 4, 28, 34, 26, 10},
            {4, 4, 29, 13, 23, 39},
            {27, 8, 30, 29, 5, 10},
            {11, 16, 2, 4, 27, 7},
            {4, 10, 14, 10, 4, 3},
            {0, 16, 5, 22, 13, 10},
            {12, 2, 25, 26, 8, 22},
            {10, 20, 18, 16, 10, 6},
            {25, 14, 18, 4, 7, 23},
            {22, 0, 17, 7, 4, 31},
            {8, 5, 34, 28, 1, 5},
            {1, 27, 0, 14, 10, 9},
            {15, 46, 12, 10, 2, 0},
            {4, 23, 8, 24, 24, 21},
            {17, 6, 6, 3, 25, 20},
        };
        DESeqDataSet dds = run(counts);
        long[] sf = new long[] {
            0x3FED30677B86E433L, 0x3FF29008C576B50EL, 0x3FF25D6617481014L, 0x3FF2F7B1983E14B1L,
            0x3FEFD42A047CAD41L, 0x3FF104080A577B4EL
        };
        double[] sizeFactors = dds.getSizeFactors();
        for (int j = 0; j < 6; j++) {
            StrictHex.assertBits("sizeFactor(" + j + ")", sf[j], sizeFactors[j]);
        }
        // the stage's inputs, built the way DESeqAnalysis.runComparison does
        double[] baseMean = new double[counts.length];
        double[] baseVar = new double[counts.length];
        for (int i = 0; i < counts.length; i++) {
            double[] norm = dds.getNormalizedCounts(i);
            baseMean[i] = X87Sum.rRowMean(norm);
            baseVar[i] = X87Sum.rRowVars(norm);
        }
        dds.setBaseMeans(baseMean);
        dds.setBaseVars(baseVar);
        org.apache.commons.math3.linear.RealMatrix design =
                DesignMatrix.createSimpleDesignMatrix(dds);
        dds.setDesignMatrix(design);
        DispersionEstimator.estimateDispersionsGeneEstWithGLM(dds,
                new org.deseq2.analysis.NegativeBinomialGLM.GLMResult[counts.length]);
        long[] alphaInit = new long[] {
            0x3FC9B64186DD44B5L, 0x3FD9C9F7519FB9DCL, 0x3FCE08E8AC6FE967L, 0x3FE0DA3A221B7717L,
            0x3FD232A956C11389L, 0x3FB905E118AB2A84L, 0x3FCC491084241744L, 0x3E45798EE2308C3AL,
            0x3FE0B84C85A7E07DL, 0x3FD1EA8C4B6E7743L, 0x3FC5EC5DAB8395BCL, 0x3FD3A75C6F0714E4L,
            0x3FB06F3198410418L, 0x3E45798EE2308C3AL, 0x3FD369B2F22CCCD8L, 0x3FD3065B812F5D41L,
            0x3FB3B7CC7FB537B8L, 0x3FD0ECFB8CE77A2BL, 0x3FD2EABFA2A9E9B6L, 0x3FC318D1CC3487EDL,
            0x3FB661700A4C5112L, 0x3FBDE51CA9F86C4DL, 0x3FB4288C64FF5983L, 0x3FB3B48535104D16L,
            0x3E45798EE2308C3AL, 0x3F8768975A1C797CL, 0x3FE621CAB2C82493L, 0x3FC9E0A44679E878L,
            0x3FB7B1069654D4B1L, 0x3E45798EE2308C3AL, 0x3FD1E0C81B7B7E1CL, 0x3E45798EE2308C3AL,
            0x3FD5B024AFAAFF64L, 0x3F95C7A2FEFE7A65L, 0x3E45798EE2308C3AL, 0x3FE0E6B48705C7B0L,
            0x3FE0E1BFD53E0732L, 0x3FD7544FFA8EECF1L, 0x3FE4E1295070084CL, 0x3FA4A53F8A580D5CL,
            0x3FD8129EE65AB966L, 0x3FD13A76DA81AC45L, 0x3E45798EE2308C3AL, 0x3FD45F3691780C41L,
            0x3FE7BBB05E41D8BEL, 0x3FEC1D0A41574034L, 0x3FE8291ABEBDD1E6L, 0x3FE95FD381721601L,
            0x3FC9DA0B8F28A0E8L, 0x3FDEA30A1DDCDF61L
        };
        long[] dispGeneEst = new long[] {
            0x3FD0E34B1DFD32D2L, 0x3FF5DF682822A236L, 0x3FDB913CAC7EC164L, 0x3FF6038CA068788BL,
            0x3FE68FD3917577BDL, 0x3FC33BEDC63C667CL, 0x3FD58B9E43CEBFB1L, 0x3E45798EE2308C3AL,
            0x3FE02BE9549CB87EL, 0x3FD406575F168BB7L, 0x3FD0915B29BF34EAL, 0x3FD81035D862B702L,
            0x3FC38322F6E458BCL, 0x3E45798EE2308C3AL, 0x3FDEB27DCB2FBA6DL, 0x3FE185AD492A2238L,
            0x3FBD8B2C30361831L, 0x3FE19357597BDDF0L, 0x3FE1B63DFA042384L, 0x3FD0DF7C0866A223L,
            0x3FC46625A29859B8L, 0x3FD00EC7439B3DD8L, 0x3FBB0DE19ED29FF0L, 0x3FC2951E5797D6E7L,
            0x3E45798EE2308C3AL, 0x3FA573424AB33F40L, 0x3FF9F86E58150E12L, 0x3FD21BDEF2FB1538L,
            0x3FC72A30BC78413FL, 0x3E45798EE2308C3AL, 0x3FD99A1F60DD5C11L, 0x3E45798EE2308C3AL,
            0x3FF284514CCA9B71L, 0x3FA4CD3E791B7F8FL, 0x3E45798EE2308C3AL, 0x3FE869E912E391D5L,
            0x3FE40F583D896674L, 0x3FDDC06E05F4CA01L, 0x3FE9E49E5F22094AL, 0x3FBFD9A9CAFB5605L,
            0x3FEA2B181A96B458L, 0x3FE238E720E3692DL, 0x3E45798EE2308C3AL, 0x3FD8E816EB0CAA89L,
            0x3FFCE0173D9ED2CEL, 0x3FF23135F5C183A9L, 0x3FFDCF24042FE659L, 0x3FEE7906D9B3082DL,
            0x3FC750B0D88FA410L, 0x3FE53143E91E5F73L
        };
        double[] init = DispersionInitializer.getInitialAlpha(dds, design,
                1e-8, Math.max(10.0, counts[0].length));
        double[] est = dds.getDispersionGeneEst();
        for (int i = 0; i < counts.length; i++) {
            StrictHex.assertBits("alphaInit(" + i + ")", alphaInit[i], init[i]);
            StrictHex.assertBits("dispGeneEst(" + i + ")", dispGeneEst[i], est[i]);
        }
    }

    /** corpus case high_count: 40 genes */
    @Test
    public void geneEst_highcount() {
        int[][] counts = {
            {17208, 7018, 17074, 15996, 17644, 15137},
            {16627, 17152, 15426, 8652, 17723, 8904},
            {7760, 7519, 9911, 15422, 5627, 16636},
            {18469, 9870, 14344, 11053, 10268, 11539},
            {7873, 5298, 8378, 11806, 8101, 13095},
            {10138, 7131, 12804, 13498, 18717, 15076},
            {14387, 16566, 11000, 19736, 5244, 5062},
            {12851, 13766, 15469, 13942, 12171, 19996},
            {9261, 14356, 11037, 18191, 12297, 5305},
            {14829, 15005, 10626, 16653, 10427, 15451},
            {14203, 14264, 6940, 9298, 18885, 7495},
            {12619, 14077, 14692, 8951, 18101, 8031},
            {5615, 12059, 12061, 12023, 18751, 19244},
            {5894, 13940, 18278, 8754, 14826, 10964},
            {8777, 18998, 13266, 10683, 18231, 8966},
            {9195, 8293, 8485, 5589, 9096, 5387},
            {19594, 15440, 13918, 18284, 6413, 17807},
            {15742, 11044, 6051, 6170, 13588, 12767},
            {11200, 12380, 11578, 11692, 12127, 12545},
            {13837, 8700, 14871, 10973, 14000, 10497},
            {10115, 18135, 11048, 5705, 7552, 14272},
            {16355, 5269, 18280, 16066, 14981, 16776},
            {16633, 8760, 7034, 14366, 11269, 10656},
            {19856, 18028, 9892, 8840, 17911, 9732},
            {11866, 14664, 6343, 16794, 6999, 19504},
            {8222, 7029, 10292, 5269, 9089, 11220},
            {15892, 18440, 18206, 8095, 16950, 8448},
            {9029, 14739, 7574, 5209, 15448, 7642},
            {18566, 11389, 11203, 5747, 17210, 8692},
            {10283, 17484, 6054, 8357, 7570, 15170},
            {8077, 6186, 18935, 11384, 7096, 16724},
            {18374, 5578, 17285, 5993, 9489, 17050},
            {15970, 14371, 11864, 8861, 15408, 11709},
            {14010, 14718, 16979, 5465, 16119, 11636},
            {13642, 14764, 11304, 11677, 12983, 14588},
            {16408, 16920, 12273, 10325, 10537, 5292},
            {19643, 5155, 17322, 18338, 8571, 5992},
            {9418, 8065, 17168, 6556, 7660, 5661},
            {11368, 19700, 16403, 13630, 14557, 16889},
            {8012, 8226, 6595, 11996, 5872, 13930},
        };
        DESeqDataSet dds = run(counts);
        long[] sf = new long[] {
            0x3FF19B9FE8337C1FL, 0x3FF17BF39E282883L, 0x3FF0D1978CA70D3BL, 0x3FECC1AECCAEEC6BL,
            0x3FF0FB4B314CB321L, 0x3FF02A0931AF1B8BL
        };
        double[] sizeFactors = dds.getSizeFactors();
        for (int j = 0; j < 6; j++) {
            StrictHex.assertBits("sizeFactor(" + j + ")", sf[j], sizeFactors[j]);
        }
        // the stage's inputs, built the way DESeqAnalysis.runComparison does
        double[] baseMean = new double[counts.length];
        double[] baseVar = new double[counts.length];
        for (int i = 0; i < counts.length; i++) {
            double[] norm = dds.getNormalizedCounts(i);
            baseMean[i] = X87Sum.rRowMean(norm);
            baseVar[i] = X87Sum.rRowVars(norm);
        }
        dds.setBaseMeans(baseMean);
        dds.setBaseVars(baseVar);
        org.apache.commons.math3.linear.RealMatrix design =
                DesignMatrix.createSimpleDesignMatrix(dds);
        dds.setDesignMatrix(design);
        DispersionEstimator.estimateDispersionsGeneEstWithGLM(dds,
                new org.deseq2.analysis.NegativeBinomialGLM.GLMResult[counts.length]);
        long[] alphaInit = new long[] {
            0x3FB46161020401FDL, 0x3FAFB2ED6BE9206FL, 0x3FC2F5349EF0EA67L, 0x3FAA1D41B144930BL,
            0x3FB16F835C1D47E4L, 0x3FA9FEE08CCBE3E5L, 0x3FD3811FDDF915A3L, 0x3FA5E0AF2CCAC744L,
            0x3FC8CDCC3DD67368L, 0x3FAE1ABD885A6578L, 0x3FC1099A8E60F825L, 0x3FB16A273A3EBA84L,
            0x3FB71E05D5ACC4B1L, 0x3FBF4D4395BEB3F7L, 0x3FB96F71F357BF51L, 0x3F9FC1EBA4616295L,
            0x3FBD7CB4E8660A09L, 0x3FBC634505EF9354L, 0x3F6CAFC4F930570CL, 0x3FA273171C4C40C8L,
            0x3FC22EDFF631A4C4L, 0x3FBD9411C83EF6FBL, 0x3FBC83DB738AE078L, 0x3FB8933F703E510DL,
            0x3FC7B105054CBB63L, 0x3FAEB476F869E88FL, 0x3FB39532FB00021AL, 0x3FC2CA5950FCCA39L,
            0x3FC0D343ADF15F58L, 0x3FC4871361D55C62L, 0x3FCD74A2F5C67153L, 0x3FCBBD86E4ECC645L,
            0x3F974FFE7C6EEEC2L, 0x3FB4C7F37046723FL, 0x3F83C150E394C9BCL, 0x3FB3DED1F9390705L,
            0x3FD39F84EC4EE909L, 0x3FBCB9470E696C2FL, 0x3FA07B8E8D7DCFA3L, 0x3FB86270D47900D3L
        };
        long[] dispGeneEst = new long[] {
            0x3FBF2B802AA982C9L, 0x3FAFB2ED6BE9206FL, 0x3FC8F4AFAC03BF77L, 0x3FAA1D41B144930BL,
            0x3FB16F835C1D47E4L, 0x3FA9FEE08CCBE3E5L, 0x3FD3811FDDF915A3L, 0x3FA5E0AF2CCAC744L,
            0x3FC8CDCC3DD67368L, 0x3FAE1ABD885A6578L, 0x3FC1099A8E60F825L, 0x3FB16A273A3EBA84L,
            0x3FB71E05D5ACC4B1L, 0x3FC687E7A692A777L, 0x3FB96F71F357BF51L, 0x3F9FC1EBA4616295L,
            0x3FC882C503831E3EL, 0x3FC38EB7D8AAF04FL, 0x3F6CAFC4F930570CL, 0x3FA9AEC1707ACA4DL,
            0x3FC22EDFF631A4C4L, 0x3FCA240BD81ADFD4L, 0x3FBC83DB738AE078L, 0x3FB8933F703E510DL,
            0x3FC7B105054CBB63L, 0x3FAEB476F869E88FL, 0x3FB39532FB00021AL, 0x3FC2CA5950FCCA39L,
            0x3FC0D343ADF15F58L, 0x3FC4871361D55C62L, 0x3FCD74A2F5C67153L, 0x3FD29B077E4532ECL,
            0x3F974FFE7C6EEEC2L, 0x3FBB7381441421FDL, 0x3F83C150E394C9BCL, 0x3FB3DED1F9390705L,
            0x3FDA1919A64ABBD9L, 0x3FBCB9470E696C2FL, 0x3FA69CBD5A645F84L, 0x3FBEAB0D5D1E19A4L
        };
        double[] init = DispersionInitializer.getInitialAlpha(dds, design,
                1e-8, Math.max(10.0, counts[0].length));
        double[] est = dds.getDispersionGeneEst();
        for (int i = 0; i < counts.length; i++) {
            StrictHex.assertBits("alphaInit(" + i + ")", alphaInit[i], init[i]);
            StrictHex.assertBits("dispGeneEst(" + i + ")", dispGeneEst[i], est[i]);
        }
    }

    /** corpus case fuzz_03: 50 genes */
    @Test
    public void geneEst_fuzz03() {
        int[][] counts = {
            {20, 24, 7, 12, 4, 21},
            {3, 14, 12, 21, 0, 25},
            {24, 3, 16, 18, 16, 33},
            {21, 6, 0, 14, 13, 29},
            {7, 11, 0, 16, 27, 29},
            {12, 16, 12, 15, 23, 6},
            {22, 15, 14, 18, 11, 2},
            {8, 18, 15, 25, 20, 25},
            {12, 6, 3, 4, 12, 3},
            {10, 8, 29, 11, 14, 33},
            {23, 23, 16, 17, 29, 6},
            {8, 37, 8, 41, 30, 15},
            {7, 29, 28, 17, 10, 9},
            {10, 24, 15, 17, 19, 20},
            {8, 3, 13, 7, 7, 6},
            {4, 21, 11, 16, 8, 2},
            {31, 24, 12, 21, 19, 22},
            {2, 23, 35, 18, 15, 31},
            {28, 15, 3, 4, 7, 7},
            {14, 12, 12, 27, 5, 24},
            {18, 6, 25, 15, 12, 16},
            {5, 21, 7, 7, 2, 5},
            {7, 26, 21, 21, 31, 22},
            {12, 11, 18, 26, 6, 17},
            {20, 16, 12, 17, 23, 18},
            {15, 28, 17, 36, 17, 21},
            {0, 26, 9, 4, 21, 34},
            {16, 16, 12, 24, 7, 27},
            {22, 23, 22, 8, 29, 22},
            {6, 3, 4, 10, 11, 16},
            {28, 9, 2, 37, 15, 27},
            {16, 22, 18, 7, 10, 8},
            {21, 15, 26, 7, 0, 26},
            {10, 9, 4, 24, 21, 16},
            {8, 26, 24, 14, 19, 11},
            {2, 3, 28, 34, 26, 10},
            {4, 4, 29, 13, 23, 39},
            {27, 8, 28, 29, 5, 10},
            {11, 16, 2, 4, 27, 7},
            {4, 10, 14, 10, 4, 3},
            {0, 16, 5, 22, 13, 10},
            {12, 2, 25, 26, 8, 18},
            {10, 20, 18, 16, 10, 6},
            {25, 14, 18, 4, 13, 23},
            {22, 0, 17, 7, 4, 31},
            {8, 5, 27, 28, 1, 5},
            {1, 27, 0, 14, 14, 9},
            {15, 46, 12, 10, 15, 0},
            {4, 23, 8, 24, 20, 18},
            {10, 8, 8, 3, 25, 15},
        };
        DESeqDataSet dds = run(counts);
        long[] sf = new long[] {
            0x3FF0623230982C87L, 0x3FF29008C576B50EL, 0x3FF13E5126DF6A2AL, 0x3FF2AB67DC1C15D3L,
            0x3FF046C13B4BAEEFL, 0x3FF104080A577B4EL
        };
        double[] sizeFactors = dds.getSizeFactors();
        for (int j = 0; j < 6; j++) {
            StrictHex.assertBits("sizeFactor(" + j + ")", sf[j], sizeFactors[j]);
        }
        // the stage's inputs, built the way DESeqAnalysis.runComparison does
        double[] baseMean = new double[counts.length];
        double[] baseVar = new double[counts.length];
        for (int i = 0; i < counts.length; i++) {
            double[] norm = dds.getNormalizedCounts(i);
            baseMean[i] = X87Sum.rRowMean(norm);
            baseVar[i] = X87Sum.rRowVars(norm);
        }
        dds.setBaseMeans(baseMean);
        dds.setBaseVars(baseVar);
        org.apache.commons.math3.linear.RealMatrix design =
                DesignMatrix.createSimpleDesignMatrix(dds);
        dds.setDesignMatrix(design);
        DispersionEstimator.estimateDispersionsGeneEstWithGLM(dds,
                new org.deseq2.analysis.NegativeBinomialGLM.GLMResult[counts.length]);
        long[] alphaInit = new long[] {
            0x3FCE8FA3EE05DC73L, 0x3FDAF387294D6DE4L, 0x3FD047B669C44569L, 0x3FE073FA3D442E59L,
            0x3FD29BA5A621D338L, 0x3FB560A2A9D40ECCL, 0x3FC7C494C33DA3C0L, 0x3E45798EE2308C3AL,
            0x3FD4E43EBF7C7777L, 0x3FD52769F5E6203AL, 0x3FC291F8621CB7A5L, 0x3FD4586F4EB7C85BL,
            0x3FB784DBFA6E1EC2L, 0x3E45798EE2308C3AL, 0x3E45798EE2308C3AL, 0x3FD4F8DDDAB160E8L,
            0x3FA174D4EA919F94L, 0x3FD28C7DCC1708EFL, 0x3FCEFA2424745A00L, 0x3FB74F658FCA7F0AL,
            0x3FB56173FC14C29EL, 0x3FC12D72BF484487L, 0x3FB7798B41A552C1L, 0x3FB70EF41DA9049FL,
            0x3E45798EE2308C3AL, 0x3F957BDBF25A1E51L, 0x3FE5B065E2FC871FL, 0x3FB080B22774BC3DL,
            0x3FB4CAA1F0E4B662L, 0x3E45798EE2308C3AL, 0x3FD8370B3E325EF0L, 0x3E45798EE2308C3AL,
            0x3FDA74E896DB138EL, 0x3E45798EE2308C3AL, 0x3FB1B9F31F1A25FCL, 0x3FE24D2E27A8162BL,
            0x3FE153FFFB48F7FFL, 0x3FD5C9F788400F55L, 0x3FE42F5A833CC761L, 0x3FB5FBE9755741B1L,
            0x3FD7F0B97480BE7CL, 0x3FD31F17C5A1FA11L, 0x3E45798EE2308C3AL, 0x3FC7A6B2631E12BBL,
            0x3FE6FCFC9E4688CAL, 0x3FEA45D7393C41DEL, 0x3FE66AC971D90A42L, 0x3FE277B52DD5A1EAL,
            0x3FC6A70BF987E64CL, 0x3FC862774D91D4F0L
        };
        long[] dispGeneEst = new long[] {
            0x3FD6608F47E58055L, 0x3FF6D760ACC15FB1L, 0x3FDBC3C81F85A3F3L, 0x3FF418667DB8E48BL,
            0x3FE40F7AB4136158L, 0x3FC2218B417C9B62L, 0x3FD357B229457498L, 0x3E45798EE2308C3AL,
            0x3FD982247AF994F5L, 0x3FD7A5B193222713L, 0x3FCD3D05F22F0878L, 0x3FD8A3D681D92B09L,
            0x3FCA0E7F4B979FC9L, 0x3E45798EE2308C3AL, 0x3E45798EE2308C3AL, 0x3FDF4A677593F0D3L,
            0x3FB1BE6A3F4175AEL, 0x3FE3CAE52C9E55FEL, 0x3FDEAB26ACAE9DAEL, 0x3FCC5BBB711E31F4L,
            0x3FC79DE378BA12DFL, 0x3FD15F95A616CAC5L, 0x3FC120EAB20640B6L, 0x3FC4A8795ACD7956L,
            0x3E45798EE2308C3AL, 0x3FA98081F5386C1FL, 0x3FFA9DC545D8F108L, 0x3FC2575F9C2A16B0L,
            0x3FC4CC9EB03C2FECL, 0x3E45798EE2308C3AL, 0x3FE3D4A81D0777BFL, 0x3E45798EE2308C3AL,
            0x3FF406D1E2BDCD09L, 0x3E45798EE2308C3AL, 0x3FC0E9072D767023L, 0x3FED0E3DFD568FA5L,
            0x3FE5D8CE389341A7L, 0x3FDD324D03EFA20CL, 0x3FE86B39CBED4892L, 0x3FC77997173B8320L,
            0x3FEC3C73D668C23EL, 0x3FE2CF2BE5177BFDL, 0x3E45798EE2308C3AL, 0x3FD3B0055478CA15L,
            0x3FFC5627A47E5D94L, 0x3FF196CC294A5C38L, 0x3FFE438794BC4F26L, 0x3FF20A72F50039DDL,
            0x3FCA56169952875EL, 0x3FDA3B7E1509A818L
        };
        double[] init = DispersionInitializer.getInitialAlpha(dds, design,
                1e-8, Math.max(10.0, counts[0].length));
        double[] est = dds.getDispersionGeneEst();
        for (int i = 0; i < counts.length; i++) {
            StrictHex.assertBits("alphaInit(" + i + ")", alphaInit[i], init[i]);
            StrictHex.assertBits("dispGeneEst(" + i + ")", dispGeneEst[i], est[i]);
        }
    }

    /** corpus case all_zero_heavy: 100 genes */
    @Test
    public void geneEst_allzeroheavy() {
        int[][] counts = {
            {0, 0, 0, 0, 0, 0},
            {2, 38, 36, 11, 28, 35},
            {10, 43, 46, 17, 29, 28},
            {32, 18, 31, 60, 44, 34},
            {43, 27, 2, 28, 4, 20},
            {0, 0, 0, 0, 0, 0},
            {7, 18, 21, 20, 37, 4},
            {19, 31, 34, 53, 8, 40},
            {17, 9, 56, 19, 51, 22},
            {36, 47, 8, 40, 51, 24},
            {0, 0, 0, 0, 0, 0},
            {48, 46, 28, 12, 1, 34},
            {39, 8, 47, 39, 37, 24},
            {8, 3, 31, 43, 39, 29},
            {26, 41, 22, 45, 15, 37},
            {0, 0, 0, 0, 0, 0},
            {21, 4, 21, 31, 20, 16},
            {33, 14, 40, 25, 3, 40},
            {19, 48, 29, 41, 9, 50},
            {1, 17, 4, 30, 23, 8},
            {0, 0, 0, 0, 0, 0},
            {47, 36, 20, 14, 24, 34},
            {16, 33, 4, 11, 3, 20},
            {31, 1, 44, 14, 22, 10},
            {21, 20, 24, 59, 20, 24},
            {0, 0, 0, 0, 0, 0},
            {13, 5, 35, 43, 26, 39},
            {26, 11, 20, 12, 53, 21},
            {7, 8, 10, 29, 44, 42},
            {9, 28, 55, 66, 20, 29},
            {0, 0, 0, 0, 0, 0},
            {33, 20, 1, 36, 3, 8},
            {4, 24, 44, 31, 29, 46},
            {19, 3, 39, 42, 55, 33},
            {36, 34, 55, 14, 46, 14},
            {0, 0, 0, 0, 0, 0},
            {16, 5, 32, 15, 1, 15},
            {25, 32, 30, 16, 1, 40},
            {40, 23, 43, 10, 23, 40},
            {15, 5, 25, 32, 25, 24},
            {0, 0, 0, 0, 0, 0},
            {18, 15, 7, 0, 31, 7},
            {42, 35, 31, 50, 7, 44},
            {14, 26, 5, 23, 14, 18},
            {54, 48, 9, 33, 20, 21},
            {0, 0, 0, 0, 0, 0},
            {15, 30, 24, 11, 8, 54},
            {49, 12, 22, 24, 49, 38},
            {11, 40, 21, 13, 46, 11},
            {20, 58, 19, 5, 5, 52},
            {0, 0, 0, 0, 0, 0},
            {49, 49, 41, 34, 41, 10},
            {22, 0, 35, 25, 33, 18},
            {35, 7, 14, 33, 39, 32},
            {44, 41, 3, 2, 13, 33},
            {0, 0, 0, 0, 0, 0},
            {56, 27, 34, 4, 12, 35},
            {41, 40, 36, 45, 3, 23},
            {31, 41, 16, 61, 5, 16},
            {4, 26, 10, 26, 20, 5},
            {0, 0, 0, 0, 0, 0},
            {6, 50, 7, 10, 14, 4},
            {14, 41, 1, 21, 14, 15},
            {36, 12, 2, 22, 8, 65},
            {32, 44, 22, 23, 25, 27},
            {0, 0, 0, 0, 0, 0},
            {9, 14, 31, 16, 30, 34},
            {25, 31, 37, 7, 4, 12},
            {31, 2, 12, 31, 46, 23},
            {38, 3, 22, 2, 28, 5},
            {0, 0, 0, 0, 0, 0},
            {52, 27, 16, 37, 20, 39},
            {11, 20, 42, 20, 54, 20},
            {43, 5, 49, 20, 15, 37},
            {1, 8, 16, 58, 13, 10},
            {0, 0, 0, 0, 0, 0},
            {30, 39, 33, 13, 23, 24},
            {26, 16, 16, 11, 9, 37},
            {46, 8, 24, 10, 16, 6},
            {5, 34, 28, 41, 9, 39},
            {0, 0, 0, 0, 0, 0},
            {23, 58, 11, 12, 49, 43},
            {9, 21, 43, 45, 39, 16},
            {38, 29, 18, 41, 25, 42},
            {23, 7, 28, 6, 31, 44},
            {0, 0, 0, 0, 0, 0},
            {28, 24, 44, 37, 48, 18},
            {43, 11, 41, 43, 18, 31},
            {2, 0, 39, 37, 14, 36},
            {43, 12, 27, 49, 37, 23},
            {0, 0, 0, 0, 0, 0},
            {35, 23, 16, 18, 1, 39},
            {16, 31, 12, 40, 38, 8},
            {35, 37, 7, 7, 46, 14},
            {57, 39, 39, 40, 25, 24},
            {0, 0, 0, 0, 0, 0},
            {11, 27, 45, 33, 45, 31},
            {9, 12, 46, 4, 20, 28},
            {5, 56, 47, 39, 1, 16},
            {24, 39, 20, 10, 3, 36},
        };
        DESeqDataSet dds = run(counts);
        long[] sf = new long[] {
            0x3FF3BD449E77F0AFL, 0x3FF2B2125824D48FL, 0x3FF3EB6CA6127FACL, 0x3FF4276A25DFCB5DL,
            0x3FF237946957F649L, 0x3FF427C66DDDA9D4L
        };
        double[] sizeFactors = dds.getSizeFactors();
        for (int j = 0; j < 6; j++) {
            StrictHex.assertBits("sizeFactor(" + j + ")", sf[j], sizeFactors[j]);
        }
        // the stage's inputs, built the way DESeqAnalysis.runComparison does
        double[] baseMean = new double[counts.length];
        double[] baseVar = new double[counts.length];
        for (int i = 0; i < counts.length; i++) {
            double[] norm = dds.getNormalizedCounts(i);
            baseMean[i] = X87Sum.rRowMean(norm);
            baseVar[i] = X87Sum.rRowVars(norm);
        }
        dds.setBaseMeans(baseMean);
        dds.setBaseVars(baseVar);
        org.apache.commons.math3.linear.RealMatrix design =
                DesignMatrix.createSimpleDesignMatrix(dds);
        dds.setDesignMatrix(design);
        DispersionEstimator.estimateDispersionsGeneEstWithGLM(dds,
                new org.deseq2.analysis.NegativeBinomialGLM.GLMResult[counts.length]);
        long[] alphaInit = new long[] {
            0x7FF00000000007A2L, 0x3FD4C333BFA49F43L, 0x3FC5647B40A03A19L, 0x3F92BDA0AB226C1EL,
            0x3FE020EDA6F81E0CL, 0x7FF00000000007A2L, 0x3FD83FD2E5F9A73AL, 0x3FCA3179FB9C61F9L,
            0x3FDC37287F9F4E2CL, 0x3FCB600E8F8DF6DCL, 0x7FF00000000007A2L, 0x3FDAE02A534C5E3BL,
            0x3FC3CF654C63FE04L, 0x3FD864E7C97D2911L, 0x3FBB13BA1A9EC7B2L, 0x7FF00000000007A2L,
            0x3FC31B64D78CAA4FL, 0x3FD1DCAC2849B4C3L, 0x3FCC909133A812E3L, 0x3FE3565134145E3AL,
            0x7FF00000000007A2L, 0x3FB8C3BEA48F2F03L, 0x3FDFBE1B7F9059DEL, 0x3FD8ADA88B90F114L,
            0x3FBBF0ABF80D0DDDL, 0x7FF00000000007A2L, 0x3FD0B6D466202AA8L, 0x3FD4779CF02A1906L,
            0x3E45798EE2308C3AL, 0x3FD571F5AEC10206L, 0x7FF00000000007A2L, 0x3FE7802545B9738DL,
            0x3FCB5B11EC4CFADFL, 0x3FD5267C1E6D6B11L, 0x3FCD8C705DC1A855L, 0x7FF00000000007A2L,
            0x3FDC181CF4C69670L, 0x3FD2613F8856FA89L, 0x3FC2863298B3046AL, 0x3FC00F324803B9F9L,
            0x7FF00000000007A2L, 0x3FE60203C4C4743FL, 0x3FC31015E73DC58BL, 0x3FC2D6FF7A21CFA5L,
            0x3FC8A5CB4D07E2A0L, 0x7FF00000000007A2L, 0x3FDC8D9BA13CACE0L, 0x3FCAFB16E307A81CL,
            0x3FDCBCF737642024L, 0x3FE7B73E69C0F5DBL, 0x7FF00000000007A2L, 0x3FC145C90A2A3CBBL,
            0x3FD2F31C88989819L, 0x3FCAC1825B8F72E4L, 0x3FE4ED40B4EA1092L, 0x7FF00000000007A2L,
            0x3FD85DB61574B0D7L, 0x3FCC735C0254CD93L, 0x3FDE2B43371A4B40L, 0x3FD93510AAE72BECL,
            0x7FF00000000007A2L, 0x3FE8E3D84E671BF6L, 0x3FE120185B15EF36L, 0x3FEB02B5DAA00AB2L,
            0x3F82FCCA11BBEC67L, 0x7FF00000000007A2L, 0x3FC641EB44650548L, 0x3E45798EE2308C3AL,
            0x3FDA8F6EFDC0CDD9L, 0x3FE9BD13F42B2C85L, 0x7FF00000000007A2L, 0x3FC0BEC6D2A90221L,
            0x3FD6B29397086760L, 0x3FD3150013FD1112L, 0x3FE6BDE2FFCA3C1DL, 0x7FF00000000007A2L,
            0x3E45798EE2308C3AL, 0x3FCCB3D0877C4AD0L, 0x3FD21811C3747675L, 0x3FD32D2231057718L,
            0x7FF00000000007A2L, 0x3FD84285CD1BBDA3L, 0x3FCFB724971B0A68L, 0x3F9D2C964B3F92A1L,
            0x3FD44145D045FF65L, 0x7FF00000000007A2L, 0x3FBC2D8B06233E23L, 0x3FC2AB43D67C9D2EL,
            0x3FE4F73F9E38A8DDL, 0x3FC30982C75FBA0BL, 0x7FF00000000007A2L, 0x3FD5A609AE2FF392L,
            0x3FD18D4FA9F2BD6CL, 0x3FDF8C5A0DC80C80L, 0x3F84F138B870E2C4L, 0x7FF00000000007A2L,
            0x3FC18C052D4416DBL, 0x3FE0A1A4DF5294DAL, 0x3FE685A9AE6DD223L, 0x3FD85F31231FA2F2L
        };
        long[] dispGeneEst = new long[] {
            0x7FF00000000007A2L, 0x3FE9F428A1A7F49AL, 0x3FD2A54915A21C7FL, 0x3FA8EC6B2ACC2CAAL,
            0x3FEF15F0E7708CF4L, 0x7FF00000000007A2L, 0x3FE230FE4AFD38B5L, 0x3FD56546D78233D7L,
            0x3FE00E0620461BE6L, 0x3FD86472FD344C16L, 0x7FF00000000007A2L, 0x3FE843D0CF156D48L,
            0x3FD3A907C5F199CFL, 0x3FDE662812F31D97L, 0x3FC2DCBB46C5DA87L, 0x7FF00000000007A2L,
            0x3FD0694A92D92BFBL, 0x3FE2687B7245DDD0L, 0x3FD6C6C948FDF3A3L, 0x3FE945A3FDC59F6AL,
            0x7FF00000000007A2L, 0x3FC2AD521643E2A6L, 0x3FE56531C09263ABL, 0x3FEDF64BB1833781L,
            0x3FC1814BC18F2742L, 0x7FF00000000007A2L, 0x3FD4D0CDE0389E0BL, 0x3FD611F812A1B713L,
            0x3E45798EE2308C3AL, 0x3FDC72936E4A3F3CL, 0x7FF00000000007A2L, 0x3FF5294E77F4BE84L,
            0x3FDDED8DC05BE850L, 0x3FE03508E46C1B87L, 0x3FD1435C42AE6C2CL, 0x7FF00000000007A2L,
            0x3FE88F5B4DDC9CF5L, 0x3FE911A4C16176CCL, 0x3FCA30D994A5E4BCL, 0x3FC4D86730C8A240L,
            0x7FF00000000007A2L, 0x3FF8EB5370822D0EL, 0x3FD54B4D5DDC7786L, 0x3FCF4428CE44EA41L,
            0x3FD6D6D8CDA7BD33L, 0x7FF00000000007A2L, 0x3FDF61DADECE55BCL, 0x3FD0886CCF8BBF4BL,
            0x3FE00C44A340494CL, 0x3FED5B725F919A77L, 0x7FF00000000007A2L, 0x3FCA7A71C6412555L,
            0x3FF5412B8506C4C9L, 0x3FCD9C6855074C39L, 0x3FF2CCF095941FADL, 0x7FF00000000007A2L,
            0x3FDCA7A2C98409C8L, 0x3FE01F5692C4D914L, 0x3FE4A25D3BAEAC74L, 0x3FE32B16D27FF02DL,
            0x7FF00000000007A2L, 0x3FE9CEB12F1EB33FL, 0x3FECDCC5613EAA12L, 0x3FF00EEF1DE3A6F5L,
            0x3FA7B28A726AB41BL, 0x7FF00000000007A2L, 0x3FCACA667D7A0E86L, 0x3E45798EE2308C3AL,
            0x3FE2C1AB8869DCBAL, 0x3FF2F9058547C5B1L, 0x7FF00000000007A2L, 0x3FC6807216CEBA66L,
            0x3FD7402CAD881DF5L, 0x3FE09FEE1AFE4A46L, 0x3FEBE3E489CC230FL, 0x7FF00000000007A2L,
            0x3E45798EE2308C3AL, 0x3FD0A2662D9CC6FDL, 0x3FD8654F6782416CL, 0x3FE1DE500B109FD5L,
            0x7FF00000000007A2L, 0x3FE1112BCB998EF9L, 0x3FD6851D560E7B6AL, 0x3FAD8AF298B54568L,
            0x3FE11017497F0F96L, 0x7FF00000000007A2L, 0x3FC2A7AC8423D4FFL, 0x3FCEA2020747A6C7L,
            0x40004CCD7C903E16L, 0x3FC92C34BD739274L, 0x7FF00000000007A2L, 0x3FEA8981F4FB9BAFL,
            0x3FD99E237173231FL, 0x3FE69BA128159EE3L, 0x3F9FBFFD3E4CAAA0L, 0x7FF00000000007A2L,
            0x3FCA091A7E1EC28BL, 0x3FE4E8501265212BL, 0x3FF4BDA42FD52C15L, 0x3FE1D425A8244B5CL
        };
        double[] init = DispersionInitializer.getInitialAlpha(dds, design,
                1e-8, Math.max(10.0, counts[0].length));
        double[] est = dds.getDispersionGeneEst();
        for (int i = 0; i < counts.length; i++) {
            StrictHex.assertBits("alphaInit(" + i + ")", alphaInit[i], init[i]);
            StrictHex.assertBits("dispGeneEst(" + i + ")", dispGeneEst[i], est[i]);
        }
    }

}
