package org.deseq2.strict;

import org.deseq2.math.X87Sum;
import org.junit.Test;

/**
 * Golden vectors from R 4.1.2's long double reductions (verify/oracle/
 * x87_oracle.R): sum(), rowMeans(), the two-pass mean() and
 * genefilter::rowVars(), over uniform, mixed-scale, cancelling, denormal
 * and overflowing inputs.
 */
public class X87ReductionsGoldenTest {

    /** R case 0, n=1 */
    @Test
    public void reductions000_n1() {
        double[] x = StrictHex.D(new long[] {
            0x412A70D7D713188BL
        });
        StrictHex.assertBits("sum", 0x412A70D7D713188BL, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x412A70D7D713188BL, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x412A70D7D713188BL, X87Sum.rMean(x));
    }

    /** R case 23, n=1 */
    @Test
    public void reductions001_n1() {
        double[] x = StrictHex.D(new long[] {
            0x3FED2A2943CCCCCCL
        });
        StrictHex.assertBits("sum", 0x3FED2A2943CCCCCCL, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x3FED2A2943CCCCCCL, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x3FED2A2943CCCCCCL, X87Sum.rMean(x));
    }

    /** R case 46, n=2 */
    @Test
    public void reductions002_n2() {
        double[] x = StrictHex.D(new long[] {
            0x40EC7E8000000000L, 0x40F6378000000000L
        });
        StrictHex.assertBits("sum", 0x41023B6000000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x40F23B6000000000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x40F23B6000000000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x41BFC21E08000000L, X87Sum.rRowVars(x));
    }

    /** R case 69, n=2 */
    @Test
    public void reductions003_n2() {
        double[] x = StrictHex.D(new long[] {
            0x405D3B0DE64A0000L, 0x40830EB4EB570000L
        });
        StrictHex.assertBits("sum", 0x4086B616A8204000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x4076B616A8204000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x4076B616A8204000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x40FDA8AE6FE3391CL, X87Sum.rRowVars(x));
    }

    /** R case 92, n=3 */
    @Test
    public void reductions004_n3() {
        double[] x = StrictHex.D(new long[] {
            0xC00EA66509E00000L, 0xC00EA66509E00000L, 0xC00EA66509E00000L
        });
        StrictHex.assertBits("sum", 0xC026FCCBC7680000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0xC00EA66509E00000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0xC00EA66509E00000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x0000000000000000L, X87Sum.rRowVars(x));
    }

    /** R case 115, n=3 */
    @Test
    public void reductions005_n3() {
        double[] x = StrictHex.D(new long[] {
            0x7FDDD1D2AB45C4E5L, 0x7FD48FAB533FE990L, 0x7FD537306E664E69L
        });
        StrictHex.assertBits("sum", 0x7FF0000000000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x7FD7DD8F79A3FEF5L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x7FD7DD8F79A3FEF5L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x7FF0000000000000L, X87Sum.rRowVars(x));
    }

    /** R case 138, n=4 */
    @Test
    public void reductions006_n4() {
        double[] x = StrictHex.D(new long[] {
            0x4197D78400000000L, 0x4197D78400000000L, 0x4197D78400000000L, 0x4197D78400000000L
        });
        StrictHex.assertBits("sum", 0x41B7D78400000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x4197D78400000000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x4197D78400000000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x0000000000000000L, X87Sum.rRowVars(x));
    }

    /** R case 161, n=5 */
    @Test
    public void reductions007_n5() {
        double[] x = StrictHex.D(new long[] {
            0x4341C37937E08000L, 0x3FF0000000000000L, 0xC341C37937E08000L, 0x3FE7160A7D600000L,
            0x3FEA1200E6000000L
        });
        StrictHex.assertBits("sum", 0x40044A02D8D80000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x3FE03B357A466666L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x3FE03D225D3D70A4L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4683B8B5B5056E17L, X87Sum.rRowVars(x));
    }

    /** R case 184, n=5 */
    @Test
    public void reductions008_n5() {
        double[] x = StrictHex.D(new long[] {
            0x01151503C8DAA47AL, 0x00000000001F462AL, 0x00000000006AE886L, 0x00DD34EFC9A0F72AL,
            0x00EA5C94A072A2F5L
        });
        StrictHex.assertBits("sum", 0x011A33E5598308D5L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x00F4F6511468D3DEL, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x00F4F6511468D3DEL, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x0000000000000000L, X87Sum.rRowVars(x));
    }

    /** R case 207, n=6 */
    @Test
    public void reductions009_n6() {
        double[] x = StrictHex.D(new long[] {
            0x3FF86330AD93565FL, 0x3FCC2A568AD60705L, 0x3FDA7C3914D038FBL, 0x3FD0CCBD31857546L,
            0x3FD7950B2EDB3236L, 0x400B0C101B230418L
        });
        StrictHex.assertBits("sum", 0x4018AE0704A015E3L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x3FF07404ADC00E98L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x3FF07404ADC00E98L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x3FF91108B62B5AB4L, X87Sum.rRowVars(x));
    }

    /** R case 230, n=6 */
    @Test
    public void reductions010_n6() {
        double[] x = StrictHex.D(new long[] {
            0x410C344D4A9667CAL, 0x3F7C1D8C0D0EF535L, 0x3FBD825990F81D19L, 0xBE229EE3D7D6F2EBL,
            0x3F8231EA7B502B44L, 0x417B6550AD7611C8L
        });
        StrictHex.assertBits("sum", 0x417B9DB94A23E591L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x41526926316D43B6L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x41526926316D43B6L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x42DF2C6446EC6DA3L, X87Sum.rRowVars(x));
    }

    /** R case 253, n=7 */
    @Test
    public void reductions011_n7() {
        double[] x = StrictHex.D(new long[] {
            0x3FF0613CA4B33333L, 0x3FD8840915333334L, 0x40059CBEE6666667L, 0x401151CA1A266666L,
            0x4006E84492D9999AL, 0x3FF620AE14E66666L, 0x40012FEEF599999AL
        });
        StrictHex.assertBits("sum", 0x402DAA7F48A66666L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x4000F3B672A83A84L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x4000F3B672A83A84L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x3FFC1959B93DED4BL, X87Sum.rRowVars(x));
    }

    /** R case 276, n=7 */
    @Test
    public void reductions012_n7() {
        double[] x = StrictHex.D(new long[] {
            0x40EFEC0000000000L, 0x40DB608000000000L, 0x40E7228000000000L, 0x40E8C48000000000L,
            0x40F20B9000000000L, 0x40D33D0000000000L, 0x40F4FB3000000000L
        });
        StrictHex.assertBits("sum", 0x4116A5E800000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x40E9E22DB6DB6DB7L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x40E9E22DB6DB6DB7L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x41C11BD8CFF9E79FL, X87Sum.rRowVars(x));
    }

    /** R case 299, n=8 */
    @Test
    public void reductions013_n8() {
        double[] x = StrictHex.D(new long[] {
            0x40635823C7A40000L, 0x4075239B6C790000L, 0x4064ACDE94AD0000L, 0x40663D36CFFB0000L,
            0x405CBD0B4D1E0000L, 0x407636E9E6380000L, 0x407D73EE1FC50000L, 0x408119C686E5C000L
        });
        StrictHex.assertBits("sum", 0x40A22A4BFD35E000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x40722A4BFD35E000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x40722A4BFD35E000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x40D97AC4C578B326L, X87Sum.rRowVars(x));
    }

    /** R case 322, n=9 */
    @Test
    public void reductions014_n9() {
        double[] x = StrictHex.D(new long[] {
            0x400AF7CEEC500000L, 0x400AF7CEEC500000L, 0x400AF7CEEC500000L, 0x400AF7CEEC500000L,
            0x400AF7CEEC500000L, 0x400AF7CEEC500000L, 0x400AF7CEEC500000L, 0x400AF7CEEC500000L,
            0x400AF7CEEC500000L
        });
        StrictHex.assertBits("sum", 0x403E56C8C9DA0000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x400AF7CEEC500000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x400AF7CEEC500000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x0000000000000000L, X87Sum.rRowVars(x));
    }

    /** R case 345, n=9 */
    @Test
    public void reductions015_n9() {
        double[] x = StrictHex.D(new long[] {
            0x7FE0A182378391D8L, 0x7FDD133CE4433EAFL, 0x7FD4443E93D8C330L, 0x7FDC11BE2212CD07L,
            0x7FD9143E9CADE5DDL, 0x7FDE42346348F800L, 0x7FD88F1D34DF2332L, 0x7FE1A41A06798158L,
            0x7FD39C94D4694237L
        });
        StrictHex.assertBits("sum", 0x7FF0000000000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x7FDB4610CA99CD65L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x7FDB4610CA99CD65L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x7FF0000000000000L, X87Sum.rRowVars(x));
    }

    /** R case 368, n=10 */
    @Test
    public void reductions016_n10() {
        double[] x = StrictHex.D(new long[] {
            0x4197D78400000000L, 0x4197D78400000001L, 0x4197D783FFFFFFFFL, 0x4197D783FFFFFFFFL,
            0x4197D783FFFFFFFFL, 0x4197D783FFFFFFFFL, 0x4197D78400000001L, 0x4197D78400000001L,
            0x4197D783FFFFFFFFL, 0x4197D783FFFFFFFFL
        });
        StrictHex.assertBits("sum", 0x41CDCD6500000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x4197D78400000000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x4197D78400000000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x3CB0000000000000L, X87Sum.rRowVars(x));
    }

    /** R case 391, n=10 */
    @Test
    public void reductions017_n10() {
        double[] x = StrictHex.D(new long[] {
            0x4341C37937E08000L, 0x3FF0000000000000L, 0xC341C37937E08000L, 0x3FE30E73AA200000L,
            0x3FE36D4207200000L, 0x3FCF8EBDCD000000L, 0x3FD8D17B1BC00000L, 0x3FA58CBEA4000000L,
            0x3FD72450BE800000L, 0x3FE54E29B2400000L
        });
        StrictHex.assertBits("sum", 0x400F40502B880000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x3FD9004022D33333L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x3FD900536078F5C3L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x467187BDF63DB731L, X87Sum.rRowVars(x));
    }

    /** R case 414, n=12 */
    @Test
    public void reductions018_n12() {
        double[] x = StrictHex.D(new long[] {
            0x0000000000007F0EL, 0x000000000006EF5EL, 0x00617132DCE8989DL, 0x00000000568EF0BBL,
            0x0000001665812DDAL, 0x014AC139F3B271CCL, 0x012B4F3D12B83A31L, 0x0000001FA531D9AAL,
            0x01A1AAAE6CB7B3FEL, 0x00000000008EB542L, 0x0000002D587518EFL, 0x000047DA047A8DF2L
        });
        StrictHex.assertBits("sum", 0x01A23103A8D082ADL, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x0168415A366B58E7L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x0168415A366B58E7L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x0000000000000000L, X87Sum.rRowVars(x));
    }

    /** R case 437, n=12 */
    @Test
    public void reductions019_n12() {
        double[] x = StrictHex.D(new long[] {
            0x3FF0BD3A30D20375L, 0x3FD570C6FF99DB00L, 0x3FDADA8518038AEFL, 0x3FD311E6960D1FC6L,
            0x3FD18C249FC7887EL, 0x3FD367E40AF3A2ACL, 0x3FE7F8200B8B57C2L, 0x3FCE89B3928533D0L,
            0x3FD491737BB11675L, 0x400FBC8622A1CE51L, 0x3FDC83E539BD9568L, 0x3FD1CE1948F4BB52L
        });
        StrictHex.assertBits("sum", 0x40215A17087BC70FL, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x3FE722C960A50969L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x3FE722C960A50969L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x3FF199DD2F4EDE40L, X87Sum.rRowVars(x));
    }

    /** R case 460, n=16 */
    @Test
    public void reductions020_n16() {
        double[] x = StrictHex.D(new long[] {
            0xBFE1907262EA0F0EL, 0xBE5C648B78DF71C4L, 0xBFD7EB99D05C12C8L, 0x40162C9A753145F2L,
            0x411C2309BDA207D3L, 0x41E0AE800404F1ADL, 0xBFEFEA9667A6ED7EL, 0x3F389C96ED21C7D1L,
            0x3F54817786FBB508L, 0xBFF5C9154F1BBC23L, 0xBF0388252E3EC9B4L, 0x406FED8C3B8C61BEL,
            0xBEF3E17ACC1D476CL, 0x3E6F444C3194B9E8L, 0x3F079132E77EAE99L, 0x4064240AD8CF3B21L
        });
        StrictHex.assertBits("sum", 0x41E0AF6150ACE4E2L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x41A0AF6150ACE4E2L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x41A0AF6150ACE4E2L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4391644FE6E7E22AL, X87Sum.rRowVars(x));
    }

    /** R case 483, n=24 */
    @Test
    public void reductions021_n24() {
        double[] x = StrictHex.D(new long[] {
            0x3FE76A7283333334L, 0x3FE9A4487F000000L, 0x40116B9FF08CCCCDL, 0x40129ED7CB59999AL,
            0x400908607CE66667L, 0x400842A937800000L, 0x3FE2041F7A99999AL, 0x400250D1B4733333L,
            0x4013B45FC4C66666L, 0x3FE3904F60333333L, 0x400CC1B42A59999AL, 0x3FD8E8F654666666L,
            0x4011152F0C2CCCCDL, 0x3FEBDF9ADD99999AL, 0x4010EE7DFFC66666L, 0x3FF0A35DA8E66666L,
            0x40031FD8F1B33333L, 0x3FFA20DD67B33333L, 0x3FDA905DF399999AL, 0x3FD7509F47333334L,
            0x4008726F10E66667L, 0x4007C613ED19999AL, 0x3FFA016A2B4CCCCCL, 0x4012819CC6E00000L
        });
        StrictHex.assertBits("sum", 0x404C49AF06866666L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x4002DBCA0459999AL, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x4002DBCA0459999AL, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4004BB8E1C6077A3L, X87Sum.rRowVars(x));
    }

    /** R case 506, n=24 */
    @Test
    public void reductions022_n24() {
        double[] x = StrictHex.D(new long[] {
            0x40E356E000000000L, 0x40F05FC000000000L, 0x40E99FC000000000L, 0x40F1C22000000000L,
            0x40E0156000000000L, 0x40F7FA8000000000L, 0x40F57E0000000000L, 0x40F7C1E000000000L,
            0x40E257E000000000L, 0x40E6EAA000000000L, 0x40F459E000000000L, 0x40F26B7000000000L,
            0x40E73E2000000000L, 0x40E3EF4000000000L, 0x40F5401000000000L, 0x40EFEE8000000000L,
            0x40B4410000000000L, 0x40F0613000000000L, 0x40F0349000000000L, 0x40EFBD2000000000L,
            0x40E0C66000000000L, 0x40EE1E8000000000L, 0x40F7FAB000000000L, 0x40C2DB0000000000L
        });
        StrictHex.assertBits("sum", 0x4135F97B00000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x40ED4CA400000000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x40ED4CA400000000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x41C42D565B9F4DEAL, X87Sum.rRowVars(x));
    }

    /** R case 529, n=48 */
    @Test
    public void reductions023_n48() {
        double[] x = StrictHex.D(new long[] {
            0x408C47FAA1230000L, 0x4077E98E21748000L, 0x4068F6AEAC590000L, 0x405D9FE989700000L,
            0x4078FFF462450000L, 0x408942989B818000L, 0x408575094B134000L, 0x405EDBEC46960000L,
            0x408AB9A3D8B40000L, 0x40719539AB510000L, 0x407681B887028000L, 0x40838B302E814000L,
            0x408D95D7F2474000L, 0x407344C82CE00000L, 0x408223D227440000L, 0x407C51F4AB1F0000L,
            0x408CB4B7BCD1C000L, 0x4088C250D4794000L, 0x407CC0F20CCE0000L, 0x408CE33A919F8000L,
            0x40877D363DC28000L, 0x40853E4095644000L, 0x408A22A5379EC000L, 0x4087645957F10000L,
            0x401DFD639F000000L, 0x40705E5CCE250000L, 0x4085CAE1039F0000L, 0x406AAB53EECA0000L,
            0x4060A1DDD5040000L, 0x406E76701D330000L, 0x40554E6E92640000L, 0x408B62A2891DC000L,
            0x4070D4D7DCA20000L, 0x4082AE3905E0C000L, 0x4081F806CA228000L, 0x40755C47C2048000L,
            0x40772DF15E6B0000L, 0x4078DB1F37D08000L, 0x408A9FCDC3A00000L, 0x408D877801564000L,
            0x408BF980E0930000L, 0x4076E9B110FE8000L, 0x40865A2027E08000L, 0x4086210568F38000L,
            0x40752CF581F88000L, 0x4082D4639492C000L, 0x408AD69ECCA80000L, 0x4066685F3FE20000L
        });
        StrictHex.assertBits("sum", 0x40D913B9000DBC00L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x4080B7D0AAB3D2ABL, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x4080B7D0AAB3D2ABL, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x40F3487B68C44B75L, X87Sum.rRowVars(x));
    }

    /** R case 552, n=48 */
    @Test
    public void reductions024_n48() {
        double[] x = StrictHex.D(new long[] {
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L,
            0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L, 0xC0084CE867A00000L
        });
        StrictHex.assertBits("sum", 0xC06239AE4DB80000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0xC0084CE867A00000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0xC0084CE867A00000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x0000000000000000L, X87Sum.rRowVars(x));
    }

    /** R case 644, n=3 */
    @Test
    public void reductions025_n3() {
        double[] x = StrictHex.D(new long[] {
            0x3FE0000000000000L, 0x3FE0000000000000L, 0x4008000000000000L
        });
        StrictHex.assertBits("sum", 0x4010000000000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x3FF5555555555555L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x3FF5555555555555L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4000AAAAAAAAAAABL, X87Sum.rRowVars(x));
    }

    /** R case 667, n=8 */
    @Test
    public void reductions026_n8() {
        double[] x = StrictHex.D(new long[] {
            0x4008000000000000L, 0x4000000000000000L, 0xC004000000000000L, 0x3FE0000000000000L,
            0x4000000000000000L, 0x4000000000000000L, 0x4008000000000000L, 0xC004000000000000L
        });
        StrictHex.assertBits("sum", 0x401E000000000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x3FEE000000000000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x3FEE000000000000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4014692492492492L, X87Sum.rRowVars(x));
    }

    /** R case 690, n=4 */
    @Test
    public void reductions027_n4() {
        double[] x = StrictHex.D(new long[] {
            0x4008000000000000L, 0x3FF0000000000000L, 0x3FE0000000000000L, 0x401C000000000000L
        });
        StrictHex.assertBits("sum", 0x4027000000000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x4007000000000000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x4007000000000000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4021755555555555L, X87Sum.rRowVars(x));
    }

    /** R case 736, n=4 */
    @Test
    public void reductions028_n4() {
        double[] x = StrictHex.D(new long[] {
            0x401C000000000000L, 0x3E45798EE2308C3AL, 0x3FF8000000000000L, 0x3FF8000000000000L
        });
        StrictHex.assertBits("sum", 0x402400000055E63CL, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x400400000055E63CL, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x400400000055E63CL, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4022FFFFFF70D59DL, X87Sum.rRowVars(x));
    }

    /** R case 759, n=48 */
    @Test
    public void reductions029_n48() {
        double[] x = StrictHex.D(new long[] {
            0x3E45798EE2308C3AL, 0x4000000000000000L, 0x4008000000000000L, 0x3FF0000000000000L,
            0x3E45798EE2308C3AL, 0x3FF0000000000000L, 0xC004000000000000L, 0x3FF0000000000000L,
            0xC004000000000000L, 0xC004000000000000L, 0x3E45798EE2308C3AL, 0x4000000000000000L,
            0x4008000000000000L, 0x3E45798EE2308C3AL, 0x4000000000000000L, 0x3FF8000000000000L,
            0x4000000000000000L, 0x3FF8000000000000L, 0x3FF0000000000000L, 0x401C000000000000L,
            0x3FE0000000000000L, 0x40C81CD6C8B43958L, 0xC004000000000000L, 0x3FE0000000000000L,
            0x3FF0000000000000L, 0x3FF0000000000000L, 0x3E45798EE2308C3AL, 0x3FF8000000000000L,
            0x4000000000000000L, 0x3FF8000000000000L, 0x3FF0000000000000L, 0x3E45798EE2308C3AL,
            0xC004000000000000L, 0x3FE0000000000000L, 0x3FE0000000000000L, 0xC004000000000000L,
            0x401C000000000000L, 0x4000000000000000L, 0x3E45798EE2308C3AL, 0x4008000000000000L,
            0xC004000000000000L, 0x4008000000000000L, 0xC004000000000000L, 0x4008000000000000L,
            0x401C000000000000L, 0x4008000000000000L, 0x40C81CD6C8B43958L, 0xC004000000000000L
        });
        StrictHex.assertBits("sum", 0x40D827B6C8B48481L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x40801A79DB230301L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x40801A79DB230301L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4157B4EF75D47719L, X87Sum.rRowVars(x));
    }

    /** R case 805, n=5 */
    @Test
    public void reductions030_n5() {
        double[] x = StrictHex.D(new long[] {
            0x401C000000000000L, 0x3FF8000000000000L, 0xC004000000000000L, 0x401C000000000000L,
            0x401C000000000000L
        });
        StrictHex.assertBits("sum", 0x4034000000000000L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x4010000000000000L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x4010000000000000L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4032E00000000000L, X87Sum.rRowVars(x));
    }

    /** R case 828, n=12 */
    @Test
    public void reductions031_n12() {
        double[] x = StrictHex.D(new long[] {
            0x40C81CD6C8B43958L, 0x40C81CD6C8B43958L, 0x3E45798EE2308C3AL, 0x40C81CD6C8B43958L,
            0x40C81CD6C8B43958L, 0x40C81CD6C8B43958L, 0x3FF0000000000000L, 0x4008000000000000L,
            0x4008000000000000L, 0x3FE0000000000000L, 0x3FE0000000000000L, 0x3FE0000000000000L
        });
        StrictHex.assertBits("sum", 0x40EE251C7AE14D0CL, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x40B418BDA740DE08L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x40B418BDA740DE08L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x4183444A53D005C8L, X87Sum.rRowVars(x));
    }

    /** R case 851, n=13 */
    @Test
    public void reductions032_n13() {
        double[] x = StrictHex.D(new long[] {
            0xC25DF45A2E4DB8AFL, 0x4259D33CDA700A96L, 0xC2631F1F88ED503EL, 0x4251A095CACEABF2L,
            0x426DEF8C0B70E3B7L, 0x42672184CEA0532BL, 0x42208CB66C1F5BE7L, 0x423800C6460EE420L,
            0x426592A7952BD82AL, 0xC250F98D0BA21CBCL, 0xC2523A92A54D78ACL, 0x4277E0E44FC7E12CL,
            0xC26952BF9D11A854L
        });
        StrictHex.assertBits("sum", 0x4281C88C9ED497D3L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0x4245E32339A33104L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0x4245E32339A33104L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x44DC4684DAB0F0FDL, X87Sum.rRowVars(x));
    }

    /** R case 874, n=36 */
    @Test
    public void reductions033_n36() {
        double[] x = StrictHex.D(new long[] {
            0xC2774918034BDDDAL, 0xC2768DA7C19CFAD3L, 0xC23968A2DF1ABCEDL, 0xC27112072813DC4FL,
            0x4249720C3FAD0406L, 0x427231C682EB4D8CL, 0x42724F1873296AFEL, 0x425C3512F55A8162L,
            0xC2664C9CAD17827AL, 0x4274B4DB1918144EL, 0xC27CC07E4FBD51DFL, 0x4258A38018A7E7B4L,
            0x426BC77F19734E6DL, 0x426074B209F4A51DL, 0x4246408F64381F45L, 0x426DDC0845BA4F0DL,
            0x426835001D5B75F8L, 0xC26D71BB16154886L, 0x42146E88FF877E78L, 0xC261117795F1DDFEL,
            0xC26C0512125CCDA8L, 0x42686896313AA42FL, 0x4273AB0C5199C1A9L, 0xC261337004B490AFL,
            0xC276CE9B4E74DF2CL, 0xC2777CA22AA1A0F9L, 0x427497D6C89CAAC8L, 0xC266772EF79587E3L,
            0xC27301816562E72FL, 0xC26B988B98816789L, 0x425D9253A2D82943L, 0x425FB8071E24AD6FL,
            0x42818334FCF3AE72L, 0x426234577CD1BBBFL, 0xC242201F406BA5E6L, 0xC269A53231AF32DEL
        });
        StrictHex.assertBits("sum", 0xC271EA4D80636EC9L, X87Sum.sum(x));
        StrictHex.assertBits("rowMeans", 0xC21FD96D56061A49L, X87Sum.rRowMean(x));
        StrictHex.assertBits("mean", 0xC21FD96D56061A49L, X87Sum.rMean(x));
        StrictHex.assertBits("rowVars", 0x44F00AB968BDC5F8L, X87Sum.rRowVars(x));
    }

    /** R's two-pass mean of two values is the plain (a + b)/2 */
    @Test
    public void twoValueMeanIsPlainMean() {
        double a = StrictHex.D(0x3FD12D496963543EL);
        double b = StrictHex.D(0x3FC7298AF2A41C6DL);
        StrictHex.assertBits("mean", (a + b) / 2.0, X87Sum.rMean(new double[] {a, b}));
        StrictHex.assertBits("rowVars of one value is NaN", Double.NaN, X87Sum.rRowVars(new double[] {a}));
    }
    /** R's long double sum is NOT the plain double sum: 0.1 + 0.2 + 0.3 */
    @Test
    public void plainDoubleSumDiffers() {
        double[] x = {0.1, 0.2, 0.3};
        double plain = (0.0 + x[0]) + x[1] + x[2];
        org.junit.Assert.assertNotEquals(StrictHex.bits(plain), StrictHex.bits(X87Sum.sum(x)));
        StrictHex.assertBits("R sum", 0.6, X87Sum.sum(x));
    }
}
