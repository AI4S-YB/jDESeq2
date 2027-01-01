package org.deseq2;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.Assert;
import org.junit.Test;

public class GeneralDesignMatrixDecimalTest {
    @Test
    public void readsRDecimalBitsInAuxiliaryMatrices() throws IOException {
        Path csv = Files.createTempFile("deseq2-r-decimal", ".csv");
        try {
            // Expected bits from R 4.1.2 read.csv on x86-64, not a Java round trip.
            Files.writeString(csv, "gene,s1,s2,s3,s4,s5\n"
                    + "g,1.237644001152855,0.598379607729495,1.12438047855737,0.97119897783004,1.351752187530464\n",
                    StandardCharsets.UTF_8);
            double[][] matrix = GeneralDesignCLI.matrix(csv.toString(), List.of("g"),
                    List.of("s1", "s2", "s3", "s4", "s5"), "normMatrix", false);
            long[] expected = {0x3ff3cd63cbd0ac70L, 0x3fe325ecfdb953e2L, 0x3ff1fd76627aa2c0L,
                    0x3fef140fe0f6096eL, 0x3ff5a0c6e6dbd63aL};
            for (int i = 0; i < expected.length; i++) {
                Assert.assertEquals("sample " + (i + 1), expected[i], Double.doubleToRawLongBits(matrix[0][i]));
            }
        } finally {
            Files.delete(csv);
        }
    }
}
