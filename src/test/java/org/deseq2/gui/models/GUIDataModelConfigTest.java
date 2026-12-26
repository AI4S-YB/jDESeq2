package org.deseq2.gui.models;

import org.deseq2.data.CountMatrixInput;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import static org.junit.Assert.*;

/** Saving, loading and re-importing for the wizard's data model. */
public class GUIDataModelConfigTest {
    @Rule public TemporaryFolder temp = new TemporaryFolder();

    private static final String MATRIX = "gene,s1,s2,s3,s4\n"
            + "g1,1,2,3,4\n" + "g2,5.2,0,10,7\n" + "g3,0,0,0,0\n" + "g4,9,9,1,1\n";

    private File matrix(String name, String text) throws IOException {
        File file = temp.newFile(name);
        Files.write(file.toPath(), text.getBytes(StandardCharsets.UTF_8));
        return file;
    }

    private List<String> names(File dir) {
        return Arrays.stream(dir.list()).sorted().collect(Collectors.toList());
    }

    private static String quoted(String s) {
        return "\"" + s.replace("\\", "\\\\").replace("\"", "\\\"") + "\"";
    }

    private static void group(GUIDataModel model, String name, String... samples) {
        SampleGroup group = new SampleGroup(name);
        for (String sample : samples) group.addSample(sample);
        model.addSampleGroup(group);
    }

    @Test
    public void saveThenLoadRestoresMatrixGroupsAndComparisonsInOrder() throws Exception {
        File csv = matrix("counts.csv", MATRIX);
        GUIDataModel first = new GUIDataModel();
        CountMatrixInput input = first.importCountMatrix(csv);
        assertEquals(1, input.roundedValues);
        assertEquals(4, first.getGeneCount());
        group(first, "B", "s4", "s3");
        group(first, "A", "s1", "s2");
        first.addComparison(new ComparisonPair("B", "A"));

        File config = new File(temp.getRoot(), "config.json");
        first.saveConfiguration(config);
        String text = new String(Files.readAllBytes(config.toPath()), StandardCharsets.UTF_8);
        assertTrue(text.contains("\"version\": \"1.0\""));
        assertTrue(text.contains("\"countMatrixPath\": " + quoted(csv.getAbsolutePath())));

        GUIDataModel loaded = new GUIDataModel();
        loaded.loadConfiguration(config);
        assertEquals(first.getCountMatrix().getFilePath(), loaded.getCountMatrix().getFilePath());
        assertEquals(first.getCountMatrix().getGeneIds(), loaded.getCountMatrix().getGeneIds());
        assertEquals(first.getCountMatrix().getSampleIds(), loaded.getCountMatrix().getSampleIds());
        assertTrue(Arrays.deepEquals(first.getCountMatrix().getCounts(), loaded.getCountMatrix().getCounts()));
        assertEquals(2, loaded.getGroupCount());
        assertEquals("B", loaded.getSampleGroups().get(0).getName());
        assertEquals(Arrays.asList("s4", "s3"), loaded.getSampleGroups().get(0).getSamples());
        assertEquals(Arrays.asList("s1", "s2"), loaded.getSampleGroups().get(1).getSamples());
        assertEquals(1, loaded.getComparisonCount());
        assertEquals("A_vs_B", loaded.getComparisons().get(0).getComparisonName());
        assertEquals(1, loaded.getImport().roundedValues);
        assertEquals(4, loaded.getImport().preview.length);
        assertTrue(loaded.getUnassignedSamples().isEmpty());
    }

    @Test
    public void relativeMatrixPathIsResolvedAgainstTheConfigurationFile() throws Exception {
        File dir = temp.newFolder("project");
        File csv = new File(dir, "counts.csv");
        Files.write(csv.toPath(), MATRIX.getBytes(StandardCharsets.UTF_8));
        File config = new File(dir, "cfg.json");
        Files.write(config.toPath(), ("{\"version\":\"1.0\",\"countMatrixPath\":\"counts.csv\","
                + "\"groups\":[],\"comparisons\":[]}\n").getBytes(StandardCharsets.UTF_8));

        GUIDataModel model = new GUIDataModel();
        model.loadConfiguration(config);
        assertEquals(csv.getAbsolutePath(), model.getCountMatrix().getFilePath());
        assertEquals(0, model.getGroupCount());
    }

    private File invalidConfig(String body) throws IOException {
        File config = new File(temp.getRoot(), "invalid.json");
        Files.write(config.toPath(), body.getBytes(StandardCharsets.UTF_8));
        return config;
    }

    private static String config(File csv, String groups, String comparisons) {
        return "{\"version\":\"1.0\",\"countMatrixPath\":" + quoted(csv.getAbsolutePath())
                + ",\"groups\":[" + groups + "],\"comparisons\":[" + comparisons + "]}";
    }

    private static final String GROUP_A = "{\"name\":\"A\",\"samples\":[\"s1\",\"s2\"]}";
    private static final String GROUP_B = "{\"name\":\"B\",\"samples\":[\"s3\",\"s4\"]}";
    private static final String GROUP_EMPTY = "{\"name\":\"E\",\"samples\":[]}";
    private static final String A_TO_B = "{\"control\":\"A\",\"treatment\":\"B\"}";

    private void rejects(File csv, String groups, String comparisons, String message) throws Exception {
        rejectsBody(csv, config(csv, groups, comparisons), message);
    }

    private void rejectsBody(File csv, String body, String message) throws Exception {
        GUIDataModel model = new GUIDataModel();
        model.importCountMatrix(csv);
        group(model, "Old", "s1");
        File config = invalidConfig(body);
        try {
            model.loadConfiguration(config);
            fail("Expected rejection: " + message);
        } catch (IOException e) {
            assertTrue(e.getMessage(), e.getMessage().contains(message));
        }
        // A rejected file leaves the current matrix and groups untouched.
        assertEquals(1, model.getGroupCount());
        assertEquals("Old", model.getSampleGroups().get(0).getName());
        assertEquals(0, model.getComparisonCount());
    }

    @Test
    public void loadRejectsInconsistentContentAndKeepsTheCurrentState() throws Exception {
        File csv = matrix("counts.csv", MATRIX);
        rejects(csv, "{\"name\":\"A\",\"samples\":[\"s1\",\"s9\"]}", "", "s9");
        rejects(csv, "{\"name\":\"A\",\"samples\":[\"s1\",\"s2\"]},{\"name\":\"B\",\"samples\":[\"s3\",\"s1\"]}", "", "two groups");
        rejects(csv, "{\"name\":\"A\",\"samples\":[\"s1\"]},{\"name\":\"A\",\"samples\":[\"s2\"]}", "", "listed twice");
        rejects(csv, "{\"name\":\" \",\"samples\":[]}", "", "group name");
        rejects(csv, "{\"name\":\"A\",\"samples\":[1]}", "", "Invalid sample");
        rejects(csv, GROUP_A, "{\"control\":\"A\",\"treatment\":\"Z\"}", "unknown group");
        rejects(csv, GROUP_A, "{\"control\":\"A\",\"treatment\":\"A\"}", "same group");
        rejects(csv, GROUP_A + "," + GROUP_EMPTY, "{\"control\":\"A\",\"treatment\":\"E\"}", "without samples");
        rejects(csv, GROUP_A + "," + GROUP_B, A_TO_B + "," + A_TO_B, "listed twice");
        rejects(csv, GROUP_A, "{\"control\":\"A\"}", "Invalid comparison");
        rejectsBody(csv, config(csv, GROUP_A, "").replace("\"comparisons\":[", "\"other\":["), "comparisons");
    }

    @Test
    public void loadRejectsBrokenFiles() throws Exception {
        File csv = matrix("counts.csv", MATRIX);
        String good = config(csv, "", "");
        String[][] cases = {
                {good.replace("\"1.0\"", "\"2.0\""), "Unsupported configuration version"},
                {good.replace(quoted(csv.getAbsolutePath()), "\"\""), "Missing countMatrixPath"},
                {good.replace(quoted(csv.getAbsolutePath()), quoted(new File(temp.getRoot(), "nope.csv").getAbsolutePath())),
                        "Cannot read the configured count matrix"},
                {good.replace("\"groups\":[]", "\"group\":[]"), "groups"},
                {good.replace("\"comparisons\":[]", "\"comparison\":[]"), "comparisons"},
                {good.substring(0, good.length() - 2) + ",}", "unexpected character"},
                {"{\"a\":1,\"a\":2}", "duplicate key"},
                {"{\"a\":1} x", "trailing content"},
                {"[1,2]", "top level must be an object"},
                {"{\"a\":\"\\x\"}", "invalid escape"},
                {"{\"a\":01}", "expected ',' or '}'"},
                {"{\"a\":1e999}", "out of range"},
                {"", "unexpected end of input"},
        };
        for (String[] bad : cases) {
            try {
                new GUIDataModel().loadConfiguration(invalidConfig(bad[0]));
                fail("Expected rejection of " + bad[0]);
            } catch (IOException e) {
                assertTrue(bad[0] + " -> " + e.getMessage(), e.getMessage().contains(bad[1]));
            }
        }
        // Rejecting a file never touches the staged file of an earlier save.
        assertEquals(List.of("counts.csv", "invalid.json"), names(temp.getRoot()));

        // Non-UTF-8 bytes and oversized files are refused as well.
        File bytes = new File(temp.getRoot(), "gbk.json");
        Files.write(bytes.toPath(), new byte[]{'{', '"', 'a', '"', ':', '"', (byte) 0xD6, (byte) 0xD0, '"', '}'});
        try {
            new GUIDataModel().loadConfiguration(bytes);
            fail("Expected rejection of GBK bytes");
        } catch (IOException e) {
            assertTrue(e.getMessage(), e.getMessage().contains("not valid UTF-8"));
        }
        File big = new File(temp.getRoot(), "big.json");
        Files.write(big.toPath(), new byte[ConfigJson.MAX_BYTES + 1]);
        try {
            new GUIDataModel().loadConfiguration(big);
            fail("Expected rejection of an oversized file");
        } catch (IOException e) {
            assertTrue(e.getMessage(), e.getMessage().contains("larger than"));
        }
    }

    @Test
    public void importKeepsGroupsOnlyWhileEverySampleStillExists() throws Exception {
        File csv = matrix("counts.csv", MATRIX);
        GUIDataModel model = new GUIDataModel();
        model.importCountMatrix(csv);
        group(model, "A", "s1", "s2");
        group(model, "B", "s3", "s4");
        model.addComparison(new ComparisonPair("A", "B"));

        // Re-reading the same matrix keeps the grouping made for it.
        model.importCountMatrix(csv);
        assertEquals(2, model.getGroupCount());
        assertEquals(1, model.getComparisonCount());

        File other = matrix("other.csv", MATRIX.replace("s1", "t1").replace("s2", "t2")
                .replace("s3", "t3").replace("s4", "t4"));
        model.importCountMatrix(other);
        assertEquals(0, model.getGroupCount());
        assertEquals(0, model.getComparisonCount());
        assertEquals(Arrays.asList("t1", "t2", "t3", "t4"), model.getUnassignedSamples());
        assertEquals(other.getAbsolutePath(), model.getCountMatrix().getFilePath());

        // Partial overlap still counts as a different matrix.
        File partial = matrix("partial.csv", MATRIX.replace("s3", "t3").replace("s4", "t4"));
        GUIDataModel half = new GUIDataModel();
        half.importCountMatrix(csv);
        group(half, "A", "s1", "s2");
        group(half, "B", "s3", "s4");
        half.importCountMatrix(partial);
        assertEquals(0, half.getGroupCount());
        assertEquals(Arrays.asList("s1", "s2", "t3", "t4"), half.getUnassignedSamples());
    }

    @Test
    public void saveNeedsAMatrixAndWritesUtf8RegardlessOfPlatformCharset() throws Exception {
        GUIDataModel model = new GUIDataModel();
        try {
            model.saveConfiguration(new File(temp.getRoot(), "empty.json"));
            fail("Expected refusal without a matrix");
        } catch (IOException e) {
            assertEquals("No count matrix is loaded", e.getMessage());
        }

        File dir = temp.newFolder("数据 矩阵");
        File csv = new File(dir, "计数counts.csv");
        Files.write(csv.toPath(), MATRIX.getBytes(StandardCharsets.UTF_8));
        model.importCountMatrix(csv);
        group(model, "对照\tA", "s1");
        File config = new File(temp.getRoot(), "saved.json");
        model.saveConfiguration(config);

        String text = new String(Files.readAllBytes(config.toPath()), StandardCharsets.UTF_8);
        assertTrue(text.contains(quoted(csv.getAbsolutePath())));
        assertTrue(text.contains("对照\\tA"));
        GUIDataModel loaded = new GUIDataModel();
        loaded.loadConfiguration(config);
        assertEquals(csv.getAbsolutePath(), loaded.getCountMatrix().getFilePath());
        assertEquals("对照\tA", loaded.getSampleGroups().get(0).getName());
        assertEquals(List.of("saved.json"), names(temp.getRoot()).stream()
                .filter(name -> name.endsWith(".json")).collect(Collectors.toList()));
    }

    @Test
    public void failedSaveLeavesNeitherTargetNorStagedFile() throws Exception {
        File csv = matrix("counts.csv", MATRIX);
        GUIDataModel model = new GUIDataModel();
        model.importCountMatrix(csv);
        File target = temp.newFolder("occupied");
        Files.write(new File(target, "keep.txt").toPath(), new byte[] {1});
        try {
            model.saveConfiguration(target);
            fail("Expected refusal to replace a non-empty directory");
        } catch (IOException expected) {
            // the platform decides the exact reason
        }
        assertEquals(List.of("keep.txt"), names(target));
        assertEquals(List.of("counts.csv", "occupied"), names(temp.getRoot()));
    }

    @Test
    public void configJsonReadsEveryValueTypeStrictly() throws Exception {
        File file = new File(temp.getRoot(), "values.json");
        String text = "\ufeff{\"s\":\"a\\\"b\\\\/\\b\\f\\n\\r\\t\\u0041\\u4e2d\",\"i\":-7,\"big\":1234567890123456789,"
                + "\"d\":1.5e3,\"t\":true,\"f\":false,\"n\":null,\"o\":{\"x\":[1,\"two\",[]]},\"z\":{},\"e\":[]}";
        Files.write(file.toPath(), text.getBytes(StandardCharsets.UTF_8));
        Map<String, Object> root = ConfigJson.readObject(file.toPath());
        assertEquals("a\"b\\/\b\f\n\r\tA中", root.get("s"));
        assertEquals(-7L, root.get("i"));
        assertEquals(1234567890123456789L, root.get("big"));
        assertEquals(1500.0, root.get("d"));
        assertEquals(Boolean.TRUE, root.get("t"));
        assertEquals(Boolean.FALSE, root.get("f"));
        assertNull(root.get("n"));
        assertEquals(Arrays.asList(1L, "two", List.of()), ((Map<?, ?>) root.get("o")).get("x"));
        assertEquals(Map.of(), root.get("z"));
        assertEquals(List.of(), root.get("e"));
    }
}
