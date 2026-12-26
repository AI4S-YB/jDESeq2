# DESeq2 Java 快速开始

## 1. 构建或解包

从源码构建需要 JDK 11 或 21 和 Ant。依赖 JAR 不随源码入库：在仓库根先执行 `python3 -IB verify/fetch_dependencies.py --lib lib`（从 Maven Central 下载并核对 SHA-256），再执行：

```bash
ant test
ant -f build-pure-java.xml test-jar-resource dist-pure-java
java -jar build/deseq2-pure-java.jar --help
```

如果已经拿到 `deseq2-pure-java.jar`，只需 JVM。无需 R、编译器或单独安装 BLAS、LAPACK。分发包内的 `.sha256` 可用 `sha256sum -c deseq2-pure-java.jar.sha256` 验证。

## 2. 准备三个文件

1. `counts.csv`：首列基因名，其余列是样本。表头使用唯一的样本名；也可用 Tab 分隔。小数向上取整，不能把空字段或非数值当作零。
2. `sample.info`：每行 `样本名  类型  组名`，空白分隔、无表头；组内顺序会影响计算顺序。第二列为原脚本保留字段。
3. `comp.info`：每行两个组名，空白分隔、无表头。例如 `J15 J21`。

仓库的 `demodata/` 有一套完整输入。GUI 用户可运行：

```bash
java -Xmx4g -cp build/deseq2-pure-java.jar org.deseq2.gui.DESeqGUI
```

导入计数矩阵，建立分组和对比，选择新的输出目录。每次比较将产生两张表和一份 PDF。若只需要 CLI，不必打开图形界面。
向导中把样本从"Unassigned Samples"拖进分组，比较方向固定为 log₂(处理组/对照组)。File 菜单可把分组和对比保存为 JSON 配置，下次用 Load Configuration 重新载入；重新导入样本名不同的矩阵会移除为旧矩阵建立的分组。

## 3. 执行三文件分析

下面用仓库内的演示数据，在一个新目录生成结果。请不要在存有旧结果的目录反复执行。

```bash
mkdir demo-output && cd demo-output
java -Xmx4g -jar ../build/deseq2-pure-java.jar \
  ../demodata/gene_count_matrix.csv ../demodata/sample.info ../demodata/comp.info true true
```

- 倒数第二个参数：`true` 逗号；`false` Tab；`auto` 自动检测。
- 最后一个参数：`true` 以比较的第一组为分母，`J15 J21` 对应 log₂(J21/J15)；`false` 方向相反。**文件名不随方向翻转**，请记录实际参数。
- 每个比较先过滤取整后行和 ≤10 的基因，再完成 Wald、异常值处理和 apeglm 收缩。输出 `*_results.all.xls`、`*_results.padj01.logFC2.xls` 和 `*_MAplot.pdf`。`.xls` 是 Tab 分隔文本，使用 UTF-8 打开。显著集按 `padj ≤ 0.01` 且 `|log₂FC| ≥ 1` 筛选。
- 默认使用实际 UTC 时间生成 PDF。需要可重放文件时，在 `-jar` 前加 `-Ddeseq2.pdf.epoch=946684800`。这会改变时间戳，不会修改输入或统计结果。

## 4. 任意设计公式

三文件流程固定为两组比较。多因子、交互、协变量或无截距设计用通用设计入口，输出与 R 的 `DESeq()` + `results()` 同构：

```bash
mkdir general-output
java -Xmx4g -cp build/deseq2-pure-java.jar org.deseq2.GeneralDesignCLI \
  counts.csv sample_info.csv "~batch+condition" general-output
```

`sample_info.csv` 首列是与计数矩阵列一致的样本名，其余每列一个变量（纯数字列为协变量，其他为因子）。常用选项放在 `-cp` 前：`-Ddeseq2.contrast=condition,B,A`（或每个系数一个数的数值对比）、`-Ddeseq2.coef=RESULTS_NAME`、`-Ddeseq2.lrt.reduced=~batch`、`-Ddeseq2.fitType=local`、`-Ddeseq2.lfcThreshold=0.5`、`-Ddeseq2.altHypothesis=greater`、`-Ddeseq2.normMatrix=FILE`、`-Ddeseq2.weights=FILE`。输出 `general_results.csv`、`general_dispersions.csv` 和 `general_size_factors.csv`。完整选项和未覆盖的 R 参数见 [README](README.md) 与 [验证说明](verify/README.md)。

选项名写错、大小写不符，或把别的入口的选项给了这个入口，程序会直接报错并列出它读取的选项，不会悄悄忽略。三文件 CLI 和 GUI 只读取 `-Ddeseq2.pdf.epoch`。

## 验收而非日常运行

下列命令用另一个目录、一个小型固定样例，对比两张表、一张 PDF 和写表前的双精度数值。运行该校验需要 JDK 和 Python（不需要 R）。在仓库根执行：

```bash
python3 -IB verify/check_offline_workflow.py --jar build/deseq2-pure-java.jar --out build/offline-new
```

Windows 的 Python 命令可用 `py`。全语料与 R 的验收流程、范围和限制见 [verify/README.md](verify/README.md)。本指南不对所有工作负载或平台作性能保证。
