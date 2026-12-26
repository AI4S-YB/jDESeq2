# jDESeq2

**RNA-seq differential expression analysis in pure Java.** Run a three-file comparison from the command line or the Swing desktop wizard. Both produce full and filtered tables and an MA plot PDF. The JVM is the only runtime requirement; R is used for reference testing, not for analysis.

[Quick start / 快速开始](QUICK_START.md) · [Verification / 验证](verify/README.md) · [License / 许可](#许可与第三方代码) · [Issues](https://github.com/AI4S-YB/jDESeq2/issues)

## 2.0.0 概览

jDESeq2 用 Java 实现 RNA-seq 差异表达分析。三文件命令行和桌面向导共用两组 Wald 检验、异常值替换和 apeglm 收缩流程。通用设计入口还支持批次校正、交互项、自定义对比和似然比检验（LRT）。

| 2026-12-23 本地验证 | 结果 |
| --- | --- |
| Windows JDK 21、Linux（WSL）JDK 11 | 各 53 个 JUnit 套件、1,310 个测试通过，无跳过 |
| 核心语料 | 两端各 30 个案例、306 个文件，数值和文件字节差异均为 0 |
| 原脚本及扩展工作流 | 9 个工作流、63 个输出文件与对应 R 参考逐字节一致 |
| 桌面向导 | 32 步自动化测试通过，导出 CSV 按单元格核对原值 |
| 原三文件流程耗时中位数 | Java 15.055 秒，R 35.500 秒（同一主机、同一 CPU） |

参考版本为 R 4.1.2、DESeq2 1.34.0 和 apeglm 1.16.0。PDF 对比固定生成时间。以上是指定环境、数据与选项下的实测结果，不代表任意输入或所有 R 接口都能逐位复现。详见[验证边界](#验证边界)及[实测记录](docs/SEMANTIC_DIFFS.md#界面修订后的复验2026-12-23)。

## 构建与运行

安装 JDK 11 或 21、Ant 和 Python 3.10+。下列命令从 Maven Central 获取 8 个构建和测试依赖，按锁文件逐项校验 SHA-256，再构建 Java 11 兼容的 JAR。Windows 可将 `python3` 换为 `py`；离线构建可在第一条命令后加 `--from-dir 受信任目录`。

```bash
python3 -IB verify/fetch_dependencies.py --lib lib
ant test
ant -f build-pure-java.xml test-jar-resource dist-pure-java
java -jar build/deseq2-pure-java.jar --help
```

**原软件三文件入口**（在一个新目录输出，不往 `demodata/` 写文件）：

```bash
mkdir my-results && cd my-results
java -Xmx4g -jar ../build/deseq2-pure-java.jar \
  ../demodata/gene_count_matrix.csv ../demodata/sample.info ../demodata/comp.info true true
```

第 4 个参数是分隔符：`true` 表示逗号，`false` 表示 Tab，省略则自动识别。第 5 个参数是 `refAtFirst`：对 `comp.info` 中的 `A B`，`true` 表示 log₂(B/A)，`false`（默认）表示 log₂(A/B)。两种方向的文件名前缀都保持 `A_vs_B`，不要在同一目录覆盖另一方向的结果。

每次比较按 `sample.info` 组内顺序取样；先对计数向上取整，再保留所选样本计数和 **大于 10** 的基因。输出：

- `A_vs_B_results.all.xls`：按 padj 排序的六列表格。`log2FoldChange`、`lfcSE` 是 apeglm 收缩后的估计及后验标准差；`pvalue`、`padj` 保留检验结果。
- `A_vs_B_results.padj01.logFC2.xls`：`padj ≤ 0.01` 且 `|收缩后 log₂FC| ≥ 1` 的行。这两个 `.xls` 都是 UTF-8 Tab 文本，不是二进制 Excel 文件。
- `A_vs_B_MAplot.pdf`：使用未按 padj 排序的结果绘制。为对齐原始 `DiffAnalysis.r`，保留 `paste0` 产生的两行标题和 geneplotter 的自动纵轴。PDF 为 R 4.1.2 默认设备兼容格式，Creator/Producer 是兼容字段，并不表示 Java 程序调用了 R。

**GUI**：在项目根运行 `java -Xmx4g -cp build/deseq2-pure-java.jar org.deseq2.gui.DESeqGUI`，或使用 `bash run_gui_jar.sh` / `run_gui_jar.bat`。预览仅显示前 100 条显著结果，数字按 5 位有效数字右对齐显示，点击表头按数值排序（升序时 NA 在最后，降序时在最前），列宽随内容自适应，表头悬浮提示说明各列含义；CSV 导出从完整文件读取，保留全部原值，可选择全表或显著集。更改显著性门槛时，显著集改名为 `_results.filtered.xls`，避免以默认阈值误标。GUI 不覆盖已有同名结果；比较进行中取消时不发布任何文件。File 菜单可把分组和对比保存为 UTF-8 JSON 配置并在下次加载；加载时重新读取矩阵并校验每个样本和比较，重新导入样本名不同的矩阵会移除为旧矩阵建立的分组。

**核心语料入口**：`java -Xmx4g -cp build/deseq2-pure-java.jar org.deseq2.DESeqAnalysis counts.csv output-dir`。这是固定 12 样本布局的四比较验证入口，另支持带 `sample_info.csv` 的语料。它不执行原脚本的预过滤和必经收缩，不能用它的验证结果替代三文件工作流。

在 `org.deseq2.DESeqAnalysis` 入口可将 `-Ddeseq2.shrink=normal`、`apeglm` 或 `ashr`（三选一）放在 `-cp` 前，另存 `*_shrink.csv`。三个模式都保留原始行序。normal 的 `statShrink` 和 `pvalueShrink` 是附加诊断，不替代主表中的检验结果。ashr 的零标准误和缺失估计不参与拟合，但保留先验均值和标准差，不能当成显著性证据。该实现对照的是 mixsqp 的完整矩阵分支，不承诺与随机低秩近似逐位相同。混合分量超过 25 个且方向步需要最小范数回退（LAPACK DGELSD 分治路径）时，Java 无法与 R 逐位一致，会明确报错并提示改用 `normal`、`apeglm` 或更少的分量，不会返回近似值。

**归一化**：语料 CLI 默认使用 `-Ddeseq2.sizeFactors=ratio`。`poscounts` 对应低层 `estimateSizeFactorsForMatrix`；`poscounts-dds` 对应 `estimateSizeFactors(dds,type="poscounts")`，含正数几何均值和样本间居中。Java API 的 `SizeFactorEstimator.estimateSizeFactorsForMatrix` 支持未取对数的 `geoMeans` 和从 0 开始的 `controlGenes`。`CountsUtils.fpkmBasepairs` 接受逐基因 bp，`fpkmAvgTxLength` 接受逐基因逐样本的 bp 矩阵。原 `fpkm` 仍以 kb 为单位。`estimateNormFactors` 独立返回归一化矩阵；要让归一化矩阵或观测权重贯穿离散度、Wald/LRT 与结果，使用下面的通用设计入口。语料 CLI 另接受 `-Ddeseq2.sizeFactors=iterate`、`-Ddeseq2.locfunc=median|mean`、`-Ddeseq2.geoMeans=FILE`、`-Ddeseq2.controlGenes=FILE`、`-Ddeseq2.vst=fast`（配 `deseq2.vst.nsub`、`deseq2.vst.blind`、`deseq2.vst.fitType`）和 `-Ddeseq2.rlog=false`（冻结 dispFit，可配 `deseq2.rlog.intercept`、`deseq2.rlog.betaPriorVar`）。

**通用设计入口**（任意 `~` 公式，R 的 `DESeq()` + `results()`）：

```bash
java -Xmx4g -cp build/deseq2-pure-java.jar org.deseq2.GeneralDesignCLI \
  counts.csv sample_info.csv "~batch+condition" output-dir
```

`sample_info.csv` 首列是与计数矩阵列一致的样本名，其余每列一个变量：全是数字的列按协变量，其他按因子（水平按码点排序，同 R 的 `factor()`）。公式支持 `+`、`-`、`0`/`1`、`:`、`*`，列名与 `resultsNames(dds)` 一致（无截距时不做 `_vs_` 重命名）。`-D` 选项放在 `-cp` 前：`deseq2.normMatrix=FILE`（基因×样本的正归一化因子矩阵）、`deseq2.weights=FILE`（非负观测权重）、`deseq2.sizeFactors=FILE`（每行 `sample,value`）、`deseq2.sfType=ratio|poscounts`、`deseq2.fitType=parametric|local|mean`、`deseq2.minReplicatesForReplace`、`deseq2.coef=RESULTS_NAME` 或 `deseq2.contrast=v1,v2,…` 或 `deseq2.contrast=factor,numerator,denominator` 或 `deseq2.contrast=list:coef+coef~coef`（R 的 list 对比，配 `deseq2.listValues=v1,v2`，默认 `1,-1`）、`deseq2.lfcThreshold`、`deseq2.altHypothesis`、`deseq2.useT`（配 `deseq2.useT.df`）、`deseq2.cooksCutoff`、`deseq2.independentFiltering`、`deseq2.alpha`、`deseq2.lrt.reduced=~公式`（LRT 可带 `coef`/`contrast`，不接受阈值和 t 分布）。不给 `coef`/`contrast` 时取最后一个系数；无截距且无交互时取公式最后一个变量的末水平对首水平。输出 `general_results.csv`、`general_dispersions.csv` 和（未给归一化矩阵时）`general_size_factors.csv`。秩亏设计、不存在的水平或系数、全零对比等按 R 的原文拒绝。R 的 `addMLE`、`tidy`、`format` 参数没有对应入口。

**选项检查**：每个入口都拒绝它不读取的 `-Ddeseq2.*` 选项——未知的、前缀或大小写拼错的，以及只被其他入口读取的——在读取任何输入之前以退出码 1 报错并列出自己读取的全部选项，不会悄悄忽略。三文件 CLI 和 GUI 只读取 `-Ddeseq2.pdf.epoch`。

## 验证边界

- 原脚本验收直接运行 R 4.1.2、DESeq2 1.34.0、apeglm 1.16.0 并对照 `java -jar`；同时独立截取写表前的原始位模式，检查行序、符号零和 NA。R 的默认 PDF 每次带真实时间。重放时双方固定同一 UTC 秒，Java 使用 `-Ddeseq2.pdf.epoch=946684800`，比较原始字节，不删除元数据。
- 30 案核心门要求 37 份输入与元数据、306 份 R 参考摘要不变，并核对输出集、数值和原始文件字节。历史 `verify/run_all.sh` 是容差回归，不是发布签字。
- `verify/check_offline_workflow.py` 可用内置小样例在无 R 的 JDK 环境验证 CLI、解释执行和原始数值。`verify/check_package_pure.py` 校验依赖及资源，输出 CycloneDX 清单。
- `verify/run_scientific_checks.sh JAR 重放数据根 新输出目录` 在 WSL 参考环境一次性跑完 44 项 Linux 侧检查：严格语料、中间值阶段、离线/并发/VM 重放、分布与 Wald 原始位、权重、size factor、vst/rlog、通用设计矩阵与通用流水线、mixSQP 方向步、扩展功能、命令行选项、原版工作流与无头 GUI。每项都记录退出码，输出目录必须是新路径。
- 明确不支持并在运行时报错、不做近似替代的项目：ashr 方向步落入 25 阶以上的 DGELSD 分治回退、秩亏设计、不存在的水平/系数、全零对比、LRT 配阈值或 t 分布、任意 R `locfunc`，以及任何入口不读取的 `-Ddeseq2.*` 选项（`verify/check_cli_options.py` 对四个入口做负控制）。其余未覆盖项逐条列在 `collect_candidate.py` 归档的 `summary.json` 的 `unverified` 里。
- `DESeqAnalysis` 的未收缩 Wald 模式支持 `-Ddeseq2.lfcThreshold=0.75`、`-Ddeseq2.altHypothesis=greaterAbs`（或 `lessAbs`、`greater`、`less`）、`-Ddeseq2.useT=true` 和可选的 `-Ddeseq2.useT.df=2.5`。两组数值对比用 `-Ddeseq2.contrast=0,-1` 等截距、处理系数权重。Java API `WaldHypothesis` 还支持逐基因自由度。三文件 CLI 和 GUI 保持原脚本的默认检验，不读取这些实验选项。
- 桌面向导门 `verify/check_gui_desktop.py` 需要 `xvfb` 和 `twm`：在私有 X 显示上用真实鼠标键盘事件走完 `DESeqGUI`（文件选择器、原生拖放分组、组合框、对话框、配置保存与加载、取消和各类拒绝路径，32 个已核对步骤），写出的 12 份文件与原版工作流的 R 参考逐字节相同。它是自动化走查，不替代人工可用性验收。
- 性能门槛记录在 `verify/config/performance-thresholds.json`（方案第 2.5 节的数值与确认记录）。`bench/evaluate_performance.py` 对同一 JAR 的九个计时场景逐条判定：先正确后计时、每个场景的耗时中位数与 p95 比值、几何均值、峰值内存及堆/native/GC/分配报告、单核与冷暖分开、预热与样本数及原始记录；任一条不满足，性能签字为 false。R 与 Java 冷进程在同一台主机的同一 CPU 上交替运行，每场景 5 对预热加 20 对测量；结论不覆盖其他平台和未列出的工作负载。
- 许可决定记录在 `verify/config/license-decision.json`（2026-12-22，经项目所有者授权作出）：`verify/check_package_pure.py` 只有在该记录覆盖全部待决问题、并且按 SHA-256 指向构件内的 NOTICE 时才给出 `license_signoff: true`；改动 NOTICE 或删去任一决定都会让它变回 false。这些决定是工程判断，不是法律意见，残余风险逐条写在记录和 `docs/LICENSE_REVIEW.md` 里。
- 这些门**不代表**所有 DESeq2 功能、任意设计或任意平台的 R 结果均已复刻。两系数 Cook’s 截断值有单独的穷举检查，其他系数走 R 的通用 F 分位数路径。QF02 与 WD01 的验证范围和历史 R 标志问题见[验证说明](verify/README.md)。完整功能、平台、性能与许可审核需分别验收。

详见 [快速开始](QUICK_START.md)、[验证说明](verify/README.md)、[数值实现记录](docs/SEMANTIC_DIFFS.md)、[许可审查与决定记录](docs/LICENSE_REVIEW.md) 及 [NOTICE](NOTICE)。

## 许可与第三方代码

本项目采用 GNU GPL 第 3 版或更新版本（[声明](LICENSE) · [许可全文](licenses/GPL-3.txt)）。它是从 R 的 DESeq2、apeglm、ashr 等
上游软件翻译并修改而来，每个上游的许可声明、署名和处理依据见 [NOTICE](NOTICE) 与
[许可审查与决定记录](docs/LICENSE_REVIEW.md)。

关于 apeglm：apeglm 最初提交时写的是 "GPL (>=2)"，也就是“第 2 版或更新”；是审稿人要求写明具体
版本号，作者才改成了 "GPL-2"（[Bioconductor/Contributions issue 446](
https://github.com/Bioconductor/Contributions/issues/446)）。本项目据此把 apeglm 的翻译代码按
“第 2 版或更新”处理，随本项目一起以 GPL 第 3 版分发。

如果 apeglm 的作者看到本项目并对这一处理有异议，请通过 [GitHub Issues](https://github.com/AI4S-YB/jDESeq2/issues) 联系维护者：我们
可以随时撤下相关代码或整个项目。

## 引用

Love, M. I., Huber, W., Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15:550. [DOI](https://doi.org/10.1186/s13059-014-0550-8)

Zhu, A., Ibrahim, J. G., Love, M. I. (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics*, 35(12):2084–2092. [DOI](https://doi.org/10.1093/bioinformatics/bty895)
