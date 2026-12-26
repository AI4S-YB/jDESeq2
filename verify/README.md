# verify/ — DESeq2 Java ↔ R 差分验证工具链

借鉴 tracy-java/dicey 方法论(M1 基线先行、M5 oracle 对拍、M10 对抗语料、
M12 仓库工程):对**每一个**语料 case,分别用 WSL 里的 R DESeq2(参考实现)
与本仓库 Java 实现(待验证方)跑完整流程,按分层容差逐指标机器判定。

## 严格验收入口（2026-12-12）

`run_all.sh` 是**容差回归与功能smoke**，不等于最终发布验收。核心数值语料现有独立
fail-closed入口：固定30个case、306个必需CSV，核对完整行键/列序、binary64值和原始
文件字节。缺文件、缺case、非零退出、原生后端加载、输入/参考/JAR运行中改变均失败。
不删除或改写参考，不复用旧Java输出。NaN/NA按导出类别检查，不宣称NaN payload一致。
`verify/config/strict-corpus-lock.json` 固定 37 个输入/元数据与 306 个 R 输出的 SHA-256；
即使两端碰巧同时生成相同的新值，改过的输入或参考也无法通过此门。

```bash
# 构建目录必须全新；例子在Git Bash执行
ant -Dbuild.dir=C:/Temp/deseq-build test
ant -f build-pure-java.xml -Dbuild.dir=C:/Temp/deseq-build test-jar-resource

# WSL/Linux：同一JAR在全新目录运行所有语料
bash verify/run_strict_corpus.sh \
  /mnt/c/Temp/deseq-build/deseq2-pure-java.jar \
  /mnt/c/Temp/deseq-strict-new
# 最后要求 STRICT PASS files=306 structural=0 numeric_differences=0 byte_different_files=0
```

产物：`manifest.json`（输入/ref/JAR SHA及输出profile）、`status.tsv`、每case运行及
类加载日志、`strict.json`。主/rep7x7参考使用默认 `-Ddeseq2.csv.profile=main`；
apple逐期参考使用 `quoted`（R write.csv默认字符串引号及逻辑NA）；factorial参考自身
显式quoted。严格入口设 `-Ddeseq2.factorial.reference=true`，直接输出 `lrt_genotype.csv`、
`lrt_stage.csv`、`lrt_interaction.csv`，不再重命名后对拍，不夹带两张诊断表。原有
`FactorialLRT.runWithSamples` 仍可生成带前缀的历史诊断输出。每个 case 的文件清单也要匹配，
多一个文件或用软链接替代文件都不能通过。

补充门：
- `python3 -I verify/tests/test_strict_contracts.py`：单bit、NA、负零、字节差异/缺失等负控制。
- `python3 -I verify/tests/check_artifact.py JAR`：资源、native载荷/加载器及debug类检查；
  该静态检查不代替运行时零加载路径证据。
- `python3 -I verify/tests/test_pure_java_backend.py --classpath JAR`：具体Java后端、
  生产矩阵运算与原factory负控制。仅classpath同classloader，非JPMS支持承诺。
- `R_LIBS_USER="$HOME/Rlibs" FEATURE_REFERENCE=r FEATURE_JAR=JAR bash bench/run_feature_battery.sh constant_expr`：
  真实R功能数值对照；默认不设置 `FEATURE_REFERENCE` 时仅smoke，不能宣称R位同。
- `python3 -I verify/run_error_contract.py --jar JAR --out NEW_DIR`：错误退出契约，含正控制；
  不比较跨语言stderr文字。
- `python3 -IB verify/check_cli_options.py --jar JAR --out NEW_DIR --data-root 重放数据根`：选项负控制，
  21 例都必须在读取任何输入之前以退出码 1 被拒且不留文件，三平台（Windows 两次、WSL 一次）报告逐字节相同。
  11 例是 R 会拒绝的取值；另 10 例是入口不读取的选项——未知的（如 `deseq2.addMLE`）、拼错前缀或大小写不符的、
  以及只被别的入口读取的（给 `DESeqAnalysis` 的 `deseq2.normMatrix`、给三文件 CLI 和 GUI 的任何分析选项）。
  起初这些选项被悄悄忽略、照常退出 0，该门对上一版 JAR 正是在第 12 例失败。开头在临时目录里跑一次不带选项的正控制。
- `bench/run_fair_benchmark.py --case CASE --jar JAR --strict-manifest M --strict-summary S --output-parent P --cpu N`：
  按 `--case` 的语料 profile 计时（12 样本四比较主 profile、带 `sample_info.csv` 的单比较 profile、
  24 样本的 `apple_factorial` 三重 LRT），R 参考由 `bench/run_fair_reference.R` 按各 profile 的生成器配方现场重算，
  每一对都把 R、Java 的输出与锁定参考逐字节比对后才计入；绑定同一 JAR 的 30 案严格门。
  旧 `run_benchmark.sh` 的不同工作量/计时边界不能作为性能签字依据。
- `bench/run_original_benchmark.py --jar JAR --strict STRICT_DIR --workflow ORIGINAL_TRUE_DIR --r-libs "$HOME/Rlibs"`：
  原版演示三文件流程（含收缩和 PDF）。先复核正向的 `workflow.json`、全部原始位和文件哈希及
  30 案门，再交替启动 R、Java 进程，逐对核对 12 个输出。`--validation-only` 仅试跑，不出成绩。
  两个计时入口均限同一 Linux 环境，记录主机负载与可读温度，自身不签任何性能结论。
- `bench/evaluate_performance.py verify/config/performance-thresholds.json --jar-sha256 SHA --bench DIR --warm DIR --profile JFR_PROFILE_JSON`：
  用已确认的门槛（`performance-thresholds.json`，含确认记录）逐条判定同一 JAR 的九个计时场景：先正确后计时、
  每场景中位数 ≤ 1.20 且 p95 比值 ≤ 1.50、几何均值 ≤ 1.00、峰值 RSS 比值 ≤ 1.50 并具备堆/metaspace/native、
  GC、分配报告、单核与冷暖分开、预热 ≥ 5 对且测量 ≥ 20 对及原始记录。缺报告、报告不合格或任一条不满足都不签字；
  `collect_candidate.py` 据此写 `performance_signoff`。
- `python3 -IB verify/make_source_bundle.py --out NEW_SOURCE_ZIP`：仅打包生产、测试、桌面启动器、
  可离线重放的小夹具和运行资源。依赖不进入源码 ZIP，使用 `source-manifest.json` 列出的
  8 个锁定 JAR；重建时 Ant 可传 `-Dlib.dir=/path/to/lib`。此包不是法律审核结论或全量语料分发包。

这些门只覆盖明确写出的范围：完整feature/PDF、其他design/profile、跨OS可重现发布等
仍须独立完成。JUnit计数以本轮XML为准；旧日志双摘要曾把375误计为750。

一键入口（WSL）：`bash verify/run_scientific_checks.sh JAR 重放数据根 新输出目录` 先核对 JAR 与 343 个
锁定文件，再顺序执行 44 项 Linux 侧检查——严格语料、中间值阶段、纯 Java 后端、离线/并发/VM 重放、
polygamma、错误契约、pchisq/Cook's/MA/TM01/AS01/NM01、QF02、WD01、WC01、SF01、VR01、GD01、DG01、
四个语料的扩展功能、五个语料的命令行选项、两个语料的通用设计命令行、苹果两套扩展、九个原版工作流、
无头 GUI。每项前后核对 JAR 哈希，退出码写入 `exits.tsv`，任何一项失败即停止；输出目录必须是新路径。
Windows 侧的严格语料、离线、并发、VM、GUI 与各原始位检查器由 `STRICT_PYTHON=py` 和各自的
`python -I` 调用单独执行，最终由 `collect_candidate.py` 从原始文件重新计算并归档。

### 从显式输入重放冻结 R 参考

```bash
# WSL/Linux。在新目录生成，不使用旧语料、mtime 缓存或本机未跟踪参考。
python3 -IB verify/replay_core_reference.py \
  --apple-source /path/to/All.Count.Rename.xls --out /tmp/deseq-reference-new
bash verify/run_strict_corpus.sh /path/to/deseq2-pure-java.jar \
  /tmp/deseq-java-new /tmp/deseq-reference-new
```

- 苹果原件需显式取得并传入，不随发行包分发。荔枝矩阵来自仓库的
  `demodata/gene_count_matrix.csv`；两份原件均先核对 SHA。
- `config/core-reference-profile.json` 固定此核心语料实际用到的 R、关键包、BLAS/LAPACK、
  glibc、CPU flags 和 locale。`replay.json` 逐项记录运行退出码、驱动哈希和实测 profile。
- 参考机曾发生一次与本项目无关的环境漂移：WSL 的 unattended-upgrade 于 2026-12-13 09:34–09:35
  （系统时钟 +08:00）把 libc6 从 `2.35-0ubuntu3.18` 升到 `2.35-0ubuntu3.19`，`libc.so.6` 与
  `libm.so.6` 的 SHA-256 随之改变，R、libR、BLAS、LAPACK、DESeq2.so、locfit.so、Rcpp.so 与全部
  版本设置不变。重放工具按旧钉值拒绝运行。处理方式：先在不对抗漂移的情况下只重生成、不改锁，
  37 个输入与 306 个参考文件全部与 `strict-corpus-lock.json` 逐字节相同；随后更新 profile 的
  `glibc_package` 与 libc/libm 两个钉值，旧值、日期、原因与证据记入同一文件的
  `environment_history`，再用正式 `replay_core_reference.py` 重新绑定。锁文件、R 参考文件和
  所有阈值均未改动。
- Git Bash 可用 `STRICT_PYTHON=py bash verify/run_strict_corpus.sh ...` 检验 Windows
  JVM。`DATA_ROOT` 参数只选择数据；验证脚本和锁始终从代码仓库读取。

### 原版三文件工作流与数学追加门

```bash
# 原 R 脚本 vs packaged java -jar：六列 shrink 后的 TSV、显著集 TSV 和 MA PDF。
R_LIBS_USER="$HOME/Rlibs" python3 -IB verify/check_original_workflow.py \
  --jar /path/to/deseq2-pure-java.jar --counts demodata/gene_count_matrix.csv \
  --sample-info demodata/sample.info --comp-info demodata/comp.info \
  --ref-at-first true --pdf-epoch 946684800 --out /tmp/deseq-original-new

# 通用 pchisq 与辅助函数，实时 R 参考、原始位模式和单 bit 负控制。
bash verify/oracle/run_r_dist_check.sh /path/to/deseq2-pure-java.jar /tmp/deseq-dist-new
```

三文件门先检查必要的本地包，再运行原脚本和 `java -jar`。`--pdf-epoch` 在单独 R
进程中固定 `time()`，在 JVM 通过 `-Ddeseq2.pdf.epoch` 指定相同秒数。R 驱动、主机时钟、
结果文件均不改写；开发时的 C 时钟探针不进入 JAR。完整报告在 `workflow.json`：

- `files` 比较每个必需表和 MA PDF 的全部原始字节，禁止额外文件；
- `bits` 是第二次独立执行的写表前对照，不是从 TSV 读回。`DA01` 记录有序 UTF-8 行键、
  五列 big-endian binary64，含符号零、NA payload；另检查两端开启探针的输出和各自正常
  运行的文件相同。显著集行也计入检查总数，不能当成新的独立基因。
- `--ref-at-first false` 使用另一个全新输出目录检验反方向。默认时钟是 946684800 UTC。
- 原演示报告和实际文件分别在同一父目录的 `original-true`、`original-false` 后，运行
  `python3 -IB verify/check_gui_workflow.py --jar "$JAR" --workflows "$PARENT" --out "$PARENT/gui-Linux"`。
  测试观察到真正进入 `PairwiseWald.fit` 才发取消请求，确认无文件泄漏后复用 API；核对两方向
  的回调、上/下调计数和 24 份原版文件，调用 `ResultsPanel.exportCsv` 全量检查 16 张表。
  这是无头 GUI 后端验证，不冒充可视化桌面交互测试。
- 桌面向导门 GU01 需要虚拟显示（`xvfb` 与 `twm` 两个系统包），独立于一键入口运行：
  `python3 -IB verify/check_gui_desktop.py --jar "$JAR" --workflows "$PARENT" --out "$PARENT/gui-desktop"`。
  驱动 `verify/oracle/GuiDesktopWizard.java` 在私有 X 显示上用 `java.awt.Robot` 的真实鼠标键盘事件
  走完 `DESeqGUI`：文件选择器导入、用原生拖放把 12 个样本拖进 4 个组、组合框弹出列表、输入框、
  目录选择器、确认对话框、结果表导出、File 菜单保存配置并在新窗口加载、取消，以及重复组名、同组
  比较、重复比较、无效输出目录、既有结果、非法矩阵、不一致配置等拒绝路径，共 32 个已核对步骤，
  任何一次点击未生效或出现计划外对话框即失败。审计逐字节核对：首次运行与加载配置后的运行各
  12 份文件等于原版工作流的 R 参考文件；8 张导出 CSV 逐格等于 R 表；阈值改为 padj ≤ 0.05、
  |log2FC| ≥ 0.5 后的筛选表恰为全表中满足条件的行；取消后的目录为空。截图在 `shots/`。
  这是自动化桌面走查，不替代人工可用性验收，也不覆盖其他观感、键盘导航和 Windows 桌面。
  没有 root 时可先 `bash verify/fetch_private_xvfb.sh 空目录` 只下载并解包五个包
  （`dpkg -x`，逐个核对签名包列表中的 SHA-256），再在该目录下用
  `verify/desktop_xvfb_namespace.sh 目录 命令…` 运行上面的检查：私有用户/挂载命名空间让
  `xkbcomp` 出现在 `/usr/bin`，并提供私有的 1777 `/tmp/.X11-unix`（WSLg 的同名目录是共享的
  0777，普通用户起的 X 服务器无法在其中绑定套接字）；系统里不安装任何东西。

补充命令（每个输出目录都必须是新路径）：

```bash
# 同一 JAR、无需 R：真实 CLI + -Xint + 探针；小样例有打乱的列和 ceiling 行和边界。
python3 -IB verify/check_offline_workflow.py --jar "$JAR" --out /tmp/offline-new
# 同一 JVM：8 线程交替复用两份只读设计，16 个独立输出目录逐文件核对冻结哈希。
python3 -IB verify/check_parallel_workflow.py --jar "$JAR" --out /tmp/parallel-new
# 按编译 class、依赖和资源锁验证，并生成 inventory.json 和 sbom.cdx.json。
python3 -IB verify/check_package_pure.py --jar "$JAR" --classes "$BUILD/classes" --out /tmp/inventory-new
# R 在线对照，含时间戳/阈值负控制；不触及既有参考。
bash verify/oracle/run_ma_plot_check.sh "$JAR" /tmp/ma-new
bash verify/oracle/run_cooks_cutoff_check.sh "$JAR" /tmp/cooks-new
```

`run_r_dist_check.sh` 的通用 `pchisq` 验证不含 `qf`；两系数 Cook’s 的单独验证覆盖
`qf(.99, 2, d)` 的 `1:400000` 及 `d>400000` 的两项控制。其他系数使用下面的独立 QF02 检查。

```bash
# $DATA 为已通过哈希重放的数据根，$OUT 为全新工作目录。
bash verify/oracle/run_r_dist_check.sh "$JAR" "$OUT/dist"
bash verify/oracle/run_quantile_check.sh "$JAR" "$OUT/dist/reference/rdist.bits" "$OUT/quantile"
bash verify/oracle/run_wald_check.sh "$JAR" "$DATA" "$OUT/wald"
```

**不要直接把 RDIS v1 的 qf 标志当作逐行生效。** R 4.1.2 的 `lower.tail`、`log.p` 只取首项。
旧生成器一次传入两列标志，实际全按 `FALSE/FALSE` 计算，其中 308,708 行与所标参数不符。
这不影响旧门检验的 pchisq 和已执行的辅助项。QF02 独立核对旧调用的原始位，原 447,732 行的
输入不动，按标志分四次调用真实 R 并另抽 256 个标量复核。原先正数 `log.p` 作为非法输入保留，
另加 77,940 行有效对数概率；六类辅助项另查 87,085 个值。`RDIS_NOMINAL_FLAGS_FAIL` 是保留的
历史标签诊断，不是对有差异的 Java 值放行。两份数据都固定 SHA-256，并有变异与截断负控。

WD01 在 `tiny_rand`、`sparse_peaks`、`high_count` 的 2/4 列设计上指定相同的 size factor 和
离散度，直接对照 `nbinomWaldTest` 与 `results`。包含系数、单位/反向/复合对比、四种假设，
正态或 t（默认、标量、逐行 df），核对全部 6 列、行键、NA 和有符号零。该项隔离检验拟合至
结果的链路，不把固定离散度当作完成任意设计的自动离散度估计。另有 `pt` 四模式 366,048 项。

WC01（`run_weights_check.sh JAR NEW_OUTPUT`）在 14 个设计（两组 9 种 n/p、4×2 因子、连续协变量
及其交互、仅截距）× 60 基因 × 7 种权重模式上，直接对照编译参考包的 `fitBetaWrapper`、
`fitDispWrapper`、`fitDispGridWrapper` 与 `fitNbinomGLMs` 的三种 optim 模式，核对 125,714 个
原始位，含权重删去整个设计单元时 Armadillo 的 "matrix is singular" 错误路径。
SF01（`run_sizefactors_check.sh`）在 8 个矩阵上对照 `estimateSizeFactorsForMatrix`、
`estimateNormFactors`、`estimateSizeFactors.DESeqDataSet` 与 `estimateSizeFactorsIterate`：
ratio、poscounts、`locfunc = median/mean`、给定 geoMeans、数值/逻辑/空的 controlGenes、
normMatrix，以及 `type = "iterate"`（`niter = 1` 不收敛的错误与 R 相同），核对 32,836 个原始位。
R 接受任意 `locfunc` 函数；Java 只提供 `median` 与 `mean`，其他名字报错。
VR01（`run_vst_rlog_check.sh`，需要 JUnit jar：默认取 `lib/`，或用 `JUNIT_LIB` 指定目录）：
快速 `vst(nsub)`（nsub 100/333/1000/1234、blind TRUE/FALSE、三种 fitType、两个 R 错误及其原文）
与冻结 rlog 契约（blind=FALSE 复用 dispFit、用户 intercept、用户 betaPriorVar、intercept 长度
错误），2500 基因 × 12 样本，核对 413,345 个原始位。金标在 `verify/golden/`（`size_factors/`、
`transforms/`），`ant test` 的 `SizeFactorsGoldenTest` 与 `VstRlogGoldenTest` 不需要 R 即可
重算全部值。三个脚本各带一位翻转与截断负控制（VR01 另加多余段），输出目录必须新建。
GD01（`run_general_design_check.sh JAR NEW_OUTPUT`）：`ModelFormula` 把 R 公式编译成 `model.matrix`
（列名、`resultsNames` 与矩阵逐位；无截距时不做 `_vs_` 重命名，即 `renameCols <- hasIntercept`），
通用流水线 `GeneralDesignAnalysis` 在 14 个案例（两组、批次数值协变量、交互、仅截距、normMatrix、
观测权重、useT、离群替换与重拟合、LRT）上对照编译参考包的 `DESeq()` 全部中间量与 `results()`，
核对 1,141,285 个原始位，带一位翻转与截断负控制；`ant test` 的 `ModelFormulaGoldenTest`
（51 个公式，含 12×0 的 `~0`）与 `GeneralDesignGoldenTest` 不需要 R。
PO01（`check_pipeline_options.py --case C --data-root DATA --jar JAR --out NEW_OUTPUT`，五个语料案例）：
经 `DESeqAnalysis` 命令行端到端对照 R 的 `estimateSizeFactorsIterate`、`locfunc = mean`、geoMeans、
controlGenes、快速 vst、`vst(nsub)`、非盲 vst、冻结 dispFit 的 rlog、用户 intercept 与 betaPriorVar。
GC01（`check_general_cli.py`，`mid_scale` 与 `sparse_peaks`）：`org.deseq2.GeneralDesignCLI` 的
39 个案例对照 `DESeq()` + `results()` 的原始位：可加、交互、无截距与数值协变量设计，数值对比、
字符对比（存储系数、取反、避开参照水平的 ±1 对比、无截距的两条规则）与 list 对比（单侧、
`listValues`）、带对比的 LRT、
lfcThreshold、权重、poscounts、给定 size factor、fitType local/mean、cooksCutoff=Inf、
independentFiltering=FALSE、alpha=0.5、useT 配数值对比、minReplicatesForReplace=3 的 Wald 与 LRT，
另有 9 个拒绝（秩亏两种、对比写法四种、list 对比重名与未知系数、LRT 不接受阈值）与 R 原文一致。
DG01（`run_dgelsd_check.sh JAR NEW_OUTPUT`）：mixsqp 0.3-54 的 SQP 方向步
（`compute_activeset_searchdir`：带移位的 Cholesky 循环，再由 Armadillo 10.8.1 的 `solve()` 在
Cholesky、LU、DGELSD 最小范数之间分派）。R 侧用同一份 RcppArmadillo 头文件现场重放 272 个案例
（原 140 个：20 种阶数 × 7 种结构；扩展 132 个：12 种阶数 × 11 种结构，阶数 25–200，跨过 DGEBRD
的分块阈值），再用纯 g++ 构建逐字节复现同一份参考，语料与两份拆分文件的 SHA-256 都钉在脚本里。
188 个不落入 25 阶以上最小范数回退的案例，最终矩阵 B 与解 p 共 826,474 个值逐位一致；其余 84 个
案例（参考确实走了 DGELSD 分治路径）`MixSqp` 必须抛出固定的 `IllegalStateException`，一个都不许
作答。带一位翻转、截断和"把已验证语料当作应拒绝语料"三个负控制。
背景：f2j 包里的 DGELSD 是 3.8 之前的 LAPACK 转写，在这 84 个案例上没有一个与参考相同；按
LAPACK 3.10.0 逐例程转写的分治链（DGEBRD/DLABRD、DORMBR、DLALSD、DBDSQR、DLASDA/DLASD6-8/
DLALS0/DLASD4/DLAED6）同样未能复现——72 个给出不同的解、12 个（129 与 200 阶）INFO 非零，因为
参考解取决于世俗方程根的最低位。因此网格长度超过 25 的最小范数回退属于不支持项：真实数据上
（`AS01` 的 9 次 ashr 调用，以及全部扩展与苹果 ashr 检查）方向步从未走到这条回退，一旦走到就
明确报错并提示改用 `normal`、`apeglm` 或更少的混合分量。

**NA 与 NaN 按 R 的 `R_IsNA` 区分。** R 把低位字为 1954 的 NaN（`7ff00000000007a2`，以及算术
置了静默位后的 `7ff80000000007a2`）都当作 NA：`formatC`/`format` 对它们打印 `NA`，对其他 NaN 打印
`NaN`。Java 的 `RDpq.isNA` 与 CSV 写出器按同一规则。端口内部凡 R 持有 NA 的位置
（`buildDataFrameWithNARows` 的行：全零基因的 dispGeneEst/dispFit/dispMAP、LRT 统计量等）都携带
NA 字；阈值检验下全零基因的 `stat`/`pvalue` 是 R 对 NA 做算术得到的 `7ff80000000007a2`，
Java 复现同一字。

**参考二进制内嵌的 Armadillo 是 10.7.3，不是已安装的 0.10.8.1.0。** `DESeq2.so` 是 Ubuntu 的
`r-bioc-deseq2 1.34.0+dfsg-1`，按 Launchpad buildinfo 以 RcppArmadillo 0.10.7.3.0、Rcpp 1.0.7
和 g++ 11.2.0 构建；Armadillo 是头文件库，所以它的 `op_inv` 对 2×2、3×3 病态矩阵先走
`guess_sympd_anysize`（Cholesky 路线），而 ashr、mixsqp、apeglm 用的是 10.8.1。两个版本的行为
分别记录在 `verify/config/core-reference-profile.json` 的 `compiled_in_headers`。
另：已安装的 irlba 2.4.1 在 R 4.1.2 上对任何输入都报错，mixsqp 的低秩 SVD 分支因此永远不可达。
`verify/oracle/run_write_table_check.sh REPO NEW_OUTPUT` 独立验证 TSV 序列化。
CI 可跑无 R 的校验，但没有冻结 Linux 参考环境与完整语料时不等于完成 R 全门。

## 扩展功能的精确检查

在冻结的 WSL 环境执行。`JAR` 指向待验纯包，`DATA` 是 `replay_core_reference.py` 完成的目录。用全新的输出目录，不要混用不同 JAR 的报告。

```bash
set -euo pipefail
export R_LIBS_USER="$HOME/Rlibs" LC_ALL=C.UTF-8 TZ=UTC
OUT=$(mktemp -d /tmp/deseq-extensions.XXXXXX)
for c in constant_expr high_count tiny_rand sparse_peaks; do
  python3 -IB verify/check_extended_features.py --case "$c" --jar "$JAR" \
    --data-root "$DATA" --out "$OUT/$c"
done
bash verify/oracle/run_transform_math_check.sh "$JAR" "$OUT/transform"
bash verify/oracle/run_normalization_check.sh "$JAR" "$OUT/normalization"
bash verify/oracle/run_ashr_check.sh "$JAR" "$OUT/ashr"
# apple107 需要已重放的用户提供矩阵，显式传入待核验候选的 SHA-256。
python3 -IB verify/check_apple_features.py --jar "$JAR" --jar-sha256 "$EXPECTED_JAR_SHA256" \
  --data-root "$DATA" --out "$OUT/apple-extensions"
```

`apple107` 按 BLO 三个对照、KID 三个处理的顺序分析 45,116 行（含 7,659 个全零行）。
除上述 8 项，还逐一核对 MA 和离散度的绘图数据、缺失分类以及 normal 的附加 Wald 重拟合诊断列。
这是数值和文本类别验证，不是苹果原版三文件流程的表格/PDF 字节门。

- 每案跑四个比较。VST、rlog、fpm、normTransform 和 poscounts 对比 R 实际 binary64 与 Java 文本回读值，不把该检查描述为写出前原始位或原始文件字节对照。
- normal、apeglm、ashr 还分别跑一次独立观察进程，`ES01` 记录方法、比较、全部行键及交错排列的 LFC/SE 原始位。CSV 要求 R 的两种缺失标记均写作 `NA`，探针另行区分 `7ff00000000007a2`、`7ff80000000007a2` 和普通 NaN。两次 Java 运行的全部 CSV 必须逐文件同哈希。normal 末尾两列诊断只查结构及观察前后稳定性。
- `NM01`：5 组 88,836 个原始值。先区分低层 POSCOUNTS 和 DDS 的 `sum(log(x[x>0])) / length(x)` → exp → log → 居中，再测指定几何均值、控制基因、独立归一化因子矩阵、两种 FPM 和按 bp / `avgTxLength` 的 FPKM。矩阵估计独立通过不等于已支持整个带权 GLM。
- `check_parallel_workflow.py` 在同一 JVM 使用 8 个工作线程交替共享两份只读设计矩阵，并在两次调用间原地更改另一矩阵。160,000 次离散度计算逐位对照无缓存视图；16 次并行三文件流程的 48 份产物分别核对 R 哈希。此测试不授权在计算途中修改输入或让不同任务写入同一路径。
- `TM01` 比较 R 的 log2、asinh、sinh，含缺失标记的全部位；`AS01` 检查 9 组真实 ashr 调用的尺度、权重、后验均值和标准差，含缺失估计、零 SE、弱效应和下溢。脚本均有位变异及文件长度负控。
- ashr 目标为 2.2.63、mixsqp 0.3-54 的等权、零中心正态混合、完整矩阵路径。`AS01` 观察实际 `usesvd` 标志，遇到随机低秩路径即拒绝认证。SQP 方向步的最小范数求解：不超过 25 阶时走 LAPACK 3.10.0 的 DBDSQR 路径（`SmallLeastSquares`，逐位对照）；超过 25 阶时 Armadillo 改调 DGELSD 的分治路径，Java 无法逐位复现，明确报错而不是返回近似值（见下文 DG01）。这些门不覆盖任意先验和模型。

## 中间值与并发复验

```bash
# 直接捕获安装版 DESeq2 各 wrapper 的中间值、OLS 起点及实际优化回退。
python3 -IB verify/stages/run_stages.py --jar "$JAR" --sha256 "$EXPECTED_JAR_SHA256" \
  --data-root "$DATA" --out "$OUT/stages"
# 补测另外三个独立时期；保留原始输入与 R 采用的全部行。
python3 -IB verify/check_apple_periods.py --jar "$JAR" --jar-sha256 "$EXPECTED_JAR_SHA256" \
  --data-root "$DATA" --out "$OUT/apple-periods"
python3 -IB verify/check_vm_replay.py --jar "$JAR" --out "$OUT/vm"
bash verify/oracle/run_polygamma_check.sh "$JAR" "$OUT/polygamma"
```

`run_stages.py` 核验无观测权重的 QR 拟合。输出的 `audit.json` 列出可观测的字段和明确排除项；
不能把 `exp(log_alpha)` 的比较说成内部对数位也受检。旧诊断脚本接受的前缀、空记录及不完整
优化日志不算通过。`run_polygamma_check.sh` 对真实 R 的 400,274 个输入、800,548 个输出进行
逐位比较，并行复算，检查单比特与三种截断负控。`check_vm_replay.py` 检查四种可见处理器配置，
不是多线程加速声明。

## 常驻核心与写出分段计时

`python3 -IB bench/run_warm_core.py --jar "$JAR" --strict "$OUT/linux-strict" --case mid_scale --cpu 8 --output-parent "$OUT"`。要求同一 JAR 完成完整严格门，选用本机允许的一个 CPU；两侧各一个常驻进程，每轮都在预加载的矩阵上重新创建四个模型。协调进程按单调时钟分别记录请求至结果完成、请求至实际写盘完成的耗时，交替先后顺序，5 轮预热和 20 轮正式计算均需三方逐字节比较。测量不包含加载包或读入数据的耗时，不可与冷进程、真实三文件或 RSS 混报。

## 依赖与分发核验

- `verify/config/java-upstreams.json` 记录上游 Maven Central 制品坐标对应的来源依据；二进制哈希、真实类数和十份许可文本摘要见 `pure-java-lock.json`。netlib 3.0.4 的两个 JAR 与官方发行逐字节相同，父 POM 及 11 个保留类的源文件均为 MIT。不能使用历史 BSD-2 说明。
- f2j 与 `net.sourceforge.f2j:arpack_combined_all:0.1` 一致，POM 写 "The BSD License" 而未注明变体。2026-12-22 的许可决定（`verify/config/license-decision.json`，经项目所有者授权作出）按三条款 BSD 形式处理，并记录了 apeglm、ICC 配置和演示数据的依据与残余风险（`docs/LICENSE_REVIEW.md`）。`check_package_pure.py` 只有在决定覆盖全部待决问题、且按 SHA-256 指向构件内的 NOTICE 时才给出 `license_signoff: true`；`release_complete` 不由数值或许可通过自动开启。

## 一键容差回归（保留历史入口）

```bash
bash verify/run_all.sh
# 末行: VERIFY TOTAL PASS=x FAIL=y SKIP=z
#       VERIFY ALL GREEN (exit 0) | VERIFY REGRESSIONS (exit 1)
```

## 前置条件(一次性)

1. **WSL Ubuntu 22.04** + 参考实现(版本锁定,勿升级,否则基线漂移):
   ```bash
   wsl -u root -e bash -c "apt-get install -y r-bioc-deseq2 r-base-dev"
   ```
   锁定版本:**DESeq2 1.34.0**(Bioconductor 3.14)/ R 4.1.x。验证:
   `wsl -e bash -c "Rscript -e 'packageVersion(\"DESeq2\")'"`
2. Windows 侧:JDK 11+、ant(Git Bash 内可用)。
3. DESeq2 R 源码已解压至 `verify/reference-src/`(gitignore;来自
   bioconductor 3.14 官方 tarball),供考古与 oracle 用,运行时不需要。

## 套件清单

| 阶段 | 脚本 | 作用 |
|---|---|---|
| 语料 | `gen_corpus.py` | 合成、fuzz、rep7x7、荔枝子集及错误输入；不是全部 30 案生成器 |
| R 参考 | `run_ref.sh` | 历史 runner，不重建 factorial；完整重放使用上方 `replay_core_reference.py` |
| Java 运行 | `run_java.sh` | 每案跑 `DESeqAnalysis`,强制纯 Java BLAS(确定性) |
| 对比 | `compare_results.py` | 按 `config/tolerances.csv` 逐指标判定,输出 `TOTAL PASS/FAIL/SKIP` |
| 错误路径 | `compare_errors.sh` | 双方退出码对照 `errors_manifest.csv`(差异清单即清单) |

## 容差分层(config/tolerances.csv 是唯一权威)

- **L1 拟字节级**:sizeFactors、baseMean,rel ≤ 1e-9,要求 100%。
  (写盘 15 位有效数字的舍入上限 ~5e-16,远低于阈值。)
- **L2 线性**:log2FC / lfcSE / stat ≤ 0.1%,dispGeneEst ≤ 1%,dispFit/MAP ≤ 5%。
  当前已知差距(见 `baseline_v1.1.3.txt`)正是 Phase 3 数值深耕的对象。
- **L3 log 空间**:pvalue / padj:|Δlog10| ≤ 0.01(p 值继承 dispersion 误差,
  跨 decade 指数级放大,线性相对容差无意义)。
- **L4 生物学**:padj < 0.05 判定一致率 ≥ 99.99%,**不得回退**。

历史文档(VALIDATION_GUIDE / VALIDATION_SYSTEM_SUMMARY / 旧
validate_consistency.sh)各持一套互相矛盾的容差,全部废弃,以本目录为准。

## 差异清单(Java 与 R 的已知刻意分歧)

- **错误信息文案**:Java 异常消息与 R error 天然不同,不逐字节对比;
  只要求"双方都拒绝"(errors_manifest.csv 记录期望退出行为)。
- **replaceOutliers**：两组入口中任一设计单元有 ≥7 个重复即可进入替换判定；
  `rep7x7` 覆盖此重拟合路径。`dispOutlier` 是离散度标志，新的严格文件门逐值对照。
- 参考环境、适用范围与数值边界见 `docs/SEMANTIC_DIFFS.md`。

## 目录(生成物全部 gitignore)

```
verify/corpus/<case>/counts.csv + ref/   # 语料 + R 参考(可再生)
verify/java/<case>/*.csv + *.run.log     # Java 输出(可再生)
verify/corpus_errors/<case>/counts.csv   # 错误路径语料(可再生)
verify/java_errors/  verify/work/        # 错误运行输出 / 汇总 JSON
verify/baseline_v1.1.3.txt               # 入库的基线差距快照(证据)
```
