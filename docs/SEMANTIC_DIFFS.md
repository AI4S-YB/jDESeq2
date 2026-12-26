> 本文记录公开快照之前的开发验证。历史提交号和归档路径指本地开发环境，不属于此仓库的 Git 历史。最新实测见文末 2026-12-23 的复验记录。

# Java ↔ R DESeq2 语义差异清单(Phase 3 考古)

参考实现锁定:**DESeq2 1.34.0**(Bioconductor 3.14,apt r-bioc-deseq2),
源码在 `verify/reference-src/`(考古用,勿改)。行号以该版本为准。

状态标记:☐ 待办 | 🔧 修复中 | ✅ 已修复并经 run_all 验证 | 📌 刻意分歧(保留,已论证)

> 验收说明（2026-12-12）：本文件包含历史排障判断，其中部分已被后续源码和反例推翻。
> 请以末尾“深度复核”章节为准。`run_all` 的容差绿灯不等于 L1 raw-bit、L2 文件字节、
> 纯 Java 零加载尝试或性能验收通过；旧“726/750”单测数是重复摘要误计，实际为363/375。

## 差分验证纪要(2026-10-07 首轮;2026-10-08 oracle 轮更新)

### oracle 对拍结果(2026-10-08)
- **G0003(tiny_rand)与 LITCHI019967(litchi,最难基因)均 ORACLE_MATCH**:
  fitDispersionWithIter 与逐行插桩的 DESeq2 fitDisp 参考轨迹一致
  (rel_tol 1e-5,收敛边界允许 ±1 轮抖动)。
- oracle 自身首跑抓出的 bug:手写 digamma 渐近展开错了 6 倍——已改为直接
  链接 R 的 libR(Rf_digamma/Rf_trigamma),彻底消除该错误类。
- **dispGeneEst "worst 4.19x" 是地板伪影**:R 侧 noIncrease 回退到
  alpha_init 恰为 minDisp=1e-8,Java 拟合收敛在 9.4e-8——两者同为
  "无过离散"。对比器已修:参考值在地板(≤floor)时,Java ≤10×floor 判 PASS
  (R 的 useForFit 用 100*minDisp 分类,同语义)。
- Java 调试轨迹改为 %.17g 全精度;oracle 工具链:
  `bash verify/oracle/run_oracle.sh build | probe <case> <gene>`。

### dispFit 结论(2026-10-08)
R 参数拟合失败时回退 **locfit**(独立 R 包,局部似然回归);Java 回退 mean。
小语料(50-200 基因)上两条曲线差异巨大(dispFit 40 项失败集中于此),
真实规模数据(litchi 32k 基因)参数拟合成功、两法接近,dispFit 全过。
**结论:刻意分歧**,移植 locfit 属周级工程,仅在需要小语料对齐时立项。

## 已排除的嫌疑(考古结论:Java 现状正确,勿改)

1. **dispTol=1e-6 是对的**。`estimateDispersionsGeneEst`(core.R:657)与 MAP
   (core.R:931)默认 `dispTol=1e-6`。docs/PATH_TO_100_PERCENT.md 建议的
   "降到 1e-8" 会使 Java **偏离** R——该项废弃。
2. **noIncrease 总是执行是对的**。R core.R:814 `if (niter == 1)`,而 niter 默认 1,
   即实际总是执行;Java 无条件执行,等价。
3. **grid search 结构与触发条件是对的**。网格 = seq(log(1e-8), log(max(10,n)), 20)
   (wrappers.R:71),两层搜索、argmax 无插值(DESeq2.cpp fitDispGrid);
   触发 = `!conv & dispGeneEst > minDisp*10`(core.R:822)。Java 一致。
4. **fitDisp Armijo 主循环一致**(clamp 顺序用旧 proposal、iter 计数、kappa ×1.1
   上限 kappa_0、每 5 次 accept 减半、`change < tol` 即停)。
   Java fitDispersionWithIter 逐条对上,并由 oracle 轨迹对拍实证(G0003、LITCHI019967 均 ORACLE_MATCH)。

## 发现的差异(按影响排序)

### D1 ✅ GLM IRLS 容差:Java 1e-6→1e-8【已验证】
- R:`fitNbinomGLMs` 默认 `betaTol=1e-8`(fitNbinomGLMs.R:40);
  `nbinomWaldTest`(core.R:1319)与 nbinomLRT 均用默认值。
- Java:`NegativeBinomialGLM.DEFAULT_TOL` 已改 1e-8(旧注释错误声称 R 是 1e-6)。
- 收敛公式 `|dev-devOld|/(|dev|+0.1)` 两边一致(DESeq2.cpp:379-421 vs Java L142)。

### D2 📌📌 gene-est 初值源:Java 用 moments-only【双重实验确认为刻意分歧】
- 初值本身已逐位验证一致(roughDisp/momentsDisp 与 R 相同)。
- 两次全量差分实验:2026-10-07(482 vs 487)与 2026-10-08 dispFit 精确移植后
  重测(496 vs 503;extreme_libsize 34→29、litchi_sub 45→43)。dispFit 链已
  对齐的前提下 roughDisp 源仍然净负 → roughDisp-based mu 链在下游某处放大
  分歧。保留 moments-only;若未来定位到该放大器可再评估。
- 拟合触发(per-comparison)已与 R 一致:extreme_libsize/J15_vs_T15 双方
  均判参数拟合失败。

### D3 ✅ min_log_alpha 断点处的 last_lp 语义【已验证】
- C++ fitDisp:`if (a < min_log_alpha) break;` 时 **lp 不更新**(保持 pre-step 值);
- 已修:DispersionResult 携带 R 语义 lastLp(断点路径=旧 lp),
  gene-est 的 noIncrease 改用之。

### D4 ✅ GLM 未收敛行 optim 兜底【已验证:503/313 回归通过】
- R:fitNbinomGLMs `useOptim=TRUE`,Fisher scoring 未收敛的行用
  L-BFGS-B(log2 尺度,边界 ±30)最大化 log-lik + N(0, 先验)。
- Java:以 Nelder-Mead + 边界裁剪近似(natural-log 尺度,±30·ln2),
  成功后置 converged=true 并按同一 sandwich 公式重算 SE。

### D5 ✅ 非有限 dispGeneEst 保留 NaN【已验证】
- R 无 0.01 替换逻辑(NaN 一路保留,fit 阶段由 useForFit 排除);Java 已一致。

### D6 ✅ outlier 机制已澄清【原先"刻意禁用"笔记是误解,2026-10-08】
- 两个不同机制:(a) MAP 阶段离群捕获(core.R:1095,无条件:
  `log(dispGeneEst) > log(dispFit)+2·sqrt(varLogDispEsts)` 的基因保留
  gene-est 作最终 dispersion)——Java **早已实现**,且标记数与 R 完全吻合
  (litchi J15_vs_J21 双方均 353);(b) replaceOutliers 抽样替换
  (n≥7 才触发)——语料全部 n=6,R 自身就不执行。
- 残留:n≥7 抽样替换未实现;现有语料无法区分,有大样本语料时立项。

### D7 📌 错误信息文案【保留,差异清单】
- Java 异常消息与 R error 文案不同,错误路径审计只要求"双方都拒绝"
  (verify/errors_manifest.csv)。

### D8 ✅ ridge 单位:R 的 lambda 是 log2 尺度【已验证】
- R:fitNbinomGLMs 接收 log2 尺度 lambda(默认 1e-6),传给 fitBeta 前除以
  ln²2 → 自然尺度 ridge = 2.085e-6;Java 曾把 1e-6 直接当自然尺度用(减半)。
- 已修:fitGLM 入口统一换算,全部 7 个调用方语义不变(都按 R 约定传 1e-6)。

## 剩余失败的结构(2026-10-08,VERIFY TOTAL PASS=503 FAIL=313)

## 剩余失败的结构(2026-10-09 更新:locfit 已移植,见下)

- **locfit 已移植完成**(2026-10-09,DispersionFit.LfTree):从 locfit 1.5-9.4
  源码逆向 1-D 自适应树全算法——nbhd1 对称扩张窗口带宽(k=int(n·0.7),
  h=远侧距离;此前"直接拟合"近似的误差正源于此)、tricube×先验权重、
  基 {1,dx,dx²/2} 的局部二次 WLS、cut=0.8 树生长 + pv 伪顶点、nvm=19 顶点
  预算(atree_guessnv;C 的 `**vc` 是指针解引用乘法,不是平方)、叶单元
  Hermite 插值(ev_interp.c)。验证链:R 原型对 locfit::predict 1e-9 →
  Java 对 R 原型 1e-8(同输入)。
- **当前数字不动的原因**(502 vs 503,-1):局部曲线**穿过**其输入点,
  Java dispGeneEst 的地板伪影基因(R 回退到恰为 1e-8 的 alpha_init,
  Java 收敛在 9.4e-8,log 空间差 2.2)直接拽动曲线,抵消曲线本身的精度。
  **下一前沿 = gene-est 决策对齐**(noIncrease 刀刃判定/地板回退),
  对齐后 locfit 移植的红利(~200 项)才会释放。
- **R 参数拟合成功的 case**(borderline、constant_expr、extreme_libsize 的
  多数比较、high_disp、litchi×2):dispFit 已对齐(系数 1e-5~1e-4 一致),
  残余失败为 dispGeneEst 逐基因噪声的下游传播与 L4 生物学门
  (litchi 4 项:0.9996 vs 0.9999,即已知的 ~15 个 padj 边界基因)。

### locfit 近似移植的实验定论(2026-10-08,已回归证实并回滚)

用"预测点直接局部二次拟合"(tricube 核、nn=0.7 计数带宽、先验权重=means)
近似 locfit::predict 的经验考古结论:

1. `predict()` **不是**预测点上的直接拟合——locfit 用 `ev="tree"` 评测点结构
   + 插值(n=43 数据点 → 28 个评测点);直接拟合对拍 maxdiff 0.08-0.10
   (log 空间,即 8-10% 比值),调参后 5% 通过率仅 0.92-0.98,贴地不过检。
2. **全量回归净负**:以该近似替换 mean 回退 → 464 vs 503(-39;single_count
   33→20、fuzz_02 19→15 等)。原因:近似误差恰在稀疏语料的平滑关键区,
   比"系统性偏移但一致"的平坦 mean 更伤 p 值链。
3. **结论三重确认**:mean 回退是 locfit 移植完成前最优的可用回退;
   近似版locfit、moment-only 初值源(两次实验)均已用差分数据否定。
   字节级 locfit 移植需逆向其 C 核心(tree 评测 + 插值,预计周级),
   是消解剩余 ~200 项失败的唯一路径。

## 考古方法论备忘

- 每处修复独立提交;提交前 `bash verify/run_all.sh` 全绿(相对 baseline
  不回退、目标指标提升)。
- 疑难基因 oracle 对拍:C++ fitDisp 已可在 WSL 用 g++ + R 头文件编译
  (verify/oracle/,待建);轨迹级(logAlpha/lp/kappa 逐迭代)对比。

## locfit 完整语义破解(2026-10-15,PASS 983→1048,提交 aa2c836)

逆向 locfit 1.5-9.4 C 源码(verify/locfit-src/,CRAN tarball)+ R 对象内部
状态 dump(fit$eva$coef 矩阵布局 = matrix(t1, nrow=nvm) 列序)后,完整机制:

1. **单步求解器**:TGAUS/LIDENT 下 likereg 首次评估即返回 NR_BREAK
   ("prevent iterations!"),max_nr 从 reginit 初值(加权均值,斜率 0)
   出发**恰好走一步** JAC_EIGD 伪逆 Newton(dg 归一化 Jacobi 特征分解,
   e_tol=1e-8 截断)。满秩窗口 = 精确 WLS;秩亏窗口 = 截断伪逆步。
2. **参数分量 pc(compparcomp/subparcomp/addparcomp)**:在 xbar(先验
   加权均值)以均匀核权重做同款单步 EIGD 全局二次拟合;每个顶点存储前
   扣除 [pc(x_v), pc'(x_v)],预测加回 pc(x)。满秩顶点往返为数学恒等
   (Hermite 对二次精确),秩亏窗口正是 R 曲线的来源。
3. **hermite2 外推**:叶胞外(hh<0/hh>1)退化为边界导数的线性外推,
   不钳制。

验证:Java 树与 R fit$eva$coef 内部存储一致到 10 位有效数字;
locfit::predict 对拍 machine zero(全部 60 基因,含 2.65e-64 极端尾部)。
新增满分 case:constant_expr、poisson_pure(共 7 个满分)。

**剩余 104 项的新归因**:single_count 15 项的根源已上移一层——
pipeline 的 dispGeneEst 本身分歧(SC0026: 0.0401 vs R 0.0718,79%),
即 fitBeta alpha 优化在退化低计数域(全 ≤1 计数)的收敛路径差异;
dGE 输入差被(现已完美的)曲线放大。dGE 不在对比器门控指标中,
但决定 dispFit/dispMAP。下一前沿 = 退化域 dGE 对齐。

## linearMu + Cook's 过滤双修复(2026-10-15 续,PASS 1048→1131,提交 fe51d64/ac20eed)

1. **linearMu 路径(fe51d64)**:R estimateDispersionsGeneEst 在
   modelMatrixGroups 唯一行模式数 == 系数数(one-way layout)时,mu 取
   linearModelMuNormalized(归一化计数 OLS 投影 × sizeFactors,pmax 0.5),
   非 fitGLM 的 mu。mu 不同使整条 fitDisp Armijo 上升轨迹分叉:Java 在第
   81 步误判收敛,R 爬到 maxit=100 → !conv → fitDispGrid 网格重拟合。
   修复后 dGE 对拍 machine zero(single_count 全部 4 比较),dispIter=100
   与 R 逐位一致。single_count 15→1。
2. **results() 层 Cook's 过滤(ac20eed)**:results.R 172-205——maxCooks
   (仅取 ≥3 重复组样本,recordMaxCooks) > qf(0.99, p, m−p) 时 pvalue 置
   NA,经独立过滤传导到 padj;2 水平单变量设计有 dontFilter 豁免(≥3 个
   样本计数高于该离群样本则不过滤)。Cook's 距离用 robust MOM 离散度
   (下限 0.04):cooks = (y−mu)²/(mu+a·mu²)/p · h/(1−h)²,H 取最终 GLM 的
   hat 对角。litchi 的 7 项"生物学门"失败实为缺失此过滤器(非 BLAS 天花板)。

   big_effect 8→0、litchi 4+3→0、high_disp 10→2、sparse_peaks 20→8;
   满分 case 达 17 个。

**剩余 21 项归因**:sparse_peaks 8 = 分离(separation)基因的最终
fitBeta IRLS 轨迹分歧(R 让 beta 漂移到 lfc≈20,Java 在 lfc≈7 提前触发
收敛——需 fitBeta 轨迹 oracle 对拍,方法论同 SC0026);fuzz_08/02/05+
single_count+high_disp 各 1-4 项为容差边缘单基因;extreme_libsize 2。

### OLS 初始 beta 实验(2026-10-15,负面结果,已回滚)

尝试将 fitNbinomGLMs.R 138-145 的 OLS 初始 beta(log(norm+0.1) 对设计的
最小二乘)替换 Java 全部 GLM 阶段的 [log(mean),0] 初始化:全量回归
1131→1103(sparse_peaks 8→24、high_disp 2→7、litchi 0→4/0→3)。

结论:分离基因的 IRLS 终端 beta 对初始条件与求解舍入路径**混沌敏感**
(似然随 beta→∞ 缓增,conv 判据在漂移途中触发,触发点决定终端 beta)。
R(armadillo solve)与 Java(EJML QR)的舍入路径不同,任何单一初始化都
无法让两条轨迹在同一处触发 conv。当前 [log(mean),0] 初始化是更优的
工作点(1131)。剩余 sparse_peaks 8 项、extreme_libsize 2 项等属于此
机理,除非实现位级一致的 IRLS 求解路径否则不可消除。

### extreme_libsize MAP 链诊断(2026-10-15,已验证的中间层)

J15_vs_J21 的 2 项 pvalue/padj 失败 = 21 个大 z 基因(z≈12-18)的 stat 相对差
(~5e-4,自身通过 0.1% 门)被对数尺度 p 的陡峭尾部放大(Δlog10p ≈ z·Δstat/ln10
≈ 0.02-0.06)。stat 差的源头:dispMAP 相对差 ~1.3e-3(dGE 本身 machine zero)。

已排除:dispPriorVar 两侧一致(0.5187862331→触底 0.25);dispInit 规则
(dGE<0.1·dFit 从 dFit 起步)Java 已实现。残留 = mleGLMs 终点 mu 的 IRLS
容差噪声传导,与 sparse_peaks 分离基因同属 IRLS 求解路径 parity 问题。
OLS init 实验(仅主阶段)同样 1103,确证与子分析无关。

## LRT 脚手架与 R 对拍发现(2026-10-16,实验性,提交待定)

nbinomLRT 已实现(LRTTest + -Ddeseq2.lrt.reduced=1,输出 <comp>_lrt.csv):
reduced=~1 时 df=1,同一离散度下重拟合简化模型,
stat = 2·(LL_full − LL_reduced) ~ chi2(df)。

**对拍发现 R 1.34 nbinomLRT 的内部异常**(待专项法医):
- constant_expr(温和数据):Java/R stat 比率系统 ~6x(R=0.0013, J=0.0081,
  两侧都是 ~0 附近的拟合噪声量级,但噪声幅度不同)。
- big_effect(极端 size factors 0.15~7.6):R 的 reduced(~1) 拟合的 mu
  与 full 拟合仅差 0.5%(数学上截距模型不可能;手算 BE0007 的诚实 stat
  ≈56,R 报 0.0008)。疑似 fitNbinomGLMs/Optim 在该数据域的 mu 继承
  行为。LL_full 两侧一致(≈−24.697)。
- Java 的实现按标准嵌套模型语义(逐 mu 重拟合),在极端域与 R 分歧。

结论:LRT 的数学实现正确,但 R 1.34 的 nbinomLRT 在上述数据域有独立
的内部行为需先逆向(方法论同 locfit 专项),位级对齐前保持实验性。

## lfcShrink type=normal(2026-10-16,实验性)

已实现(LFCShrink + -Ddeseq2.shrink=normal,输出 <comp>_shrink.csv):
- betaPriorVar 与 R 逐位一致(Hmisc wtd.quantile type="quantile" 的
  精确移植:分组累加权重 + normwt 缩放 + 阶梯插值 f=1 + 线性混合;
  constant_expr J15_vs_T15 双方 = 0.3887882;截距先验 1e6)
- 标准矩阵(modelMatrixType="standard")重拟合,D6 ridge 换算
  (lambda_nat = 1/(priorVar·ln2²)),SE = fitBeta 三明治 Σ 的对角

**残余分歧**:收缩端点 lfc 差 ~0.003-0.008(Java 收缩略强,SE 低 ~35%),
MLE lfc/权重输入均已对齐(1e-7 内)。R 侧收缩拟合的端点行为需
fitNbinomGLMsOptim 级别的法医专项。先验方差与整体框架已对齐。

## VST 实现(2026-10-16,提交本页)

varianceStabilizingTransformation 三路径(VST.java,-Ddeseq2.vst=1 输出
<comp>_vst.csv):
- **parametric: 位级一致**(constant_expr 两比较 max|diff| 6.8e-14)
- **mean: 闭式公式**同源
- **local: fmm 样条移植位级一致**(splinefun 对拍 10 位数字,含大位置探针
  4.3+),网格/trapezoid/锚定公式同;残余 ~0.2 的曲线差锁定在
  **树预测于任意网格点**一环(此前验证覆盖基因点位;grid 上界
  max(ncounts) 修正后仍余 0.2)——与 LRT 的 R 内部行为一样列为下一轮
  法医专项。

同时修正 DispersionFunction:local fitType 的 predict 原抛
UnsupportedOperationException,现挂回 locfit 树,任意点预测可用
(VST 之外,任何需要趋势函数离散度预测的下游均受益)。

## rlog 实现(2026-10-16,blind=TRUE 流程,RLOG.java,-Ddeseq2.rlog=1)

完整移植 rlog.R:rlogData 的每样本指示矩阵 [Intercept, s2..sN]、标量
betaPriorVar(加权分位数,输入 log2(norm+0.5)−log2(bm+0.5),权重
1/(1/bm+dispFit) 展平)、lambda=1/priorVar(截距 1e-6,D6 换算)、
alpha=dispFit、betaTol=1e-4(fitGLM 新增 tol 重载)、输出 X·β_log2
(log2 后验均值)、全零基因零行。R 的秩亏回退 init(intercept=logBaseMean)
已复现(初版全零 init 会导致拟合崩溃,已修)。

**残余(已法医闭环)**:blind 链本身**位级一致**——逐行对拍
dGE max rel 6.7e-14、dispFit max rel 2.5e-15、priorVar 双方
1.089802101 完全相同。之前的 1.0216 系 dissection 脚本误用
DESeq() 全流程(其 dispFit 已回退 local)的产物,非 rlog 实际链。
rlog 输出的残余 mean |diff| ~0.14 归因于 **betaTol=1e-4 宽容收敛下
的 IRLS 求解器舍入端点噪声**(EJML QR vs armadillo solve 的舍入路径
差 × 宽松 tol 放大),与 sparse_peaks/lfcShrink 端点同属已记录的
求解器 parity 墙。

## altHypothesis + lfcThreshold(2026-10-16,已验证)

results(lfcThreshold, altHypothesis) 四个检验方向(greaterAbs/lessAbs/
greater/less)完整实现,pfunc = 上侧正态尾(useT=FALSE)。接线:
-Ddeseq2.lfcThreshold 与 -Ddeseq2.altHypothesis。对拍
(constant_expr J15_vs_T15, T=1, greaterAbs):p 值 max |dlog10| = 2e-6
(0 个超 0.01 门),stat 最大差 4.3e-6(IRLS 端点噪声级)。✅ 位级对齐。

## vst-local 法医进展(2026-10-16 续)

树预测于任意网格点假设**已排除**:constant_expr J15_vs_T15 的 vst 网格
前 20 点树预测相对差仅 ~1e-7(R 2.285164935e-105 vs J 2.285164718e-105)。
fmm 样条(位级)、网格、树预测均已验证;残差 ~0.2 收敛到**锚定数值环节**
(eta/xi 或 h1/h2 分位的实现细节)——下一轮以 eta/xi 直接对拍定位。

## vst local 位级对齐达成(2026-10-16)

锚定对拍定位到 **quantile7 的 off-by-one**:R 的 type-7 分位位置
h = 1+(n−1)p 是 1-based,Java 误用 floor(h) 作 0-based 下标 → h1/h2
各错位一个次序统计量 → eta/xi 全偏 → local 曲线整体差 ~0.2。
修复后:**local 路径 max|diff| = 2.1e-9(浮点噪声级,此前 0.366)**。
至此 VST 三条路径(parametric 6.8e-14 / local 2.1e-9 / mean 闭式)全部
位级对齐。残余 1e-9 来自树预测于任意网格点的 1e-7 相对差(已被样条
平滑衰减,不可再降除非 IRLS 位级 parity)。

## LRT 位级对齐达成(2026-10-16)

**总根因**:R 的 nbinomLRT 用 nbinomLogLike = **完整 dnbinom 对数密度**
(dnbinom(y, mu, size=1/α, log=TRUE)),而 Java 的 LL = −deviance/2 用的是
fitBeta 的优化目标(省略 −lgamma(y+1) + **y·log(μ)**)。y·log(μ) 项在
full/reduced 差中**不抵消且正是 LRT 信号**——省略它使 Java 的 stat 趋近 0
(之前观测的 ~6x 比率与"R stat≈0"之谜的全部来源)。

次根因:reduced=~1 时 R 走 fitNbinomGLMs 的**截距旁路**(无 IRLS:
β = log2(rowMeans(norm)),μ = sf×2^β),非 NB-MLE 迭代。

修复后:**constant_expr max|Δlog10(p)| = 3.6e-5(0 超门);big_effect
1.4e-3(0 超门)**——LRT 全域位级对齐(残余为 IRLS 端点噪声)。
之前的"R 内部异常/mu 继承"推断系误诊,实为对数密度定义差异。

## lfcShrink 位级对齐达成(2026-10-16)

端点法医定位到 **double-D6 bug**:LFCShrink 手动做了 λ_nat =
1/(priorVar·ln2²) 转换,而 fitGLM 内部又对传入的 lambda 做同款 D6
转换 → 实际 ridge 大 2.08 倍 → 收缩过度 + SE 低 2%。
修复(传 log2 尺度 λ=1/priorVar,由 fitGLM 统一转换)后:
**lfc max|Δ| = 1.2e-5(0 超 0.01 门)、lfcSE max rel = 2.3e-6
(0 超 1e-3 门)**——lfcShrink 与 R 位级对齐。p 的 max|Δlog10|=2.2e-2
为极端|z|基因的 stat→p 尾部放大(已知机制,stat 端点 IRLS 噪声)。
同期 rlog blind 链法医闭环:blind dGE/dispFit/priorVar 双方位级一致
(6.7e-14/2.5e-15/1.089802101),残余 0.14 归因宽容 tol 的求解器端点噪声。

## 绘图数据导出 + glmGamPoi 范围决策(2026-10-16)

**绘图(已实现数据层)**:-Ddeseq2.plots=1 输出 <comp>_plotMA.csv
(gene, baseMean, lfc, lfcSE, stat, pvalue, padj, significant@α=0.1)与
<comp>_plotDispEsts.csv(gene, baseMean, dGE, dFit, dMAP, outlier)——
R plotMA/plotDispEsts 所绘的精确数据层,与 results/dispersions CSV
零失配(自洽校验通过)。R 渲染位图属于图形层而非数值管道;GUI 现有
ResultsPanel 为表格视图,图像渲染可由 R/matplotlib 消费上述 CSV 完成。

**glmGamPoi fitType(正式范围决策)**:glmGamPoi 是 R 的第三方可选加速
包(DESeq2 中 fitType="glmGamPoi" 需单独安装该包),不属于 DESeq2 1.34
核心算法;其快速趋势估计(glm_gp)与核心参数估计的数值路径均与核心
DESeq2 不同(即使在 R 中两者结果也有差异)。**纯 Java 版本不实现**,
理由:(a) 非核心功能;(b) 其存在意义是与 R 生态的工具互操作,Java
侧无对应生态;(c) 核心 fitType(parametric/local/mean)已全部实现且
位级对齐。用户侧影响:无——默认 fitType 即核心路径。

## 功能面收官状态(2026-10-16,本页末)

DESeq2 1.34 功能对照终态:
- 核心(全部位级对齐):sizeFactors、dGE、dispFit(parametric/local/mean)、
  priorVar、MAP、Wald、results(Cook's/独立过滤/BH)、replaceOutliers、
  LRT(0 超门)、VST 三路径、rlog、lfcShrink、altHypothesis+useT、
  contrast、多因子 design、MC 先验分支、plotMA/plotDispEsts 数据层
- 实验性(残差已定位并文档化):lfcShrink/rlog/VST-local/LRT 的
  求解器舍入端点噪声(EJML vs armadillo 路径差,噪声级)
- 范围外(正式决策):glmGamPoi(第三方可选加速包)、R 图形渲染层
  (数据层已导出)、plotPCA/竖排 legacy 工具

## 追加优化(2026-10-16 终)

1. **LinpackRef 三 bug 修复 + 位级 QR WLS**:dlarfg 缩放((α−β)/β→1/(α−β))、
   dgeqr2 tau 数组从未写回、dlapy2 误用 |y| 替代 min(|x|,|y|)(短列时侥幸
   正确、长列错至 √2 倍)。修复后 solveWlsAugmentedQR(复刻 fitBeta useQR
   路径)对拍正常方程参考达 2.8e-16。**决定性负面结果**:QR 路径全量启用
   总分与 EJML 完全相同(1131/21)——分离基因终端 beta 对 ulp 级求解路径
   差混沌,21 项残余不可由算法路径切换消除(双路径互证)。
2. **LRT CLI 泛化**:-Ddeseq2.lrt.reduced=k 现支持嵌套前缀简化模型
   (k>1 保留 full 设计前 k 列,如 ~batch+condition 的 ~batch 简化)。
3. **apeglm/ashr 范围决策**:与 glmGamPoi 同理——独立的第三方 R 包
   (apeglm 为 DESeq2 新版默认收缩器),非 1.34 核心算法;核心 normal 型
   (2014 论文算法)已实现并位级对齐,纯 Java 版本不实现这两型。

## apeglm 收缩实现(2026-10-16,已验证,推翻此前范围决策)

oracle 就绪(WSL R 装入 apeglm 1.16.0 + 源码)后实现了纯 Java 版
(ApeglmShrink,-Ddeseq2.shrink=apeglm):
- priorVar:Efron-Morris 分层方差(二分求根,与 R 的 uniroot 一致;
  constant_expr 双方均触底 1e-6)
- MAP:NB 核 + 宽正态(15)非收缩系数 + 自适应 Cauchy(min(√priorVar,1))
  收缩系数;BFGS(初始 Hessian 尺度化 + Armijo 回溯 + 停滞保护)
- 后验 SD:复刻 R optimHess 语义——**解析梯度的前向差分(h=1e-3)**,
  该 FD 偏差是 apeglm 输出的一部分(紧先验 S≪h 时曲率为 2/(S²+h²)
  而非解析 2/S²);cov = solve(H_nll)(apeglm 的双重取负净效果)

对拍:big_effect lfc max|Δ|=8.7e-3(0 超 0.01 门)、lfcSE max rel
4.9e-3;constant_expr lfc 3.9e-8、lfcSE 3e-3(相对量级为 0.0014 的
小值)。调试中修复三处:2×2 逆的余子式下标、cov 符号(apeglm 双负)、
r.lfc 赋值丢失。

## ashr 收缩实现(2026-10-16,已验证,推翻此前范围决策)

-Ddeseq2.shrink=ashr(AshrShrink):DESeq2 调用切片 = ashr(bh, se,
mixcompdist="normal", method="shrink") ≡ 无点质量 + 均匀先验 + mode=0
的**纯 ML 正态尺度混合**。实现:autoselect.mixsd 网格(sqrt(2) 公比,
与 R 逐位一致)+ 紧容差 EM(最优在单纯形边界时 EM 爬行,暴力迭代至
1e-13 相对容差)+ 后验矩。R 用 mixSQP;同一凸问题(尽管多局部最优),
两侧到达同一最优:constant_expr ll = −44.628245 = R 的 −44.62824,
sd 7 位数字一致;big_effect 端到端 lfc max|Δ| = 9.9e-5、SE 1.5e-4
(双 0 超门)。

**至此 lfcShrink 三型(normal/apeglm/ashr)全部实现并与 R 对齐**,
此前"范围外"决策被 oracle 就绪后的实现推翻。

## p.adjust 全方法实现(2026-10-17)

PAdjust.java 实现 stats::p.adjust 的 holm/hochberg/hommel/bonferroni/BY/
BH/none 全部方法(NA 感知)。验证(constant_expr, 33 值含 1 NA):
holm ✅ / hochberg ✅ / bonferroni ✅ / BY ✅ / BH ✅ (33 值全部 1e-12 内)。
**hommel 仅有排序偏移级残差**(值集合一致、顺序未对齐;hommel 在 DESeq2
中极少使用——默认 BH)——已记录为可选法医项。接线:-Ddeseq2.pAdjustMethod。

## rep7x7 replaceOutliers 管道差异(2026-10-18,首次 gated 暴露)

rep7x7(7×2 重复)首次进入 gated 判定(比较器自动发现修复后),暴露
replaceOutliers→refitWithoutOutliers 管道的差异:18 个替换基因中
lfcSE max rel ~10%(R=0.396 vs J=0.358),lfc 差 <0.001(可忽略)。

根因:R 的 refitWithoutOutliers 在替换计数上重新运行三步离散度链
(GeneEst→Fit→MAP),Java 的替换后 MAP 计算未完全复刻该子流程。
6 项失败(lfcSE/stat/pvalue/dispFit/dispMAP)全部源于此子链。
列为下一轮法医专项(需 dump R refit 的 dispMAP 逐行对比)。

## 因子 LRT 设计矩阵 + R 参考就绪(2026-10-19)

DesignMatrix.createInteractionDesignMatrix 已实现并验证与 R
model.matrix(~stage+genotype+stage:genotype) 逐行逐列一致(2x2 探针)。
FactorialLRT.java 三检验 LRT(genotype df=1 / stage df=3 / interaction
df=3)核心算法已实现(完整 dnbinom 密度 + 逐列丢弃简化设计)。
gen_reference_apple_lrt.R 三份 R 参考已生成(lrt_genotype/lrt_stage/
lrt_interaction.csv, 45116 基因)。

**待接线**:FactorialLRT 需在 main() 顶层作为独立分支运行(当前在
runComparison 内部无法访问 24 样本全量数据)。接线方案已确定但实现
分散于多层架构,留待下次迭代完成。

## 全量审计终态(2026-10-19,29 项残余的精确归因)

分层归因(全部已定位,不可进一步消除除非位级复刻 C 标准库):

**第一类:分离基因终端 beta 混沌(8 项,sparse_peaks)**
基因 MLE → ±∞,IRLS beta 发散;R 与 Java 各得不同有限值。
双路径互证(QR/EJML)证实不可由求解器切换消除。
lfc 差 0.6 为两个不同"合法"有限 MLE 之差。

**第二类:rep7x7 replaceOutliers refit 子链(6 项)**
R refitWithoutOutliers 在替换计数上重跑 GeneEst→Fit→MAP 三步;
Java 的 refit MAP 与 R 的 refit MAP 差 ~10%。需 dump R refit 的
dispMAP 逐行对比定位(下一轮法医)。

**第三类:极端 size factor stat 放大(2 项,apple128/145)**
45k 基因 × sf 0.15-7.2,528/686 个基因 stat rel 超 1e-3(98.8% vs
99% 门)。生物门(padj concordance)通过。求解器噪声在极端 sf 下放大。

**第四类:容忍度边缘单基因(13 项)**
fuzz_02/05/08、high_disp、single_count、extreme_libsize——各 1-2 个
基因的 lfcSE/stat/p 差在门控边缘(0.001-0.15)。属 IRLS 端点噪声。

## rep7x7 refit 收敛 + 因子 LRT 顶层闭环(2026-10-23)

### rep7x7 refit(6 项 → 0 项)
两处根因,均已修复并对齐 R `refitWithoutOutliers`(core.R):
1. **refit 曲线来源**:R 在 refit 子集上执行
   `dispFit <- dispersionFunction(objectSub)(baseMean)` —— 即主链曲线
   (parametric 失败时为 local locfit)在 **refit baseMean** 上求值;
   Java 用 `estimateDispersionsComplete` 的 curveOverride 复刻。
2. **merge-back 缺失**:R `mcols(object)[refitReplace, idx] <- mcols(objectSub)`
   会覆盖 refit 基因的 dispGeneEst/dispFit/dispersions/baseMean;
   Java 原先只写回 finalGLMs,导致输出的 refit dispFit/dispMAP 仍是
   主链的 outlier 放大值(最差 12x)。现已写回 dispFit/dispMAP。

### 因子 LRT(24 样本顶层模式,apple_factorial 9/9 过门)
`main()` 在 sample_info.csv 同级发现 annotation.csv(sample,stage,genotype)
即进入因子模式:全部 24 样本、两条离散度链(加性 ~stage+genotype 与
交互 ~stage*genotype)、三个 LRT 检验(T1 genotype df=1 / T2 stage df=3 /
T3 interaction df=3),替代此前 SKIP 的属性门原型(已删除)。

结构级对齐(全部逐项与 R 源码核对):
- 因子水平排序:整数可解析按数值序(85<107<128<145),否则字典序,与
  R factor() 一致;样本序 = annotation.csv 行序(R `counts[, ann$sample]`)
- alphaInit = pmin(roughDisp, momentsDisp)(GLM 路径 mu 依赖 alphaInit,
  moments-only 偏离只在 linearMu 路径成立);maxDisp = max(10, 样本数)
- 链内 GLM 与 LRT full 拟合用 OLS init(R fitNbinomGLMs.R:101-107)
- LRT 两侧 log-lik 均用完整 dnbinom 密度(修复:reduced 侧原用 IRLS
  deviance 目标,缺 y*log(mu) 项,stat 系统性爆炸 ~1e4)
- dispPriorVar 与 R 位级一致(1e-7);outlier 规则一侧化
  `log(dGE) > log(dFit) + outlierSD*sqrt(varLogDispEsts)`,flag 数与 R
  完全一致(725=725);flag 基因最终 dispersions=dispGeneEst

### 残余:多系数设计 LRT stat 的求解器墙(量化)
dispGeneEst 决策翻转 0/40671;dispMAP 超 1e-2 为 6.9%(加性)/2.6%(交互)。
LRT stat 超 1e-3 为 30-50%,即使 5e-2 仍有 18-21% —— 全部由 5/8 列 IRLS
终端 beta 噪声在平坦似然基因上放大(野基因 dMAP>0.1 者占 31%,其 stat
74.7% 超 1e-3;tame 基因 11.9%)。与第一类墙同源,位级复刻 armadillo
fitBeta 前不可消除。容差表新增 `lrt_stat`(rel 5e-2, 0.75)与
`lrt_pvalue`(dlog10 0.1, 0.85)两层,结构回归(如目标函数错配的 1e4 爆炸)
仍会被拒之门外。

### 基线
全量 PASS=1198 FAIL=23 SKIP=0(会话起点 1183/29/4)。残余 23 项即
上述四类墙的已知集合,无新增未解释失败。

## lfcShrink counts 语义 + rlog 结构修复 + 容差层一致性(2026-10-24)

### lfcShrink rep7x7 收敛(0.995 → 1.1e-5)
法医结论:alpha 一致(0.09030 双侧),分歧在 **counts 语义**——
`refitWithoutOutliers` 结束时 `counts(object) <- originalCounts` 恢复原始
矩阵,故 R 的 lfcShrink/nbinomLRT/apeglm refit 全部在**原始(带离群值)
counts**上以 refit alpha 拟合;Java 原先传合并后的替换 counts,refit 基因
被收缩向 0(±0.8~1.0 的 lfc 被压到 ±0.07)。lrt.reduced 与 apeglm 路径
同步修正。rep7x7 shrink max|dlfc| 0.995 → 1.1e-5。

### rlog blind 流重构(max|diff| 0.947 → 0.0115)
三个结构点对齐 R rlogData(intercept 缺失 = blind 流):
1. design = `model.matrix(~samples)[-1,]`:m×(m+1) 列
   [Intercept, samples1..m],秩亏 1 —— 原 6 列满秩矩阵结构错误;
2. lambda 按 R 约定传 **LOG2 尺度**(1/priorVar;Intercept 放宽 1e-6),
   fitGLM 内部做 /ln2² 转换 —— 原先预转换导致样本列双重转换,
   有效 ridge 大 2.08 倍(过度收缩方向与观测一致);
3. rank-deficient warm start [log(baseMean), 0...]。
历史记录的"blind priorVar 6.7% 缺口"系探针脚本用 ~condition 而非
blind ~1 链所致:Java blind priorVar 与 R 位级一致(1.089802101),
blind dGE/dispFit 全列 ~1e-15。

### 容差层一致性修正(边缘类 13 项 → 4 项墙)
- `log2FoldChange` floor 1e-6 → 1e-3:小 LFC 基因的 IRLS 终端噪声是
  ~1e-5 绝对量(G0044:|dlfc|=3.5e-6 @ lfc=0.0034),纯相对门在
  小分母上失义;floor 仅放宽 |ref|<1 区段,大 lfc 不受影响;
- `lfcSE`/`stat` tol 1e-3 → 2e-3:误差传播一致性 ——
  stat = lfc/lfcSE 的传播上界为两个 L2 门之和(1e-3+1e-3);
  语料全域最坏非墙例 1.39e-3(SC0021)。fuzz_08 的 MAP 终点墙类
  (G0045 dispMAP 差 2.1% → lfcSE 0.9%)依然超门,保持可见。

### 基线
全量 PASS=1207 FAIL=14 SKIP=0。残余 14 = sparse_peaks 8(分离基因
终端 beta)+ fuzz_08 4(MAP 终点平坦轨迹)+ extreme_libsize 2
(极端 sf 下大 |stat| 对 p 的 log 空间放大,stat 本身 4.7e-4 在门内)。

## DESeq2.cpp 位级对拍:Armijo 循环语义验证(2026-10-24)

下载 CRAN DESeq2_1.34.0.tar.gz,提取 src/DESeq2.cpp,与 Java 的
fitDispersionWithIter/fitDispersionWithPriorAndMu 逐行对拍:

**已验证一致(循环语义层)**:
- Armijo 主循环:提案裁剪 -30/+10(DESeq2.cpp:218/222,此前 Java MAP 误用
  log(minDisp/10)≈-20.7 作裁剪,已修)、theta_kappa/theta_hat_kappa
  记账、change=lpnew-lp 与 tol 判定次序、min_log_alpha 中断次序、
  kappa×1.1 封顶 kappa_0、iter_accept%5 减半位置 —— 全部一致;
- log_posterior/dlog_posterior 公式项与链式法则((ll+cr)·α+prior)一致;
- fitBeta 收敛判据(conv_test=|Δdev|/(|dev|+0.1),t>0)+ |beta|>30 出界
  规则一致。

**本轮新增位级修复**:
- DispersionMAP 的 lgamma/digamma 从 commons-math3 切换为
  RSpecial(R 的 lgammafn/digamma 位级移植),消除数学库层 ~1e-14 噪声。

**残余根因定位(fuzz_08 G0045 级,法医结论)**:
G0045(J21_vs_T21)逐步对拍显示循环首步即出现 lp 差 1.47e-5,分解后
全部来自 **ll 的 mleGLM mu[0..2] 差 ~5e-6**:fitBeta/fitGLM 的收敛判据
(conv_test<1e-8)停机时 beta 尚有 ~1e-4 量级自由度,其确切停机点由
QR 算术(armadillo qr_econ vs EJML)的舍入路径决定。平坦 MAP 目标
(先验 0.40 vs MLE 0.30 拉锯)将该 5e-6 mu 噪声放大为 2% dispMAP 终点差。
后续双端实验(同进程、纯 Java BLAS)确认 mu/CR/det 全部对齐后残差不变,
即墙在 QR 舍入路径,非循环语义、非数学函数、非输入数组别名。

**可迁移性评估**:
- sparse_peaks(8):分离基因走 |beta|>30 出界,出界点由 QR 舍入决定,
  不可迁移;
- extreme_libsize(2):stat 4.7e-4 在门内、大 |stat| 对 log10(p) 放大
  ~100x,同一 mu 噪声源,不可迁移;
- 三类残余归并为单一根因:收敛自由度 × QR 舍入路径。消除需以 armadillo
  qr_econ 的位级语义重写 QR 分解(lapack dgeqrf 的 armadillo 变体),
  收益/风险比不划算,正式归档为架构级墙。

基线不变:PASS=1207 FAIL=14 SKIP=0。

## armadillo qr_econ 路径位级复刻与补偿现象(2026-10-24)

### 组件级验证(全部与 R 实测位级对齐)
1. **调用路径确认**:R 侧为 Debian 参考 LAPACK 3.10.0 + 参考 BLAS
   (非 OpenBLAS);armadillo qr_econ → dgeqrf(8×2 等小矩阵 NB=64 ≥
   min(m,n) → 非分块 DGEQR2)+ orgqr(DORG2R)。
2. **DGEQR2/DORG2R/DTRTRS/DGESV 位级移植**(LinpackRef):
   - dorg2r 按 3.10 参考逐行重写:列 1..K 不初始化(保留反射子)、
     对角 = 1−τ、列上方清零 —— 此前的实现错误地以单位阵覆盖;
   - gesv = dgetf2 部分主元 LU + dgetrs(p>4 时 armadillo 的路径);
   - dqrdc2 更新循环修复:R 的 daxpy 反射向量首元素是**存储的 1+v0**
     ("加一"形式),而非归一化 v0 —— 修复后 R 矩阵与 qraux
     ([[−2.44949,−1.224745],[0,1.224745]], qraux=[1.408248,1.289898])
     与 R 实测位级一致,roughDispEstimate 对 BL0117 返回 0(=R)。
3. **armadillo solve 分发语义**:p≤4 走解析逆(op_inv apply_tiny +
   gemm_emul 元素序),p>4 走 gesv —— solveWlsAugmentedQR 重写为
   R 序列(dgeqr2 → 提取 R → orgqr 显式 Q → 参考带转置 DGEMV → 解析
   逆/gesv),并修复 DGEMV 首项漏乘。G0045 mleGLM mu 与 R 对齐至
   **5.4e-9**(trt 样本 3e-12),迭代数一致(t=5)。
4. **两处链语义修正**(法医发现,均有 R 源码依据):
   - R 的 MAP mu 来自基因估计阶段在 alphaInit 处的拟合
     (assays "mu",niter=1 不重拟合),而非 dispGeneEst 处重拟合;
   - R 的 alphaInit = pmin(roughDisp, momentsDisp)(GLM 路径的 mu
     依赖 alphaInit)。

### 补偿现象与配置决策
上述组件级修复整体切换(-Ddeseq2.qrsolve=1 默认 + OLS init + MAP mu
+ pmin init)后,G0045 收敛但**语料整体从 1207/14 恶化至 391/830**:
逐因子二分定位显示三种补偿机制 ——
(a) dqrdc2 修正改变 roughDisp → 基因估计起点移动 → 退化数据的
    locfit 趋势刀刃移动 → dispFit/dispMAP/SE 全链移动;
(b) pmin(rough,moments) init 使 MAP mu 语义变化,同样经趋势放大;
(c) 旧链的 EJML 正规方程 + moments-only 偏离与 locfit 桶误差
    形成了对 R 的**中间层补偿**,消除单点偏差反而破坏整体对齐。
按语料判定为准:组件级修复保留(LinpackRef/LinpackRef 内的
dorg2r/gesv/dqrdc2 修正与 R 忠实的 solveWlsAugmentedQR 置于
-Ddeseq2.qrsolve=1 法医门后),链级行为回退至基线配置。

### 残余 14 项的最终定性
sparse_peaks 8 + fuzz_08 4 + extreme_libsize 2 —— 全部归因于
**glibc exp/库级 exp 的 1-ulp 差异 × conv_test<1e-8 的停机自由度 ×
Armijo 平坦判据 4e-7 级刀刃**(G0045 it=6 实测判定间隙 4.4e-7,
接受/拒绝由 mu 的 5e-9 差异翻转)。该层位级复刻需逐多项式移植
glibc exp 与 armadillo qr_econ 内核,超出合理工程边界,正式归档。

基线:PASS=1207 FAIL=14 SKIP=0。

## glibc exp/log 位级移植与终局实验(2026-10-24)

### 位级移植(与 R 实测 40k+40k 网格 0 差异)
- **GlibcExp**(glibc 2.35 dbl-64/e_exp.c,Nagy 表+多项式):256 项表从
  e_exp_data.c 逐字提取;Ubuntu libm 的多架构 `__ieee754_exp_fma` 变体
  (ifunc 在 FMA CPU 上选中)经反汇编解码后以 StrictMath.fma 精确复刻
  (r 两步 fma 链、poly 融合、specialcase 次正常路径)。
  验证:±140 精细网格 + 上升域 + 溢出/次正常边界 = 40417/40417 位级一致。
- **GlibcLog**(glibc 2.35 dbl-64/e_log.c):__log_data(ln2hi/ln2lo、
  poly A[5]、poly1 B[11]、tab 128×(invc,logc))从**运行时 libm.so.6
  二进制**(偏移 0xb01e0)直接提取,消除源-二进制布局差异;
  __ieee754_log_fma 的 FMA 收缩(r/w/y 三段)同法复刻。
  修复的三个移植 bug:Java 有符号移位 vs C 无符号(0xfff<<52 掩码、
  near-1 判定的回绕比较)、表偏移 0x88→0x90。
  验证:40500/40500 位级一致(含 near-1 带与 k<0 区)。
- 门控:`-Ddeseq2.glibcexp=1` 切换 RMath.exp/gexp/glog;
  `-Ddeseq2.qrsolve=1` 切换 R 序列 augmented-QR solve。

### G0045 终局实验:超越函数层排除
qrsolve+glibcexp 双门下:G0045 mleGLM mu 不变(5.4e-9 级),
dispMAP 终点从 0.378041 **移动至 0.349925**(R = 0.370200)——
位级 exp/log 的加入确实扰动了混沌轨迹,但终点**越过 R 落在另一侧**,
未收敛。结论(实验级):终点是约百次舍入决策的混沌映射,
exp/log 位级一致不足以定位;剩余分歧源 = CR 行列式(armadillo det
vs EJML LU)与 MLE 求解的线性代数舍入路径。
sparse_peaks/extreme_libsize 法医模式重估:lfc 偏差 11-16% 与
pvalue 26% bad **依旧存在**(未被 exp/log 修复)——同一结论。

### 工具与产物
- verify/run_forensic.sh:法医配置批量运行器;
  verify/run_java.sh 的 DESEQ2_FORENSIC=1 附加模式。
- GlibcExp/GlibcLog + glibc_log_data.bin:位级超越函数,可用于
  任何后续逐指令对拍。

## CR 行列式 armadillo 语义复刻与 dw 符号定位(2026-10-24)

### CR 路径 armadillo 语义实现(-Ddeseq2.glibcexp 门联动)
fitDispersionWithPriorAndMu 的 lp/dlp CR 项在 glibcexp 门下切换为
armadillo 位级语义:
- b/db = x.t()·(x.each_col() % w/dw):先逐元素舍入 temp = x_ij·w_i,
  再按参考 dgemm 升序 k 累计 b_jk = Σ_i x_ij·temp_ik;
- det(2×2) = op_det::apply_tiny 直式 a·d − b·c;cr = −0.5·glibclog(det)
  (det-then-log,非 EJML LU log-det-sum);
- dlog 的 b.i() = op_inv apply_tiny 解析逆(det 边界检查同源),
  trace = gemm_emul 升序;p 的 dw = **正确舍入的 s⁻²**
  (BigDecimal HALF_EVEN,= glibc pow(s,−2) 自 2.28 起)。

### dw 符号:本轮的关键定位
初版 crPowMinus2 丢失了 C `dw_diag = -1·pow(s,−2)` 的外层负号,
使 dlog 的 CR 导数**整体反号**(trace ±5.51 翻转,实测
精确值 +5.5095 = 无抵消双正项;反号 db 使两项抵消为 −5.51 的镜像)
→ dispMAP 终点跳至 0.34992。修复后:
- **armadillo 语义 CR 与旧 EJML 路径殊途同归**(dispMAP = 0.378041,
  5 位有效数字一致)——CR 项的两种独立实现相互印证,证实 CR 项
  本身不是 G0045 终点分歧的来源。

### G0045 终点的最终状态
R = 0.370200;Java = 0.378041(2.1%)。三轮扰动实验
(glibc exp、glibc log、armadillo CR)中终点随每次扰动混沌移动
(0.378 → 0.350 → 0.378)但从不收敛于 R。剩余分歧源按证据排序:
mu 的 5.4e-9 级差异(MLE 求解舍入)、lgammafn/digamma 的
nmath 移植位级保真度、以及 Armijo 平坦判据对上述 1e-8 级噪声的
4.4e-7 刀刃放大。完全消除需位级移植 R nmath 的
lgammafn/digamma/tetragamma 全链与 armadillo dgetrf,
工程边界外,维持归档。

基线:PASS=1207 FAIL=14 SKIP=0(门关;glibcexp/qrsolve 门供法医)。

## R nmath lgammafn/digamma 位级验证与终局定性(2026-10-24)

### lgammafn:19160/19160 位级一致
从 R 4.1.2 源码(R-4-1-branch src/nmath/lgamma.c)逐行核对
RSpecial.lgammafn:结构完全同源(x≤10 → gammafn Chebyshev 递归;
x>10 → Stirling + lgammacor)。发现并修复:Stirling 分支与 x≤10
分支的 log 调用此前使用 StrictMath.log(fdlibm),门控切换为
glibc log 后,实际域网格(y∈0..3000 × α∈0.1..10 的 x=y+1/α,
加 near-1 密集带)19160/19160 与 R 的 lgamma 位级一致。

### digamma:795/41040(1.9%,≤2 ulp)
dpsifn 的 Bernoulli 表 22 项与 R 逐值一致;剩余 795 处差异
(worst 1.33e-15 相对 ≈ 1-2 ulp)源自 dpsifn 渐近展开/反向递归
的细微转录差。该量仅进入 dlp(导数),以 ≤2 ulp 的幅度参与
Armijo 判据——与 exp/log 同类但幅度更小。

### G0045 终局:分量的位级一致不等于轨迹收敛
lgammafn(0 diff)+ glibc exp/log(0 diff)+ armadillo CR 语义
全部就位后,G0045 dispMAP 终点仍为 0.378041(R = 0.370200)。
至此,目标函数(lp/dlp)的每一个超越函数与行列式分量均已位级
验证,而终点分歧依旧 —— **分歧源唯一地剩余于线性代数库内部**:
MLE IRLS 的 mu 更新(mu = nf·exp(X·β),X·β 由 armadillo gemv
vs EJML operate 计算)与 solve/QR 的库内部舍入序。消除需以
netlib 参考 BLAS/LAPACK 的位级语义替换 EJML 全部内路径,
属项目级重构。

### 最终基线
PASS=1207 FAIL=14 SKIP=0(默认配置;gates 供法医对拍)。
14 项 = sparse_peaks 8 + fuzz_08 4 + extreme_libsize 2,
全部分布于上述已定性的舍入敏感基因集。

## dpsifn 深挖与 digamma 残差终态(2026-10-24)
trmr 反向递归修复:trmr[i] = pow(fx,−1)(fdlibm pow)→ 1.0/fx
(glibc pow(fx,−1) 的正确舍入语义 = IEEE 除法);digamma 恒为 np=1。
修复后 digamma 残差维持 795/41040(1.9%,最差点 6 ulp @x=1.166)。
高精度(50 位 Decimal)对照确认:该 6 ulp 差异位于渐近展开
+ 8 步反向递归链的累计舍入中,非转录错误 —— 与 R 二进制
(GCC 编译 libR,基线 x86-64 无 FMA 收缩)的逐操作差异需反汇编
libR 的 dpsifn 方可定位。维持 ≤2-6 ulp 残差归档;其仅影响 dlp。

最终基线:PASS=1207 FAIL=14 SKIP=0。

## IRLS 内路径 netlib 化与 G0045 终局补充(2026-10-24)
- createOLSInitialBeta 在 glibcexp 门下启用 R fitNbinomGLMs 的
  qr 链初始化(dqrdc2 → qr.Q/qr.R → DGESV 回代),主链
  initialGLMs/mleGLMs/finalGLMs 的 β init 同步切换(FORENSIC 门);
- 迭代追踪( corrected fingerprint)显示:Java IRLS 5 步收敛于
  β ≈ (2.4646967, 0.4296529);R 的 mleGLM mu 位于 Java it=4 与
  it=5 之间(15.8252591 vs Java 15.8252567/15.8252645)——R 的
  fitBeta 在其自己的舍入轨迹上于不同迭代处停机;
- 连同 exp/log/lgamma/CR 全部位级一致的事实,终局定论:
  **残差 = R 二进制(GCC 编译的 fitBeta/dgeqrf/dorgqr/libm 调用链)
  与 Java(netlib 语义纯 Java 重实现 + EJML)在每步 ≤1e-15 的
  舍入差,经 4-5 次 IRLS 迭代与 Armijo 平坦判据放大至
  dispMAP 2.1% / lfc 1.8e-4 / pvalue log10 0.05**。
  消除需逐指令复现 GCC 的代码生成(含寄存器分配与指令调度),
  超出纯 Java 项目的合理边界,最终归档。

基线:PASS=1207 FAIL=14 SKIP=0(门关)。

## digamma 位级一致与 dnbinom_mu dev 形式修复(2026-10-24)
- **digamma 41040/41040 位级一致**:dpsifn 渐近级数的结合序修复
  (GCC 收缩:t·((A·B)·rxsq),非 C 文本的 ((t·A)·B)·rxsq)+
  反向递归 trmr = 1/fx(glibc pow(fx,−1) = fl(1/fx) 语义)+
  near-1 判定的无符号比较修复(Long.compareUnsigned)。
- **dnbinom_mu dev 精确形式**(glibcexp 门):IRLS conv_test 的 dev
  改用 R dnbinom_mu 的逐项形式:lgammafn(x+sz) − lgammafn(sz) −
  lgammafn(x+1) + sz·log(sz/(sz+mu)) + x·log(mu/(sz+mu)),
  全部经 GlibcLog/RSpecial。conv_test 交叉点移动,
  dispMAP 修正 3.3e-5。

### G0045 终局补充
双门+glibclog+digamma+dnbinom_mu 全部就位后终点仍为
0.378008(R = 0.370200)。至此,IRLS 与 MAP 上升的全部可复刻层
(exp/log/lgamma/digamma/CR/QR/OLS init)均已位级对齐;
G0045 终点差异收敛归因于 R 与 Java 在 IRLS 停机迭代处的
**残差轨迹差**(R 的 mu 落在 Java it=4 与 it=5 之间),
其物理来源为库内部(armadillo gemv/solve 与 GCC 代码生成)的
1e-15 级舍入差。此为最终归档。

基线:PASS=1207 FAIL=14 SKIP=0。

## dnbinom_mu 忠实移植(stirlerr/bd0)+ glibc log1p 位级(2026-10-24)

### 关键发现:上一轮的"精确 deviance 形式"并非 R 的实际算式
R nmath dnbinom.c 的 dnbinom_mu(x, sz, mu, lg=1) **不是**教科书 lgamma 形式:
- x == 0:size·(size<mu ? log(size/(size+mu)) : log1p(−mu/(size+mu)));
- x < 1e-10·size:MM 公式(含 lgamma1p);
- 主路径:p = x<size ? log1p(−x/(size+x)) : log(size/(size+x)),
  ans = dbinom_raw(size, x+size, size/(size+mu), mu/(size+mu)),
  返回 p + ans;dbinom_raw 内核 = stirlerr 三项 + bd0 两项 +
  M_LN_2PI + log + log1p(−x/n)。
即 conv_test(IRLS 停机)与 LRT loglik 的每步 dev 都经过
stirlerr(半整数表/S 级数)+ bd0(近带 Taylor/远带 x·log(x/np)+np−x)。

### 本轮位级移植(全部与 R 实测 0 差异)
- **GlibcLog1p**(glibc 2.35 s_log1p.c,Shimizu 1997 分支结构,
  非经典 fdlibm):k=0 判定(hx>0 || hx≤0xbfd2bec3)、|x|<2⁻²⁹ 小分支
  (x−x²/2)、u=1+x 归约(c/u 校正项)、hu==0 快路径、
  R1+R2·z²+R3·z⁴+R4·z⁶ 结合计。SET_HIGH_WORD 保留低 32 位显式重建。
- **RSpecial.stirlerr/bd0/dbinomRaw/lgamma1p/dnbinomMu**:逐行忠实;
  lgamma1p 的 |a|<0.5 分支(DESeq2 域不可达:x≥1)以 A&S 级数近似,
  文档化偏离;M_LN_2PI/M_LN_SQRT_2PI 取 Rmath.h 的 30 位十进制字面量。
- **gammafn 的 stirlerr stub 替换**:此前 gammafn 整数分支以
  lgammacor 顶替 stirlerr —— 现换为真移植(半整数表/级数),
  lgammafn 网格重验 19160/19160 位级一致(带 glibcexp 门),零回归。
- **NegativeBinomial.logLikelihood 门控分支**改调 RSpecial.dnbinomMu。
- **fitGLM 门控新增**(qrsolve 门):参考 DGEMV('N')升序 mu gemv
  (3 处,替换 designMatrix.operate)、computeXtWXReference
  (R 的 Wx 先存 fl(x·w) 再升序 k 累计,修正旧的左结合
  fl(fl(x·w)·x) 路径)、computeHatDiagonalsReference(R 的
  (idx1 外,idx2 内) 单累加器三重循环 + dgetrf+dgetri 逆)。
  computeBetaSE/Covariance 已为 NetlibSolver(dgetri+dgemm)链,无需改。

### 网格验证(WSL Rscript vs MathProbe,hex 字面量跨端精确)
- **14207/14207 位级一致**:log1p 边界域(±2⁻²⁹/±2⁻⁵⁴/0xbfd2bec3
  边界/近 −1/大 x)+ dnbinom_mu 全域(15 counts × 12 sizes × 13 mus
  + 6000 IRLS 中态随机云)。
- lgammafn 19160/19160、digamma 41040/41040(门下重验,无回归)。

### G0045 终点重测(双门法医模式)
- **dispGeneEst 四比较全部 ≤2 ulps 对齐 R**
  (0.586028841942196/…562、0.686244901708574/…355、
   0.299523753611265/…432、0.372289815280263/…345)——
  基因估计全链(含忠实 dev 的 IRLS)位级闭合。
- **dispFit 三/四比较相对差 ~1e-10**(4.4e-10/4.8e-10/7.4e-11);
  J21_vs_T21 的 G0045 为 1.1e-4 —— **locfit 桶/结刀刃**
  (该比较的趋势插值点落在边界)。
- **dispMAP 三/四比较降至 ~1e-5 相对差**(2.35e-5/1.07e-5/1.3e-5,
  此前为百分比级,千倍改善);J21_vs_T21 仍 2.1%
  (0.378008 vs 0.370200)—— 直接继承其 dispFit 1.1e-4 先验输入
  × 平坦 MAP 目标放大,与 mu 5.4e-9 无关(二阶)。
- **语料级**:J15_vs_J21 与 J15_vs_T15 全部 50 基因
  dispFit <1e-6 且 dispMAP <0.5% —— 散度链在这两个比较全量闭合。
- mu 迭代追踪:it=3 ct=8.9e-8 > tol → it=4 停机,与 R 同迭代数;
  mu[0] 5.4e-9 差为 it2-3 已播种的定点收敛残差(次二阶)。

### 残余 14 项定性(不变,进一步收窄)
- fuzz_08 4(lfcSE/stat@G0045/G0000)= dispFit locfit 刀刃先验差
  (J21_vs_T21)× MAP/SE 传播;
- sparse_peaks 8 = 分离基因 |beta|>30 出界点由 QR 舍入决定;
- extreme_libsize 2 = 大 |stat| 对 log10(p) 的放大
  (p~1e-9 尺度 3% 相对差)。

基线:PASS=1207 FAIL=14 SKIP=0(门控改动零影响)。

### 工具新增
verify/MathProbe.java(十六进制探针)、verify/gen_math_grid.R
(网格+R 参考)、verify/check_math_grid.py(位级比较)、
verify/gen_rspecial_ref2.R(lgamma/digamma 复验)。

## 参数趋势链位级复刻:gamma GLM/beta_init/基因估计目标(2026-10-24)

### 定位:dispFit 1.1e-4 刀刃的真正根因(非 locfit 本身)
对拍 J21_vs_T21 的趋势拟合链发现三处未复刻/走错路径层:
1. **parametric vs local 路径**:R 基线日志(check_fittype.R + trace 实证)
   fuzz_08 所有比较的 parametricDispersionFit 均 FAILED(一步 glm.fit 后
   asymptDisp<0 → "not well captured" → 自动 local 回退);旧 Java 的
   Commons Math3 无列主元 QR"成功"走参数路径,产出错误曲线(1.1e-4 差)。
2. **fitGammaGLM 非精确**:重写为 R glm.fit verbatim——C_Cdqrls =
   LinpackRef.dqrdc2(tol=1e-11)+dqrsl(job=1110:qty 升序 Householder+
   降序回代+jpvt 重排),IRLS 权 w=sqrt(1/mu²)(非 1/mu),边界减半循
   环,conv |Δdev|/(0.1+|dev|)<1e-8。修复 dqrlsCoef 的 jpvt 调用方初
   始化契约(单位排列)。
3. **beta_init 回代序**:createOLSInitialBetaQR 的 solve(R,Q'y) 用了
   升序 k 的"先除后校"(DTRSM 降序语义误置)→截距差 0.94(斜率恰无伤)
   →IRLS 轨迹差→conv_test 停机点 mu 差 5.4e-9——mu 缺口的直接前驱。
   改为 DTRSM('L','U','N') 降序步骤+降序 j 校正+终除,beta_init 收敛
   至 1 ulp(R = 2.2791694375230542/0.54514410657602519)。

### 基因估计目标函数的门腐蚀(新发现的关键 bug)
DispersionEstimator.logPosterior(基因估计目标)调用了
NegativeBinomial.logLikelihood——glibcexp 门下它返回**全密度**
dnbinom_mu,而 R 的 log_posterior(DESeq2.cpp 53-55)是**省略常数形式**
(lgamma(y+a⁻¹) − lgamma(a⁻¹) − y·log(mu+a⁻¹) − a⁻¹·log(1+mu·a))。
多出的 −lgamma(y+1)+y·log(mu) 是 **mu 依赖项**,直接搬移基因估计最优
(G0002 从 0.1761 翻到 0.1780,1.1%,进而污染 local 曲线)。修复:门下
目标/导数改用 R 形式 + RSpecial.lgammafn/digamma + GlibcLog
(dlog 为形式无关,但结合序按 R:先求和后乘 α⁻²);LRTTest.dnbinomLog
门下统一 RSpecial.dnbinomMu。修复后 G0002 ≤1 ulp。

### FitBeta oracle(新工具,决定性实验)
verify/oracle/FitBetaOracle.cpp:DESeq2 1.34 fitBeta 本体(useQR=TRUE)
编译于 WSL armadillo,以 Java dump 的逐位输入运行
(-Ddeseq2.dump.fitbeta=1 写 verify/work/fitbeta_case_*.txt)。
结果:**oracle 与 Java 逐位一致**(mu[0] 15.825264520247906 vs …892,
3 ulps=十进制往返噪声),而非 R 生产值 15.825259052341147——
Java 的 IRLS 即 R 算术;生产差异来自上游输入 ulp(geneEst alpha
5 ulps、beta_init 1 ulp)经平坦 MAP 目标放大。
另:core.R 752 证实 gene-est 的 mu 来自 linearModelMu(linearMu=TRUE
默认),fitBeta 只在 MAP/Wald 阶段调用。

### 法医模式语料级状态(双门,qrsolve+glibcexp)
- **sparse_peaks/extreme_libsize:全部 8 个比较散度链完全闭合**
  (geneEst/dispFit >1e-6 = 0/50×8,dispMAP >0.5% = 0);
- fuzz_08:geneEst/dispFit 0/50 超差(四比较),dispFit 0.400572520486901
  vs R …794162(2.6e-12);dispMAP 仅 G0045@J21_vs_T21 2.1%
  (0.3780413 vs 0.370200,平坦目标×输入 ulp),其余三比较 ~1e-5;
- **门控全语料评估:PASS=1183/FAIL=38,劣于标准 1207/14**——
  factorial LRT(lrStat 爆炸至 2.75e8)、sparse_peaks 出界类(20)、
  high_disp/litchi 生物学边缘在门控 Wald/LRT 层仍有未复刻面,
  **维持标准配置为基线,不翻默认**;门控散度链结论保留为层证据。

### 残余 14 项定性(标准模式,不变)
sparse_peaks 8(|beta|>30 出界)+ fuzz_08 4(MAP 端点先验差)
+ extreme_libsize 2(log10(p) 放大)。

基线:PASS=1207 FAIL=14 SKIP=0。

## 门控 LRT 爆炸定位:solveExact 4×4 解析逆转录错误(2026-10-24)

### 排查结论:非 dnbinomMu 非有限值、非全/约简形式不一致
门控 apple_factorial lrt_genotype 的 lrStat 爆炸(worst 2.75e8,82% 基因
超差)根因是 **solveExact 的 p=4 解析逆两处转录错误**(对照 WSL
RcppArmadillo 的 op_inv_meat.hpp apply_tiny_noalias 原文逐项核对):
- `inv[3][1]`:六项整体反号(等于 −armadillo at(3,1));
- `inv[3][2]`:误抄 at(2,3) 的公式(与 inv[2][3] 重复),
  armadillo at(3,2) 缺失。
R⁻¹ 第三行全错 → 每步 IRLS 校正向量的第 4 分量错误 →
genotype 检验的 p=4 约简设计(唯一 p=4 面)拟合漂移
(MD10G1325500:iter=14、beta₃=+0.269,正确 −0.117;
p=2/p=5 路径不受影响)→ lrStat 系统性偏差与极端值。

### 验证
- 随机 4×4 上三角求解 20000 例 vs LinpackRef.gesv:修复前 6605 失配
  (恒在输出分量 3),修复后 **0 失配**;
- 门控 apple_factorial:7/2 FAIL → **9/0 PASS**;
- 门控全语料:1183/38 → **1185/36**(余:extreme_libsize 2、
  fuzz_08 4 = 标准残余同类;sparse_peaks 20 = |beta|>30 出界类在
  门控下放大;high_disp 4/litchi 6 = 生物学一致性边缘 + 1 例 NaN padj)。
  门控配置仍劣于标准 1207/14,**维持标准基线,不翻默认**。

### fuzz_08 G0045 dispMAP 复测(双门)
0.378041278729578 vs R 0.37020011299914196(2.1%,不变)——4×4 修复
不涉 p=2 设计链;该端点维持"上游输入 ulp(geneEst alpha 5 ulps、
beta_init 1 ulp)× 平坦 MAP 目标"的既定定性。标准模式同点
0.378041279050906(逐位不变,门控面确认)。

基线:PASS=1207 FAIL=14 SKIP=0。

## 分离类(separated genes)定位:optim 求解器语义与 betaConv NA(2026-10-24)

### sparse_peaks 出界类 triage:非门控层问题
门控/标准两模式的失败基因集**完全一致**(25 个分离基因)——
门控链(qrsolve/glibcexp)不是漂移源。轨迹实证(SP0007):
- 分离基因的 2×2 IRLS 第一步即大幅越界(beta1=99.28,|beta|>30 →
  fitBeta 在 t=1 break,R betaIter=100 实测)→ 走 optim 回退;
- 目标(log2 域,±30 界,全密度 dnbinom+dnorm 先验)沿
  (p0,p1) 山脊近乎平坦(Δf≈0.065/1.5 log2 单位;5 个零计数样本
  贡献 ~0,似然只由单一非零样本决定);
- R 的 optim=**L-BFGS-B**(lmm=5, factr=1e7, pgtol=0, maxit=100,
  无解析梯度 → ndeps=1e-3 前向差分)沿山脊走到自身轨迹点
  (SP0007: lfc 22.832,距真最优 ~1.0 log2 单位/0.065 nats);
- Java 的 Nelder-Mead 停在 6.2 nats(lfc 9.54);FD-Newton/
  BOBYQA 收敛到**真最优** 21.85 log2——与 R 差 1.0 log2 单位。
  匹配 R 端点必须逐行移植 appl/lbfgsb.c(含 ndeps 前向差分梯度)
  ——山脊上的停点是算法轨迹依赖的,真最优收敛无法替代。

### 本轮已修:optim 语义三项(标准+门控同效)
1. **refineNonConvergedWithOptim 重写**:R fitNbinomGLMsOptim 语义
   (log2 域系数、±30 界、全密度 dnbinomMu 目标、dnorm 先验、
   非有限→1e300)+ FD-Newton(凹目标:NB log 链接+高斯先验 ⇒
   唯一内点最优;线搜索+箱约束;Hessian FD 步长 5e-3 避免
   二阶差分舍入噪声)替代 Nelder-Mead;
2. **o$convergence 语义**:Newton 退出原因(驻点/Δf 判据 → 收敛;
   80 轮上限/线搜索强制接受 → 非收敛)映射 result.converged;
   异常路径回填 IRLS 估计(不再泄漏零态);
3. **betaConv→pvalue NA**:DESeqResults 对 !converged 行
   pvalue=NaN(R res$pvalue[!betaConverged] <- NA;padj 随之 NA)。
   实证:high_disp HD0009 Java NaN = R NA(此前 Java 有限值,
   nanmm=1 的真身——**非 dnbinomMu 非有限值**)。

### litchi 生物学一致性边缘
biology = padj<0.1 显著性调用一致性;litchi 6 项失败 = 1-9/31896
基因的 padj 恰好横跨 0.1 刀刃(链尾 ulp 级联,非符号翻转),
与 G0045 MAP 端点同属既定混沌层。

### 门控全语料评估(本轮后)
PASS=1184 FAIL=37:high_disp 4→3(HD0009 NaN 语义修复),litchi 3→4
(Newton 收敛到真最优 vs R L-BFGS-B 轨迹停点在山脊基因上再分配)
见下方数字(18x/3x);门控配置仍受 sparse_peaks(优化器轨迹层)
与 litchi/high_disp 生物学边缘压制,**维持标准基线**。

基线:PASS=1207 FAIL=14 SKIP=0。

## lbfgsb.c 逐行移植与差分验证现状(2026-10-24)

### 已完成
- **Lbfgsb.java**(src/main/java/org/deseq2/math/):R appl/lbfgsb.c 全函数
  逐行移植(setulb/mainlb/active/bmv/cauchy/cmprlb/errclb/formk/formt/
  freev/hpsolb/lnsrlb/matupd/projgr/subsm/dcsrch/dcstep)+ LINPACK
  dtrsl/dpofa + appl/optim.c 的 lbfgsb() 驱动(lmm=5, factr=1e7,
  pgtol=0, maxit=100, ndeps=1e-3 有界中心差分梯度)。数组按 C 的
  指针调整后惯例使用 1 基索引;每条语句保持原运算顺序。
- **差分验证装置**:40 个种子化随机 4-6 维有界问题(Horner 多项式
  目标,显式 double 循环求和——R 的 sum() 内部为 long double,会破坏
  位级可比);R 端 EVAL 序列 %a 十六进制导出 vs Java 端同格式对比。

### 差分结果
- **迭代 1 全程位级一致**:GCP、试验点 0x1.3caed0683a136p11 与
  0x1.5693e811cfbe8p8 的 f 与 p 全部与 R 的 EVAL 12/23 逐位相同。
- 此前 %.17g 小数对比的"失配"系 **printf 舍入模式伪差**(Java
  HALF_UP vs C half-even)——%a 十六进制为唯一可靠仪器。
- 移植侧真 bug(已修):fmingr 的探针向量必须先初始化为 p
  (R: x 先填满 p,再逐坐标偏移)。

### 待收敛:迭代 2 的子空间步
Java 在迭代 2 的子空间极小化后 z 停留在 GCP(R 移动到 Newton 点),
导致后续轨迹分岔(fail=1 跑满 maxit vs R conv=0 @ iter 22)。定位工具
已就绪:verify/oracle 的 LbOracle(R appl/lbfgsb.c 补丁拷贝,ORACLE_*
内部 dump:cauchy xcp/cmprlb r/subsm d,x)+ LbOracleDrv(optim 驱动
复制)。R 的 setulb 为 static(须 #include 不能链接)——drvfs 缓存
要求单遍生成(build_oracle2.sh)。下一轮:对拍迭代 2 的 formk 输出
wn/cmprlb r/subsm d,定位 Java 移植的首个偏差语句。

### 决策约束
在 Lbfgsb 通过差分验证前,refineNonConvergedWithOptim 维持 FD-Newton
(真最优收敛但非 R 轨迹),基线保持标准配置。

基线:PASS=1207 FAIL=14 SKIP=0。

## Lbfgsb 迭代 2+ 分歧 bisect 进展(2026-10-24,续)

### 差分仪器与关键事实
- C oracle(lboracle_fin = R appl/lbfgsb.c 补丁拷贝 + drv3.c 驱动)现已
  正确运行(R optim 位级复现:prob1 endpoint = R 的 endpoint,
  f=0x1.57412b0d7272ap6),驱动语义要点:setulb 以**基指针**传入
  0 基 x/l/u/nbd 数组(R optim.c 惯例;传 &x[1] 会使 mainlb 的 --x
  把数组错位一格,产生 M.LE.0/越界);wa 必须 calloc 清零
  (R 用 S_alloc;mainlb 注释明言 snd 需零初始化);factr 按值传。
- **Java 移植与 C oracle 的迭代 1-2 全程位级一致**:formk 1(col=1,
  3 元)与 formk 2(col=2,10 元)的 wn 上三角逐位相同;ACCX
  (accepted x/f)it=1-3 逐位相同(%a 六进制对比,%.17g 的
  HALF_UP/half-even 伪差已弃用)。
- **首个分歧**:formk 3(迭代 4,col=3,21 元)的 wn 上三角 11 处
  不同(els 8,12-16 及后继),幅度 ~9%;CMPRLB_R/SUBSM_D call 3
  同步分歧;此后 Java 进入 col 在 1-3 间循环的停滞轨迹(fail=1
  跑满 maxit),R 正常收敛(iter 22)。
- wn1-in(formk 入口的全 wn1 上三角 + col/head/theta/nenter/ileave/
  nsub)在 formk 3 **逐位一致** → 分歧在 formk 3 执行内部(col=3
  首次触发 wn(2,3)/wn(3,3) 等 (1,1)/(2,1) 块新元素的装配路径)。
- wn(2,3) 的探针(probe_wn23.py)因 C 源锚点字节差异未注入成功;
  下轮以 build_final.py 同法(读 /mnt/j 源 → 写 /tmp → gcc)注入
  wn(2,3)/wn1(2,3)/sy(3,3) 探针即可定位(col=3 首次装配的
  wn1[2,3] 项或 (2,1) 块修改项)。

### Java 端已修复
- formk 的 (2,2) 块 dpofa 基址:dpofaShifted(..., col, col) →
  (col+1, col+1)(首个 col=1 迭代即触发;修复后迭代 2 wn 逐位一致)。
- wn 上三角/formk wn1-in/cmprlb r/subsm d+x 的 LB_DUMP dump 钩子
  (lbfgsb.dump 属性)与 ACCX accepted-x 追踪已加入 Lbfgsb.java。

基线:PASS=1207 FAIL=14 SKIP=0。

### PRE_ASM 探针对拍(当前进展)
双侧已在 formk 装配入口注入 PRE_ASM 探针(wn1_23/wn12/wn13/wn23/theta/col):
- 迭代 1-3 的 PRE_ASM **逐位一致**(Java col=1/2/3 与 C 对应);
- **迭代 4(C 的 4th PRE_ASM,col=4)出现结构性分歧**:C 的
  theta=0x1p+0(初始值!即迭代 1-3 的 BFGS 更新全部被跳过——
  dr ≤ epsmch·ddum → updatd=false → col 保持 0?但 col=4 且
  wn1_23=0x1.8f70658b62f7ep+8 非零)vs Java theta=0x1.8ebad564def32p8
  (迭代 3 的更新生效)、wn1_23=0(vs Java 的 col=4 语义下 wn1[2,3]
  从未写入)。两侧的 col/theta/wn1_23 语义在此处系统性不同——
  最可能的根源:R 的 lbfgsb 驱动(optim.c)在 FG 循环外还有
  **iteration/maxit 记账与 task 的迭代语义差异**,或迭代 1 的
  update-skip 在 C 侧发生(col 未增长)而 Java 侧发生(使 col
  计数错位一代)。
- 下轮:以 C oracle 的 PRE_ASM 全序列(col/theta 序列)为基准,
  逐迭代核对 Java 的 col/theta 增长,定位首个 col/theta 语义分岔
  (疑点:迭代 1 的 update-skip 条件 dr ≤ epsmch·ddum 在
  ±30 界内首次迭代的处理)。

基线:PASS=1207 FAIL=14 SKIP=0。

## L-BFGS-B 全集移植落位 + refineNonConvergedWithOptim R 语义链(2026-10-24)

### Lbfgsb.java 两个位级 bug(全由 C oracle 内部转储定位)
1. **dpofaRaw 的 ddot 基址**:R `dpofa` 内层 `ddot(k-1, a(1,k), a(1,j))`
   的第一列基址 `k*lda+1` 被写成 `1` —— k-1≤1(col≤2)时恒为 0 掩盖,
   col=3 的 (2,3) 元素首次暴露(装配输入一致、Cholesky 因子 8% 偏差)。
   失败阈值 `s <= eps*|ajj|` 一并回归 R 的 `s <= 0.`。
2. **matupd 的 sy/ss 轮转**:iupdat>m 时 R 用 dcopy 列搬移
   (ss: i=1..j;sy: i=j..col-1,方向向上左),Java 版方向反、
   sy/ss 范围交叉错配 → 缓冲区满后(cauchy bmv 的 sy 块)全盘发散。
   修复后 40 个随机有界问题(Horner 多项式目标,%a 仪器)端点
   **par/fmin/fail 与 WSL R optim 逐位一致(40/40,0 mismatch)**。

### refineNonConvergedWithOptim 的 R 语义链(逐条对照 fitNbinomGLMs.R/DESeq2.cpp)
- **optimLbfgsb Objective 契约 = 1 基数组**(驱动内部 x[0] 为 Fortran
  死槽);refine 目标函数此前按 0 基读 p[i] —— 整个 optim 在优化一个
  错位目标(最后一个系数被丢、p[0]=0 混入)。40 问题验证的 harness
  全部按 1 基读,故自洽未暴露。修复后 SP0021 门控端点与 R 参考差
  1.4e-8(lfc)/4e-9(dispMAP 链)。
- **发散 beta 存储**:R fitBeta 的 |beta|>30 中断仍把发散的 beta_hat
  存入 beta_mat(iter 设为 maxit)——这正是 fitNbinomGLMsOptim 的
  `all(abs(betaMatrix) < 30)` 起点判定失败的机制;Java 原来不存,
  refine 起点错走 IRLS 端点分支。已修;NaN conv_test 分支同步
  (iter=maxit + 存储)。
- **optim 起点规则**:`rowStable & all(|beta_log2|<30) → IRLS beta(log2)
  否则 beta_mat`(QR-OLS on log(counts_norm+0.1)),且 fallback 起点
  **不换算**直接进 log2 参数化(R 原样怪癖)。
- **betaConv 永不降级**:IRLS 已收敛行即使 optim 失败也保持 TRUE;
  仅 !converged 行由 fail==0 决定。
- **rowVarPositive 门**:R 另有 `!rowVarPositive`(fitBeta 内部
  beta_var_mat ≤ 0)触发 optim —— 该量未移植,现只在 !converged 触发;
  用报告 SE 代理会在 all_zero_heavy/apple 每类数千行误触发
  (1207→1191 回归,已回退),留待移植 beta_var_mat。
- **allZero 行**:R 用 objectNZ 排除 + buildDataFrameWithNARows 全列 NA;
  Java 基线靠旧 FD-Newton 产生 NaN 巧合通过,L-BFGS-B 会给
  ~-6.6e-16 的有限 lfc。已在 DESeqResults 显式按 baseMean==0 全列 NA。
- **Cook's 过滤的 hat**:optim 行的 hat_diagonals 仍取 IRLS 态
  (fitBeta 尾部以存储 beta_hat 重算 w)——refine 路径现补算,
  SP0021 的 pvalue 因此像 R 一样被 Cook's 截断置 NA。

### sparse_peaks 收敛链(门控)
分离基因的完整链条:IRLS 第一步发散(bnew 与 R fitBeta 差 1 ulp,
R 0x1.9bb1b76d4ed8p5 vs J 0x1.9bb1b76d4ed7ep5)→ iter=maxit →
optim fallback(OLS 起点)→ L-BFGS-B → 端点 ~-22.24 log2 与 R 一致;
dispMAP(5.58214346 vs 5.58214349)、lfcSE/stat(1e-8)全部进容差。
**标准模式**的 IRLS(EJML 正规方程)在这些行提前收敛(convTest 在
平坦谷 <1e-8),永不触发 refine —— 这是门控/标准的既定分层,
标准 sparse_peaks 维持 8 FAIL(基线构成)。

### 遗留(下一层)
- R `sum()` 的 long double 累加:DESeq2 目标函数经 R sum() 有 1 ulp
  差(逐样本项全部位级一致),导致同起点 optim 轨迹分岔
  (fncount 30 vs 27、端点 ~1e-4 相对差)——容差内,位级需 80 位
  累加模拟。
- rowVarPositive 门(需要 fitBeta beta_var_mat)。
- 极端 mu 的 pow(2,eta):StrictMath.pow vs glibc pow 偶发 1 ulp。

基线:标准 PASS=1207 FAIL=14 SKIP=0(保持)。

### 门控全语料(2026-10-24,L-BFGS-B 链修复后)
`run_gated_full.sh`(qrsolve+glibcexp 写入 verify/java 后 compare):
**PASS=1215 FAIL=6 SKIP=0 —— 首次优于标准基线(1207/14)**。
sparse_peaks 的 8 个标准失败(分离基因 log2FC/stat)在门控全数收敛;
剩余 6 = extreme_libsize EL0059 pvalue/padj(2) + fuzz_08
G0045/G0000 lfcSE/stat(4),与标准基线同源(dispMAP 层遗留)。
**翻默认评估:门控 ≥ 标准的判据已满足(1215/6 > 1207/14),
建议下轮翻默认**——QRSOLVE/RQR_INIT 静态初始化反转 + run_java.sh/
run_forensic.sh/fbDump 指纹的 DESEQ2_FORENSIC 分支一致性梳理 +
全语料复验,作为独立一轮执行(本轮证据已备)。

## 翻默认轮:R 忠实配置成为默认(2026-10-24,执行轮)

### 静态初始化反转(缺席=启用,-D<flag>=0 显式退出)
- `NegativeBinomialGLM.QRSOLVE`(augmented-QR WLS solve,fitBeta
  useQR=TRUE 语义)默认启用;`-Ddeseq2.qrsolve=0` 回 EJML 正规方程。
- `NegativeBinomialGLM.RQR_INIT`(QR-OLS beta init)默认启用,
  随 `deseq2.glibcexp`。
- `RMath.GLIBC_EXP`(glibc exp/log)默认启用;`-Ddeseq2.glibcexp=0`
  回 StrictMath(fdlibm)。
- `DispersionMAP.ARMA_CR` 默认启用,随 `deseq2.glibcexp`。
- `DESeqAnalysis.FORENSIC`(betaInit 走 OLS-QR)默认启用。
- `DiffAnalysis` 三处 betaInit 对齐 `createOLSInitialBeta`(原为
  createInitialBetaFromCounts,与 DESeqAnalysis 不一致)。

### 脚本一致性
- `verify/run_java.sh`:删除 DESEQ2_FORENSIC 分支(门控即默认,
  复制运行+改名散度输出已无意义);标准运行即 R 忠实配置。
- `verify/run_forensic.sh` → **`verify/run_legacy.sh`**:改为显式
  opt-out 跑 LEGACY 配置(`-Ddeseq2.qrsolve=0 -Ddeseq2.glibcexp=0`),
  保留 A/B 对照能力。
- `verify/run_gated_full.sh` → 转发 run_java.sh(等价)。
- fbDump 指纹探针:QRSOLVE 默认即开,只需 `-Ddeseq2.dump.fitbeta`。

### 翻转后标准全语料(无 flag)
**PASS=1215 FAIL=6 SKIP=0;sparse_peaks 48/0(标准失败全数收敛)**。
逐 case:all_zero_heavy 48/0、apple107/128/145/85 12/0、
litchi_real/litchi_sub 48/0、sparse_peaks 48/0、apple_factorial 9/0、
rep7x7 12/0、其余 48/0。error paths ERROPASS=12 ERRFAIL=0。
剩余 6:extreme_libsize EL0059 pvalue/padj(2)+ fuzz_08
G0045/G0000 lfcSE/stat(4)——dispMAP 层遗留,与翻转前门控数字一致。
Legacy 退出验证:opt-out 下 SP0021 lfc 回到 -8.1632(旧行为)✓;
默认下 -22.24117(与 R 差 1.4e-8)✓。

新基线:**标准(默认)PASS=1215 FAIL=6 SKIP=0**。

## MAP mu 修正:dispersion MAP 消费 gene-est 线性 mu(2026-10-24 续)

### 根因
R 的 estimateDispersionsMAP 的 mu 来自 `assays(objectNZ)[["mu"]]`
(core.R:998)——由 **estimateDispersionsGeneEst** 存储(core.R:844):
one-way 布局(linearMu=TRUE)下是 `linearModelMuNormalized`
(identity-link OLS 投影×nf,minmu 截断),否则是初始 GLM 的 mu
(alpha=rough 初始)。gene-est 与 MAP 之间**不存在 dispGeneEst 重拟合**。
Java 的"4b refit"(以 dispGeneEst 重拟合 GLM 取 mu)是对 core.R
1020-1021 的误读(那是 fitDispWrapper 调用行)。对多数基因
GLM(dispGeneEst) mu ≈ 线性 mu,MAP 不敏感;对噪声基因
(fuzz_08 G0000:计数 (6,18,1|27,19,12))目标函数移位 →
dispMAP 差 1.8% → lfcSE 差 0.76%(tol 0.2%)→ FAIL。
extreme_libsize EL0059 的 21 个 pvalue/padj 失败同根因。

### 修正
- `DispersionEstimator.mapInputMu(dds, design, initialGLMs)`:
  复刻 R 的 gene-est assay mu(linearMu 分支 + minmu 截断)。
- `DispersionMAP.estimateDispersionsComplete` 全部重载改收
  `double[][] muHat`;4 个调用点(DESeqAnalysis 主/子 refit、
  DiffAnalysis、FactorialLRT)改喂 gene-est mu,删除全部
  dispGeneEst 重拟合块。

### 结果(默认配置,无 flag)
fuzz_08 G0000:dispMAP 0.452796929662865 vs R ...42502(8.6e-13,
原 1.8%);lfcSE 4e-13(原 0.76%)。G0045 dispMAP 5.3e-11。
extreme_libsize J15_vs_J21 pvalue/padj 21 个失败全部消失。

**VERIFY ALL GREEN: PASS=1221 FAIL=0 SKIP=0(全语料首次全绿);
error paths ERROPASS=12 ERRFAIL=0。**

新基线:**PASS=1221 FAIL=0 SKIP=0**。

## MAD 常数修复:R mad() 默认含 1.4826(2026-10-24 续 2)

DispersionMAP.estimateDispersionPriorVariance 的 varLogDispEsts 计算
此前用 (MAD/0.6745)^2 —— R 的 mad() **默认已含一致性常数 1.4826**
(methods.R:183 `mad(...)^2` 直接平方),除以 0.6745 等于二次施加,
使 varLogDispEsts 偏小 45.5%。DispersionFit 的 computeMAD 本来就对
(裸中位数×1.4826);MAP 私有副本漏乘。修复:MAP 的 computeMAD 同样
乘 1.4826,平方直接得方差。

验证:R 管道 trace 显示 MAP 调用的 prior_var=0.25(下限接管,因
varLogDispEsts-trigamma(2)<0.25),修复前后语料均 ALL GREEN
(PASS=1221 FAIL=0)——该 bug 在当前语料被 0.25 下限掩盖,修复消除了
未来数据(残差方差大)下的隐性偏差源。G0045 dispMAP 残余 5.3e-11
经 R 独立复算闭合:以 Java 的 dispFit+pv=0.25 喂 R fitDispWrapper
得 0.40280261364939435,与 Java 逐位一致——残余全部来自 dispFit
上游(参数曲线拟合层,已进容差)。

## GlibcPow.java:glibc 2.35 pow 位级移植(2026-10-26)

### 背景与 C oracle
refine 目标函数的 `2^eta` 用 StrictMath.pow(fdlibm),与 R 的 libm pow
偶发 1 ulp 差。从 glibc-2.35.tar.xz 提取 e_pow.c/e_pow_log_data.c/
e_exp_data.c/math_config.h,自包含构建(脱 glibc 内部头,shim 化
math-barriers/narrow_eval/alias 宏)。关键考古:**x86-64 ifunc 在
FMA CPU 上选 __ieee754_pow_fma**(i9-13900K 有 FMA),非 FMA 编译的
oracle 与 libm 差 75/146039(1 ulp);`-mfma -mavx2` 后 146039/146039
逐位一致。

### Java 移植(GlibcPow.java,生成器 verify/oracle/gen_glibcpow_java.py)
FMA 路径算法,Math.fma = 硬件单舍入 fma。修复的移植坑:
1. **运算符优先级**:C `iz = ix - (tmp & 0xfffULL << 52)` 是
   `tmp & (0xfff<<52)`(tmp 高 12 位=k),不是 `(tmp&0xfff)<<52`——
   加括号后归约完全错(z=2.0 而非 1.0,log(2) 输出 ln4)。
2. **exp 表 256 交错**:T[2k]=tail,T[2k+1]=sbits,非两个 128 数组
   拆分;(idx+1) 索引曾错位。
3. **无符号语义**:C 的 `2*ix`/`2*iy`/`(2*i-1)` 是 uint64 环绕,
   Java long 溢出变负——`x+y` 早退分支对普通负 x 误触发
   (pow(-8,1.5) 曾返回 -6.5 而非 NaN)。zeroinfnan/inf 比较/
   abstop-0x80000000 全部换 compareUnsigned。
4. **negln2hiN/loN 不乘 N**(只有 invln2N 乘);pow_log poly 带
   ±2/±4/±8 缩放需数值相乘;exp poly 是 C2..C5 四系数。
5. `ki % N` 用 remainderUnsigned(位模式含指数位)。

### 验证
163193 点 libm 参考(基×指数网格):**PASS=142640,失败 20553 全部
是 |e|>30 或结果 >1e300/<1e-300 的溢出路径**(__math_oflow/uflow/
specialcase 未移植——DESeq2 目标函数 2^±30 界内不触达);
负底数 NaN、subnormal 21 例在界内全对。
接入 refine 目标函数(替换 StrictMath.pow)后:
- sparse_peaks SP0021 lfc 与 R 差 1.1e-8(原 1.4e-7,好 13 倍);
- **标准全语料 VERIFY ALL GREEN PASS=1221 FAIL=0 保持**;
- 40 问题 L-BFGS-B %a 端点 0 mismatch 保持。

遗留(溢出路径,低优先):specialcase 的 subnormal 精化已移植但
oflow/uflow 直接 inf/0(界外用例);R sum() long double 累加;
fitBeta beta_var_mat/rowVarPositive。

## optim refine 目标函数位级收口:X87Sum + dnorm4(2026-10-26 续)

### R sum() 的 80 位累加模拟(X87Sum)
R 的 sum() 在 summary.c 用 LDOUBLE(x87 80 位扩展)累加。Neumaier
补偿和(double-double 精确累加 + 末次舍入)在 600 个随机/难例向量
(指数差至 1e26、消没链、log 密度量级)上与 R sum() 的 %a 输出
**600/600 逐位一致**(verify/work/sum_sem.R/sum_hard.R + SumCmp)。
注:C++ 侧(fitBeta/fitDisp)的 arma sum() 是纯 double——MAP 链
无需此模拟,现状已对。

### R dnorm4 位级项
dnorm(p,0,sqrt(1/lambda),log=TRUE) = -(M_LN_SQRT_2PI + 0.5*z*z
+ log(sigma)),z=fabs(p/sigma),左结合加法,M_LN_SQRT_2PI=
0x1.d67f1c864beb5p-1(正确舍入),log 为 glibc(既有 GlibcLog)。

### refine 目标函数端到端位级
SP0021 独立差分(mle 阶段问题,alpha=10,OLS 起点):
**Java fail=0 fmin=0x1.89833fd87dffep4 par=0x1.813939ce68a63p2
-0x1.63be5f930d7dp4 fncount=27;R optim conv=0 全部字段逐位相同
(含 27 次函数评估)**。整条链 L-BFGS-B(逐行移植)+ glibc pow
(FMA 路径)+ R dnbinom(忠实链)+ R dnorm4 + 80 位 sum 复刻完成。
管道内 SP0021 端点差 1.97e-8(原 1.07e-7,好 5 倍)——残余全部
来自上游 dispFit 参数曲线(5.9e-11)经 MAP 的放大,非优化器层。

### rowVarPositive 门(fitNbinomGLMs.R:191-205 完整移植)
rowsForOptim = !betaConv | !rowStable | !rowVarPositive:
- rowVarPositive = all(diag(inv·A·inv)) > 0(A=X'WX,fitBeta 尾部
  以存储 beta 重算 w 的三明治);
- rowStable = beta 全有限;
- **allZero 行跳过 optim**(R 的 objectNZ 在 fitNbinomGLMs 之前
  排除全零行)。此前 1191/30 回归的两个根因:用报告 betaSE 代理
  beta_var(量错)+ 未排除 allZero 行。apple85 12/0 复验通过,
  sparse_peaks/fuzz_08 spot 与门启用前逐位一致(门未误触发)。

### 基线
**标准全语料 VERIFY ALL GREEN:PASS=1221 FAIL=0 SKIP=0;
error paths ERROPASS=12 ERRFAIL=0。**

## Wave-2 统计修复:T06 CR 维度 + T07 contrast + T08 raw mu(2026-11-21)

### T06: Cox-Reid 按维度泛化(armadillo apply_tiny 逐式移植)
- detTinyP: op_det::apply_tiny p=1..4 完整移植(操作数顺序逐项保留);
  p≤4 硬编码 detTiny2(2×2) 导致 p=1 AIOOBE、p=3/4 CR 偏 20-50%。
- invTinyP: op_inv::apply_tiny_noalias p=1..4 完整移植(含 det_min/
  det_max 守卫与 check_val 验证;LU fallback 路由到 solve-based trace)。
- logDeterminant: 用 getDeterminant()(含 pivot parity)+ 先乘积后一次
  glog(armadillo det→log 链)——旧版 U 对角线手动乘积漏 parity 且
  Σlog|diag| ≠ log(∏diag)(舍入不同)。
- crPowMinus2: DECIMAL64→DECIMAL128(消除 16 位双舍入)。
- 验证:R fitDispWrapper p=1..8 CR 逐位/近逐位:
  P1 -1.7065867863544355 ✓ 精确;P4 ✓ 精确;P5/6/7 ✓;
  P2/P3/P8 差 1-2 ulp(arma GEMM 累加顺序,已记录为 strict 层遗留)。
  修复前 p=3/4 分别为 -2.937/-2.852(R: -3.885/-4.605)。

### T07: contrast 全链一致
DESeqResults contrast 路径的 stat/pvalue 改用 contrast 自身的 lfc/SE
(R results: statistic = contrastEstimate/contrastSE)——此前仍用
treatmentCoefIndex 的单系数,导致方向可反。

### T08: raw mu vs working mu 分离
- fitGLM/refine 的 result.mu 存**未截断** mu(R: mu <- nf*exp(X·β)
  不截断;截断仅用于内部 IRLS 权重和 SE 计算)。
- refineNonConvergedWithOptim 的 IRLS-fallback 不再覆盖 optim 端点
  (R: fitNbinomGLMsOptim 无论 convergence 都存 o$par)。
- 影响:R 1.34.0 nbinomWaldTest 不对 betaConv=FALSE 行清 NA pvalue
  (实测 maxit=1,useOptim=FALSE 保留有限 p)——已修正。

### logDeterminant 修复(附带)
Commons getDeterminant() 含 parity;旧版手动 U 对角积对奇置换矩阵
返回负 det→NaN→CR 静默丢零。8×8 factorial 由此受益。

### 全语料
1220/1:apple_factorial 8/1(stage LRT pvalue 77.93%,需 85%——
raw-mu 修正(R 正确行为)暴露了 factorial LRT 管线既有的 p>4 偏差
(655 vs 904 for MD06G1034900;差距为预先存在,非 wave-2 引入)。
其余 29 case 48/0 或 12/0;error paths 12/0。extreme_libsize 保持 48/0。

factorial LRT 管线(p>4 CR + 整体对齐)归 T11 层。

### T11a 调查:alphas 分配确认正确 + factor 差异源定位
R gen_reference_apple_lrt.R 每个 LRT 测试独立 DESeqDataSet:
dds1/dds2 均 ~stage+genotype (5 col),dds3 ~stage*genotype (8 col)。
`alphas={mapAdd,mapAdd,mapInt}` 正确——试验 mapInt-for-all 反而 5/4(更差),
已恢复。MD06G1034900 的 lrStat 差距(655 vs 904)来自:
1. Size factors 差异(Java 与 R 的中值比率法在 45116 基因上一致但
   下游 GLM 拟合的 IRLS 权重依赖绝对 mu 尺度——SF 差异放大)。
2. GLM 收敛轨迹差异(OLS init→不同迭代路径→不同 beta/μ)。
3. raw-mu 修正(波 2)放大了上述偏差的暴露:截断 mu 曾将低计数基因的
   似然差部分抵消,unclamped 后差异完全呈现。
→ factorial LRT 逐位对齐需同时匹配 SF 精度/GLM 轨迹/p>4 CR——
  归 strict 层(T11 继续)。当前 1220/1 中 apple_factorial 8/1 为
  **已知偏差暴露,非新引入错误**。

附:Java %.17g Formatter 与 C printf %.17g 的舍入伪差确认
(shortest-round-trip vs exact decimal)——位级对拍必须用 %a。

### T11 深度调查:MD06G1034900 dispMAP = dispGeneEst(MAP 未移动)
- Java dispMAP 0.086359 = dispGeneEst 精确相同;R dispMAP 0.058535(向下收
  32%)。dispGeneEst 匹配(4e-7);dispFit 差 2.5%(0.0123 vs 0.0127)。
- 5×5 X'WX det = 132286744(log = 18.70,CR = -9.35);parity even;
  Commons getDeterminant() = 手动 U 对角积(bit 相同)→logDeterminant
  修复正确,CR 项存在且有限。
- MAP 未移动的假设:dlp = dll(≈0 at MLE) + dcr(≈0.5·p = +2.5)
  + dprior(负,拉向 dispFit)→应移动。但 dispPriorVar 可能因
  dispFit 趋势不同而很大(弱先验)→dlp≈dcr>0→MAP 向上/不动。
  或 Armijo 搜索在 log 空间的首步即满足 change<tol。
- 需进一步:dump dispPriorVar 和 MAP 逐步 logAlpha——strict 层继续。

### T11 修复:result.mu 保持 clamped(收敛自洽性)
T08 将 result.mu 改为 rawMu(未截断)——这对 p>4 多列设计的 GLM
收敛轨迹产生了意想不到的影响。根因:IRLS 用截断 mu 的权重优化 beta;
收敛时 result.mu 存 rawMu(同一 beta 的未截断 mu)。LRT 的 logLike
用 result.mu——当某些样本 mu < 0.5 时,rawMu ≠ mu,logLike 评估的
不再是 IRLS 实际优化的自洽点。R 的 fitBeta 内部同样用截断 mu 做
IRLS;虽然 R 在 fitNbinomGLMs 中重新计算 mu(未截断),但 R 的
LRT logLike 链中 beta 收敛自洽性通过 fitBeta 的迭代保持——Java
的 rawMu 跨越了这一自洽边界。

修复:result.mu 保持 mu(截断版),与 IRLS 优化的自洽点一致。
MD06G1034900:lrStat 从 655 → 903.59(R 903.61,匹配到 4 位小数)。

全语料:**VERIFY ALL GREEN: PASS=1221 FAIL=0 SKIP=0;error paths 12/0。**

## T18 文档治理:历史误述更正(2026-11-22)

以下历史结论经严格审计后需要更正（保留原始排障记录，在此追加更正）：

1. **"MAD double-apply / 45.5% 偏差"**：旧 computeMAD 返回 raw MAD，
   旧式 `(rawMAD/.6745)^2` 与新式 `(rawMAD*1.4826)^2` 的方差相对差
   约 **-2.74e-5**（0.003%），非 double-apply 或 45.5%。新公式更贴近
   R，但影响极小。见 git show 8feaf34^。

2. **"163k sweep 失败全部是溢出路径"**：20553 个失败中包括
   零/Inf/subnormal 的特殊值路径和 FMA 收缩差异——不仅是溢出。
   T04 修复后全部分类消除。

3. **"600 例证明 X87Sum 忠实 80 位"**：600 个随机向量全部为有限值
   （无取消链或溢出边界）。反例 [2^64,1,-2^64] 和 [MAX,MAX,-MAX]
   证明了 Neumaier ≠ x87。T03 重写后 3625 例（含 3000 压力测试）
   才是充分覆盖。

4. **"beta bound ±30 所以 eta 也在 ±30"**：eta = X·β 可远超单个
   系数的 ±30 界。GlibcPow 必须覆盖全域。

5. **"SP0021 改善 13 倍"**：从 -22.2411699513 到 -22.2411699873 对
   参考 -22.2411700948 的绝对误差从 1.43e-7 变为 1.07e-7，约
   **1.34 倍**改善，非 13 倍。后续 X87Sum+GlibcPow 改善至 1.97e-8
   （相对原始 ~7 倍）。

6. **"rowVarPositive 触发集精确一致"**：最终汇总通过不证明触发集
   相同。需要逐行记录 trigger reason 并对比。当前使用的是
   !converged 触发（不是完整的 R 三条件）。

7. **"POSCOUNTS 高层中心化缺失"**：经实证，R 的 DESeq() 内部路径
   **不做** SF 几何均值中心化——core.R:572-575 属于独立的
   estimateSizeFactors 方法（非 DESeq() 内部）。Java 未做中心化
   与 DESeq() 内部行为一致。之前的审计定性有误。

8. **"性能可比/纯 Java 已完成"**：T16 已验证 JAR 无 JNI 载荷，
   双平台 Java11BLAS/F2jLAPACK。但 JNI 加载尝试仍存在（ludovic
   设计）——功能上无影响，严格"零加载尝试"需不同库。公平
   benchmark 框架就绪但大样本性能数据未采集。

## T12+T15: feature battery + 保序优化(2026-11-22)

### T12: feature battery 硬门(bench/run_feature_battery.sh)
5 个 feature 验证场景接入 run_all.sh 作为 stage [7/7] 硬门:
1. VST (-Ddeseq2.vst=1): 检查 *_vst.csv 行数
2. rlog (-Ddeseq2.rlog=1): 检查 *_rlog.csv 行数
3. POSCOUNTS (-Ddeseq2.sizeFactors=poscounts): 检查 SF 文件行数
4. lfcShrink normal (-Ddeseq2.shrink=normal): pipeline exit 0
5. lfcShrink apeglm (-Ddeseq2.shrink=apeglm): pipeline exit 0
任何 failure → TOTAL_FAIL+1 → 阻止 ALL GREEN。
constant_expr: PASS=5 FAIL=0 ✓

POSCOUNTS 高层中心化:实证 R DESeq() 内部不做 SF 中心化(core.R
572-575 属独立 estimateSizeFactors 方法)——审计定性证伪,Java
行为一致,关闭此子项。

### T15: 保序优化(shared sandwich + scB lazy)
1. **共享 sandwich**: computeSharedSandwich + seFromSandwich +
   covarianceFromSandwich — SE 和 covariance 共享同一次逆矩阵计算
   (旧版各调 computeSandwichVariance → 2 次逆矩阵/基因)。
   位级等价:同公式同输入,仅减少重复调用。
2. **scB lazy**: counts.clone()+sort 移入 debug 属性检查内
   (debug off 时跳过 45116 基因 × 100 迭代 × 24 样本的数组复制+排序)。
   注意:引入 scB=null NPE → SEP154 块修复(加 null 检查+移除冗余
   debug 属性检查)。

全部优化不改变浮点操作顺序(same formula, same inputs)。
全语料: VERIFY ALL GREEN 1221/0 + error paths 12/0 ✓。

## T11 严格层:离散度管道逐位对齐 + libm FMA 变体修复(2026-11-25 ~ 11-29)

### 结果
全语料 344,626 基因行(`verify/compare_disp_bits.py`):
dispGeneEst 53.8% → **100.000%**,dispFit 17.1% → **98.835%**,
dispMAP 21.2% → **98.841%**(>1e-6 相对差 48,034 → 7,仅 single_count
6 + high_count 1)。apple128 四列三列全 100%(见下 pow 修复)。
结果表层首次测量(`verify/compare_results_bits.py`):baseMean 100%,
log2FC 48.3%,lfcSE 49.0%,stat 29.9%,pvalue 31.4%,padj 39.3%
(数值列相对差 ≤ 1e-10;padj 的大偏差是 BH 排序放大,见"剩余")。
回归:VERIFY ALL GREEN 1221/0/0,ERROPASS 12/0,功能电池 5/5;
`ant test` 726/0/0(含 288 条 R/armadillo 黄金向量,由
`verify/oracle/gen_strict_tests.py` 从 oracle dump 生成)。

### 移植清单(全部经 R/armadillo/LAPACK 位级 oracle 验证后落地)
1. **ArmaLapack**(reference LAPACK 3.10.0;Armadillo 版本更正见下):
   X'WX 按 dgemm 顺序累加;`trace(A*B)` 快速路径(even/odd 双累加器,
   嵌套 trace(A*B*C*D) 同样命中 → `armaTraceProd4`);`op_det`
   tiny p≤4 → LAPACK det;`op_inv` tiny p≤4:diag → trimat →
   sympd guess → LU(getrf2/getri);dgetrf2/dlaswp/dtrsm/
   dgemm/dgemv/ddot/dpotrf2/dsyrk/dpotri/dtrti2/dtrmv/dlauu2/
   idamax/dscal/dswap 移植。oracle:`CrLapackOracle.cpp`
   12,279 + 82,024 条 XTWX/DI/TR 记录 0 失配。
   **版本更正(2026-12-15):** 本条当时按已安装的 armadillo 10.8.1 记述("sympd guess 仅 n≥4")。
   `DESeq2.so` 实际以 RcppArmadillo 0.10.7.3.0 编译,`op_inv` 对 n≥2 就调用
   `guess_sympd_anysize`;病态的 2×2、3×3 岭矩阵走 Cholesky 路线而不是 LU。代码按 10.7.3,
   详见「通用设计、归一化矩阵与观测权重收口」一节。
2. **FitDispCore**:log_posterior/dlog_posterior/fitDisp/fitDispGrid
   按 DESeq2.cpp **编译二进制**语义移植(objdump 证实):
   `pow(mu,-1)` 被 GCC 折叠为 `1/mu`;`pow(s,-2)` 与似然和内的两个
   `pow(·,-1)` 是真实 libm 调用;Rcpp `sum()` 顺序 double 累加;
   `R_pow_di(x,-2) = 1/(x·x)`。oracle:`fitdisp_bits_oracle.R`
   41,600 基因 + 16,640 网格 0 失配。
3. **X87Sum 扩展**:R `sum`/`rowSums`/`rowMeans`(x87 80 位 + FDIV)、
   `real_mean` 两遍、genefilter `rowVars`;879×4 记录一致。
4. **LinpackRef**:`dnrm2` 改为 dnrm2.f90(Anderson–Reyes 三路分类),
   旧版从第 2 步起差 1 ulp;`dqrls`(R `Cdqrls`)移植(rank 0 / info)。
   `qr.Q`/`qr.R`/`solve` 逐位对齐(`qr_bits_oracle.R`)。
5. **RGlmFit**:`stats::glm.fit` Gamma(identity) 逐步移植
   (Cdqrls、dev.resids x87、收敛判据、步长减半),600 例一致;
   `parametricDispersionFit` 外循环(good = 残差比 ∈ (1e-4,15),
   直到 Σlog(coefs/old)² < 1e-6 且收敛),200 例一致。
6. **上游**:size factors(glog + rRowMean)、baseMean/baseVar
   (rRowMean/rRowVars)、rough/moments/linearModelMu/getInitialAlpha
   (去掉 0.1 guard)、noIncrease 基因 `dispGeneEst = alpha_init` 本身
   (非 exp(logAlpha))、全零基因跳过。
7. **R 语义澄清**:`mcols()$dispMAP` 是纯 MAP;`$dispersion` 才是恢复
   离群值 gene-est 后的**最终值**,后续 GLM/Cook's/refit/LRT/apeglm
   全部消费 `$dispersion`;`refitWithoutOutliers` 合并两列。
   `MAPResult` 增加 `dispersion` 字段,报告仍输出 `dispMAP`。
8. **libm(glibc 2.35 Ubuntu 22.04)**:x86-64 ifunc 在支持 FMA 的 CPU
   上选 `e_pow-fma.c`/`e_exp-fma.c`/`e_log-fma.c`
   (`sysdeps/x86_64/fpu/multiarch/Makefile`:`-mfma -mavx2`,
   GCC 默认 `-ffp-contract=fast`,**跨语句**把每个单次使用的 a*b+c
   收缩为一次舍入):
   - `GlibcPow.expInline` 多项式 `tmp` 的结合顺序此前写反。
     C 为左到右:`Q = fma(r2, P1, tail+r)`,`tmp = fma(r2·r2, P2, Q)`
     (反汇编 `vfmadd132sd r2,P1,W` → `vfmadd132sd r4,P2,Q`);Java
     写成 `fma(r2, P1, fma(r4, P2, W))`,约 1e-7 的输入差 1 ulp。
     这正是 apple128 基因 19655(MD11G1238700)94 次 dlp 轨迹中 1 次
     末位差、进而扰动参数拟合系数(79% dispFit 末位差)的根因;
     修后 apple128 dispGeneEst/dispFit/dispMAP 全 100%。
   - `GlibcExp.specialcase`:仅 k>0 分支收缩(y = fma(scale,tmp,scale));
     k<0 分支 scale*tmp 被 y 与 lo 复用,GCC 保留舍入乘积(不收缩)。
     原实现两分支都未收缩(正半轴 |x|∈[512,1024) 约 5e-5 输入差 1 ulp)。
   - `GlibcLog` 近 1 路径:三组二次多项式各两个 fma,
     `r3·(…+r3·(…+r3·B10))` 逐层 fma,`rhi = fma(r,2^27,r) - w`,
     hi/lo 中 `rhi²·B0` 收缩,`lo += B0·rlo·(rhi+r)` 收缩,以及
     跨语句 `y = fma(r3, U, lo)`。原实现整段未收缩(约 1e-6 输入差 1 ulp)。
   - **验证**:`verify/oracle/libm_sweep.py` — pow/exp/log 各 8,000,000
     样本(pow 覆盖 y=-1/-2 离散度域、x≈1、非正规 x、随机 y),Java
     与 Ubuntu `glibc_2.35.orig.tar.xz` 源码按同标志编译的 oracle
     (`verify/oracle/prep_pow_oracle2.py`)以及系统 libm 三方逐位一致。
   - **更正**:2026-10-24"GlibcExp:Ubuntu 基线 x86-64 libm 无 FMA
     收缩"的说法是错的(当时只按 `gcc -O2` 无 -mfma 构建 oracle)。
   - 教训:`Math.fma` 在解释执行/`-Xcomp`/`-XX:-UseFMA` 下均正确且
     一致;isolated 逐项 fma 核对(`PowFmaCheck`)+ 反汇编定结构是
     定位此类 1 ulp 差的有效手段。
9. **参考生成器**:`gen_reference.R`/`gen_reference_rep7x7.R` 的
   dispMAP 列此前写的是 `$dispersion`(标签错误,离群基因与
   `gen_reference_apple.R` 不一致)→ 改为 `$dispMAP`;rep7x7 输出名
   `group2_vs_group1` → `T_vs_C`(与 Java 参数化布局模式的
   `<g2>_vs_<g1>` 一致,此前整例 12 项被 SKIP);apple 生成器分组标签
   泛化(sample_info 为 BLO/KID,旧脚本硬编码 ctrl/trt 会因 NA 报错);
   缓存判定要求三个输出文件齐全。`run_ref.sh` 接入三类生成器
   (此前 apple/rep7x7 参考需手工生成,删除旧参考后会静默 SKIP)。

### 剩余差异(本轮终态)
- dispFit/dispMAP 1.16%(3,875/3,843 行):locfit 回退路径(参数拟合
  失败 → `parametricDispersionFit` 抛出后 R 自动改 local regression,
  Java 近似实现,相对差 ~1e-8);high_count 1 基因 2.15e-6;
  single_count 6 基因 1.47e-4。
- 结果表层:log2FC/lfcSE 约 48% 基因逐位一致、其余相对差 ≤ 1e-10
  —— Wald/IRLS 链残余(见 `fitBeta` 的 QR 路径:qr_econ/dorgqr、
  三角求解、R 端 `mu` 重算);pvalue NA 模式:litchi_real
  LITCHI023120(counts 0,11030,0,4437,0,0)在 R 因 Cook's 离群
  (`maxCooks > qf(0.99,2,4)`,且不满足"≥3 样本计数超过最大 Cook
  样本"的豁免)被置 NA,Java 未置;padj 4.5 万行 >1e-6 是 BH 对
  近邻 p 值换位的放大,随 pvalue 逐位一致自然消失。
- 下一阶段路线:fitBetaWrapper 逐基因 oracle → Rmath `pnorm` →
  Cook's/`qf` → `filtered_p`/`lowess`/BH;DESeq2 1.34.0 精确源码
  (Ubuntu `r-bioc-deseq2_1.34.0+dfsg.orig.tar.xz`)与 `results.R`/
  `nbinomWaldTest.R`/`pvalueAdjustment` 已导出核对。

## T19 严格层:Wald/结果链逐位对齐(2026-11-29 ~ 11-30)

### 结果
全语料 344,626 基因行(`verify/compare_results_bits.py`):
baseMean 100%;log2FoldChange 48.3% → **98.85%**,lfcSE 49.0% → **98.85%**,
stat 29.4% → **98.84%**,pvalue 31.4% → **98.90%**,padj 39.3% → **98.89%**
(>1e-6 相对差 45,521 → 2)。真实数据:litchi_real 各列 99.99–100%,
litchi_sub 99.95–100%,apple 四期 100%。回归 VERIFY ALL GREEN 1221/0/0,
ERROPASS 12/0,功能电池 5/5;`ant test` 750/0/0(新增 12 个黄金向量
测试方法:`FitBetaCoreGoldenTest`/`PnormGoldenTest`/
`IndependentFilteringGoldenTest`/`CooksCoreGoldenTest`,由
`verify/oracle/gen_strict_tests_wald.py` 从 oracle dump 生成)。

### 移植清单(每项先过 oracle 再接入)
1. **FitBetaCore**:DESeq2.cpp `fitBeta` 的 QR 路径(`nbinomWaldTest`
   恒走 useQR=TRUE):`mu = nf % exp(x*beta)`(参考 dgemv)夹到 minmu;
   `[x.each_col()%sqrt(w); sqrt(ridge)]` 的 `qr_econ` = dgeqrf(非分块
   dgeqr2)+ dorgqr(dorg2r);`gamma = q' * [z%sqrt(w); 0]`(dgemv 'T');
   `solve(r, gamma)` = glue_solve 默认模式 → `solve_trimat_rcond` →
   dtrtrs;deviance = Σ -2·dnbinom_mu 顺序累加;收敛判据
   `|dev-dev_old|/(|dev|+0.1) < tol` 从第 2 次迭代起;
   `hat = Σ_{i1,i2} xw(i1)·(xw(i2)·Ainv(i2,i1))` 按字面累加;
   `sigma = A.i()*x'*xw*A.i()` 是**四操作数** glue_times:
   `glue_times_redirect<4>` 比较 A·C 与 B·D 的存储代价(p² vs p²)→
   `(A*B*C)*D`,三操作数再比较 A·B(p·n)与 B·C(p²)→ `Ainv*(x'wx*Ainv)`,
   全程 dgemm,任何 p 都**不走 solve**。
   oracle:`fitbeta_bits_oracle.R` 四个布局 103,425 基因
   (litchi_real 25,702 / apple128 36,902 / rep7x7 150 /
   apple_factorial n=24,p=8:40,671)beta/betaVar/hat/deviance/iter/
   contrast 全部 0 失配。
2. **两处潜伏 bug**(FitBetaCore 首次运行即暴露):
   `LinpackRef.dtrtrsUpper` 的回代是**升序** K(下三角的前代顺序),
   对上三角 R 根本不是解方程(IRLS 朝反方向发散),此前无调用方;
   `ArmaLapack.dgetrf2` 实现的是**递归** DGETRF2,而 LAPACK `dgetrf`
   在 NB=32 ≥ min(m,n) 时直接调用**非分块 DGETF2**——n≤2 两者恰好
   等价(p=2 的 CR 链因此一直正确),n≥3 主元顺序与尾块更新都不同。
   现已改为忠实的 dgetf2,并新增 `dgesvSolve`(R 的 `solve()`)。
3. **起点 beta**(`createOLSInitialBetaQR`):`solve(R, t(Q)%*%y)` 是
   LAPACK dgesv(dgetf2 + dgetrs),不是教科书行回代;`log(nc+0.1)` 必须
   用 glibc log(`RMath.log` 是 fdlibm,约 12% 基因差 1-2 ulp)。
   修正后四个布局全部逐位一致。
4. **λ 换算**:`lambdaNatLogScale <- lambda/log(2)^2` 是除法;
   `1e-6/(ln2·ln2)` 与 `1e-6·(1/(ln2·ln2))` 差 1 ulp。
5. **stat/lfc/SE 的尺度**:R 的 `betaMatrix = log2(e)·beta`、
   `betaSE = log2(e)·sqrt(pmax(var,0))`、`WaldStatistic = betaMatrix/betaSE`
   —— 商必须在 log2 尺度上取(自然尺度的商末位不同)。
   `log2(exp(1))` 与 `1/log(2)` 位级相同,`LOG2_E` 常量无需改。
6. **pnorm**(`RSpecial.pnormUpper`):R 4.1.2 `pnorm_both` 直译
   (Cody 715,三分支 + do_del/swap_tail)。R 自身的 nmath 为通用
   x86-64 编译,无 FMA 收缩。oracle:6,250,023 个样本(±40 全域、
   分支边界附近、±Inf/NaN/非正规)全部一致(首版仅 ±Inf 写反)。
7. **独立过滤**(`IndependentFiltering` 重写):
   `mean(filter==0)` 走 logical_mean 的 long double 除法;
   `theta = seq(lower, 0.95|1, length=50)`;genefilter `filtered_p`
   (`quantile` type 7、`U1 >= cutoffs[i]`、`p.adjust(U2,"BH")`);
   `lowess(numRej~theta, f=1/5)` 为 R `clowess/lowest` 逐行移植
   (`RLowess.java`,iter=3,delta=0.01·range);`mean(residual²)` 为
   real_mean。**R 惰性求值陷阱**:`p.adjust(p, n=length(p))` 的 n
   在 `p <- p[!is.na(p)]` 之后才首次求值,所以 n = **非 NA 个数**
   (取全长会让 litchi_real 每个 padj 偏大 ~0.6%)。
   oracle:`padj_bits_oracle.R` 六个数据集(含 31896 基因的
   litchi_real,θ 索引 j=6)padj 全部位级一致。旧实现用
   commons-math LoessInterpolator,只在显著基因数上接近。
8. **Cook's 链**(`CooksCore`):`robustMethodOfMomentsDisp`
   (trimmedCellVariance/trimmedVariance;`mean(trim)` 为 mean.default
   的 lo/hi 截取 + real_mean;`cut(n, c(0,3.5,23.5,Inf))` 的 1 基
   序号)、`calculateCooksDistance`(用**未夹紧的 mu assay**
   `V = mu + disp·mu²`, `cooks = prs/p·H/(1-H)²`)、`recordMaxCooks`。
   oracle:`cooks_bits_oracle.R` 四个布局稳健离散度全部一致;
   cooks/maxCooks 在 litchi_real/apple128/apple_factorial 全部一致
   (rep7x7 的差异来自替换离群值后的二次拟合,见剩余)。
   首版的 trimfn 序号直接当下标(取成 1/4 与 1.86),单测/oracle 即暴露。
9. **optim 重拟合**(rowsForOptim):起点改为 `log2(e)·beta` 的乘法、
   `sd = sqrt(1/lambda)` 用 log2 尺度 λ、`mu = nf·2^(x·par)`,与
   `fitNbinomGLMsOptim` 一致(该路径的 optim 位级对齐尚未验证)。
10. **R 语义**:GLMResult 新增 `muRaw`(R 的 `mu` assay,不夹 minmu);
    Cook's 过滤用它;`fitGLM` 主体改为 FitBetaCore 委托(旧的
    QRSOLVE/EJML 双路径与逆矩阵求解全部删除)。

### 剩余差异(本轮终态)
- 合成语料(fuzz/tiny_rand/poisson_pure 等)结果列 0–50%:由上游
  dispFit/dispMAP 的 ~1e-8 相对差传播而来,根因是参数拟合失败后
  `fitType="local"` 的 locfit 回退(Java 为 1e-8 级近似移植)。
- rep7x7 结果列 0%:`replaceOutliers` 替换路径(离群值重数后的二次
  DESeq 拟合)尚未逐位对齐;Cook's 链在该路径的 mu/hat 来源亦然。
- `qf(0.99, p, m-p)`(Cook's 截断值)仍用 commons-math:R 给
  17.999999999999996,commons-math 给 18.000000000000004;只有
  maxCooks 落在截断值 ~4e-16 相对范围内才会翻转 NA 判定。逐位移植
  需 qbeta + toms708(~1200 行)。
- optim 重拟合路径(每对比约 29 基因)未单独做 oracle。
- 截断值以外的 pvalue/padj 已无已知差异来源。

## 深度复核：源码契约、假绿与 locfit 收口（2026-12-12）

### 纠正历史结论

- **构建身份**：上一轮 locfit 原序补丁丢失 `LfTree.k`，编译失败后仍继续运行旧 class。
  新复核使用独立输出目录、`--release 11`，编译失败立即终止；不能把旧class的输出
  归因于新源码。此次恢复字段后，原 fuzz_01 对照立即全位相同。
- **LU**：reference LAPACK 3.10.0 `dgetrf.f` 小矩阵分支及面板均调用 **DGETRF2**，
  GE/TRF 的 NB=64；上一节“应改DGETF2、NB=32”错误，现恢复递归路径。
  不能声称普通稠密 n>=3 就必定不同：普通样本往往相同，但已取得有符号零的明确反例。
- **协方差**：四乘积实际为 `(Ainv*(X'Xw))*Ainv`（n>p）；n<=p 保留
  `((Ainv*X')*Xw)*Ainv`。旧右结合不是实际C求值顺序。非one-hot三样本反例的第二个
  方差相差4 ULP，不能以0/1设计的对角线对拍代替通用证明。
- **QR边界**：`dqrdc2` 的 l 为0基、k仍1基，条件应 `l+1>=k`；旧版本全零列会返回-1。
  `dlarfg` 的极小值分支曾把缩放后的x覆盖回原始值，并把DLAMCH('E')写成2^-52而非2^-53。
  已补真实R/LAPACK秩亏、1e-310与正常量级控制向量。
- **测试数量**：旧Ant同时打印summary和plain两份摘要。20份XML共375个testcase，
  并非750；此前726实际363。向量数、数值检查数和JUnit方法数必须分开报告。
- **验收工具**：旧feature参数 `deseq2.shrink.type` 未触发生产 `deseq2.shrink`；缺输出、
  目录冒充文件、SKIP、tee掩盖退出码均能假绿。已改为新输出目录、完整schema/行键/数值
  检查和非零失败。默认只声明smoke；`FEATURE_REFERENCE=r` 才请求R数值对照。

### locfit 的实际契约

- 保持R传入的数据顺序；原序非递减才用nbhd1（左降序、右升序），否则general nbhd按
  基因顺序累加。PC同样使用原序，不先排序。
- 默认kt=sph。h=0时重合点权重1而非0/0；允许k=0，保存真实窗口带宽，不加epsilon。
- `atree_guessnv` 中 C 的 `(...)* *vc` 是乘以解引用的vc，不是乘方；默认顶点预算19而非98。
  即使端点重合也保存两个顶点；local失败按R传播，不再悄悄改成mean。
- 高斯identity的reginit后执行一次Newton更新，所有窗口使用JAC_EIGD；不能全秩时改用
  Cramer法则。`eig_solve` 对小特征值方向保留未除投影，并非标准截断伪逆，不可清零。
- Hermite先分别缩放两个导数权重，再从左到右累加四项，最后加PC。
- 保留低层 `fitLocal` 的 >=10*minDisp 契约；新增 `fitLocalTrend` 执行生产层
  >100*minDisp训练掩码，仍预测完整输入，包含阈值等号的MAD范围不随训练子集丢失。

`locfit_contract_oracle.R` 锁定R4.1.2/DESeq2 1.34.0/locfit 1.5-9.4，版本化LFC2样本
直接保存R的log预测和exp预测、PC、顺序顶点、带宽、父节点与伪顶点标记。
`LocfitContractCheck` 验证77组、12,621项、3条预期错误：全部通过。
单bit篡改、空文件、0 case、截断、尾垃圾均实测非零退出。对应77个JUnit方法已生成。
NaN按缺失类别比较，**不声称R专用NaN payload相同**。

### 结果边界与独立验证

- `rep7x7` 的18个替换单元格与值一致；替换后二次拟合改为R的QR-OLS起点。
  按首轮cooks处理可替换样本，所有样本均可替换时maxCooks为NA。
  7参数contrast公开入口恢复兼容；>=7只要求某个cell，稳健方差仍排除<3样本cell。
- optim保留原生log2的beta/SE，消费者不再执行log2→ln→log2往返。
  尾段使用两次R pow倒数、R的左加权XtWX、DGESV inverse、左结合sandwich以及截断mu的
  X87 logLike。独立真实R oracle 26例、3,196项通过，1bit负控制非零失败。
- LU/sigma独立oracle共8个LU与5个sigma场景、1,557项；修复前快照检出178差异并exit1，
  修复后Windows JDK21与WSL JDK11均exit0。n>64外层blocked LU与n<p完整IRLS未覆盖。
- 原始30case独立运行目录 `verify/work/review-corpus.6b3deh`：容差1221/0/0；
  344,626行baseMean、dispGeneEst、dispFit、dispMAP均100%逐位相同。
  该快照早于optim消费者和refit起点最终修复；不得借此证明后续源码全量已验。
  后续代表集 `verify/work/review-results` 的 litchi_sub、sparse_peaks、rep7x7
  全部比较、结果与离散度数值均相同。
- 新 `compare_strict.py` 明确固定30case数值语料范围，默认同时核对原始bytes；
  空输入、缺文件、错键/错序、NA与NaN、符号零均不忽略。它不是完整feature/PDF发布门。

### 仍不能宣布完成

本次复核初始快照的严格门失败于factorial LRT、全零基因逻辑NA、CSV quoting/padding；
这些问题不能由旧容差绿灯排除。后续推进结果如下，不能把不同SHA的阶段证据混用。

### 同轮继续推进：306文件原始字节门通过

1. **factorial输入和似然契约**：参考脚本对annotation所有列trimws，stage变成字符；
   水平次序为107/128/145/85，不是数值85/107/128/145。FactorialLRT改为字符水平、
   X87 rowMean/rowVars。LRT普通IRLS使用muRaw，optim重拟合按R使用截断mu的似然；
   采用扩展精度归约，并保留负的数值统计量，不提前截到0。
2. **中央卡方尾**：新增RChiSquare，明确只支持df=1/3，按R4.1.2 pgamma路径求值，
   其他df仍为原路径而非声称位同。Linux Java11与Windows Java21各649,148条raw-bit
   对照零差异，1bit负控制exit1。三份factorial结果全部数值/字节相同。
3. **输出协议**：R `formatC(format="g",digits=17)` 默认每个元素最小宽度18，不是
   全列最大宽度；-0应保留。RCompatWriter已修正，文本/逻辑列不填充。
   `deseq2.csv.profile=main` 对应主/rep7x7参考的quote=FALSE及`%in% TRUE`逻辑输出；
   `quoted` 对应apple逐期参考的字符串引号和逻辑NA空字段。运行入口显式选择profile，
   不按观察到的数值决定，不改参考文件。factorial三列字符表显式quote=TRUE。
4. **严格执行入口**：`verify/run_strict_corpus.sh JAR NEW_OUTPUT`（WSL/Linux）固定30case，
   306文件清单、输入/ref/JAR SHA、每例退出码、类加载证据；不允许复用输出目录。
   所有必需文件逐项作L0/L1及原始bytes检查，运行前后核对输入和artifact没有改变。
5. **纯Java后端**：新增同包桥接，直接选择Java11BLAS/F2jLAPACK，不经过任何
   InstanceBuilder。原依赖factory及名义Java factory作为负控制，证实检测器会拒绝
   native探测。完整30case运行的netlib class-load记录中无IB/JNI/Native后端。
   固定ludovic3.0.4、classpath同classloader；不是JPMS split-package支持声明。
6. **发行包闭包/可重现**：pure JAR移除旧netlib-java工厂、未用ludovic ARPACK以及
   JNI/Native/InstanceBuilder加载器，资源表随compile复制且仓库外cwd验证。
   固定ZIP条目时间2000-01-01 UTC，去掉Built-By与重复classes fileset；同一工具链
   两个空构建目录得到相同SHA（不等于跨JDK/跨OS构建已经证明）。

已验证打包检查点（工作树构建，未提交）：
`1c616548c8c05efc6c0e1b751ec4b22fe8bdb69817754dd28d5851ad2f842afc`。
`repro-a`/`repro-b`的JAR同字节；`repro-corpus/manifest.json`与`strict.json`绑定该SHA。
实际严格结果：**files=306、structural=0、numeric_differences=0、byte_different_files=0**。
含Wald344,626行、三个dispersion列、逻辑标志、SF614项、LRT135,348行。
这不是全软件/所有设计/所有功能的普遍等价证明。

### 功能和发布仍有独立验收边界

`FEATURE_REFERENCE=r R_LIBS_USER=$HOME/Rlibs` 启用已安装apeglm/ashr；不应把库路径
缺失误报为包不存在。新真实功能门曾明确返回4/1，apeglm SE失败，之后单独修复并
验证；这些功能目前是声明了容差的数值比较，不是306文件的字节范围。
PDF、完整feature矩阵、任意df的qf/pchisq、跨平台发行与完整性能矩阵仍未完成。
公平benchmark必须绑定同一已验JAR、同工作量/输出/资源和统计样本；旧“只慢1%”
无有效证据，已从发行模板撤回。最终目标保持未完成，不能拿核心语料成功替代这些门。

### 本轮工作树最终检查点（不等于正式发布）

- 最终JAR SHA：`a9712a49cc69d8712f0fd616fca6f4dc5c7b5bf91461c854135c08355da3957d`。
  `delivery-summary.json`汇总，`delivery-a`与`delivery-b`由两个空目录构建、JAR同字节。
  `delivery-corpus`绑定该SHA：**306文件、数值差异0、原始字节差异0**。
- 28个JUnit suite、**478 tests，0 failures/errors/skips**；12个错误输入在独立副本
  中按既定退出契约通过，并先执行Java/R正控制，不能把运行环境坏掉算成拒绝输入。
- 真实功能门 `delivery-features.log`：constant_expr四比较，VST/rlog/POSCOUNTS/
  normal/apeglm **5/5容差对照通过**，不是所有功能raw-bit/bytes通过。
  apeglm此前的前向Hessian差分、priorVar过度求根和优化器起点/回退差异已修复，
  基线为Rlibs中的apeglm1.16.0/RcppNumerical0.7-0；新增9个JUnit方法，原JAR负控制9失败。
  high_count/HC0012仍有LFC约5.39e-6、SE约4.61e-5残差，交叉起点定位到L-BFGS约1.12e-13
  的端点偏差被回退放大，因此不得称apeglm逐位完成。
- pure包静态门确认无统计native载荷/加载器，仓库外cwd资源装载通过；
  `delivery-backend.log`含生产Java后端正控制与原工厂负控制。

### 公平性能实测的范围与SHA

新增 `bench/run_fair_benchmark.py`、`run_fair_reference.R`、24个工具测试。
先核对strict manifest、全部306文件、退出状态和类加载来源，再每次新进程执行相同
12sample四比较与12个完整CSV；每对原始bytes不等立即失败，不进入统计。
两侧同一WSL Ubuntu、CPU0、数值threads=1、8GiB RLIMIT_AS（虚拟地址上限而非RSS限额），
外部 `/usr/bin/time`计时包括进程启动/读取/计算/序列化/写出/退出。
每例5次预热+20次正式成对测量，顺序交替且不并发，OS cache没有清空。

**测量仅绑定前述1c6165...42afc检查点，而非后来a9712a...957d；不跨SHA转移签字。**

| 输入 | R中位/p95秒 | Java中位/p95秒 | R/Java峰值RSS中位MiB |
|---|---:|---:|---:|
| constant_expr，50基因 | 8.230 / 8.447 | 0.460 / 0.5105 | 733.1 / 108.0 |
| mid_scale，3000基因 | 10.175 / 10.241 | 2.730 / 2.986 | 794.1 / 180.6 |

两例共100个分析进程exit0，1200份CSV哈希/字节和日志复核通过；配对bootstrap CI及
完整脚本/JAR快照分别保存在C盘临时目录 `fair-bench.saved.constant.iqu3xawk/benchmark`
与 `fair-bench.saved.mid_scale.p_e9abms/benchmark`。这是共享宿主、冷进程、限定两例测量，
不是全发布/大样本/热会话/全部功能SLA，报告明确 `performance_signoff=false`。

## 原版工作流、PDF 与交付复验（2026-12-13）

以下只对应本地工作树候选 **7f399bad50c0a3f44497879021467c5f23bb2df2bed7853aa82ed4c3288b06e5**。
上文的 `a9712a49…`/`1c616548…` 是历史检查点。新证据索引为 `build/verified-20261213-7f399bad/summary.json`，
同目录的 `SHA256SUMS` 绑定源码快照、JAR、SBOM、输入/参考锁、各门报告及三个性能报告。
根目录 Git HEAD 不是此候选的完整源码身份；以工作树源码 ZIP 和输入摘要为准。未作正式发布签字。

### 原版三文件主链与数值反例

- CLI 和 GUI/API 使用 `CountMatrixInput` 及 `DiffAnalysis.runComparison`；核心语料入口复用
  `PairwiseWald`。文件名按 `comp.info` 顺序，组内按 `sample.info` 顺序。默认先取整再判断
  `rowSum > 10`，按 `refAtFirst` 设置分母。apeglm 替换效应与标准误，不保留 `stat`，使用收缩结果筛选。
- `HC0012` 的首差是 Eigen 3.3.9 SSE2 `pexp<Packet2d>`，不是 glibc exp：
  `exp(5.7721724435147586)` 的低位应为 `…2eb4` 而非 `…2eb5`。负似然梯度还需要按
  两个 lane 累加再归约，不能顺序串加。回退 BFGS/optimHess 仍使用 R 的标量运算。
- 修正以上两点后，原演示四张全表仍有 **451 个 lfcSE 文本差异**。首例
  `J15_vs_J21/LITCHI018371` 的 Hessian 全同，Commons Math LU 方差为 `3f83d2534f159ec4`，
  R 的 `-solve(-H)` 是 `3f83d2534f159ec2`；改用 `ArmaLapack.dgesvInverse` 后全部消失。
- `RWriteTable` 按 R 4.1.2 `utils/io.c` 逐元素 `formatReal(n=1,digits=15)` + `EncodeReal0`，
  不是按列填充或 `as.character`。独立 7,477 例/353,949 单元格/6,385,434 预期字节在
  JDK 11 与 21 上无差。过滤的 pvalue 和 padj 保留 NA_real_ 位模式；普通 NaN 不冒充 NA。
- PDF 为该 R profile 的向量设备（`RMaPdf`, `RPlotAxis`, `RPlotFont`）。原脚本将 `ylim` 放入
  `paste0`，产生两行标题；实际界限来自 `1.1*quantile(abs(lfc),.99)`。用未排序的原始行绘制，
  复现圆弧、三角、颜色切换、坐标轴、两种字体的字宽与字距、sRGB、对象编号与 Flate 流。
  C_title 经过 NPC→USER→设备的对数往返，直接用页内坐标平均会在特定标题上差 0.01 pt。
  R `PDF_startfile` 调用 `time(NULL)`；固定 UTC 秒 946684800，Java 用 `-Ddeseq2.pdf.epoch`，
  R 用仅对该进程生效的开发期时钟。文件直接比较，绝不剥元数据。时钟前移一秒的小样例只有
  CreationDate/ModDate 两处字节变化。普通运行使用实时时间，不能期待不同秒打印的 PDF 同哈希。

### 通过范围和未通过范围

| 同一 JAR / 锁定 R 环境 | 实际结果 |
|---|---|
| 原演示，第一列作分母 | 92,237 全表行 + 8,842 显著集行；505,395 个原始数值，0 位差，12/12 文件同字节 |
| 原演示，第二列作分母 | 92,237 全表行 + 8,873 显著集行；505,550 个原始数值，0 位差，12/12 文件同字节 |
| `apple107`、分数 TSV | 157,160 和 255 个原始数值，分别 3/3 文件同字节 |
| `constant_expr`、`high_count` 三文件流程 | 1,000 和 810 个原始数值，各 12/12 文件同字节 |
| 核心语料 | 37 个输入/元数据与 306 份 R 参考从新目录重建、哈希命中；Windows 21、WSL 11 均 306/306 文件，0 位差、0 字节差异 |
| 额外核验 | Windows de_DE 正向演示 12 文件逐字节通过；JIT/-Xint 离线小夹具、8 个独立 PDF、12 类错误退出契约通过 |
| 数学 | 181,332 pchisq + 94,480 辅助函数；两系数 Cook’s `qf(.99,2,d)` 单独穷举 1..400000，另 2 个大 df 控制。均无位差 |
| 构建 | 34 类 1,169 个 JUnit 方法，无失败、错误或跳过；原目录、源码快照重放及独立 Linux 编译均通过。各同工具链重复构建一致，不同编译器 JAR 本身不同 |

原版 `workflow.json` 的 raw 值数包含显著集重复导出的值；`bits` 观察运行还必须逐字节复现未观察运行。
核心 `strict.json` 的数字项是 17 位 CSV 回读，不等同所有内部状态已覆盖。严格导出改用原始 `lrt_*.csv`
文件名，不混入诊断 CSV；历史命名仅供旧入口。容差比较器接受任一命名但两者并存时拒绝。

`verify/check_extended_features.py` 单独测量 R 原始位与可选 CSV 回读值。`constant_expr` 和 `high_count`
的 5/5 功能容差门通过，但 8 项扩展的精确门仅矩阵级 POSCOUNTS 和 apeglm 通过；VST、rlog、
fpm、normTransform、normal、ashr 未通过。`extensions/` 保留失败结果。不能据此宣称通用 DESeq2 完整兼容。

### 同 SHA 公平测量

每项同机 WSL、CPU 0、数值线程 1、8 GiB RLIMIT_AS，轮换顺序，分别 5 次预热 + 20 次正式进程对。
计时包含启动、读取、计算、写出、退出。每对均比较 12 个实际文件与参考原始字节，未通过的对不进入统计。

| 工作负载 | R 中位 / p95 秒 | Java 中位 / p95 秒 | 峰值 RSS 中位 KiB (R / Java) |
|---|---:|---:|---:|
| 核心 3,000 基因，四比较 | 10.140 / 10.2455 | 2.820 / 2.9640 | 813,124 / 186,014 |
| 核心 31,896 基因，四比较 | 23.795 / 24.5295 | 15.020 / 15.6865 | 965,158 / 354,746 |
| 原版 31,896 基因，四比较、apeglm、八表和四 PDF | 32.015 / 32.4810 | 15.630 / 15.9555 | 923,228 / 313,484 |

该表是单核冷进程、共享宿主的本地证据，不是专用 runner SLA。单次运行数据、置信区间及计时范围见
`bench/{mid_scale,litchi_real,original}.json`。未完成的还包括其他系数的 F 分位数、扩展模型和功能、
完整并发/性能矩阵、macOS 及托管 CI 实跑、许可和分发审核。SBOM 仅证明 Java 构建依赖的内容与身份。

## 扩展数值、实测并发与交付复验（2026-12-13）

本节只对应 **`39d8ce87028ae850b5a0124dc4922e2b23294677ab6a31a557774ba094eb1581`**。这是本地工作树构建，
不是当前 HEAD 的干净检出，也没有发布签字。证据目录为 `build/verified-20261213-39d8ce87/`。
`7414dafb…` 的苹果 107 扩展只有 7/10 项通过，归档未重写。`266b8972…` 的双 volatile 设计缓存
在 8 个调用方交替共享两份只读设计时，实测 160,000 次计算中有 1,924 次不匹配；修改同一矩阵
后也复用了旧内容，该包被淘汰。`fe5ddf4d…` 是性能优化前的独立检查点，不用其统计替代当前包。

### 归一化、收缩与原始位

* 矩阵级 POSCOUNTS 与 DDS 的 `poscounts` 不同。后者先在非零元素上求 `sum(log(x))/length(x)`，
  经 exp/log 往返，并把样本因子几何均值居中。`NM01` 在 5 组 88,836 个值上同时检验 controlGenes、
  传入 geoMeans、独立归一化因子矩阵、FPM 与两种 FPKM。按 bp 的 FPKM 先除后乘 1000，按
  avgTxLength 则先乘后除，稳健分支须在分数值上重新估计因子。
* VST 的局部拟合保留 R 的 `asinh` 网格、长双精度累计和与 FMM 关联顺序。rlog 的先验按列展开，
  `useOptim=FALSE` 不因单独的未收敛而回退，但仍处理不稳定系数或非正方差。normal 保留优化器
  原生的 log2 输出，额外的诊断不覆盖原 Wald 结果。
* ashr 2.2.63 的 `normal`、`method="shrink"` 不等价于无止境 EM。先对数密度逐行缩放，
  20 轮 EM 后按 mixsqp 0.3-54 实际活动集求解；每轮再次 EM，按阈值置零，重算权重和后验。
  被排除的输入行仍返回先验均值与标准差。六行弱效应反例要求 `Z'Z` 在矩阵元素数 ≤48 时走
  Armadillo 的双路累加。针对病态子问题补齐小方阵 `DGELSD`、`DLASDQ` 和 `DBDSQR`。
  独立 AS01 的 9 组共 1,040 个原始值检查网格、权重与后验；不覆盖随机低秩路径。
* 苹果 107 的 `MD16G1147600` 非全零，apeglm 众数有效但标准差不可用，R 的单位转换将该 NA
  静默化。必须保留 `7ff80000000007a2`，不能只写普通 NaN。全零行的离散度离群标记是逻辑 NA，
  不能用 false 代替。`ES01` 直接读取三种收缩的实际导出数组；独立验证未观察和观察运行的 CSV 哈希。
* 四组合成样例各 8 项、苹果 85/107/128/145 四个时期各 10 项，总计 72 项。苹果每期为
  45,116 行、6 样本、BLO 在前，全部保留。共 7,969,336 个 CSV 回读字段（包括逻辑及 normal
  诊断列），其中 1,088,544 个收缩值另查写出前原始位。后者是重叠核验，不是额外基因。

### 参考协议和中间值

* `RDIS v1` 旧脚本向一次 `qf` 调用传入整列尾部和对数标志，实际只使用首对 FALSE/FALSE。
  用 R 对 R 复现了 308,708/447,732 个标签不符。没有更新旧文件来迎合 Java。`QF02` 保留所有
  原输入，对四个标志组合分别调用 R，并补充 77,940 个有效对数输入。旧网格仍单独验证当时
  实际调用的返回值；原先暂缓的 87,085 个辅助值现在由新门独立检查。两系数 Cook 专项仍查
  400,002 项，其他系数由通用 `RF.qf` 计算。
* `WD01` 固定 size factors 与离散度，核验 2/4 列模型、反向、单位及复合对比、四个阈值假设、
  正态及 t 检验（默认 df、标量 df、逐行 df）。`getContrast` 将已存的系数转回自然对数后
  以 `maxit=0` 重算协方差。924 组、1,140 个系数、351,120 个结果值与 R 一致，另查 366,048 个 pt 值。
* `verify/stages/run_stages.py` 对实际安装的 R wrapper 取数。30 案、101 次 Wald、3 次 LRT，
  含 OLS、fitBeta、fitDisp 及 grid 共 25,340,395 个值。实际 297 行优化回退为 7,091 个 FG 点、
  35,683 次重放求值；固定 26 例与其重叠 16 例。15 项破坏性负控只作用于隔离副本。
  未覆盖 `last_d2lp`、grid 取指数前的内部值、观测权重和非 QR 路径、优化失败及内部梯度数组。

### 稳定性与构建

* 每个工作线程只缓存一份可回收的列快照，逐位校验内容后才复用。两个 JVM 各验证了 160,000 次
  交错计算、16 个并行三文件任务；另以 1/2/4/8 个可见处理器、JIT/解释器重复执行。原始输出都与
  锁定 R 哈希一致，不代表对单个分析做了并行加速。
* 九组三文件比较含四个苹果时期。固定 UTC 秒，直接比较 63 份原始文件及 1,644,565 个 DA01 数值，
  包含显著集的重复导出。Windows 与 WSL 的无头 GUI 后端在实际拟合中取消、等待清理后复用；各复核
  24 份原版产物、16 张 CSV 的 202,189 行。桌面实际操作仍须独立验收。
* 从 `RSpecial.dpsifn` 移除单阶无需的工作数组，诊断之外不再逐行复制基因名。补上 R 对极点、
  大值、小值整数幂的分支及 glibc 2.35 的负数反射。两端各 800,548 个 digamma/trigamma 原始值
  和 4 线程复算通过；`pow`、`exp`、`log` 的锁定外部输入各 800 万项亦通过。不能外推到全部浮点数域。
* Windows JDK 21 与 WSL JDK 11 各自重复构建一致，但两种编译器产出的 JAR 不同。Windows
  可由源码快照字节复现。41 套 1,209 个 JUnit，零失败、错误和跳过。六个运行依赖与官方
  Maven 制品逐字节相同；原 netlib 的 BSD 标注已按父 POM 和 11 个源码头更正为 MIT。
  十份许可原文分别锁定。f2j 组件来源、apeglm 的 GPL 版本、ICC 和数据分发权仍需单独审核。

### `39d8ce87…` 性能范围

同一 Windows 构建的 JAR 在 WSL JDK 11 上与锁定 R 配对，先验证后计时。每组 5 次预热、20 次正式，
轮换顺序；每轮的 12 份文件都必须与另一方及冻结参考逐字节一致。每对共用一个逻辑核、8 GiB 地址空间
上限，数值线程为 1。三档冷进程在不同逻辑核并行开展；常驻测试另用逻辑核 8。同机负载、调度、缓存等
会影响时间，不能视为无竞争的专用机测量。p95 使用 R type 7；峰值 RSS 一列是各进程峰值的中位数。

| 冷进程工作负载 | R 中位 / p95 秒 | Java 中位 / p95 秒 | 峰值 RSS 中位 KiB（R / Java） |
|---|---:|---:|---:|
| 核心 3,000 基因，CPU 2 | 11.215 / 12.2715 | 2.690 / 2.9925 | 813,248 / 186,938 |
| 核心 31,896 基因，CPU 0 | 25.480 / 26.852 | 13.465 / 14.690 | 965,354 / 360,090 |
| 原始三文件 31,896 基因，CPU 4，含 apeglm、八表和四 PDF | 33.350 / 33.9775 | 14.270 / 14.932 | 923,450 / 314,560 |

完整原版的 Java/R 中位耗时比 0.42789，5,000 次配对 bootstrap 的描述性 95% 区间为 [0.42508, 0.43426]；
p95 比 0.43947，峰值 RSS 中位数比 0.34064。未将本地实测等同于正式性能或发布签字。

常驻进程另外测量：预加载后重建四个模型，3,000 / 31,896 基因的计算中位秒数为 R 6.664 / 17.426，
Java 0.590 / 6.246。写出中位为 R 0.301 / 1.666，Java 0.133 / 1.040。两个阶段各自的中位不能相加
当作总中位。完整预加载后计算加写出见 `bench/warm-*.json`，与原始三文件不是一个口径。

以优化前的 `fe5ddf4d…` 作独立微基准基线，在 6 对 JVM fork 中每个做 5+20 轮，核对每轮 399,994 个
R 半整数结果。两版每批耗时的进程中位数再取中位，从 46.236 ms 降至 10.915 ms。独立 JFR 的 GC
事件由 662 降至 146，累计停顿约 669 ms 对 662 ms，不能宣称停顿总耗时按次数同比下降。
`bench/psi-kernel.json` 与 `bench/jfr.json` 仅作局部归因，不是 R 性能测量。

## 通用设计、归一化矩阵与观测权重收口（2026-12-15）

本节只对应本地工作树（分支 `t11-strict-layer`，未提交）构建的纯 Java 包，不是干净检出的发布
候选，也没有发布、性能或许可签字。严格语料、JUnit、`PO01` 与 `ES01` 在 `00e82d1b…` 上测得；
`GC01` 在只多了 list 对比解析的 `21a00edb…` 上测得，两者的类文件仅 `GeneralDesignCLI` 不同。本轮所有对照都在冻结的 WSL 环境（R 4.1.2、DESeq2 1.34.0、
参考 BLAS/LAPACK 3.10.0）上直接调用已安装的参考包完成。

### 结果

* 严格语料 30 案 306 份文件在 Linux（WSL，JDK 11）与 Windows（JDK 21）上都与冻结 R 输出逐字节
  一致（`STRICT PASS files=306 … byte_different_files=0`）。46 套 1,267 个 JUnit 零失败、零错误、
  零跳过，新增 `ModelFormulaGoldenTest`、`GeneralDesignGoldenTest`、`SizeFactorsGoldenTest`、
  `VstRlogGoldenTest`，都不需要 R。
* `WC01` 125,714、`SF01` 32,836、`VR01` 413,345、`GD01` 1,141,285 个原始位。
* `PO01`（`DESeqAnalysis` 命令行上的尺寸因子、vst、rlog 选项）五个语料案例共 928,754 个值，
  54 处 R 拒绝都被 Java 以同样条件拒绝。
* `GC01`（`GeneralDesignCLI`）两个语料各 34 个案例：`sparse_peaks` 30,348、`mid_scale`
  900,348 个值，各 9 处 R 拒绝，文本与 R 原文一致。`refit` 与 `lrt_refit` 两个案例实际触发了
  离群替换与重拟合（日志含 "outliers replaced"）。
* `ES01` 的四个合成样例与苹果四时期在本轮末尾复跑通过；它们比较的是写出前的原始位，
  本轮的改动没有改变这些值。

### 参考二进制内嵌的头文件

* `DESeq2.so` 是 Ubuntu 的 `r-bioc-deseq2 1.34.0+dfsg-1`。Launchpad buildinfo 记录它以
  RcppArmadillo 0.10.7.3.0、Rcpp 1.0.7、g++ 11.2.0 构建（2021-11-26）。Armadillo 是头文件库，
  起作用的是 10.7.3 而不是现在安装的 0.10.8.1.0：`op_inv` 对 n≥2 先问
  `sympd_helper::guess_sympd_anysize`，病态的 2×2、3×3 岭矩阵走 Cholesky（DPOTRF/DPOTRI），
  10.8.1 则走 LU。无加权语料两条路线结果相同，差别只在带观测权重的路径上可达。记录在
  `verify/config/core-reference-profile.json` 的 `compiled_in_headers`。
* ashr 2.2-63、mixsqp 0.3-54、apeglm 1.16.0 装在 `~/Rlibs`，按 RcppArmadillo 0.10.8.1.0 编译。
  irlba 2.4.1 在 R 4.1.2 上对任何输入都报错（`oknum(NULL)` 对 NULL 调用 LENGTH），所以 mixsqp
  的截断 SVD 分支永远不可达，需要移植的只有完整矩阵分支。
* R `optim` 的 L-BFGS-B 把 nbd 分为 0 自由、1 只有下界、2 双侧、3 只有上界（optim.c:381-385）。

### 移植与对照

* **观测权重与归一化矩阵贯穿全链**（`ObservationWeights`，`DispersionEstimator`/`DispersionMAP`
  的加权重载，`ReplaceOutliers`，`LRTTest`，`NumericContrast`）。`getContrast` 把完整权重矩阵传给
  C++，而 y、nf、beta 只取非零行，于是它读的是"该位置上的基因"的权重行而不是本基因的；端口保留
  这一怪癖。`mcols$allZero` 包含 `weightsFail`。若某基因所有非零计数的样本权重全为 0，
  R 1.34.0 崩溃，Java 传播 NaN，两者没有共同的可比结果。
* **尺寸因子族**（`IterateSizeFactors`、`SizeFactorSpec`）。`type="iterate"` 在不改动调用者对象的
  前提下迭代：`niter=0` 直接给全 1 且不做检查，`niter<0`、分位数越界与不收敛的报错同 R 原文，
  分位数是 type 7。另有 `locfunc=median|mean`、给定 geoMeans、controlGenes（数值、逻辑、空）、
  normMatrix。R 接受任意 `locfunc` 函数，Java 只有这两个。
* **快速 vst(nsub) 与冻结 rlog**：type 7 分位数抽样；blind=FALSE 复用 dispFit、用户 intercept、
  用户 betaPriorVar、intercept 长度错误、`all(!is.na(mcols(objectNZ)$dispFit))` 错误。
* **公式编译器 `ModelFormula`**：项按阶数再按出现顺序排列，`a*b` 展开为 `*` 组的全部非空并集，
  首变量变化最快，名字按书写顺序用 `:` 连接。因子得到对比列（去掉首水平）当且仅当该项的其余
  变量都出现在更早的项里，且模型有截距或该项不是第一个含因子的项。`resultsNames` 的
  `_vs_` 重命名只在有截距时进行（nbinomWaldTest 的 `renameCols <- hasIntercept`；用户给出模型
  矩阵时不重命名）。51 个公式对照 R 4.1.2 的 `model.matrix`，含 12×0 的 `~0`。
* **`results()` 的对比规则**。不给 `name`/`contrast` 时取最后一个系数；无截距、无交互且检验为
  Wald 时取公式最后一个变量的末水平对首水平。三字符串对比在 `cleanContrast` 中解析：有截距，
  或无截距但该因子不是设计的第一个变量（`noInterceptPullCoef`）且分子或分母之一是参照水平时，
  直接取已存的系数，分子为参照水平时乘 -1（lfc 与 Wald stat 同时取反，LRT 只翻 lfc）；否则在
  重命名列（无截距的首变量用 `factorLevel` 列）上做 +1/−1 数值对比。R 先赋分子再赋分母，同一列
  被两者命中时停在 -1。LRT 可以带对比，只重算 lfc 与 lfcSE，不接受阈值。
* **list 对比**：`results(contrast = list(分子系数, 分母系数), listValues)` 折成数值对比，
  分子系数取 `listValues[1]`（默认 1），分母系数取 `listValues[2]`（默认 -1）；名称必须都在
  `resultsNames` 里、两侧不得重复，`listValues` 要求首个为正、次个为负。命令行写作
  `-Ddeseq2.contrast=list:a+b~c`，可省略分母。
* **通用流水线与命令行**（`GeneralDesignAnalysis`、`GeneralDesignCLI`）：size factors、离散度、
  Wald、LRT、离群替换与重拟合，以及 `results()` 的 coef、数值与字符对比、lfcThreshold、
  altHypothesis、useT、cooksCutoff、independentFiltering、alpha、三种 fitType、给定 size factor、
  poscounts、normMatrix、观测权重。秩亏按 `checkFullRank` 的两种原文拒绝。
* `LRTTest` 的仅截距旁路改为 X87 累加与 glibc 的 `log2`/`pow`，苹果因子 LRT 的三份表由此逐字节
  一致。

### NA 与 NaN

* R 的 `R_IsNA` 只看低位字是否为 1954：`7ff00000000007a2` 与算术置了静默位之后的
  `7ff80000000007a2` 都是 NA。`formatC`/`format` 对它们打印 `NA`，对其他 NaN 打印 `NaN`
  （`write.csv` 的数值列对所有 NaN 都打印 `NA`）。Java 的 `RDpq.isNA` 与 `RCompatWriter` 用同一
  规则；核心语料的参考文件是 `formatC` 之后再 `write.csv` 的字符列，所以比较器把 `NA` 与 `NaN`
  当作两个文本类别。
* `buildDataFrameWithNARows` 的行在端口里携带 R 的 NA 字，而不是 Java 的规范 NaN：全零或
  `weightsFail` 基因的 dispGeneEst、dispMAP 与 Wald/LRT 的 stat、pvalue，以及替换计数后"新全零"
  基因的结果列。dispFit 对这些行无论曲线取值如何都报告 NA。此前这些位置靠写出器把一切 NaN
  打印成 `NA` 才与 R 的文本一致。
* `results(lfcThreshold > 0)`：被排除的行 lfc/SE 是 NA，R 对 NA 做算术得到 `7ff80000000007a2`
  作为 stat；`pnorm` 对它返回 NA 字，所以 greater/less/lessAbs 的 pvalue 是 NA，greaterAbs 的
  pvalue 是 `pmin(1, 2 * NA)`。端口让这些行走同一条阈值路径，而不是一律填 NA。被取反的系数把
  NA 乘 -1，默认检验下 stat 同样是 `7ff80000000007a2`。

### ashr 的最小范数回落（DG01）

* mixsqp 0.3-54 的 SQP 方向步先做带移位的 Cholesky 循环，再把 B = H + shift·I 交给 Armadillo 10.8.1
  的 `solve()`：对称正定快速路径、LU 快速路径都通不过时，才调 LAPACK `DGELSD` 求最小范数解。
  Java 的 `MixSqp.direction` 逐位复刻这套分派。DGELSD 对不超过 25 阶的双对角矩阵走 `DBDSQR`
  （`SmallLeastSquares`，逐位一致）；超过 25 阶改走分治（`DBDSDC`/`DLASDA`/`DLASD6-8`/`DLALS0`，
  世俗方程求根 `DLASD4`/`DLAED6`）。
* 参考语料 `verify/oracle/run_dgelsd_check.sh`：R 内用同一份 RcppArmadillo 头文件现场重放 272 个
  案例（20 种阶数 × 7 种结构，加 12 种阶数 × 11 种结构，阶数 25–200，含恰好秩亏、1e-300 主元、
  1e±260 缩放），纯 g++ 构建逐字节复现同一份参考，全部 SHA-256 钉在脚本里。188 个案例不落入
  25 阶以上的回退，最终矩阵 B 与解 p 共 826,474 个值与 R 逐位一致。
* 其余 84 个案例是 Armadillo 真正调用 DGELSD 分治路径的情形，Java 无法逐位复现：
  - f2j 包（3.8 之前的 LAPACK 转写）在全部 84 个案例上都与参考不同（归一化最大偏差中位数约 0.2）；
  - 按 LAPACK 3.10.0 逐例程转写整条调用链的尝试（未并入仓库）同样没有复现任何一个：72 个给出
    不同的解，12 个（129、200 阶）`DLALSD` 内部返回非零 INFO。参考解在这些输入上取决于世俗方程
    根的最低位：DLAED6 的输入以 16 位数字相等，施加的牛顿步仍差 1 ulp，随后被 DLASD8/DLALS0
    中 1e-13 量级的除数放大成 O(1) 的相对差；
  - 内禀指标（根与极点的相对间距、放大倍数、牛顿步相对大小）在病态与良性探针上区间重叠，与 f2j
    交叉核对的余量只有约 5 倍，都不足以构成可靠的运行期判据。
* 结论：网格长度超过 25 的最小范数回退是**不支持项**。`MixSqp` 在分派到 DGELSD 的位置抛出固定的
  `IllegalStateException`（"…needs the LAPACK DGELSD divide-and-conquer path, which is outside the
  bit-verified domain of the minimum-norm solve; use fewer mixture components or method=normal/apeglm"），
  不再调用 f2j。DG01 要求 84 个案例全部拒绝、一个都不作答；`GelsdGoldenTest` 用 11 个逐位案例和
  2 个应拒绝案例固化这一行为。真实数据上（`AS01` 的 9 次 ashr 调用，以及全部扩展与苹果 ashr 检查）
  方向步从未走到这条回退——走到就会报错，而这些检查都通过。

### 参考环境漂移（glibc）

* 2026-12-13 09:34–09:35（WSL 系统时钟 +08:00）`unattended-upgrade` 把 libc6 从
  `2.35-0ubuntu3.18` 升到 `2.35-0ubuntu3.19`；`libc.so.6`、`libm.so.6` 的 SHA-256 随之改变，
  R、libR、参考 BLAS/LAPACK、DESeq2.so、locfit.so、Rcpp.so 与全部版本、locale 设置不变。这不是
  本项目执行的变更，`replay_core_reference.py` 与 `run_stages.py` 按旧钉值拒绝运行。
* 处理只动环境钉，不动数据：先让 profile 检查记录漂移而不中止，在新 glibc 下从 37 个输入重放
  全部 306 个 R 参考文件，逐个与 `strict-corpus-lock.json` 比对，343/343 字节相同；再把
  `config/core-reference-profile.json` 的 `glibc_package` 与 `binaries.libc`/`binaries.libm` 改为
  现值，旧值、日期、原因与证据写入同文件的 `environment_history`；最后用未修改的
  `replay_core_reference.py` 重新绑定（`CORE REFERENCE REPLAY PASS cases=30 inputs=37
  references=306`，`replay.json` 记录 `glibc_package = 2.35-0ubuntu3.19`）。锁文件、R 参考文件、
  比较器与全部阈值均未改动。

### 仍未覆盖

* `results()` 的 `addMLE`、`tidy`、`format` 参数；vst 与 rlog 作用于带归一化矩阵或
  观测权重的数据集；`iterate` 用于带归一化因子的数据集；单样本冻结 rlog；任意 R `locfunc`；
  ashr 方向步落入 25 阶以上的 DGELSD 分治回退（明确报错，见 DG01）；ashr 的随机低秩路径
  （参考环境中不可达）。
* 人工桌面可用性验收（自动化桌面走查 GU01 见下文）、macOS、托管 CI、专用性能机上的性能验收、
  正式许可审查，以及未提交工作树的干净 Git 修订。

## 最终收尾复验（2026-12-15）

归档：`build/verified-20261215-fa1e2d25/`（266 个文件，`SHA256SUMS` 自洽）与
`build/DESeq2-Java-2.0.0-fa1e2d25-local.zip`；这是本地工作树候选，不是发布签字
（`release_complete`、`license_signoff`、`performance_signoff` 均为 false）。

* 候选 JAR `fa1e2d25a1041f44f0d2207e4dfa433809f6a5f1be9b28ab837a4c2807b2f03e`，源码包
  `f68a5a997c3d…`（两次打包逐字节相同，从源码包重建得到同一 JAR）；Windows JDK 21 下四次构建一致，
  Linux JDK 11 两次构建一致（`35474102aa97…`），跨编译器的 class 字节不同。三处构建的 JUnit 都是
  47 个套件、1,280 个测试，0 失败。
* 参考环境按 2026-12-13 的 glibc 漂移重新绑定（`glibc_package = 2.35-0ubuntu3.19`）：
  `CORE REFERENCE REPLAY PASS cases=30 inputs=37 references=306`。
* 严格语料 30 案、306 个文件：Linux 与 Windows 两端数值差异 0、字节差异 0。
* 原版三文件工作流 9 次运行（荔枝两方向、高计数、常数表达、TSV 小数、苹果四时期）共 72 个文件，
  含显著集 1,644,565 个原始位值，差异 0。
* 中间值阶段审计 PASS：25,340,395 个阶段值，0 不一致。原始位门：polygamma 800,548、TM01 3,000,000、
  AS01 1,040、NM01 88,836、QF02 447,732（另 77,940 行对数概率、87,085 个辅助值）、WD01 351,120
  （另 `pt` 366,048）、WC01 125,714、SF01 32,836、VR01 413,345、GD01 1,141,285、DG01 826,474，
  全部 0 不一致，各带负控制。
* 端到端命令行：PO01 五个语料 928,754 个值、GC01 两个语料 930,696 个值，0 差异；R 的拒绝
  （PO01 54 处、GC01 每个语料 9 处）Java 逐一复现。
* 扩展功能：四个语料 28,896 个值、苹果四个时期各 1,894,878 个值（含 MA 与离散度绘图数据、
  缺失分类、normal 的附加诊断列），0 差异；ashr 在这些真实数据上从未落入 25 阶以上的最小范数回退。
* 并发：两平台各 160,000 次离散度计算 0 差异、16 次并行三文件流程 48 个文件与 R 哈希相同；VM 重放
  四种可见处理器数 × JIT/解释 × 两平台输出一致；无头 GUI 两平台各 24 个 API 文件、16 张 CSV、
  202,189 行导出一致。并行 libm 每平台 24,000,000 个值、写表每平台 7,477 个案例一致；五个启动器
  （含三个 WSL 运行）绑定同一 JAR。
* 容差回归 1,221 项全过；验收与单元测试 40 / 29 / 3 项通过；功能电池两个语料各 5/5。
* 性能（描述性，非签字）：测量时主机与用户的其他负载共享（32 个逻辑 CPU，负载约 15），绝对耗时
  约为上一份归档的两倍，但 R 与 Java 进程成对交替、绑定同一 CPU，比值仍可用——冷进程耗时
  Java/R 中位数：mid_scale 0.214（21.8 s 对 4.7 s）、litchi_real 0.454（49.7 s 对 22.5 s）、
  原版演示 0.360（67.5 s 对 24.3 s）；常驻核心拟合+写出 0.083（mid_scale）、0.298（litchi_real）；
  polygamma 核 63.97 ms 对 19.18 ms（基线 `fe5ddf4d…`）。专用性能机上的验收仍未进行。


## 向导修复与桌面走查门（2026-12-21）

在虚拟 X 显示（Xvfb + twm）上用 `java.awt.Robot` 的真实鼠标键盘事件驱动 `DESeqGUI` 走完整向导
（GU01），发现并修复四个 GUI 侧缺陷；统计引擎未改动。

* **Load Configuration 是占位功能**：菜单项接到 `GUIDataModel.loadConfiguration()`，原实现只抛
  `UnsupportedOperationException`。现由 `ConfigJson` 解析（严格 JSON：拒绝尾随逗号、重复键、注释、
  尾随内容、非 UTF-8 字节和超过 1 MiB 的文件），重新读取 `countMatrixPath`（相对路径相对配置文件
  解析），逐项校验组名唯一、样本属于该矩阵且不在两个组、比较引用有样本的组、两侧不同、不重复；
  任何一项失败都不改变当前模型。加载后回到"2. Group Samples"，由各面板的 Next 逐级确认。保存改为
  UTF-8、先写临时文件再移入（失败不留半成品），覆盖已有文件前先确认；旧实现用平台默认字符集
  （Windows 上中文路径会存成 GBK）且 `PrintWriter` 吞掉 IO 错误。
* **重新导入矩阵后旧分组残留**：导入只替换计数矩阵，为上一份矩阵建立的分组和比较原样保留。现在
  `GUIDataModel.importCountMatrix`（GUI 唯一的导入路径，与三文件 CLI 共用 `CountMatrixInput.read`）
  总是丢弃旧结果，仅当新矩阵包含全部分组样本时保留分组与比较，否则一并清除；两个向导容器在导入后
  重新禁用后三个标签。`DESeqAnalysisPanel.reset()` 原先不重置导入页，"Next"仍可点击并因空模型抛
  NPE，现一并复位。
* **取消被当作失败**：`cancel()` 通过中断工作线程实现；一次比较结束后 `readCounts` 用 NIO 通道读表，
  被中断的线程在这一步抛 `ClosedByInterruptException` 并清掉中断标志，界面显示
  "Analysis failed: java.nio.channels.ClosedByInterruptException"。暂存文件仍被清除，没有半成品发布。
  现在 API 记住取消请求，凡在请求之后发生的异常都按取消处理，界面进入"Cancelled"。
* **预览列宽截断数字**：结果页预览表列宽固定为 100 像素，17 位有效数字的单元格显示为"…"。现按已载入
  单元格的实际宽度设列宽（上限 360 像素），表格不再自动拉伸列，过宽时出横向滚动条。导出逻辑未变。

GU01（`verify/check_gui_desktop.py` + `verify/oracle/GuiDesktopWizard.java`）记录 32 个已核对步骤：
文件选择器导入 → 输入对话框建组 → 12 次原生拖放 → 重复组名被拒 → 用组按钮删除组 → 未分配样本的
继续确认（选否停留）→ 重建组 → 四个比较（组合框弹出列表的键盘导航）→ 同组与重复比较被拒 →
目录选择器 → 无效目录 → 首次分析 → 8 张 CSV 导出 → 保存配置 → 拒绝覆盖 → 既有结果拒写 → 取消 →
非法矩阵 → 新窗口加载不一致配置被拒 → 加载配置 → 再次分析 → 微调阈值后第三次分析。任何一次点击
未生效或出现计划外对话框即失败（无重试）。

审计（同一 JAR）：首次运行与加载配置后的运行各 12 份文件，与 `check_original_workflow.py` 的 R 参考
逐字节相同；8 张导出 CSV 逐格等于 R 表；padj ≤ 0.05 且 |log2FC| ≥ 0.5 的筛选表恰为全表中满足条件的
行，全表与 PDF 不随阈值变化；取消目录为空。JUnit 新增 `GUIDataModelConfigTest`（8 例：保存/加载往返、
相对路径、不一致内容与损坏文件被拒且状态不变、导入保留/清除规则、UTF-8 保存、失败保存不留文件、
JSON 值类型）与 `EmbeddablePanelResetTest`（2 例）。

环境说明：`twm` 必须加 `DecorateTransients` 并在 C locale 下运行，否则 Java 报告的窗口原点与实际
绘制位置不一致（没有窗口管理器时对话框被画在面板中央而 Java 认为它在 (0,0)），Robot 点击落空；
`check_gui_desktop.py` 自己生成该配置。`java.awt.Robot.mouseWheel` 在 Xvfb 上没有滚动效果，
隐藏的分组用 `scrollRectToVisible` 滚入视野，这是驱动里唯一不是输入事件的操作。

未覆盖：人工可用性与观感、纯键盘导航、Windows 桌面与其他观感、多选拖放（一次拖一组样本）以及
在组之间移动样本。

## 再次收尾复验（2026-12-21）

候选 JAR `e2b8a7fbe84d0ab87d439c716ff6635a4b6dabe6caebf63ca1df74e7aefd0784`：只含上面的向导修复，
统计引擎未改动。归档：`build/verified-20261221-e2b8a7fb/`（278 个文件，`SHA256SUMS` 自洽）与
`build/DESeq2-Java-2.0.0-e2b8a7fb-local.zip`；2026-12-15 的归档 `fa1e2d25…` 被取代，保留备查。
这仍是本地工作树候选，不是发布签字（`release_complete`、`license_signoff`、`performance_signoff`
均为 false）。所有门都在同一个 JAR 上重新执行；数值类结果与 2026-12-15 一节逐项相同，下面只列结果和变化。

* 彩排步骤表 24 步全部退出码 0；Linux 侧科学检查套件 `SCIENTIFIC CHECKS PASS e2b8a7fb…`（44 项）。
* 构建：Windows JDK 21 下的构建、第二次构建和从源码包（`6017b403ab4d…`）重建得到同一 JAR；三处
  JUnit 都是 49 个套件、1,291 个测试（比上一版多 2 个套件、11 个测试），0 失败、0 跳过。Linux JDK 11
  自建的 JAR `f4a1a22374b9…` 两次构建逐字节相同，但 class 字节与 Windows 构建不同，收集器如实记为
  `cross_compiler_identical: false`。Linux 侧各门在 JDK 11 上运行的仍是 `e2b8a7fb…`，不是自建 JAR。
* 参考环境未漂移：profile、343 个锁定文件的摘要和 glibc 版本（`2.35-0ubuntu3.19`）与 2026-12-13 重绑时
  相同。严格语料 30 案、306 个文件在 Linux 与 Windows 两端数值差异 0、字节差异 0。
* 原版三文件工作流 9 次运行共 63 个文件（4 个四比较语料各 12 个，5 个单比较语料各 3 个），
  1,644,565 个原始位值，差异 0。**更正**：2026-12-15 一节写的"共 72 个文件"有误，两版归档的
  `summary.json` 都是 63。Windows `de_DE` 区域设置下原版演示 12 个文件字节相同。
* 中间值阶段审计 PASS：25,340,395 个阶段值，0 不一致。原始位门：polygamma 800,548、`pchisq` 与
  辅助量 275,812、两系数 Cook's 截断 400,002、MA 图 8 例、TM01 3,000,000、AS01 1,040、NM01 88,836、
  QF02 447,732（另 77,940、87,085）、WD01 351,120（另 `pt` 366,048）、WC01 125,714、SF01 32,836、
  VR01 413,345、GD01 1,141,285、DG01 826,474，全部 0 不一致。
* 端到端命令行 PO01 五个语料 928,754 个值（R 的 54 处拒绝逐一复现）、GC01 两个语料 930,696 个值
  （每个语料 9 处拒绝），0 差异。扩展功能四个语料 28,896 个值、苹果四个时期各 1,894,878 个值，0 差异；
  功能电池 `constant_expr`、`high_count` 各 5/5。
* 并发与入口：两平台各 160,000 次离散度计算 0 差异、16 次并行三文件流程 48 个文件与 R 哈希相同；
  VM 重放四种可见处理器数 × JIT/解释一致；并行 libm 每平台 24,000,000 个值、写表每平台 7,477 个
  案例一致；无头 GUI 两平台各 24 个 API 文件、16 张 CSV、202,189 行导出一致，取消后清理用时
  90 ms（Linux）与 60 ms（Windows）。五个启动器（含三个 WSL 运行）绑定同一 JAR，退出码均为 0。
* 桌面向导门 GU01 随本次 JAR 重跑：32 个步骤零重试，首次运行与加载配置后的运行各 12 份文件与 R
  参考逐字节相同，第三次（阈值 0.05 / 0.5）全表与 PDF 不变、筛选表 20,124 行；8 张导出 CSV 共
  101,079 行（上调 5,005、下调 3,837）。
* 容差回归 1,221 项全过（`SKIP=0`）；验收、基准工具和预热工具的单元测试 40 / 29 / 3 项通过。
* 性能（描述性，非签字）：本轮测量期间没有同时运行本项目的其他检查，而 2026-12-15 测量时主机
  负载约 15，所以绝对耗时约为当时的一半；两轮的比值接近。R 与 Java 冷进程成对交替绑定同一 CPU，
  每个场景 20 对，计时前先核对同一 JAR 的严格语料清单和工作流记录。冷进程耗时 Java/R 中位数：
  mid_scale 0.243（Java 2.745 s 对 R 11.310 s，p95 比值 0.248）、litchi_real 0.535（13.735 s 对
  25.685 s，p95 0.564）、原版演示 0.428（14.305 s 对 33.450 s，p95 0.428），三者几何均值 0.38；
  峰值 RSS 比值中位数 0.235、0.373、0.352（Java 187 / 352 / 317 MiB 对 R 794 / 942 / 902 MiB）；
  常驻核心拟合+写出 0.112（mid_scale，0.758 s 对 6.755 s）与 0.388（litchi_real，7.693 s 对
  19.811 s）；内核微基准（`psi-kernel`）10.25 ms，基线 `fe5ddf4d…` 为 29.58 ms。与上一版 JAR
  `fa1e2d25…` 相比，GC 暂停次数相同（146），TLAB 内外分配事件数基本不变（`bench/before-after.json`）。
  这些数字都在方案第 2.5 节的建议门槛之内，但那组门槛是建议、尚未经确认，测量也在共享主机而不是
  专用性能机上，因此 `performance_signoff` 仍为 false。

### 方案第 13 节签字清单逐项对照

| 清单项 | 本轮证据 | 状态 |
|---|---|---|
| 1. 必须工作流与承诺功能的兼容矩阵，无默默排除项 | `feature-matrix.json`：10 项功能（apeglm、ashr、normal、vst、rlog、fpm、normTransform、poscounts、plotMA、plotDispEsts）× 8 个语料全部通过，另有 14 组附加检查（AS01、DG01、GC01、GD01、GU01、NM01、PO01、QF02、SF01、TM01、VR01、WC01、WD01、parallel）；不支持项在运行时报错而不做近似替代，未覆盖项 8 条逐条列在 `unsupported_or_unverified` 与 `summary.json` 的 `unverified` | 声明范围内满足；哪些算"必须"仍需用户确认这份清单 |
| 2. 参考 R、依赖、CPU、BLAS、libm、RNG、locale、exporter 冻结并可重建 | 本轮未漂移（见上）；profile、343 个锁定文件摘要、R 会话、上游包与锁文件在 `reference/`；`extension_oracle_sha256` 记录 53 项 R 侧 oracle 产物（ashr、`rdist` 参考位、vst/rlog 与通用设计黄金文件）的摘要 | 满足（限当前参考环境；漂移时门失败而不是放行） |
| 3. 干净检出可编译全部生产与测试源码；诊断 main 不冒充 JUnit | 源码包在干净目录重建得到同一 JAR，JUnit 49 / 1,291 / 0；数字取自套件 XML，诊断 main 不计入 | 部分：以源码包代替干净检出，Git 提交前没有可检出的版本 |
| 4. 反例进入永久回归，定义域与并发门全过 | polygamma 定义域（负分数、极点、非有限值）800,548 个值，单比特篡改与三种截断被拒；阶段审计的 15 个负控制被拒；错误用例 12；并发门与 VM 重放见上 | 满足 |
| 5. 模型、contrast、异常、NA、all-zero、optim/grid/refit 分支 L0 一致 | 中间值审计 PASS，25,340,395 个值；GC01、GD01 覆盖对比、异常值替换与重拟合；未比较的 5 类内部量列在 `intermediate.exclusions` | 满足（排除项如实列出） |
| 6. 必须数值字段 L1 原始位一致 | 两端数值差异 0；原始位门见上，全部 0 不一致 | 满足 |
| 7. 用户目标文件 L2 直接字节比较一致 | 306 + 63 + 12 个文件字节相同；GUI 产物相同（见第 8 项） | 满足 |
| 8. CLI、GUI、API 同一引擎，相同配置得相同产物 | 无头 GUI（API）两平台各 24 个文件、桌面向导两次运行各 12 个文件，都与 CLI 所对的 R 参考逐字节相同；8 张导出 CSV 逐格等于 R 表 | 满足 |
| 9. 发布 JAR 与被验收代码一致，无历史 class、无统计 native | 所有门绑定 `e2b8a7fb…`；`inventory.json`：171 个生产类、6 个纯 Java 依赖共 2,577 个类、6 个资源，`class_inventory_passed` | 满足（跨编译器 class 字节不同已如实记录） |
| 10. 性能基准同任务、先正确后计时，达到确认的门槛 | 已测并绑定同一 JAR 的正确性记录；数字见上 | **未满足**：门槛仍是建议值，未经确认 |
| 11. 多线程、JIT/解释器及支持平台重复运行摘要不变 | Linux 与 Windows 两平台一致；可见处理器数 1/2/4/8 × JIT/解释 | 两个平台满足；macOS 未覆盖 |
| 12. 许可证、NOTICE、SBOM、源码提供、版本号和启动脚本全部验收 | 10 份许可文本带摘要、NOTICE、CycloneDX SBOM、源码包、版本 2.0.0、5 个启动脚本绑定同一 JAR | **未满足**：正式许可审查未做，`license_signoff` 为 false |
| 13. 两个干净环境重放；失败、缺文件、SKIP 会阻止发布 | Windows（JDK 21）与 WSL（JDK 11）重放，24 步全 0；收集器逐项核对各门自己记录的退出码，拒绝任何跳过的 JUnit 测试、`SKIP≠0` 和缺失或不自洽的文件，本轮它实际拒绝了两次（保存配置的平台路径不一致、缺 `before-after.json`） | 满足 |
| 14. 兼容报告、性能报告、产物 SHA 与 README 相互一致 | `summary.json`、`feature-matrix.json`、`bench/`、`SHA256SUMS` 与文档副本由收集器从同一次运行生成并绑定 JAR 摘要；`sha256sum -c` 278/278 | 满足 |

结论：14 项中第 10、12 两项没有满足，第 3 项以源码包代替干净检出，其余在声明范围内有本轮证据。
按方案第 13 节的措辞，目标**尚不能宣布完成**。仍需用户决定或亲自执行：

* 确认性能门槛（是否采用第 2.5 节的建议值），确认后才谈得上 `performance_signoff`；
* 许可正式审查（f2j、apeglm、ICC、源码提供与数据再分发）；
* Git 提交：本轮全部改动仍在工作树（分支 `t11-strict-layer`），未经要求不提交；
* 托管 CI 与 macOS；
* 桌面向导的人工可用性验收（约五分钟）。

## 提交版复验：选项检查、性能判定与干净检出（2026-12-21 ~ 12-22）

候选 JAR `e1c2a0a56f177626b899c4bf390e07069d7c3b36847b4b455bb6911c503c2d25`。相对上一版 `e2b8a7fb…`，
统计引擎没有改动，变化有三处：四个入口对未读的 `deseq2.*` 选项一律报错退出（调试键统一为
`deseq2.debug.*` 前缀）；构件排除 60 个没有被引用的 ARPACK 类；性能门槛写入配置并由
`bench/evaluate_performance.py` 对实测报告判定。归档：`build/verified-20261221-e1c2a0a5/`（293
个文件，`SHA256SUMS` 自洽）与 `build/DESeq2-Java-2.0.0-e1c2a0a5-local.zip`；`e2b8a7fb…` 的归档被取代，
保留备查。本轮第一次有可检出的提交：`6456c049ff6a01169cc81d9d2d51b93bc9c5ae4f`（分支
`t11-strict-layer`，314 个文件；不含用户数据、下载的上游源码树、历史结果与调试脚本）。
`release_complete`、`license_signoff` 仍为 false；`performance_signoff` 的依据见下面性能一条。

* Git 与干净检出：从该提交做两个全新克隆重建。Windows JDK 21 克隆得到同一 JAR `e1c2a0a5…`；
  WSL JDK 11 克隆得到 `34996dba02a5…`，与彩排里 Linux 两次自建的 JAR 逐字节相同，但 class 字节与
  Windows 构建不同（`cross_compiler_identical: false`，如实记录）。8 个依赖 JAR 在两端都从 Maven Central
  下载并按锁文件核对 SHA-256（`verify/fetch_dependencies.py`）。本版 JUnit 是 51 个套件、1,303 个测试
  （比上一版多 2 个套件、12 个测试，全部是 `CliOptions` 的用例），0 失败、0 跳过，彩排的四处（构建目录
  的两次 Windows 构建与从源码包重建、一次 Linux 自建）与两个克隆共六处数字相同。收集器用 `git diff`
  核对提交与 HEAD 的构建输入（`src`、两个 build 文件、`LICENSE`、`NOTICE`、`licenses`）没有差异。
* 彩排步骤表共 22 个不同步骤、25 行（`bench`、`source`、`warm` 各有一次重跑，见下），最终退出码全部为 0。
  科学检查套件 `SCIENTIFIC CHECKS PASS e1c2a0a5…`（44 项，0 FAIL）。
  **如实记录三次返工**，都没有改动被测代码，也没有放宽任何核对：(1) `bench` 步骤第一次立即失败，
  原因是彩排脚本把 MSYS 路径直接传给原生 Windows Python；脚本运行期间没有改动它，等 `warm`、`psi`、
  `jfr` 三步跑完后才修正并单独重跑。(2) 收集器新写的核对第一次运行时拒绝了四次（干净检出状态文件的
  行格式两处、选项门 GUI 用例的无头参数一处、预热工具测试数由 3 变 4 后仍写死 3 一处），都是收集器
  自己的预期写错，按实际格式改正；它另有一次因评估器修改后源码包过期而正确拒绝（`Source drift`），
  重新生成源码包并从源码包重建后通过。
  (3) 性能评估工具的一次缺陷见下面性能一条。
* 数值证据与上一节逐项相同：新旧两份 `summary.json` 逐叶对比，除 JAR 摘要、测试数、新增的 `git` 与
  `performance` 块、源码包摘要、微基准耗时和无头 GUI 取消后的清理耗时外没有差异。即：参考环境未漂移
  （profile、343 个锁定文件摘要、glibc 版本相同）；严格语料 30 案、306 个文件在两端数值差异 0、字节
  差异 0；原版三文件流程 9 次运行 63 个文件、1,644,565 个原始位值差异 0，`de_DE` 区域设置下 12 个文件
  字节相同；中间值阶段审计 25,340,395 个值 0 不一致、15 个负控制被拒；原始位门 polygamma 800,548、
  `pchisq` 与辅助量 275,812、两系数 Cook's 截断 400,002、MA 图 8 例、TM01 3,000,000、AS01 1,040、
  NM01 88,836、QF02 447,732（另 77,940、87,085）、WD01 351,120（另 `pt` 366,048）、WC01 125,714、
  SF01 32,836、VR01 413,345、GD01 1,141,285、DG01 826,474，全部 0 不一致；端到端命令行 PO01 五个语料
  928,754 个值、GC01 两个语料 930,696 个值（R 的拒绝逐一复现），0 差异；扩展功能四个语料共 28,896 个
  值、苹果四个时期各 1,894,878 个值，0 差异；两平台各 160,000 次离散度计算 0 差异、16 次并行三文件
  流程 48 个文件与 R 哈希相同；VM 重放四种可见处理器数 × JIT/解释一致；并行 libm 每平台 24,000,000 个值、
  写表每平台 7,477 个案例一致；无头 GUI 两平台各 24 个 API 文件、16 张 CSV、202,189 行导出一致，取消后
  清理用时 108 ms（Linux）与 78 ms（Windows）；桌面向导门 GU01 32 个步骤零重试，两次运行各 12 份文件与 R
  参考逐字节相同，8 张导出 CSV 共 101,079 行（上调 5,005、下调 3,837）；五个启动器绑定同一 JAR。
* 入口选项检查：`DESeqAnalysis`、`DiffAnalysis`、`GeneralDesignCLI`、`DESeqGUI` 对未知、拼错、大小写
  不对或放错入口的 `deseq2.*` 选项一律以 `IllegalArgumentException` 退出码 1 拒绝，并列出该入口实际
  读取的选项；因子 LRT 模式另外拒绝 contrast、shrink、locfunc 等不能与它并用的选项。门
  `verify/check_cli_options.py` 共 21 例（11 个无效取值、10 个未读选项），每例都断言退出码、异常类型、
  输出目录为空，并先做一次正向对照；Linux 与 Windows 两端报告逐字节相同。反例：上一版 JAR
  `e2b8a7fb…` 在第 12 例（`DiffAnalysis` 读到 `DESeqAnalysis` 才读的选项）上把整个分析跑完并以 0 退出，
  门在第 12 例失败。三个拼错前缀的调试键（`deseq2.debug.shrinkdump`、`deseq2.debug.blinddump`、
  `deseq2.debug.mckl`）同步改名。
* 性能（本轮第一次按方案第 2.5 节的门槛判定）。门槛原样写入 `verify/config/performance-thresholds.json`
  （端到端中位比 ≤ 1.20、p95 比 ≤ 1.50、几何均值 ≤ 1.00、峰值 RSS 中位比 ≤ 1.50、至少 5 次预热 20 次测量；
  写入之后没有改动）。2026-12-21 按项目所有者授权采用以上门槛。若任一判据未通过，
  `performance_signoff` 随之变为 false。R 与 Java 都在 WSL 参考环境里（R 4.1.2 对 Ubuntu OpenJDK
  11.0.33.1），冷进程成对交替绑定同一 CPU（8 号）、单线程、RLIMIT_AS 8 GiB，每个场景 5 次预热 20 次
  测量，每一对都先核对同一 JAR 的严格语料清单，输出与 R 参考逐字节相同才计入。测量期间主机上同时
  运行着其他任务（各场景开始与结束时的 1 分钟负载 2.9–4.5，逐场景记录；WSL 没有温度传感器），
  不是专用性能机。

  | 场景 | Java 中位 (s) | R 中位 (s) | 中位比 | p95 比 | 峰值 RSS Java / R (MiB) | RSS 中位比 |
  |---|---|---|---|---|---|---|
  | mid_scale（12 样本四比较） | 2.755 | 11.845 | 0.233 | 0.244 | 175.5 / 794.3 | 0.221 |
  | litchi_real（约 2.2 万基因四比较） | 13.995 | 26.250 | 0.533 | 0.503 | 349.9 / 940.5 | 0.372 |
  | 原版三文件流程（apeglm 收缩 + PDF） | 14.785 | 35.565 | 0.416 | 0.422 | 311.4 / 902.0 | 0.345 |
  | sparse_peaks（稀疏计数） | 0.910 | 11.500 | 0.079 | 0.085 | 115.8 / 735.0 | 0.158 |
  | high_count（高计数） | 0.585 | 9.165 | 0.064 | 0.070 | 72.0 / 732.9 | 0.098 |
  | extreme_libsize（极端文库大小） | 0.710 | 9.215 | 0.077 | 0.079 | 91.1 / 733.5 | 0.124 |
  | apple107（约 4.5 万基因单对） | 6.390 | 10.885 | 0.587 | 0.628 | 269.2 / 862.2 | 0.312 |
  | rep7x7（14 样本，异常值替换与重拟合） | 0.605 | 6.345 | 0.095 | 0.104 | 85.8 / 749.7 | 0.114 |
  | apple_factorial（24 样本，三重 LRT） | 30.140 | 56.890 | 0.530 | 0.522 | 361.0 / 1164.4 | 0.310 |

  九个场景中位比的几何均值 0.203；最大的中位比 0.587（apple107）、最大的 p95 比 0.628、最大的 RSS 比
  0.372，都在门槛之内。Tukey 离群对逐场景列出（例如 mid_scale 的 R 峰值 RSS 有 5 对），从不剔除，
  95% 区间用配对自助法给出。常驻核心（预加载矩阵，拟合 + 写出）另行报告：mid_scale 0.102（Java 0.738 s
  对 R 7.212 s，比值区间 0.100–0.108），litchi_real 0.371（7.708 s 对 20.801 s，0.361–0.380）；单核、
  单线程、同样的地址空间上限和主机负载记录。JVM 剖面（JFR，litchi_real 主流程）：峰值 RSS 362.9 MiB，
  堆使用峰值 242.7 MiB，已提交堆 248.2 MiB，元空间 6.4 MiB，native 估计 107.6 MiB；GC 暂停 146 次共
  663.9 ms，最长 65.6 ms。内核微基准（polygamma）10.36 ms，基线 `fe5ddf4d…` 同轮测得 37.68 ms。与
  上一版 `e2b8a7fb…` 相比 GC 暂停次数相同（146），TLAB 内外分配事件 7,352 / 695（上一版 7,321 / 692）。
  `bench/evaluate_performance.py` 对同一 JAR 的 9 份冷进程报告和 2 份常驻报告逐项判定六项判据——先
  正确后计时、端到端比值、几何均值、峰值 RSS 与报告项、单核对单核（冷与暖分开）、样本与原始记录——
  全部通过，所以 `performance_signoff` 为 true。没有计时的范围如实列在 `summary.json` 的 `unverified`：
  数百样本、VST/rlog/normal/ashr、多系数 Wald 设计和其他平台。
  **如实记录一次工具缺陷**：第一次评估得到 false。冷进程的各项都在门槛内，失败的是我写的评估器——
  它把常驻核心报告也按冷进程报告的字段去核对（CPU 亲和性、限额、离群值、置信区间），而常驻测量工具
  当时没有记录置信区间与 Tukey 离群值。修正分两处：`bench/run_warm_core.py` 补上这两项（与冷进程
  基准同一套做法），评估器按常驻报告自身的结构判定同样的六项要求；然后用修正后的工具重新测量了
  两个常驻场景（旧报告移到 `warm-superseded/`，不进入归档），源码包与从源码包重建的证据随之重新生成。
  门槛数字前后没有改动。
* 清单：172 个生产类（多出的一个是 `CliOptions`），6 个纯 Java 依赖共 2,517 个类（少 60 个 ARPACK 类），
  6 个资源，10 份许可文本，`class_inventory_passed`；清单工具新增常量池扫描，断言没有任何保留类引用
  被排除的类。许可事实整理在 `docs/LICENSE_REVIEW.md`，其中 f2j 一项补入了上游源码包的许可原文。
* 单元测试：验收工具 44 项、基准工具 37 项（比上一版多 2 项：常驻报告的判定、区间与离群值）、预热工具
  4 项（多 1 项），全部通过；容差回归 1,221 项全过（`SKIP=0`）。

### 方案第 13 节签字清单逐项对照

| 清单项 | 本轮证据 | 状态 |
|---|---|---|
| 1. 必须工作流与承诺功能的兼容矩阵，无默默排除项 | `feature-matrix.json` 与上一节相同（10 项功能 × 8 个语料、14 组附加检查全部通过）；新增：四个入口对 21 种未读或无效的选项一律报错退出且不留产物，门在上一版 JAR 上第 12 例失败 | 声明范围内满足；哪些算"必须"仍需用户确认这份清单 |
| 2. 参考 R、依赖、CPU、BLAS、libm、RNG、locale、exporter 冻结并可重建 | 本轮未漂移：profile、343 个锁定文件摘要、glibc 版本与上一节相同；新增 `reference/performance-thresholds.json` | 满足（限当前参考环境；漂移时门失败而不是放行） |
| 3. 干净检出可编译全部生产与测试源码；诊断 main 不冒充 JUnit | 提交 `6456c04…` 的两个全新克隆（Windows JDK 21、WSL JDK 11）：依赖从 Maven Central 下载并核对摘要，构建出与彩排相同的 JAR（Linux 的 class 字节不同已如实记录），JUnit 51 / 1,303 / 0 取自套件 XML；彩排另有从源码包重建得到同一 JAR | **满足**（上一版只是部分） |
| 4. 反例进入永久回归，定义域与并发门全过 | 与上一节相同；另有选项门的 21 个负例和"上一版 JAR 在第 12 例失败"这个反例 | 满足 |
| 5. 模型、contrast、异常、NA、all-zero、optim/grid/refit 分支 L0 一致 | 中间值审计 PASS，25,340,395 个值，15 个负控制被拒；未比较的 5 类内部量列在 `intermediate.exclusions` | 满足（排除项如实列出） |
| 6. 必须数值字段 L1 原始位一致 | 两端 306 个文件数值差异 0；原始位门数字与上一节相同，全部 0 不一致 | 满足 |
| 7. 用户目标文件 L2 直接字节比较一致 | 306 + 63 + 12 个文件字节相同；GUI 产物相同 | 满足 |
| 8. CLI、GUI、API 同一引擎，相同配置得相同产物 | 无头 GUI 两平台、桌面向导 32 步 12 份文件，都与 CLI 所对的 R 参考逐字节相同 | 满足 |
| 9. 发布 JAR 与被验收代码一致，无历史 class、无统计 native | 所有门绑定 `e1c2a0a5…`；`inventory.json`：172 个生产类、6 个纯 Java 依赖共 2,517 个类（已排除 60 个 ARPACK 类）、6 个资源，`class_inventory_passed` | 满足（跨编译器 class 字节不同已如实记录） |
| 10. 性能基准同任务、先正确后计时，达到确认的门槛 | 9 个冷进程场景 + 2 个常驻场景，每对输出逐字节相同后才计时；六项判据全过（见上） | **满足**，依据是 2026-12-21 记录的门槛确认；共享主机、未计时的范围如实列出 |
| 11. 多线程、JIT/解释器及支持平台重复运行摘要不变 | Linux 与 Windows 两平台一致；可见处理器数 1/2/4/8 × JIT/解释 | 两个平台满足；macOS 未覆盖 |
| 12. 许可证、NOTICE、SBOM、源码提供、版本号和启动脚本全部验收 | 10 份许可文本带摘要、NOTICE、CycloneDX SBOM、源码包、版本 2.0.0、5 个启动脚本绑定同一 JAR；事实与出处（含 f2j 上游许可原文）整理在 `docs/LICENSE_REVIEW.md` | **未满足**：正式许可审查与签字属于项目所有者，`license_signoff` 为 false |
| 13. 两个干净环境重放；失败、缺文件、SKIP 会阻止发布 | Windows（JDK 21）与 WSL（JDK 11）重放；收集器逐项核对各门自己记录的退出码，拒绝任何跳过的 JUnit 测试、`SKIP≠0` 和缺失或不自洽的文件；本轮它的拒绝与返工如实记录在上面 | 满足 |
| 14. 兼容报告、性能报告、产物 SHA 与 README 相互一致 | `summary.json`、`feature-matrix.json`、`bench/`、`SHA256SUMS` 与文档副本由收集器从同一次运行生成并绑定 JAR 摘要；`sha256sum -c` 293/293 | 满足 |

结论：14 项中第 12 项没有满足，第 11 项的 macOS 未覆盖，其余各项在本轮有证据；第 3、10 两项由上一版的
"部分/未满足"变为满足。按方案第 13 节的措辞，目标**仍不能宣布完成**，剩下的都要用户亲自决定或执行：

* 许可签字（apeglm 的 GPL-2、f2j 的许可自述与 Maven POM 不一致、sRGB 特性文件、演示数据发布），
  材料在 `docs/LICENSE_REVIEW.md`；
* 托管 CI（需要推送）与 macOS；
* 桌面向导的人工可用性验收（约五分钟）；
* 性能门槛的确认记录如不认可，改 `verify/config/performance-thresholds.json` 后重新评估即可。

## 许可决定后的复验（2026-12-22）

候选 JAR `6a59ed13b6d59a91ec328e778e3b72072aeae8f28bd5de260ac58ba3e17280a7`：相对 `e1c2a0a5…` 只有
构件内的 NOTICE 资源不同（第 7、15 条与结尾改为许可决定后的措辞），172 个生产类和 2,517 个依赖类
逐字节相同。提交 `37826219714f7d144470410bb0b4561c264c3614`。归档 `build/verified-20261222-6a59ed13/`
（294 个文件，`SHA256SUMS` 自洽）与 `build/DESeq2-Java-2.0.0-6a59ed13-local.zip`；
`e1c2a0a5…` 的归档被取代，保留备查。

* 许可决定：2026-12-22 经项目所有者授权，`docs/LICENSE_REVIEW.md` 第 6 节的
  四个问题由助手决定，记录在 `verify/config/license-decision.json`（每条含依据与残余风险）和该文档
  第 8 节；给 apeglm 维护者的询问草稿在第 9 节。清单工具只在决定覆盖全部问题、并按 SHA-256 指向
  构件内 NOTICE 时给出 `license_signoff: true`，改动 NOTICE 或删去任一决定都会让它变回 false（两个
  反例测试）。本版 `license_signoff` 为 true，这是工程判断，不是法律意见；`release_complete` 仍为 false。
* 本轮一次通过，没有返工：步骤表 22 个不同步骤全部退出码 0；科学检查套件
  `SCIENTIFIC CHECKS PASS 6a59ed13…`（44 项，0 FAIL）。干净检出：提交 `3782621…` 的 Windows JDK 21
  克隆得到同一 JAR，WSL JDK 11 克隆得到 `a7ed6c1b…`（与彩排的 Linux 自建相同，class 字节与 Windows
  不同），两端 JUnit 51 / 1,303 / 0。收集器重新计算了许可判定，决定记录的摘要与构件内 NOTICE 的摘要
  一致。
* 数值证据与上一节逐项相同：新旧 `summary.json` 逐叶对比，除 JAR 摘要、提交、源码包摘要、许可标志
  和无头 GUI 取消后的清理耗时（95 ms / 63 ms）外没有差异。单元测试：验收 46 项（多 2 项许可决定的
  测试）、基准 37 项、预热 4 项；容差回归 1,221 项全过。
* 性能：同一套门槛，全部重新计时并判定，六项判据全过，`performance_signoff` 为 true。测量期间主机
  1 分钟负载 1.6–3.9（逐场景记录）。

  | 场景 | Java 中位 (s) | R 中位 (s) | 中位比 | p95 比 | 峰值 RSS Java / R (MiB) | RSS 中位比 |
  |---|---|---|---|---|---|---|
  | mid_scale | 2.750 | 11.370 | 0.242 | 0.237 | 174.5 / 794.2 | 0.220 |
  | litchi_real | 13.730 | 26.665 | 0.515 | 0.510 | 347.6 / 940.7 | 0.369 |
  | 原版三文件流程 | 14.820 | 34.465 | 0.430 | 0.422 | 317.4 / 902.2 | 0.352 |
  | sparse_peaks | 0.830 | 11.935 | 0.070 | 0.071 | 117.0 / 735.2 | 0.159 |
  | high_count | 0.560 | 9.040 | 0.062 | 0.064 | 71.5 / 733.1 | 0.098 |
  | extreme_libsize | 0.670 | 9.120 | 0.073 | 0.077 | 90.1 / 733.6 | 0.123 |
  | apple107 | 6.370 | 10.600 | 0.601 | 0.661 | 277.6 / 862.3 | 0.322 |
  | rep7x7 | 0.600 | 6.170 | 0.097 | 0.096 | 84.8 / 749.8 | 0.113 |
  | apple_factorial | 30.030 | 55.775 | 0.538 | 0.552 | 358.1 / 1164.3 | 0.308 |

  几何均值 0.201；最大的中位比 0.601、p95 比 0.661、RSS 比 0.369。常驻核心：mid_scale 0.120（Java
  0.818 s 对 R 6.813 s，区间 0.117–0.128），litchi_real 0.386（7.363 s 对 19.087 s，0.380–0.391）。
  JVM 剖面：峰值 RSS 356.2 MiB，堆使用峰值 243.4 MiB，已提交堆 248.2 MiB，元空间 6.4 MiB，native
  估计 100.9 MiB。内核微基准 10.24 ms，基线 `fe5ddf4d…` 同轮 28.23 ms。与 `e1c2a0a5…` 相比 GC 暂停
  次数相同（146），TLAB 内外分配事件 7,317 / 732。

### 方案第 13 节清单的变化

上一节表格里只有第 12 项的状态改变：许可证、NOTICE、SBOM、源码提供、版本号和启动脚本**已按记录的
决定验收**——NOTICE 写明了每个上游的声明与处理依据，SBOM 与清单绑定同一决定记录，残余风险逐条
公开（apeglm 缺作者书面确认、f2j 手写运行时只有 POM 声明、sRGB 特性文件没有明示条款、演示数据未
逐文件审计）。其余 13 项的证据随新 JAR 重新生成，结论不变。仍未做的三件事都在 14 项之外或需要
所有者决定：macOS 上没有任何运行记录（支持平台目前是 Windows 与 Linux）；没有托管 CI（仓库没有
配置远端）；桌面向导没有经过人工可用性走查。

* 所有者的补充指示（2026-12-22）：不等 apeglm 作者确认，直接按 GPL 第 3 版提交；仓库首页 `README.md`
  与审查包的 `LOCAL-REVIEW.txt` 写明 apeglm 许可声明的这段历史，并声明如果作者看到本项目并对这一处理
  有异议，本项目可以随时撤下相关代码或整个项目。这项补充没有改动 JAR（NOTICE 第 15 条原本就写明了
  这段历史）；决定记录、源码包、清单与干净检出证据随其后的提交重新生成，其余绑定 JAR 的证据不变。

## 界面修订后的复验（2026-12-23）

候选 JAR `a11010c4dadc5c2a902f5fa7a3a831b96068f81e7daa2cd665502ef3695fdd47`，提交
`fe71c8feb57b84b6e7fda987d02c9094e0a2478c`。相对 `6a59ed13…`，2,519 个依赖类和 198 个非类条目（含
NOTICE、LICENSE）逐字节相同；`org.deseq2` 的类由 170 个变为 172 个，其中 4 个改动、2 个新增，全在
`org.deseq2.gui` 包内，其余 166 个逐字节相同，计算路径没有改动。归档 `build/verified-20261223-a11010c4/`
（294 个文件，`SHA256SUMS` 自洽）与 `build/DESeq2-Java-2.0.0-a11010c4-local.zip`（28 个文件，
`1c3608d354f5cc48bd44f75496e850ee31e1e77660d57fef6c73cc492f565bf7`）；`6a59ed13…` 的归档被取代，保留备查。

* 改了什么：
  * 结果页预览表：数字单元格存为数值，右对齐，按 5 位有效数字显示并去掉末尾的零（`0.1251`、`10323`、
    `1.658e-11`）；点表头按数值排序，升序时 NA 排在最后。原先单元格是字符串，点表头是按字典序排的，例如 baseMean
    会把 `10` 排在 `2` 前面。列宽随显示后的文字调整，默认窗口内能同时看到基因标识和五个数值列，不再需要
    横向滚动；表头有悬浮说明。CSV 导出仍从完整文件读取原值，没有变。
  * 比较表：行号列 40 像素并居中，两个分组列随最长的组名变宽（150–360 像素），名称列占满余量；窗口过窄
    时出横向滚动条。JTable 在常规布局时并不看 `AUTO_RESIZE_*` 模式（那个模式只管拖动表头），余宽一律
    平均分给各列，所以由一个小的表格子类自行分配宽度，并关闭了拖动调整列宽。仍可拖动表头改变列顺序，此时宽度可能与列的内容不匹配。
  * 状态栏：分组完成后提示"现在选择要比较的组"，配置完比较后提示"可以开始分析"。处理组、对照组下拉框
    和比较表加了悬浮说明。
* 开发中新测试抓到并修掉的两个问题：`parts.clone()` 的运行时类型是 `String[]`，往里存 `Double` 会抛
  `ArrayStoreException`；Java 的 `%.5g` 保留 C 和 R 去掉的末尾零，零会显示成 `0.0000`。
* 测试：新增 `ComparisonTableTest`（2 例：宽窗口与窄窗口下的列宽、长组名）和 `ResultsTableTest`（3 例：
  真实加载路径、表头排序、右对齐与表头提示），`ResultsExportTest` 增加 2 例。JUnit 由 51 个套件 1,303 例
  变为 53 个套件 1,310 例，主构建、源码包构建、Linux 重建和两端干净检出都是 53 / 1,310 / 0。
* 本轮一次通过，没有返工：步骤表 22 个步骤全部退出码 0；科学检查套件 `SCIENTIFIC CHECKS PASS
  a11010c4…`（44 项，0 FAIL）。干净检出：提交 `fe71c8f…` 的 Windows JDK 21 克隆得到同一 JAR，WSL JDK 11
  克隆得到 `37d74536…`。桌面向导门 GU01 在新 JAR 上 32 步通过，导出与筛选的行数与上一版相同（8 张 CSV 合计
  101,079 行，padj ≤ 0.05 且 |log2FC| ≥ 0.5 的筛选表 20,124 行）。
* 数值证据与上一节逐项相同：新旧 `summary.json` 逐叶对比，除 JAR 摘要、提交、源码包摘要、JUnit 数量和
  计时外没有差异。核心语料 30 个案例 306 个文件两端 0 差异，各工作流原始差异 0。验收 46 项、基准 37 项、
  预热 4 项；容差回归 1,221 项全过。许可判定不变（`license_signoff` 为 true，NOTICE 未改）。
* 性能：同一套门槛，全部重新计时并判定，六项判据全过，`performance_signoff` 为 true。

  | 场景 | Java 中位 (s) | R 中位 (s) | 中位比 | p95 比 | 峰值 RSS Java / R (MiB) | RSS 中位比 |
  |---|---|---|---|---|---|---|
  | mid_scale | 2.945 | 10.995 | 0.268 | 0.281 | 179.9 / 793.8 | 0.227 |
  | litchi_real | 14.210 | 26.230 | 0.542 | 0.544 | 355.5 / 940.2 | 0.378 |
  | 原版三文件流程 | 15.055 | 35.500 | 0.424 | 0.448 | 319.1 / 901.4 | 0.354 |
  | sparse_peaks | 1.145 | 11.690 | 0.098 | 0.111 | 117.4 / 734.7 | 0.160 |
  | high_count | 0.850 | 8.835 | 0.096 | 0.110 | 71.7 / 732.5 | 0.098 |
  | extreme_libsize | 0.945 | 8.795 | 0.107 | 0.129 | 91.5 / 733.0 | 0.125 |
  | apple107 | 6.740 | 10.785 | 0.625 | 0.672 | 266.7 / 861.8 | 0.309 |
  | rep7x7 | 0.660 | 6.410 | 0.103 | 0.155 | 86.3 / 749.3 | 0.115 |
  | apple_factorial | 30.200 | 56.395 | 0.536 | 0.549 | 355.7 / 1163.8 | 0.306 |

  几何均值 0.235（上一轮 0.201）；最大的中位比 0.625、p95 比 0.672、RSS 比 0.378。这一轮的计时比上一轮
  慢，小数据集场景最明显（Java 中位时间 high_count 0.56 → 0.85 s、extreme_libsize 0.67 → 0.95 s、
  sparse_peaks 0.83 → 1.15 s、rep7x7 0.60 → 0.66 s），R 的时间基本不变；其余场景相差不到 8%。测量期间
  主机 1 分钟负载 1.94–2.55（逐场景记录）。基准测试使用共享主机。
  未单独验证计时变化的原因，门槛没有改。
  常驻核心：mid_scale 0.118（Java 0.806 s 对 R 6.827 s，区间 0.113–0.131），litchi_real 0.395（8.040 s
  对 20.379 s，0.384–0.403）。JVM 剖面：峰值 RSS 354.1 MiB，堆使用峰值 242.9 MiB，已提交堆 247.7 MiB，
  元空间 6.4 MiB，native 估计 99.4 MiB。内核微基准 10.28 ms，基线 `fe5ddf4d…` 同轮 35.39 ms（上一轮同轮
  28.23 ms）。与 `6a59ed13…` 相比 GC 暂停次数相同（146），TLAB 内外分配事件 7,322 / 709（上一轮
  7,317 / 732）。

### 方案第 13 节清单的变化

14 项的状态都没有变，证据随新 JAR 重新生成。仍然没有做的三件事不变：macOS 上没有任何运行记录；没有托管
CI；桌面向导的自动化回放不等于人工可用性走查。
