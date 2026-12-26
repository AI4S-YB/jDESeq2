# 许可与再分发审查材料

状态：技术性核查已完成。2026-12-22 经项目所有者授权作出的许可决定见第 8 节和 `verify/config/license-decision.json`。
这些决定是工程判断，不代替法律意见；残余风险逐条列出。`license_signoff` 由该记录与构件内 NOTICE
的摘要绑定，`release_complete` 仍为 false。

## 1. 本项目

- `LICENSE`：GNU GPL 第 3 版或更新版本，DESeq2 Java Team，2024–2026。
- 发布物 `deseq2-pure-java.jar`：172 个生产类，加 6 个纯 Java 依赖 JAR 的 2,517 个类，JAR 内附
  `LICENSE`、`NOTICE` 与 10 份许可文本；`verify/check_package_pure.py` 逐个核对字节并输出
  CycloneDX 1.5 SBOM。
- 本仓库的 Java 源码是从上述 R/C/C++ 上游**翻译并修改**的衍生作品，与上游同样的署名义务适用。

## 2. 随 JAR 分发的第三方依赖

| 依赖 | 声明的许可 | 依据 | 义务 |
|---|---|---|---|
| Apache Commons Math 3.6.1 | Apache-2.0 | JAR 内 `META-INF/LICENSE.txt`、`NOTICE.txt`（`licenses/commons-math3-*.txt`） | 保留许可与 NOTICE |
| EJML core / ddense 0.43 | Apache-2.0 | POM 与源码头 | 保留许可与署名 |
| dev.ludovic.netlib BLAS / LAPACK 3.0.4 | MIT | 父 POM 与全部保留源码头（`licenses/ludovic-netlib-MIT.txt`） | 保留许可声明 |
| net.sourceforge.f2j arpack_combined_all 0.1 | POM 写 "The BSD License"，未注明变体；上游 f2j 0.8 源码包自述为 "GPL 加 BSD 广告条款"（第 7 节），两者不一致 | `verify/config/java-upstreams.json`；第 7、8 节 | 按 POM 声明处理，从严用三条款 BSD 形式（第 8 节） |

f2j JAR 共 915 个类。构件只保留参考 BLAS/LAPACK 例程的 f2j 翻译及其错误处理和运行时辅助类
（855 个）；60 个 ARPACK 类自 2026-12-21 起排除在构件之外：对构件内每个类文件的常量池扫描确认
没有任何保留类引用它们，`verify/check_package_pure.py` 每次构建都重新检查这一点。

其余 f2j 类不是可以再裁掉的死代码：从生产类出发沿常量池引用做闭包（不含反射），`dev.ludovic.netlib`
的 `F2jLAPACK` 直接引用全部 723 个 LAPACK 例程，`F2jBLAS` 引用 70 个 BLAS 例程中的 67 个
（`Drotg`、`Srotg`、`Sdsdot` 除外），`Xerbla` 引用 `org.netlib.util.Util`，后者经它的两个入口类可达
全部 48 个 `org.j_paine.formatter` 类；生产代码自己只直接使用 `doubleW` 和 `intW` 两个包装类
（`NetlibSolver`、`BidiagonalQr`、`MixSqp`），其余包装类只出现在 ludovic 接口的签名里。

## 3. 翻译进 Java 源码的上游代码

许可字段取自参考环境里实际安装的包（`Rscript -e 'packageDescription(p)$License'`）。

| 上游 | 版本 | 声明的许可 | NOTICE 条目 |
|---|---|---|---|
| DESeq2 | 1.34.0 | LGPL (>= 3) | 1 |
| R 数学库（dnbinom、pgamma、polygamma、qf 等） | R 4.1.2 | GPL-2-or-later | 2 |
| glibc libm（pow、exp、log、log2 等） | 2.35 | LGPL-2.1-or-later | 3 |
| locfit | 1.5-9.4 | GPL (>= 2) | 8 |
| 参考 LAPACK/BLAS | 3.10.0 | BSD 类，田纳西大学声明 | 9 |
| LBFGSpp 头文件（RcppNumerical 自带） | 0.7-0 | MIT（RcppNumerical 整包为 GPL (>= 2)） | 10 |
| Eigen SSE 指数与矩阵向量例程 | 3.3.9 | MPL-2.0（文件级） | 11 |
| R base graphics / grDevices | 4.1.2 | GPL-2.0-or-later | 12 |
| ashr | 2.2-63 | GPL (>= 3) | 13 |
| mixsqp | 0.3-54 | MIT + file LICENSE | 14 |
| genefilter | 1.76.0 | Artistic-2.0 | 15 |
| apeglm | 1.16.0 | DESCRIPTION 写 **GPL-2**（三个源文件没有许可头）；投稿时为 "GPL (>=2)"（第 8 节） | 15 |

## 4. 构件内的资源文件

- `Helvetica.afm`、`Helvetica-Bold.afm`：Adobe 系统公司版权，Adobe Core 14 AFM 许可条款随
  `MustRead.html` 一起保留。不含字体程序。
- `ISOLatin1.enc`（R grDevices）、`srgb.flate`（sRGB IEC61966-2.1 特性文件，HP 1998 版权声明）。
- `glibc_log_data.bin`：由 glibc `e_pow_log_data.c` 的表生成（`verify/oracle/gen_glibc_log2.py`）。

## 5. 数据与源码提供

- 原始数据集（荔枝、苹果）不进入源码包和本地审查包；源码包只含小的离线夹具。
- `demodata/` 是原软件自带的演示数据，随仓库一起管理。
- 源码包是本项目全部源码（生产、测试、验证工具）的完整快照，与 JAR 一起提供；各依赖的
  上游 POM 与 sources JAR 摘要记录在 `verify/config/java-upstreams.json`（f2j 无 sources JAR）。

## 6. 待决问题（2026-12-22 已决定，见第 8 节）

下面保留提问时的原始表述。
1. **apeglm**：DESCRIPTION 写的是 GPL-2 而不是 "or later"，本项目声明为 GPL-3-or-later，
   同一程序里还有 LGPL (>= 3) 的 DESeq2 翻译代码。需要确认这种组合的分发依据，或向 apeglm
   作者确认许可版本。
2. **f2j 剩余部分**：Maven POM 写 BSD 但变体不明，上游源码包的 `src/LICENSE` 却自述为 GPL 加 BSD
   广告条款，且未写"或更新版本"；运行时包装类的源码头写明属于田纳西大学的 f2j 系统，没有单独
   许可；`org.j_paine.formatter` 是 Jocelyn Paine 的 Formatter 被 f2j 作者修改后的版本，f2j 包内
   没有附它的许可条款（原文与出处见第 7 节）。需要确认：翻译出的例程类按参考 LAPACK 的 BSD
   条款处理是否有据（netlib-java 项目对自己的 f2j 生成代码就是这样做的），以及 f2j 运行时类与
   本项目 GPL-3-or-later 的组合依据。可选的工程处理是改用 dev.ludovic.netlib 的同名 LAPACK
   例程（Dgecon、Dpocon、Dlas2、Dlasv2 都有），但两种实现在 ashr 的最小范数路径上是否逐位相同
   需要单独验证，本轮未做；另一条路是向 f2j 作者（f2j@cs.utk.edu）取得书面说明。
3. **sRGB 特性文件**：只有版权声明，没有明示的再分发条款；需要确认。
4. 仓库公开时是否连同 `demodata/` 演示数据一起发布。

## 7. f2j 上游许可原文（2026-12-21 补充）

Maven Central 没有 f2j 的 sources JAR，所以直接取 netlib 上的 f2j 0.8 源码发布包核对。下载件只放在
仓库之外的临时目录里阅读，这里记录地址和 SHA-256，便于复查。

| 文件 | 出处 | SHA-256 |
|---|---|---|
| `f2j-0.8.tgz`（453,146 字节） | `https://www.netlib.org/java/f2j/f2j-0.8.tgz` | `dd56243ed1475e9f7a78e63a947fca7f4528e8f055dc7433cdbb42fddea10727` |
| `f2j-0.8/src/LICENSE` | 同上包内 | `c3623518191c041dd987bdd927a22756737757405ee23103a29a250ae0562862` |
| `f2j-0.8/util/org/netlib/util/doubleW.java` | 同上包内 | `239c4aa5c4d62e4d6e563496104cdf560a5ea4ecc395e0dcce7657bf98bd4ad0` |
| `f2j-0.8/util/org/j_paine/formatter/README` | 同上包内 | `06fa18f0b599a3809120381904c2fc411efcc6e93f9759e33232259c1516be4d` |
| `jlapack-0.8.tgz`（1,308,644 字节） | `https://www.netlib.org/java/f2j/jlapack-0.8.tgz` | `2b24831b81233489790619602e27121e151353e114a03d192b7447584993a76a` |
| `jlapack-0.8/README` | 同上包内 | `2d1e261f6f4e993647bac08cede5219ac54836d67dc102174ae10799a8c2b54a` |

原文摘录（未作解释）：

* `f2j-0.8/src/LICENSE` 第一段："The license covering the f2j source code is basically GPL with
  the addition of the BSD advertising clause." 其后是 "GNU GENERAL PUBLIC LICENSE Version 2,
  June 1991" 全文，到第 12 条为止，没有附带含 "or (at your option) any later version" 的示例声明。
* `doubleW.java` 文件头："This file is part of the Fortran-to-Java (f2j) system, developed at
  the University of Tennessee." 作者署名 Keith Seymour；文件里没有许可条款。`javap` 核对构件里的
  `doubleW`、`intW` 与这份源码的结构一致（一个公开字段和一个构造器）。
* `j_paine/formatter/README`："This directory contains the Formatter package written by Jocelyn
  Paine. http://www.j-paine.org/Formatter — This is actually a modified version of the Formatter,
  hacked up to work with f2j." `Formatter.java` 头部注明修改处以 "kgs" 标记。包内没有许可条款。
* `jlapack-0.8/README`（2007-05-31）只说明 `f2jutil.jar` 是 "utilities required for running f2j
  translated code"，没有许可声明。

相关的先例（不是法律结论）：netlib-java 项目用自己的 f2j 插件从参考 Fortran 生成同名的
`org.netlib` 类，其 `LICENSE.txt`（`https://github.com/fommil/netlib-java/blob/master/LICENSE.txt`）
采用三条款 BSD 文本，版权行包括 Samuel Halliday（2013）、田纳西大学（1992–2011）、加州大学伯克利
分校（2000–2011）和科罗拉多大学丹佛分校（2006–2011）。

## 8. 决定（2026-12-22）

项目所有者把第 6 节的四个问题交给助手决定。
决定写在 `verify/config/license-decision.json`，NOTICE 第 7、15 条与结尾随之改写；清单工具只在决定
覆盖全部问题、并按 SHA-256 指向构件内 NOTICE 时给出 `license_signoff: true`，改动 NOTICE 或删去
任一决定都会让它变回 false。这是工程判断，不是法律意见。

1. **项目许可**：保持 GPL-3.0-or-later。翻译进来的上游都允许以 GPL 第 3 版使用：DESeq2
   LGPL-3.0-or-later、ashr GPL-3.0-or-later、R 数学库与 locfit GPL-2.0-or-later、glibc libm
   LGPL-2.1-or-later、参考 LAPACK/BLAS BSD、mixsqp MIT、genefilter Artistic-2.0、LBFGSpp MIT、
   Eigen（文件级）MPL-2.0；依赖为 Apache-2.0 与 MIT。
2. **apeglm**：按 GPL-2.0-or-later 处理。依据是公开的投稿记录：apeglm 0.0.10 提交 Bioconductor 时
   DESCRIPTION 写的是 "GPL (>=2)"；审稿人 2017-08-14 的意见是
   "[CONSIDER] LICENSE: specify a specific GPL license version."；作者随后在提交 a7cf80e
   （"license version GPL-2"，2017-08-21）里改成 "GPL-2"
   （https://github.com/Bioconductor/Contributions/issues/446 ）。这次改动是指定版本号，没有作者
   撤回"或更新版本"的记录。**残余风险**：严格按字面 GPL-2 只是第 2 版，不能与本作品的 GPL-3、
   LGPL-3 代码合并；本决定依据的是公开历史，不是作者的书面确认。**所有者的后续决定（2026-12-22）**：
   不等作者确认，直接按 GPL 第 3 版提交；仓库首页（`README.md`）与审查包的 `LOCAL-REVIEW.txt` 写明
   上面这段历史，并声明如果 apeglm 的作者看到本项目并对这一处理有异议，本项目可以随时撤下相关
   代码或整个项目。询问草稿仍保留在第 9 节，供需要书面确认时使用；`ApeglmShrink`、`ApeglmEigenMath`
   两个类保持独立，以便需要时拆成单独组件。
3. **f2j**：按发布者在 Maven POM 里声明的 "The BSD License" 处理，从严按三条款 BSD 保留版权声明、
   条件和免责声明，不用于背书；NOTICE 补上田纳西大学 f2j 系统（Keith Seymour）和 Jocelyn Paine
   的 Formatter 的署名。依据：翻译出的例程源自参考 LAPACK/BLAS（修改版 BSD，NOTICE 第 9 条）；
   f2j 作者发布该制品时即作此声明；netlib-java 及其后继 dev.ludovic.netlib 对同类生成代码分别按
   三条款 BSD 和 MIT 再分发。**残余风险**：运行时辅助类和 Formatter 是 f2j 的手写代码，只有 POM
   声明，而上游编译器源码包的许可声明更宽；移除它们会改变错误路径的行为和例程签名，所以保留。
4. **sRGB 特性文件**：保持 R 4.1.2 grDevices 的 `srgb.flate` 原样再分发，保留惠普版权声明。
   PDF 逐字节一致要求相同的特性文件流；ICC 自己的 sRGB v4 特性文件明确允许再分发
   （https://www.color.org/rgb-registry/srgbprofiles ），但那是另一个文件，会改变 PDF 字节。
   **残余风险**：没有找到这个 1998 年文件的明示再分发条款；接受该风险，因为文件未被修改、
   带着声明再分发，与 R 的做法相同。
5. **演示数据**：公开快照保留原脚本及三份演示输入，未附历史分析结果；本项目的原始研究数据
   不进入源码包和审查包。**残余风险**：未逐文件审计原软件演示数据的来源。

## 9. 给 apeglm 维护者的询问草稿（保留；项目所有者已决定不等答复，需要书面确认时可发送）

收件人：apeglm 的维护者（DESCRIPTION 中的 Anqi Zhu，anqizhu@live.unc.edu）。主题：
License of apeglm: "GPL-2" or "GPL (>= 2)"?

> Dear Dr. Zhu,
>
> We maintain a Java re-implementation of DESeq2 (GPL-3.0-or-later) that reproduces
> DESeq2::lfcShrink(type="apeglm") bit for bit against apeglm 1.16.0. The DESCRIPTION
> of apeglm states "GPL-2", while the original submission to Bioconductor
> (Contributions issue 446) stated "GPL (>=2)" and the version was pinned after a
> reviewer asked to "specify a specific GPL license version".
>
> Could you confirm whether apeglm may be treated as GPL-2.0-or-later, or restore
> "GPL (>= 2)" in the DESCRIPTION? A short reply would let us document the basis; a
> "no" would lead us to ship the apeglm-derived classes as a separate component.
>
> Thank you,
> （姓名、项目）
