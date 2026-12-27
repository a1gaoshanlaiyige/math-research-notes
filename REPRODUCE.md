# 复算记录

[首页](README.md) · [分科目录](CATALOG.md) · [正文代码清单](COMPUTATIONS.md)

原稿快照复算日期为 2026 年 12 月 15 日。环境为 macOS arm64、Lean 4.26.0、Python 3.12.16、Node.js 24.24.0。扩展计算使用 NumPy 2.3.5、SciPy 1.18.1、SymPy 1.14.0 和 mpmath。Lean 结果以声明的精确类型为准，脚本输出只覆盖相应计算。下面的复算没有逐行重证所有论文，也不构成同行评议。

2026 年 12 月 28 日（UTC+8）复核了[增补原稿](supplement/README.md)及[有限概形英文修订稿](picoco/README.md)。

- 解压两种格式，763 个文件逐字节相同。13 组脚本在解压目录重跑，输出与来源目录一致。第六轮另以 NumPy、SciPy 跑完扩展测试，55/55 通过。四套后续程序分别读取 37、158、90、100 份严格整数证书，范围有重叠。保留 r8 和 r9 两份不同的 verify_round9.py。
- 在 lf/lefschetz-transfers 中以 Apple Clang 21、C++17 和 -O3 从头重算 zheng_count.cpp。280 个迹与表格逐字节相同。quartic_count.cpp 对前两个素数的 80 项吻合。Gysin 界检查了 4,214 对参数及 6,275 次严格更新。
- [四素数查表页](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#test)对照原 Python 程序测试了 13,076 个输入，含全部 8,064 个射影剩余类。阅读器内 84 份原文分别与 ZIP 比对，解析 18,328 处数学表达式，545 次文内引用均能定位。文字与公式以原稿为准。
- [有限概形的数值部分](picoco/README.md)用 Lean 4.26.0 标准库复核。10 份公理报告只含标准公理。把长度下界或共面范围增加一，两次负例均在相应证明处失败。另用有理数上的精确秩计算检查 23 组网格的 332 次删点，以及平面三次曲线与扭三次曲线的例子。几何推理仍靠纸面证明。

原稿复算命令见[Zenodo 增补的 README.txt](https://zenodo.org/records/25696114/files/README.txt?download=1)。英文修订稿有独立的[复算包](https://a1gaoshanlaiyige.github.io/math-research-notes/picoco/picoco-checks.zip)。

2026 年 12 月 27 日另行复核了两篇 Ingleton 修订稿。

- [单坐标位移](ingleton/README.md)的五份 Lean 源文件给出 25 份公理报告。另有 8,531 组直接共轭检查、25 组矩阵检查及对称群枚举。
- [最小幂零类](threshold/README.md)在 Lean 4.26.0 及固定版本 Mathlib 上从空目录重编，21 份公理报告均只含标准公理。把门槛 4 改为 3、比值 2 改为 3，分别在相应定理报错。程序独立复核二元、三元压缩构造。

[第三辑的独立复算说明](third-look/VERIFY.md)另记 2026 年 12 月 16 日的检查。包括三个预印本的表格核对、1,824 个相邻极顶点的枚举、三种曲面的逐行对照和一份独立重建的 Lean 证明。

[第二辑的独立复算说明](second-look/VERIFY.md)列出 105 阶半整数顶点与五列正交表的 25 项公理报告、三份负例和五项有限计算。下面各节保留原始快照的复算范围。

## 先核文件

建议下载[固定版本](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/tag/archive-2026-12-15)，在 math-research-notes 根目录用 Python 3.9 或更高版本运行第一条即可检查这份快照。第二条独立检查早期 302 个文件。

```sh
python3 tools/check_archive.py
shasum -a 256 -c research-releases/SHA256SUMS
```

[根清单](SHA256SUMS)列出本次发布除清单自身以外的文件。它用于发现传输差异，不能代替独立签名。旧批次保留原始字节和原来的[局部清单](research-releases/SHA256SUMS)。若在其他平台取源码，请保留 LF 换行。目录可用 [build_catalog.py](tools/build_catalog.py) 重新生成。日常增加原稿后，主分支可能比这次快照更新。需要复现实验时请取对应标签。

## 从一个奇数阶反例开始

```sh
python3 tools/check_ingleton.py
```

[复核脚本](tools/check_ingleton.py)检查四个源文件的散列，再复制到空目录。只需官方 Lean 4.26.0 标准库。12 条公理报告均通过，所用公理限于 propext、Classical.choice、Quot.sound。

| 源码 | 能直接核对的陈述 |
| --- | --- |
| [IngletonWreath](information-theory/lean/ingleton-wreath/README.md) | 奇数阶反例，群阶为 $3^{84}$，比值 $3^{61}/3^{60}=3$。 |
| [IngletonFamily](information-theory/lean/ingleton-family/README.md) | 循环构造中的群律、交集计数及满足不等式的充要条件。 |
| [IngletonClass](information-theory/lean/ingleton-family/IngletonClass.md) | 同一循环族的幂零类。特别是[第 506 行的见证](information-theory/lean/ingleton-family/IngletonClass.lean#L506)同时包含群阶、54 类和六个奇数阶交集。 |
| [IngletonProducts](information-theory/lean/ingleton-products/README.md) | 六种充分的子群乘积条件及阿贝尔子群排除判据。 |

代码自行定义群律和计数。可将定义对照[长稿第 1 节](information-theory/finite-p-groups-violating-the-ingleton-inequality.md)。[最小幂零类为 4 的稿件](information-theory/the-exact-nilpotency-class-threshold-for-the-ingleton-inequality.md)还要用到压缩构造和全体低类群的排除论证。两部分在原稿快照中只有纸面证明，后续发布的 [Lean 主定理](threshold/Threshold.lean#L45)已覆盖二者。

## BCK 八位擦除

```sh
python3 combinatorics/bck-erasure-lean/all/verify.py
```

[全规模版](combinatorics/bck-erasure-lean/all/README.md)从空目录编译 230 个 Lean 文件，328 项公理检查通过。入口为 [exact_private_all](combinatorics/bck-erasure-lean/all/PrivateAll.lean#L68)。结论覆盖每个变量数及预定模式序列，见证必须同时满足除自身外的所有行。相对见证和只满足早先行的有序见证有不同定义。

[历史包 G31 与 G40](combinatorics/bck-erasure-lean/README.md)也分别独立运行了包内的 `verify.py`，结果为 111 份源文件与 224 项公理检查、108 份源文件与 223 项公理检查。版本之间有重合，不合并计数。

## 圆分多面体

- [105 阶、次数 13 的整数张量包](cyclotomic/formalization/degree-13-105/README.md)通过 21 条公理报告。负例把见证的第一个坐标从 1 改成 0，验证程序按预期拒绝。
- [同一个见证在真实圆分整数格上](cyclotomic/formalization/degree-13-105/lean/README.md)用 Mathlib v4.26.0 的依赖缓存和重新编译的三份源码，通过 12 条公理报告。改错指数规则的负例被拒绝。纯整数脚本也核对了 105 个根及两张互逆整矩阵。
- [105 与 210 阶的首次失败次数](cyclotomic/first-holes-105-and-210.md)由论文归约及两段程序共同支持。复跑结果见[计算附录](COMPUTATIONS.md)。不要用次数 13 的 Lean 结果推断最小性。关于 210 阶和[次数 12 的两个见证](cyclotomic/two-degree-twelve-witnesses.md)，本批只重跑随文计算，未获得这些命题的完整独立 Lean 工程。

有同版 Mathlib 项目时，可依照真实整数格目录中的说明使用该项目的 Lake 环境。只验证整数数据可执行以下命令。

```sh
cd cyclotomic/formalization/degree-13-105/lean
python3 check_data.py
python3 check_bridge.py
```

## 逻辑与有限步计算

| 版本 | 本轮结果 |
| --- | --- |
| [Goodstein v0.10](logic/pa-goodstein/v0.10/README.md) | 通过 all 及 regenerate 两种模式，18 个生成模块和展开证书逐字节相同。 |
| [v0.21](logic/pa-goodstein/v0.21/pa-moments-21.tar.gz) | 解包后运行 `bash replay.sh`，编译 109 个源模块。矩计算中 4,234 项 Lean 与 Python 答案一致。 |
| [v0.22](logic/pa-goodstein/v0.22/pa-adic-22.tar.gz) 和 [v0.23](logic/pa-goodstein/v0.23/pa-fold-23.tar.gz) | 两份 replay.sh 的 Python 输出均与预期记录相符，命令行边界测试通过。 |
| [Büchi v0.25](logic/buchi-spectrum/v0.25/README.md) | 直接运行 [replay.sh](logic/buchi-spectrum/v0.25/source/replay.sh)，独立目录内输出与参考记录相同。 |

Goodstein 计算给定有限步数，不断言所有起点最终归零。Büchi 的复杂度论证和另几篇取值逻辑中的跨底归约仍须阅读正文。旧文提到的局部 Lean 检查若没有完整依赖，本轮不列作重编结果。

## 其他可复算材料

```sh
python3 lefschetz-transfers/verify.py
python3 beyond-arithmetic/verify.py --extended
node k-theory/binary-jets/counting/check-binary-jet-counts-v2.js
node k-theory/binary-jets/location/check-binary-jet-location.js
```

- [Lefschetz 对应](lefschetz-transfers/verify.py)核对 32 个 Frobenius 项、6,240 个阈值测试、384 个 Whitney 次数、99 个四次 K3 极化和 24 个二次迹样例。删去根修正项后有 11 例检出差异。P50 所需的点集命题在旧快照只有[引用说明](lefschetz-transfers/projection.md)，[增补](supplement/README.md)已收入候选证明。
- [八条探索路线](guide/explorations.md)的扩展组通过 55/55 项。需预先安装 NumPy 与 SciPy，部分矩阵计算需要较大内存。
- [二元 jet](k-theory/binary-jets/README.md)的计数和位置脚本均通过。解开两个源包后分别运行 `node run.cjs` 和 `node run.cjs --full`，完整搜索包的 11 份峰值证书全部通过，最大位长 1024。

另在[旧选集](https://github.com/a1gaoshanlaiyige/bck-nonredundancy)上复跑了颜色表、抛物线两种规模的 Python 枚举、两条 Lean 构建入口和 Ingleton 七组计数。旧选集自身的 BCK 规模范围见[历史说明](https://github.com/a1gaoshanlaiyige/bck-nonredundancy/blob/main/FORMALIZATION.md)。

## 原稿中两处需要核对的转写

以下仅供读者对照。原始文件和配套校验和均予保留。

- [第五个约数，第 5 节式 (9)](number-theory/the-fifth-divisor.md#L192)的求和下标中有一个转义美元符号。依同节引理，疑为条件 $q\le Q$ 与 $(q,D)=1$ 之间的换行和左括号。紧接着的[区间计数](number-theory/the-fifth-divisor.md#L195)也混用了两种行内公式定界符。
- [半秩处的四次特征，矩阵 H](tate/quartic-characters-at-half-rank.md#L132)在第一行末出现同样的符号。可对照[五次情形的矩阵](tate/the-fifth-root-power-law-at-half-rank.md#L126)。若按这一路径复原，左下项应为 $(-i-1)^{-1}$。后面[交替字的说明](tate/quartic-characters-at-half-rank.md#L135)也有定界符不配对的现象。这一读法待核。
