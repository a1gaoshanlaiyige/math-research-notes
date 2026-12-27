# 第三辑 · 三篇预印本和两份复算补篇

[研究归档](../README.md) · [本辑下载](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/tag/third-look-2026-12-16) · [复算步骤与范围](VERIFY.md) · [12 篇原稿选读](https://a1gaoshanlaiyige.github.io/math-research-notes/)

**a1gaoshanlaiyige · 2026 年 12 月 16 日**

本辑保留前两辑的原文和版本。三篇英文预印本可独立阅读。另两项为归档原稿补入 Lean 证明和曲面分类表的复算。AI 参与了研究和整理。文稿未经外部同行评议，不主张优先权。

| 问题 | 研究稿 | 直接检查 |
| --- | --- | --- |
| 每条约束都能单独违反，约束总数可以超线性吗？ | [BCK，4 页](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/third-look-2026-12-16/bck.pdf) · [TeX](bck.tex) · [Hexagon 2612.02819v1](https://hexagonmath.org/abs/2612.02819v1) | [构造整份赋值](verify_bck.py) · [Lean 渐近界](RealBounds.md) |
| 三层零一线和能表示任意有理多面体吗？ | [运输多面体，6 页](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/third-look-2026-12-16/slim.pdf) · [TeX](slim.tex) · [Hexagon 2612.09506v1](https://hexagonmath.org/abs/2612.09506v1) | [从三组边际恢复所有允许格](check_slim.py) |
| 105 阶圆分多面体的一个极顶点连着多少条边？ | [圆分格，8 页](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/third-look-2026-12-16/facet105.pdf) · [TeX](facet105.tex) · [Hexagon 2612.09509v1](https://hexagonmath.org/abs/2612.09509v1) | [离线查表](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/third-look-2026-12-16/polar105.html) · [CSV](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/third-look-2026-12-16/polar105-star.csv) |
| 仅用一次赋值关系，能检查多大一张乘法表？ | [变底 Büchi 算术](../logic/one-valuation-and-a-product-table.md) | [Lean 定理 1](ArithmeticCertificate.lean#L773) · [有限检查](check_valuation.py) |
| 克莱因瓶的本质三角形如何同时计数？ | [曲面上的有限证书](../combinatorics/finite-certificates-for-essential-triangles.md#L84) | [从面列表重算 20 行](check_triangles.py) |

## 1. 超过线性的约束数

*Superlinear lower bounds for BCK and BoolBCK non-redundancy.*

BCK 接受三个颜色的五个非恒等排列。即使要求实例可满足，并为每条约束找到只违反它的赋值，$n$ 个变量依然能给出至少
$$
\left(\frac13-o(1)\right)\frac{n\log n}{\log\log n}
$$
条约束。对九比特置换矩阵谓词 BoolBCK，对应的常数为 $1/9$。这排除了 [Brakensiek 等第 6 节](https://arxiv.org/pdf/2610.38664v1#page=22)所问的线性上界，精确增长阶仍待定。

[原稿 003](https://a1gaoshanlaiyige.github.io/math-research-notes/003/)的构造在许多切片之间共享变量。修订稿用一次局部折叠把目标边送到六边形的一条指定边，再用两张小表协调其他切片。第 3 页的编号表列出全部 48 次查找。[原有 Lean 证明](https://github.com/a1gaoshanlaiyige/bck-nonredundancy/blob/fba399f2293135bff9d5c30a7f2acdfb17201c41/FORMALIZATION.md)覆盖构造和整数界。英文稿选用二次幂阶的有限域。

**发布后补证**　[双对数与两个首项常数](RealBounds.md)用原仓的素数阶构造，直接在 Lean 里证明了[上述两个极值函数的下界](RealBounds.lean#L194)。另可检查[任意次序下的严格下降链](RealBounds.lean#L153)和[补谓词保留全部权重支撑的必要性](RealBounds.lean#L168)。这份补证在第三辑的固定快照之后加入。

## 2. 三层、零一线和与分母七

*Universality of slim transportation polytopes with zero-one line sums.*

[原稿](../combinatorics/slim-zero-one-universality.md)的对象是任意非空有界有理多面体。修订稿给出到整个 $3\times c\times h$ 运输多面体的有理仿射同构和逆映射。每条和为一的线有两个或三个允许格，存在同一个可行数组在全部允许格上为正。一般情形下没有保持整数点的保证。问题背景见 [Yu 第 7 节](https://optimization-online.org/wp-content/uploads/2026/10/local_threshold_preprint.pdf#page=22)。

具体取 $2X=Y$、$2Y=Z$、$X+Y+Z=1$，解为 $(1,2,4)/7$。对应的 $3\times42\times54$ 数组有 234 个允许格。线方程矩阵的秩恰为 234，因而正解唯一。每个允许格的最小分母都是七。

## 3. 从一个顶点走到 1,824 个邻居

*A vertex and its neighbours in the polar of the 105th cyclotomic polytope.*

[第二辑](../second-look/vertex-105.md)给出一个最小分母为二的顶点，及其在 $S_3\times S_5\times S_7$ 下的 3,628,800 个不同像。本辑计算其对偶面的归一化体积，得到 **2,221**。结合[原稿的单边计数比较](../cyclotomic/palindromicity.md)，仅用这一轨道便得到 $2h'_{105}(1)-48h_{105}(1)\ge 8\,059\,564\,800$，从而排除回文性。这用到全部 105 个单位根作为步长，无需假设正规性。历史背景见 [Beck 与 Hoşten 的猜想 4 及后文](https://arxiv.org/pdf/math/0508136#page=13)。

沿每条边走到下一个顶点，给出下表。这里的“中心”指选来展开邻域的极顶点。轨道大小计入坐标置换，中心单列。

| 最小分母 | 相邻顶点 | 相邻顶点涉及的轨道 | 这些轨道中的不同顶点 |
| ---: | ---: | ---: | ---: |
| 1 | 756 | 739 | 2,670,796,800 |
| 2 | 917 | 915 | 3,320,352,000 |
| 3 | 136 | 136 | 493,516,800 |
| 4 | 15 | 15 | 54,432,000 |
| 中心，分母 2 | — | 1 | 3,628,800 |

合计 **3,871,929,600 个不同的非整数顶点**。若把整数顶点也计入，得到 6,542,726,400 个。两者都是整个极多面体的下界。按轨道对非整数面的体积加权后，
$$
2h'_{105}(1)-48h_{105}(1)\ge 401\,577\,523\,200.
$$

[手算证书](verify_facet.py)和[邻域枚举](check_star.py)都使用精确算术。离线页可逐格检查线和，也能用另一种方法验证每一条邻接关系。体积和枚举超出第二辑 Lean 证明的覆盖范围。

## 4. 用一次赋值检查所有乘积

给定 $s,a\ge 1$，在所有整数底 $B\ge2$ 上，用一次正的赋值关系和若干加法、乘底等原子，同时检查 $x_i,y_j<B^a$ 及全部 $r_{ij}=x_i y_j$。整个公式在选择底和数据之前固定。

两个归档快照中都未找到原稿所引的 `OneValuation.lean`。这里根据原稿第 1 至 3 节独立重建了 [Lean 证明](ArithmeticCertificate.lean)。它给出[变量原子层面的定理 1](ArithmeticCertificate.lean#L773)、[指数的完整等差数列](ArithmeticCertificate.lean#L779)和[最小指数](ArithmeticCertificate.lean#L513)。原稿定理 2 的归约和消去论证仍见纸面稿。

**发布后补篇**　[进制谱的自然密度](radix/)用同一张乘法表选出标签、检查有界方程。论文构造一个固定的正存在公式，所有输入的进制谱都有极限比例。这个比例和相应程序的停机输入集具有相同的图灵度。[Lean 证明](radix/RadixDensity.lean#L213)覆盖任意有限方程系统的密度公式和两个端点，通用丢番图表示及可计算性推论见纸面论证。可以从[四个例子](https://a1gaoshanlaiyige.github.io/math-research-notes/third-look/density/rows.html)开始读。

## 5. 三种曲面上的本质三角形

在环面、射影平面和克莱因瓶上，给定顶点数 $n$，原稿提出的本质三角形总数上界分别为 $\max(21,n+11)$、$\max(10,n+2)$ 和 $n+12$，并给出达到上界的构造。克莱因瓶上若同时指定单侧、双侧非分离、分离三种要求，须合起来计算。

[独立复算](check_triangles.py)只读原文附录的十六进制面表及正文结果表。使用模二边界方程和局部定向判断类型，逐一核对 7,187 次单步拆分。按两种相反顺序处理类型，所得表格均与正文一致。穷尽性依赖 [Sulanke 的分类计数](https://arxiv.org/pdf/math/0606690#page=3)及[克莱因瓶的修正](https://arxiv.org/pdf/math/0407008#page=2)。一般的交换和重复拆分引理见原稿。

## Provenance and terms

The author participated in the underlying research and verification. The earlier notes used AI assistance. OpenAI Codex assisted with the three English revisions, simplified the BCK argument, derived the new facet-volume and neighbour calculations, reconstructed the one-valuation proof in Lean, formalized the BCK asymptotic bounds in a later supplement and implemented the independent checks. The papers have not been externally peer reviewed. The checks cover only the [specified statements and computations](VERIFY.md).

© 2026 a1gaoshanlaiyige. The original manuscript text of the three preprints in this supplement is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code, including Lean and embedded code, and third-party material retain their existing terms. No additional software license is granted by this notice.
