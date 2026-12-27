# 八条探索路线

[全部导读](README.md) · [分科目录](../CATALOG.md) · [复算记录](../REPRODUCE.md)

[第五轮总记](../beyond-arithmetic/README.md)保留各轮记录。按轮次向下读会看到较早的数值界。下列路线标出后来推进到哪里，以及计算能说明什么。这些稿件没有给出八个一般问题的完整解答。

**12 月 28 日增补。** 后续[两份第九轮稿件](../supplement/README.md)分别达到 $a\le51$ 与 $h=2$ 时的 $a\le78$。另有[均匀辛配对着色分类](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#r9-ramsey-classification)与临界噪声估计。下文的数值对应第五轮快照。

## 1. 十维底空间上的环面秩

先固定主丛 $T^r\to X\to B$。底空间 $B$ 是连通有限 CW 复形，满足十维有理 Poincaré 对偶且 $H^1(B;\mathbf Q)=0$。用 $a$ 表示陈类张成的有理向量空间维数，用 $h$ 表示底空间奇次有理 Betti 数之和。

[有限秩证书](../beyond-arithmetic/toral-rank/MIDPOINTS.md)的目标是 $b(X)\ge 2^r$。稿件在 $a\le42$ 时不限制 $h$，在 $h=2$ 时把范围推至 $a\le55$。这两个数字按独立陈类计。即使陈类相关，右端仍用环面维数 $r$。程序先寻找线性规划权重，再用整数[核验证书](../beyond-arithmetic/toral-rank/dual_check.py)。

[十维主定理](../beyond-arithmetic/toral-rank/LINEAR.md)换了一个方向。只要 $h\le10^{-10}b_2(B)$，就不再限制 $a$。这个常数允许的奇次总维数随 $b_2$ 线性增长，但要容纳最小的正值 2，已经需要 $b_2(B)\ge 2\cdot 10^{10}$。高秩并且奇次部分很大的情形仍需别的论证。

## 2. 特定随机着色模型中的单色团

在 $\mathbf F_2^{2d}$ 中独立均匀抽取顶点。每个顶点按照自己的标签独立抽取翻色位。两点的辛配对再加上两端的翻色位，给出边的颜色。怎样选规则才能让单色 $k$ 团的概率尽量小？

[八点](../beyond-arithmetic/ramsey/EIGHT.md)与[九点](../beyond-arithmetic/ramsey/NINE.md)分别利用 6,178 与 137,352 个偶边数图的同构类。对 $k\ge10$，[割矩阵的重复计权](../beyond-arithmetic/ramsey/PIVOTS.md)在 $d\ge k+10$ 时给出极小者分类。这里固定了抽样机制，不能把结论直接当作所有图着色的最优值。

## 3. 在五维里再放一个球

[精确重合](../beyond-arithmetic/kissing-5/NOTE.md)与[带误差的配对](../beyond-arithmetic/kissing-5/SECOND.md)考察同一个问题。若存在五维 41 点接吻构型，经过任意一次统一的正交变换，它至多能与 40 个标准 $D_5$ 根中的 30 个重合。第二篇把重合放宽到欧氏距离至多 $2\cdot10^{-35}$。这限制了可能的 41 点构型与已知构型的相似性，仍容许完全不同的排列。

## 4. 另外五条路线

| 问题 | 阅读入口和界限 |
| --- | --- |
| 四维 Schoenflies | [外指向量场](../beyond-arithmetic/schoenflies/NOTE.md)与[三次嵌入](../beyond-arithmetic/schoenflies/CUBIC.md)给出可检查的充分条件。一般三次情形仍未覆盖。 |
| Kaplansky 零因子 | [有限词表](../beyond-arithmetic/kaplansky/NOTE.md)与[双侧无限词族](../beyond-arithmetic/kaplansky/SECOND.md)限制乘积两端的支撑，并使用文中群的几何作用前提。 |
| Hilbert 第十六问题 | [三个小环与一个远环](../beyond-arithmetic/hilbert-16/NOTE.md)给出二次向量场的一族参数证书。原点附近精确计数，远处只给存在性，未排除第五环。 |
| Farrell–Jones | [以图积为核的扩张](../beyond-arithmetic/farrell-jones/NOTE.md)给出借助顶点群条件和移位作用的封闭性路线。 |
| 高维 Borel 刚性 | [把单值化延拓到有限上群](../beyond-arithmetic/borel/NOTE.md)分析上一条路线何时可用。文中反例针对延拓方法。 |

## 5. 从有限计算开始

在仓库根目录运行以下命令。扩展组需 NumPy、SciPy 和较大的工作内存。

```sh
python3 beyond-arithmetic/verify.py --extended
```

[脚本](../beyond-arithmetic/verify.py)给出每项的名称和退出状态。需要逐项输出时加上选项 `-v`。检查通过说明相应枚举、等式和证书可以复现。把这些有限步骤接到一般结论上的论证见各稿正文。

[返回导读](README.md) · [仓库首页](../README.md)
