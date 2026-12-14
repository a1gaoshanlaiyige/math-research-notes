# K 理论与形式群

[全部导读](README.md) · [分科目录](../CATALOG.md) · [复算记录](../REPRODUCE.md)

两条曲线在每个测试环上都给出同构的群，能否断言曲线的几何信息也相同？先问一个更小的问题。我们做完两次测试之后，还留没留下从这一次到下一次的映射？

以下按论证次序介绍手稿。文中的最小值、一般上界和反例是作者提出的数学结论。复算附录只能核对其中指定的有限步骤。

## 1. 两条曲线，所有单次测试都分不出来

[亏格五的绝对 K₀ 例子](../k-theory/genus-five-absolute-k0-minimum.md)从五元域上的两条三重覆盖曲线开始。它们具有相同的 zeta 函数。逐个固定有限底环时，向量丛的整数 $K_0$ 甚至能连乘法和外幂一起对应，也能兼容这个环上的全部有限 étale 扩张。两条曲线的 Jacobian 在代数闭包上的 5 阶群概形却不同。

关键是逐个环选的同构未必彼此兼容。取 $R=\mathbf F_5[T]/(T^{26})$，再要求同构尊重 $T\mapsto T^5$，连加法群都无法配对。把根理想的幂零上限从 26 降到 25，稿件又能让所有拉回同时相容。

[相对 K₀ 稿](../k-theory/genus-five-relative-k0-minimum.md)只记录约化后消失的部分。那里给的是另一对超椭圆曲线。两稿都主张第一次失效出现在亏格五。下界关乎几何 $J[p]$ 的恢复，比较时忘掉极化。

## 2. 允许一次推前，能把测试环缩到多小？

回到第一篇的两条三重覆盖曲线。用 $D$ 限制测试环的根理想，要求其 $D$ 次幂为零。先保留全部拉回，再给一条有限平坦推前。下面两稿给出第一次能分开这对曲线时的 $D$。

| 允许的推前 | 最小的 $D$ |
| --- | ---: |
| 只用拉回，或允许秩至多 2 | 26 |
| 秩至多 3 | 24 |
| 秩至多 4 | 23 |
| 秩至多 5 | 21 |
| 每个局部底上由一个元素生成，秩不限 | 21 |

先看[三次推前](../k-theory/cubic-transfers-recover-frobenius.md)，再看[四次与五次的线性系统及附录代码](../k-theory/first-useful-transfer-on-the-genus-five-pair.md)。最后一行对代数的生成方式有要求。删去这一要求以后，表中没有给出任意秩的精确答案。

## 3. 换成任意光滑交换形式群，代价如何随特征增长？

[首项估计](../k-theory/the-leading-constant-for-one-finite-flat-transfer.md)将问题改为第一层 Frobenius 信息的普遍恢复。基域有限，特征 $p\ge211$。限制仍作用在推前的两端。稿件将最小厚度估到 $\sqrt{12p}+O(1)$。

[相邻两档](../k-theory/two-consecutive-candidate-thicknesses.md)进一步令 $W=\lceil\sqrt{12p}\rceil$，把可能值缩至 $W-2$ 和 $W-1$。[关于特殊纤维的限制](../k-theory/no-level-transfer-at-the-lower-threshold.md)在 $p\ge4096$ 时排除较低的一档，要求每个局部几何特殊纤维都满足文中的 level 条件，即根基的零化子等于根基的最后一个非零幂。不要把这里的排除推广到任意纤维。

## 4. 固定一只盘，标出两次可逆换元

[一只盘的两个自同构](../k-theory/two-automorphisms-recover-all-bud-maps.md)把截断到总次数 $N$ 的加法律放在 $\kappa[T]/(T^{N+1})$ 上。第一个换元是 $T\mapsto aT$，其中 $a$ 生成扩域的乘法群。第二个换元是 $T\mapsto T/(1-T)$，同时对系数作基域 Frobenius。选择扩张次数与特征互素、大小超过 $(N+1)^2$ 的剩余域就够用。

稿件要恢复的是全部同态。给定两个点群之间与两次换元都相容的群同态，可以唯一读回截断形式群之间的同态。这比只分辨同构类多了一道要求。

[超奇异情形的临界次数](../k-theory/sharp-buds-for-supersingular-abelian-varieties.md)回答另一层问题。对有限域上的 $g$ 维主极化阿贝尔簇，$g\ge2$，稿件把决定几何 $p$ 可除群所需的统一总次数定在 $p^{2g-1}$。反例在低一次处具有同构的截断加法律，且可同时要求超奇异与 $a$ 数为一。这里的次数按单项式总次数计。

## 5. 只看最后一层，会误收哪些阶数？

这条路线可以直接从一个例子开始。[二元 jet 的计数与定位](../k-theory/binary-jets/README.md)中，五个变量时，截断阶 37 在末层通过，却在较短的前缀上被淘汰。进一步的搜索问，这些误收阶在归一化区间内分布得怎样。

- 先看[等变同态的来源](../k-theory/all-equivariant-maps-on-a-jet-algebra.md)和[最后一个好阶数](../k-theory/the-last-fully-faithful-binary-jet.md)。在二元域上，$n\ge2$ 个变量只有有限多个好阶数。对其他固定有限域，稿件给出无穷多个，密度仍为零。
- [计数稿 v2](../k-theory/counting-fully-faithful-binary-jets-v2.md)处理误收数目。要找经验分布偏差的最大值，还得在二进格点以外搜索。
- [四位结构和搜索包](../k-theory/binary-jets/search/Binary-Jet-Four-Digits-and-Exact-Search.zip)提供可复算的反直觉例子。26 位的整体样本有 61,529 个误收阶，只检查 $2^{-j}$ 会选中 $2^{-5}$。完整搜索访问 207 个节点，找到的峰在 $2^{-4}+2^{-10}+2^{-26}$。四个非零位的结论只针对充分大位长。

## 6. 从一个有限群读出所有斜率

[一个有限 K 理论核与 Newton 多边形](../k-theory/newton-polygon-from-one-finite-k-kernel.md)另起一条路线。固定第 1 节规定的混合特征模型，特殊纤维曲线写成 $z^N=\bar P(x,y)$，要求 $N$ 与 $p$ 互素，且约化后几何根互异。在给定的一次常数扩张上，取固定正偶数次、有有限系数的 K 群到函数域的映射核。

定理 A 主张，在已知底层参数、层数足够高时，只需这个有限阿贝尔群的同构类型，就可恢复全部 $2g$ 条晶体斜率及重数。只有群阶还不够。第 10 节给出读回步骤，第 1 节的截止值是充分界。可对读[加权 Abel 格与首层 K₂ 核](../k-theory/weighted-abel-lattices-and-first-k2-kernels.md)。

[返回导读](README.md) · [仓库首页](../README.md)
