# 数论与圆分算术

[全部导读](README.md) · [分科目录](../CATALOG.md) · [复算记录](../REPRODUCE.md)

原始怪数能否构造出无穷多个？如果能，在给定范围内能找到多少个？前两节从约数求和讲起，第 3、4 节沿着素数链看 Pratt 树的高度，第 5 节转到代数逼近。

圆分部分从第 6 节开始。读到 105 阶的两个数字时，可以先记住它们回答的问题。**次数 13 的一个反例有完整 Lean 源码，首次失败的次数 12 来自另一篇计算辅助稿。** 各稿尚待外部同行评议。下文按原稿介绍结论，符号在各节中独立使用。

## 1. 原始怪数，从无穷多个到计数量级

一个正整数的真约数之和大于它自身，却选不出若干个不同的真约数恰好凑成它，就称为怪数。如果它的真约数中没有怪数，就称为原始怪数。

[每个充分大的二进层](../number-theory/primitive-weird-numbers-in-every-large-dyadic-layer.md)针对 [Erdős 470(ii)](https://www.erdosproblems.com/470) 提出证明。对每个充分大的整数 $k$，至少有常数倍 $2^k/k$ 对奇素数 $p<q$，使 $2^kpq$ 是原始怪数。办法是让找素数的两个短区间反向滑动，保留两次位移之积所带的算术信息。稿件不假设素数间隔猜想。

接下来先读[两个奇素数各出现一次的计数](../number-theory/counting-two-prime-primitive-weird-numbers.md)，再读[带奇素数平方的情形](../number-theory/the-square-tail-among-primitive-weird-numbers.md)。令 $W_2(N)$ 计数不超过 $N$、形如 $2^kp^a q^b$ 的原始怪数，仍取奇素数 $p<q$，但允许 $k,a,b$ 为任意正整数。稿件给出

$$
W_2(N)\asymp \frac{N^{1/3}}{\log N}.
$$

其中 $a+b>2$ 的部分至多为 $O(N^{1/12}\log\log N/(\log N)^2)$。[立方因子稿](../number-theory/no-odd-cube-with-two-odd-primes.md)还逐一排除了这类数中的奇素数立方。上述计数限于恰有两种不同奇素因子的情形，未给出全部原始怪数的计数，也未回答是否存在奇数形式的怪数。

## 2. 一个约数能由别的约数凑成吗

这次允许把任意正约数当作目标。若 $m$ 的一个约数能写成其他互异正约数之和，而把 $m$ 换成任一真约数后都没有这种现象，就把 $m$ 收入集合 $\mathcal V$。例如 6 通过了测试，因为 $3=1+2$，而 1、2、3 都没有这样的表示。

[计数上界](../number-theory/the-last-logarithm-for-one-divisor.md)与[每个尺度、每个既约剩余类的构造](../number-theory/every-scale-in-every-reduced-class-for-one-divisor.md)合起来给出一个带附加限制的量级。固定模数 $Q$、既约剩余类 $a\bmod Q$ 和 $\varepsilon>0$。只数 $\mathcal V$ 中属于该剩余类的无平方因子奇数 $m$，并要求 $m$ 的全部正约数之和小于 $(1+\varepsilon)m$。记区间 $(cX,X]$ 内满足条件的个数为 $V_c(X)$。稿件给出某个固定 $c>0$，使每个充分大的 $X$ 都满足

$$
V_c(X)\asymp_{Q,\varepsilon}
\frac{X(\log X)^{\alpha-1}}{(\log\log X)^{3/2}},
\qquad \alpha=\frac{1+\log\log 2}{\log 2}.
$$

这里用自然对数。如果把问题换成在 $\mathcal V$ 中找出每个真约数的所有约数子集和都互不相同的整数，可读[两列原始整数的交集](../number-theory/the-two-primitive-sequences-meet-at-full-order.md)。交集稿在所有充分大的尺度上给出了倒数和估计，逐点计数的同阶下界只覆盖指定的一批尺度。这里没有附加上述剩余类和约数和条件。

## 3. Pratt 树的完整高度降到了哪一步

从素数 $p$ 出发，下一步可以走到 $p-1$ 的任一素因子，直至 2。以最长路径的顶点数记高度 $H(p)$。令 $T=\log\log X$，以下先看不超过 $X$ 的素数中，除去一小部分例外后的高度上界。

[早期的三分之二次上界](../number-theory/two-thirds-for-the-height-of-a-pratt-tree.md)给出 $(\log X)^{2/3+o(1)}$。此后可按[双对数尺度上的近线性界](../number-theory/a-nearly-linear-bound-for-pratt-trees.md)、[只多一个对数因子](../number-theory/a-single-extra-logarithm-for-pratt-height.md)、[素数链的熵损失](../number-theory/entropy-loss-on-pratt-links.md)这个顺序读。最后一篇定理 3 把 $O(T\log T)$ 改进为

$$
H(p)=o(T\log T).
$$

对任意固定 $B>0$，例外比例可控制为 $O_B((\log X)^{-B})$。对不超过 $X$ 的正整数，反复应用 Carmichael 函数直到 1 的次数也有相同形式的上界。这条论证依赖前面的筛法稿件，未另加算术级数中的素数分布猜想。它还没有得到 $O(T)$ 或确定正常阶。

另有两篇能把高度写得更精细，读时要保留各自的条件。

- [限制每一步的树高](../number-theory/the-second-term-for-spread-pratt-height.md)只允许走到 $q\le p^\theta$ 的子素数，按边数计。从 $(X,2X]$ 内均匀抽取素数时，稿件把高度的中心写成 $(eT-\tfrac32\log T)/(1+e\log(1/\theta))$，并给出双侧偏差界。固定 $0<\theta\le1/2$ 时不加分布假设，$1/2<\theta<1$ 时依赖文中式 (4)。不能直接取 $\theta=1$。
- [完整树高的下尾](../number-theory/the-lower-tail-of-the-full-pratt-height.md)采用文中的算术级数估计 A，其所引来源以 T1(1) 为条件。它讨论相对 $eT-\tfrac32\log T$ 偏低的概率，只控制这一侧。

## 4. 保留一个素数，就必须保留它的所有后代

设 $S$ 是全体素数的真子集。每次把 $p$ 收进 $S$，都要把 $p-1$ 的每个素因子也收进来。取

$$
B=\prod_{p\in S}(1-1/p)^{-1}.
$$

从不超过 $X$ 的正整数中均匀抽一个数，问它的素因子全在 $S$ 中的概率有多大。用 $u=(\log X)/B$ 表示尺度，[沿最大子素数往下筛](../number-theory/pratt-largest-child/N304-Frozen.md)给出任意固定 $0<\gamma<1$ 下的上界 $C\exp(-cu^\gamma)$。

[对数窗口稿](../number-theory/dyadic-log-windows-for-hereditary-prime-sets.md)先在一定范围内把指数推进到 1。[全尺度稿](../number-theory/a-uniform-exponent-for-every-hereditary-prime-set.md)再对同一条链使用许多模数，给出所有 $X\ge3$ 上的 $C\exp(-cu)=CX^{-c/B}$，其中 $c,C$ 是独立于 $S$ 的正常数。这里的尺度由集合自身决定。要用它读出树高的典型值，还需知道相应的 $B$ 怎样随高度变化。

## 5. Mahler 型与代数逼近的精确次数

对超越数 $x$，固定相对于有理数域的代数次数 $d$，问能否找到一列次数恰为 $d$ 的代数数 $b$，让高度 $H(b)$ 趋于无穷，同时 $-\log|x-b|/\log H(b)$ 也趋于无穷。这里的高度取本原整系数最小多项式的系数绝对值最大值。可行的次数中，最小的一个给出 Mahler 的 U 型。

[共同输入集](../number-theory/a-common-set-of-inputs-for-exact-mahler-types.md)给出一个例子。可以在正实数中选出一个 Cantor 集，使每个元素可行的次数只有 3。任取其中两个不同元素，它们的和只有 9 可行，和的平方根则只有 18 可行。排除的范围包括所有其他固定次数，哪怕次数更大。

[射影次数与精确逼近](../number-theory/projective-degree-as-an-exact-mahler-type.md)把构造放到代数簇上。例如在有光滑实点的不可约有理系数平面三次曲线上，可以选出实点，使定义在有理数域上的每个非常值有理函数在该点取值后，都只有次数 3 可行。这是对特别选出的点同时成立的结论。

## 6. 圆分多面体在哪些阶有整数分解性

取全部 $m$ 次单位根，在圆分整数格 $\mathbb Z[\zeta_m]$ 的实化空间中作凸包 $C_m$。这个空间有 $\varphi(m)$ 维。例如 105 和 210 阶都在 48 维空间里。若 $kC_m$ 中某个格点无法写成 $C_m$ 中 $k$ 个格点之和，就在次数 $k$ 出现了一个孔。

[正规性分类稿](../cyclotomic/normality.md)提出，对 $m\ge2$，所有次数都没有孔，当且仅当 $m$ 至多含两种不同的奇素因子。正面情形沿用 Beck 与 Hoşten 的结果。反面构造的关键在于，选中的顶点恰好构成一个面。它们的和除以二仍是格点，若要拆分，又没有机会借助面外的点。

[半正规性稿](../cyclotomic/seminormality.md)还给出另一种反例。若有至少三种不同奇素因子，存在内部格点 $x\in kC_m$，它在次数 $k$ 无法分解，但对每个整数 $j\ge2$，$jx$ 都能写成 $jk$ 个一次格点的和。这里同时放大了点和次数。

## 7. 105 与 210 共用整数格，次数 12 的反例为何要换

[105 阶次数 13 的说明](../cyclotomic/formalization/degree-13-105/README.md)列出两版源包。早期版在整数张量模型上工作，后续版把模型与实际圆分整数环对应起来。[最终 Lean 陈述](../cyclotomic/formalization/degree-13-105/lean/Audit.lean#L12)还排除了把见证拆成任意两个正次数格点的可能，只要两次数之和为 13。具体见证是 26 个单位根之和的一半，指数和复核方法见[源码说明](../cyclotomic/formalization/degree-13-105/lean/README.md)。

把 105 次单位根的相反数也加入，便得到所有 210 次单位根。整数格相同，凸包扩大。[210 阶的次数 13 见证](../cyclotomic/signed-210-degree-thirteen.md)仍能排除拆分。但换到[两个次数 12 的见证](../cyclotomic/two-degree-twelve-witnesses.md)，105 阶的那个点在扩大后只要 9 个根就能拼出，因此 210 阶要另选一个点。

这两篇正文第 4 节都附有可独立运行的 Python 精确算术核验，第 5 节给出 Lean 定理摘录和核验记录。对应的完整 Lean 依赖未随这两篇正文提供。单个见证只能给出首次失败次数的上界。

## 8. 如何确定第一次失败

记最早出现孔的次数为 $\delta_m$。[105 与 210 的首次失败稿](../cyclotomic/first-holes-105-and-210.md)给出两个无穷族的计算辅助证明。对每个素数 $r\ge7$，

$$
\delta_{15r}=\lceil4r/3\rceil+2,\qquad \delta_{30r}=r+5.
$$

代入 $r=7$，两者都是 12。最小性还要排除次数 1 至 11 的所有反例。为此，正文把问题化到固定的八维格，附录用 Node.js 和 Python 生成并检查有限证书，Python 部分还需要 NumPy 和 SciPy。线性规划只提出候选，最后用整数运算核对。

若阶数恰有三种不同的奇素因子 $p<q<r$，还可沿两条路线读下去。

- 阶数为偶数时，[远素数稿](../cyclotomic/signed-first-hole.md)要求 $r\ge50000q$。[十线稿](../cyclotomic/ten-lines-signed.md)给出另一组充分条件，只要 $q\ge768$，就无须限制素数间距。两稿的公式都是 $r+2q+2p-12+\mathbf{1}_{p=3}$，各素因子允许取任意正整数次幂。
- 阶数为奇数时，[五行规则](../cyclotomic/universal-two-mark.md)适用于充分大的 $p$，不限制其余两个素数的相对大小。若也想覆盖小素数，可看兼顾奇偶两类的[有限判定规则](../cyclotomic/finite-cover-rule.md)。该稿从已知素因子分解出发，规则规模很大，未给出因数分解算法或实用的速度保证。

## 9. 用最少几个单位根写出一个数，会限制它生成的域吗

现在允许使用任意阶的单位根。对非零的圆分整数 $\alpha$，设最短表示用了 $k$ 项。包含它的最小圆分域，相对于 $\mathbb Q(\alpha)$ 的扩张次数最多是多少？

[导子与扩张次数](../cyclotomic/exact-conductor-index.md)把这个最大值 $d(k)$ 与整数拆分联系起来。把 $s$ 写成若干正整数之和，记这些加数能达到的最大乘积为 $b(s)$，约定 $b(0)=1$。稿件给出的公式为

$$
(d(1),d(2),d(3),d(4))=(1,2,4,6),\qquad
d(k)=12\,b(k-5)\quad(k\ge5).
$$

另一种问法是把许多份 $\alpha$ 合在一起表示，再按份平均。[稳定长度稿](../cyclotomic/stable-gap.md)在四个不同奇素数的乘积 $N$ 所对应的圆分整数环里构造了一族例子。当最小素数趋于无穷，直接表示的最少项数与长期平均每份的最少项数之比趋于 $3/2$。这是构造达到的比值，并未把它断言为所有圆分整数的统一上限。

[返回导读](README.md) · [仓库首页](../README.md)
