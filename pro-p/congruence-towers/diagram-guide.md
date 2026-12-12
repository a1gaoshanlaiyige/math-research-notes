# 怎样的同余塔能出现？ / Which congruence diagrams occur?

**先试一件小事。** 任写一串有限维 $`\mathbf F_p`$ 向量空间，在相邻两项之间任画一个往前的线性映射，最前面再接上零。这样写出的任何有限串，都能由**同一个**二步幂零一致 pro-p 群的连续若干个幂商实现。我们看的量是二阶同调除以交换对生成的类，而非整个二阶同调。甚至可以让它在这段之后立刻永远为零。

一般的有限阿贝尔 p 群串也有一条精确规则：每一步的核和余核都要被 p 杀掉。无限串不同。即使所有项都是同一个二维 $`\mathbf F_p`$ 空间，每一步都用同一个非零平方零矩阵，也无法一直延伸成这样的同余塔。它的逆极限为零，因而所有项都来自无法从极限提升的部分；而这一部分在足够深时只能按乘 p 约化。

**如何读。** 各篇均为研究手稿。层数沿用[同余塔导读](README.md)和[增长导读](profile-guide.md)的约定：群为 $`\exp(p^hL)`$，第 m 项取其第 $`p^{m+h}`$ 幂商，奇素数 $`h\ge1`$，二进 $`h\ge2`$。第零项为零。

1. [Reduction diagrams of congruence Bogomolov quotients](reduction-diagrams.md) **[C]**。先看第 1 和第 6 节的分类与例子。除了每一步的核与余核条件，还要检查极限的有限生成性、去扭核格的最终周期伸缩，以及不能提升的部分在尾端的阶和过渡。每个可行的完整塔都能在二步类中精确重现，也保留开头的非分裂扩张。第一个定理只给约化箭头，第二个另指定由外积代表乘 p 定义的反向箭头。
2. [Every eventually dilating filtered module occurs in class two](filtered-modules.md) **[R]**。逆构造的核心。用秩一矩阵把一组二次同余的取值编码成接近交换的楔。可同时指定任意有限生成极限模、扭元、全部例外层和不同增长方向的整数耦合。构造及二步群计算可独立阅读。
3. [The exact Smith cost of a congruence diagram](smith-cost.md)。观察到整条塔后，能倒推出原 Lie 格的阿贝尔化至少有哪些扭因子。例如，若仅在第 s 层出现一份 $`\mathbf F_p`$，阿贝尔化就必须有一个恰为 $`p^s`$ 阶的循环直和项。每一阶的下界可以同时达到。
4. [Projective moments and the cost of separating congruence slopes](projective-moments.md)。不同斜率并不保证整数坐标可分开。二进的例子在第 $`3q`$ 层有核格 $`(2^q u,2^{2q}v)`$，其中 $`u\equiv v\bmod2`$。换任何固定有理基、只看任意稀疏的无穷多个这些层，依旧不能同时对角化。一般秩的最小亏损由射影直线上的带标点 Vandermonde 行列式计算。

**Dependencies.** The proof of necessity uses [the general comparison](schur-comparison.md), [the persistent finite summand](persistent-classes.md) and [exact dilation](exact-dilation.md). The converse direction in [C] builds on [R], independently of the general comparison. The Smith-cost paper refines [C]. The projective-moment example can be read separately.
