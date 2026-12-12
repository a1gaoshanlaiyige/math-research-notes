# 同余塔中真正增长的部分 / Growth of congruence towers

**如果极限只有一个自由坐标，每一层到底能长多快？** 答案比只给一个斜率更精确。任取素数 p，可以先任意写一段 0、1，再把任一至少含一个 1 的有限串无限重复。用 $`w(m)`$ 表示前 m 位之和。存在一个二步幂零 Lie 格及其对应的一致 pro-p 群，使二阶同调除以交换对生成的类之后，极限为 $`\mathbf Z_p`$，第 m 层恰为 $`\mathbf Z/p^{w(m)}`$，每一步都是通常的约化。反过来，若极限为 $`\mathbf Z_p`$，它在各层的像只能这样增长。

例如先写 001，再反复写 0101，得到的前七个指数是 0、0、1、1、2、2、3。开头停了几层、什么时候第一次增长、长期平均每层长多少，都可直接从串中读出。这里的层数从规定的缩放深度开始数；指数 0 表示平凡群。

**读法。** 这三篇研究手稿续接[第一组的记号与比较定理](README.md)。B 是二阶同调的商，不是其对偶。取 $`G=\exp(p^hL)`$，奇素数时 $`h\ge1`$，二进时 $`h\ge2`$。第 m 层用 $`G/G^{p^{m+h}}`$，不是 $`G/G^{p^m}`$。一般情形只对极限在每层的像作增长断言：可能还有[不能兼容提升的有限部分](persistent-classes.md)。

1. [Exact dilation and intrinsic slopes](exact-dilation.md) **[D]**。在任意秩，滤去有限项后，存在一个固定的有理线性算子 D 和正整数 P，使核格满足 $`\Gamma_{m+P}=D\Gamma_m`$。D 可对角化，特征值为 $`p^{d_i}`$，$`1\le d_i\le P`$。斜率 $`d_i/P`$ 和相应的递增滤过只取决于有理 Lie 代数，对任意 Lie 映射函子化。这里不声称每个核格能同时按特征坐标整分裂。
2. [Periodic staircases](periodic-profiles.md) **[P]**。纯周期的反向构造。先用秩一矩阵逼近实现一个局部下界，再通过非对角块取不同下界的最大值。非分歧扩张提供足够多的剩余类作插值，最后只留一个底环坐标，因而小素数也没有额外扭项。
3. [Which rank-one profiles occur?](rank-one-profiles.md)。完整的当且仅当，包括任意有限前缀。必要性用 [D]；充分性用 [P] 的构造加上在单位处有界延迟的二次多项式，将前缀与长期周期分开实现。

**Dependencies.** [D] uses [persistent-classes.md](persistent-classes.md), including the group comparison of [schur-comparison.md](schur-comparison.md). [P] only needs the class-two formula. The classification uses [D] for necessity and [P] for sufficiency.
