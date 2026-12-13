# 数学研究手稿

这里收录可独立阅读的阶段性证明稿。稿件经过内部交叉复核，尚未由外部同行评审，不主张发表优先性。

## 首批正文

- [混特征下的二阶矩阵 pro-2 恒等式](groups/pro-2-identity.md)：自足证明稿。§§2–7 是整系数逐阶逼近，§8 转到一般矩阵，§9 检查非平凡性。
- [同一幂塔，不同的交换对乘子](groups/index-two-shared-power-tower.md)：两个指数二子群共享闭幂塔，但乘子之差可任意大。
- [Loxton 的圆分整数长度问题](cyclotomic/loxton-pivot.md)：最大共轭模和平均共轭模平方的匹配上下界。

## 怎么看更新

从[近期研究归档](research-releases/README.md)可直接浏览新稿、复算入口及验证范围。

看提交记录可追踪正文改动。后续按分支把可读稿和复核结论一起加入；未完成的论证会明确标注，不与已复核的结果混放。绝对 shtuka 的原始定义仍未确定。

## 2026-12-12 · 第二批

- **Tate 类**：[算术阈值](tate/mixed-abelian-characteristic.md) · [几何阈值](tate/geometric-abelian-ordinary.md) · [等型情形四篇，从循环分裂域开始](tate/cyclic-primary-reduction.md)
- **Gersten 与 K 理论**：[三维的可逆有限系数](gersten/transverse-effacement.md) · [加权 Abel 格与第一层 K₂ 核](k-theory/weighted-abel-lattices-and-first-k2-kernels.md)
- **圆分整数**：[单位根和的精确导子指数](cyclotomic/exact-conductor-index.md) · [圆分格行列式与临界温度](cyclotomic/primorial-determinant.md)
- **pro‑p 群**：[指数二与共同幂塔](pro-p/dyadic-index-two-towers.md) · [四篇同余塔手稿导读](pro-p/congruence-towers/README.md)

## 2026-12-12 · 第三批

- [只用一个有限 K 理论核恢复 Newton 多边形](k-theory/newton-polygon-from-one-finite-k-kernel.md)
- [同余塔轮廓中文导读](pro-p/congruence-towers/profile-guide.md)：秩一序列的完整刻画、逐层构造与周期伸缩。
- **Tate 算术补篇**：[二次范数提升](tate/quadratic-norm-lift.md) · [双二次相位提升](tate/biquadratic-phase-lift.md) · [指定素域同时取等](tate/prime-field-simultaneous.md) · [两条惯性导子](tate/two-inert-conductors.md)

## 2026-12-12 · 第四批

- **K₀ 与 Jacobian**：[无穷小探针](k-theory/universal-infinitesimal-probes-and-newton-inversion.md)、[只加一个拉回就区分的曲线例](k-theory/pointwise-k0-and-one-pullback.md)、[亏格 16](k-theory/genus-sixteen-three-point-minimum.md)、[亏格 8 的商曲线](k-theory/genus-eight-after-normalizer-quotients.md)。
- **Tate 类**：[全维数精确公式](tate/complete-dimension-law.md) · [极值刚性](tate/rigidity-and-minimal-degree.md)。
- **同余塔**：[完整同余图导读](pro-p/congruence-towers/diagram-guide.md) · [标记整图](pro-p/congruence-towers/marked-integral-diagrams.md) · [有限商看不见的交换对类](pro-p/congruence-towers/finite-quotients-invisible.md)。

## 数论之外 · 探索稿

[八个问题的第一轮实验](beyond-arithmetic/README.md)　·　[统一复算入口](beyond-arithmetic/verify.py)

- [环面秩与七维底空间](beyond-arithmetic/toral-rank/NOTE.md) · [四维 Schoenflies 与外指流](beyond-arithmetic/schoenflies/NOTE.md) · [五维接吻数与第 41 个点](beyond-arithmetic/kissing-5/NOTE.md)
- [Kaplansky 与非唯一乘积](beyond-arithmetic/kaplansky/NOTE.md) · [Ramsey 与辛配对翻色](beyond-arithmetic/ramsey/NOTE.md) · [Hilbert 16 与四环证书](beyond-arithmetic/hilbert-16/NOTE.md)
- [图积核的 Farrell–Jones 扩张](beyond-arithmetic/farrell-jones/NOTE.md) · [高维 Borel 刚性与单值化延拓](beyond-arithmetic/borel/NOTE.md)

这些探索稿给出有条件的结论、特例和方法的局限。程序只复核有限计算，八个一般问题均未在此解决。
