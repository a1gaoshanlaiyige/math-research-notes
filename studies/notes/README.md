# 数学研究札记 · 系数理想、凸几何、球面能量与两项复核

首批归档：2026-12-20。以下按主题整理：每节先放推荐入口，后列专门稿与复算。证明和证书是内部复核，不等于外审或首证认定。

## CVV：泛多项式的系数理想

任意有限个正次数的一元因子、任意普通幂：交式在交换底环成立；域上为不可删准素分解。指定商的 socle 集中在顶层。这是旧候选稿的独立重构。

**从这里读：** [普通幂交式与域上的不可删准素分解](algebra/cvv-ordinary-power-intersection-proof.md)

- [零次泛因子的分解与冗余边界](algebra/cvv-constant-factors-boundary.md)

- [CVV：三个一次因子](algebra/cvv-three-linear-forms.md)
- [一次幂一般证明](algebra/cvv-first-power-reflection-proof.md)
- [三个一次因子的全幂 socle 证明](algebra/cvv-three-linear-all-powers-socle-proof.md)
- [平方与三次幂的整系数 socle](algebra/cvv-three-linear-powers-integral-socle.md)
- [一般顶层基的独立短证](algebra/cvv-top-degree-standalone.md)
- [四个一次因子](algebra/cvv-four-linear-integral-pairing.md)
- [§6 融合复核](algebra/cvv-section6-fusion-audit.md)
- [§7 普通幂复核](algebra/cvv-section7-powers-audit.md)
- [与 CVV 原问题逐项对照](algebra/cvv-three-factor-crosswalk.md)
- [一手文献对照](algebra/cvv-primary-source-comparison.md)
- [一次 × 一次 × 二次：s=2 的整数证书](algebra/cvv-112-s2-integral-socle.md)
- [两个一次因子加任意次数：所有幂的证明](algebra/cvv-two-linear-one-arbitrary-all-powers.md)
- [任意因子次数与幂：最高层 socle 的通用证明](algebra/cvv-arbitrary-degrees-all-powers-detection.md)
- [最深项不可删的显式证人](algebra/cvv-deepest-term-witness.md)

## 椭圆、圆盘与星形标长

三角形与五角星周长可恢复任意椭圆：这是 [Corentin Fierobe，arXiv:2603.09439v1，定理 1](https://arxiv.org/html/2603.09439v1#S1) 的一个特例，本库保留直接证明及单独的反演误差分析。对一般凸形，两种读数不够。圆盘一支有允许角点的[全局 Hausdorff 误差界](geometry/disk-triangle-global-nonsmooth-stability.md)。固定平均支撑线时，任意奇数阶标星的[最佳稳定系数渐近为 π²/(2q)](geometry/odd-star-perimeter-mean-support-gap.md)；这不是普通单圈凸多边形的结果。

**从这里读：** [椭圆识别、圆度误差与高阶标星：一页导读](geometry/roundness-from-perimeters.md)

- [椭圆：三角形与五角星适用于所有轴比](geometry/ellipse-triangle-pentagram-all-axis-ratios.md)

- [一般凸曲线的反例](geometry/finite-star-lengths-nonrigidity.md)
- [圆盘内等号与误差界](geometry/contained-disk-star-equality-stability.md)
- [反演稳定性](geometry/ellipse-two-lengths-sharp-stability.md)
- [局部轴比稿](geometry/ellipse-two-marked-lengths-15-7-5.md)
- [原 53 边稿](geometry/ellipse-two-marked-lengths.md)
- [圆盘一阶变分与定面积刚性](geometry/disk-star-length-variation-and-area-rigidity.md)
- [定面积下的二阶变分](geometry/disk-maximal-triangle-second-variation.md)
- [最大内接三角周长：圆盘的局部定量稳定性](geometry/disk-triangle-local-quantitative-stability.md)
- [最大内接三角周长：无光滑假设的全局误差界](geometry/disk-triangle-global-nonsmooth-stability.md)
- [最大内接三角周长：最佳小误差系数 2/3^(5/4)](geometry/disk-triangle-sharp-hausdorff-constant.md)
- [逼近最佳系数的唯一归一形变](geometry/disk-triangle-near-extremizer-profile.md)
- [所有奇数最高绕数标星：最佳 Hausdorff 小误差系数](geometry/disk-odd-star-sharp-hausdorff-constant.md)
- [高阶标星的直径端点：最佳系数、极限形变与常宽恢复](geometry/disk-diameter-sharp-endpoint.md)
- [奇数标星：阶数与误差同时变化的锐界及任意速率恢复](geometry/disk-odd-star-joint-hausdorff-limit.md)
- [最大内接三角周长：固定平均支撑线的定量差](geometry/triangle-perimeter-mean-support-gap.md)
- [任意奇数阶标星周长：固定平均支撑线的定量差](geometry/odd-star-perimeter-mean-support-gap.md)

## 球面弦长能量

同一球面上，正则单形与若干对正交的对跖点，在已有实际失稳阈值的情形，稳定侧最小路径损失现都有显式领先项。令 δ 为距临界指数的差。

| 对跖点对数 | 适用的单形顶点数 | 最小路径损失 |
| --- | --- | --- |
| 1 对 | 至少 6 | [三次阶与精确系数](geometry/spherical-energy-cubic-constant-single-pair.md) |
| 2 对 | 至少 4 | [二次阶与精确系数](geometry/spherical-energy-quartic-constant-two-pairs-all-simplices.md) |
| 至少 3 对 | 至少 4 | [三次阶与精确系数](geometry/spherical-energy-cubic-constant-all-pair-counts.md) |

**从这里读：** [实际失稳阈值](geometry/spherical-energy-one-simplex-antipodal-thresholds.md) → [最近改进点的距离](geometry/spherical-energy-stability-radius-near-threshold.md) → [改进路径的损失](geometry/spherical-energy-near-threshold-minimax-barrier.md)。这不是全局构型分类。

- [球面弦长能量](geometry/spherical-chord-energy.md)
- [局部极值证明](geometry/spherical-chord-energy-local-proof.md)
- [不均衡块的二阶判据](geometry/spherical-energy-imbalanced-hessian.md)
- [精确失稳阈值](geometry/spherical-energy-one-simplex-antipodal-thresholds.md)
- [临界点的三阶与四阶失稳证明](geometry/spherical-energy-instability-at-criticality.md)
- [改进路径的最小暂时损失](geometry/spherical-energy-near-threshold-minimax-barrier.md)
- [三次势垒的领先常数](geometry/spherical-energy-cubic-barrier-leading-constant.md)
- [四面体加三对对跖点：领先常数闭式](geometry/spherical-energy-cubic-constant-three-pairs-tetrahedron.md)
- [三对对跖点加任意正则单形：领先常数与等号分类](geometry/spherical-energy-cubic-constant-three-pairs.md)
- [四对对跖点加正则单形：领先常数与等号分类](geometry/spherical-energy-cubic-constant-four-pairs.md)
- [任意至少三对对跖点：三次势垒显式公式、等号与小尺寸例外](geometry/spherical-energy-cubic-constant-all-pair-counts.md)
- [两对对跖点：四次势垒的精确变分常数](geometry/spherical-energy-quartic-barrier-leading-constant.md)
- [四面体加两对对跖点：四次势垒闭式](geometry/spherical-energy-quartic-constant-two-pairs-tetrahedron.md)
- [两对对跖点加任意四顶点以上单形：四次势垒闭式](geometry/spherical-energy-quartic-constant-two-pairs-all-simplices.md)
- [恰一对对跖点：Schur 临界支的三次势垒系数](geometry/spherical-energy-cubic-constant-single-pair.md)

## Chernoff：布朗运动减抛物线的峰位置

最优高斯因子针对峰位置的密度，不是峰高或峰位置的标准差；附复算证书。

**从这里读：** [Chernoff 峰位置密度](probability/chernoff-audit.md)

- [复核附录](probability/chernoff-location-audit-appendix.md)
- [可运行证书](probability/chernoff-certificate.js)

## PA 风格有限检查

仅限指定编码。已全量复核恰八字节：1,702 串通过，其中首次必须跨行的判断是 `[] ⊢ ⊥⇒⊥`，不是矛盾。五至八字节未跑 Lean；不推出 PA 一致或不一致。

**从这里读：** [八字节全量审计与复算脚本](logic/pa-eight-byte-audit.md)

- [七字节穷尽与最短跨行引用](logic/pa-seven-byte-audit.md)

- [六字节](logic/pa-six-byte-audit.md)

- [五字节](logic/pa-five-byte-audit.md)

- [PA 风格检查器：三字节](logic/pa-three-byte-audit.md)
- [四字节](logic/pa-four-byte-audit.md)

这里区分证明短稿、有限案例、复算摘要和一般猜想。内部复核不等于外审，也不构成首证声明。已公开旧稿仍见 [math-research-notes](https://github.com/a1gaoshanlaiyige/math-research-notes)；本库不改变旧库的内容或可见性。
