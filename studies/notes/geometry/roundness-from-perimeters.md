# 从最大内接周长推断圆度 / Roundness from maximal inscribed perimeters

**读者入口。** 容易混的是三个不同问题：两把尺能否识别椭圆？固定面积时一把尺能否量出离圆盘多远？越量越高阶时，小误差公式是否仍然成立？下面分别给出范围和入口。内部复核，未外审；不作首证声明。

## 1. 识别形状不等于控制误差

- **在椭圆族内：** [最大三角形和最大五角星周长唯一恢复两根半轴](ellipse-triangle-pentagram-all-axis-ratios.md)，包括圆和任意薄的椭圆。这是 [Corentin Fierobe，arXiv:2603.09439v1，定理 1](https://arxiv.org/html/2603.09439v1#S1) 在旋转数 1/3 和 2/5 的特例；本库给出直接三角证明。[反演误差的最优小噪声模量](ellipse-two-lengths-sharp-stability.md) 是单独的定量结论，优先权未核定。
- **在一般凸体中：** 任意预先指定的有限组奇星读数都不够。[解析反例](finite-star-lengths-nonrigidity.md)保留圆的指定读数，却不是椭圆。这些反例不同时保留圆的面积。
- **固定面积后：** 对面积 π、以 Steiner 点归心的凸体，单位圆盘唯一最小化这些周长。读数略高可以给出 Hausdorff 误差，下面给的是最坏情况，不是从读数唯一反推轮廓。光滑强凸情形的定性基线见 [Baranzini–Bialy–Sorrentino，arXiv:2509.06915v2，定理 4.1 与 §4.3](https://arxiv.org/html/2509.06915v2#S4.SS2)；定面积的长度比较可由该文的同周长比较、缩放和等周不等式推出。

## 2. 一张表：圆度误差的最佳首项

令 D 为单位圆盘，L_q 是边界上 q 个点按凸序编号、每次跳 (q−1)/2 个位置所得周长的最大值。q 为奇数；不是普通绕一圈的多边形。圆盘读数 M_q=2q cos(π/(2q))。绝对超额 Δ=L_q−M_q，相对超额 η=Δ/M_q。

| 观测 | 最坏 d_H(K,D) 的小误差首项 | 证明 |
|---|---|---|
| 最大内接三角形 | 2/3^(5/4) · √Δ（相对系数 2/√3） | [定值、上界与恢复](disk-triangle-sharp-hausdorff-constant.md) |
| 任意固定奇数阶最高绕数星 | C_q√Δ，其中 C_q 有显式正项和及有限三角公式；C₅≈0.34404044 | [完整系数公式](disk-odd-star-sharp-hausdorff-constant.md) |
| 仅量直径 | √(diam/2−1)，即相对系数 1 | [直径端点](disk-diameter-sharp-endpoint.md) |
| q→∞、η→0 同时 | √η，无相对速率限制；任何预指定序列都可逼近 | [联合上界及解析常宽恢复](disk-odd-star-joint-hausdorff-limit.md) |

直径一行的平方根阶是经典结果（[Groemer（1988），定理 1(b)](https://doi.org/10.4153/CMB-1988-048-3)；[Maggi–Ponsiglione–Pratelli（2014），定理 2 与注 3](https://arxiv.org/pdf/1104.4074#page=2)）。这里的定量内容是固定 Steiner 中心、等面积下的系数 1；[直径稿附录](disk-diameter-sharp-endpoint.md#附用-groemer-常宽补全得到显式有限误差界)还给出有限误差上界。

所有上界均允许角点；达到首项的构造可以是实解析严格凸体。想要对某一个有限读数立即给出保证，查[三角周长的全局无光滑误差界](disk-triangle-global-nonsmooth-stability.md)，不要直接把渐近首项当保证。另一个[固定平均支撑线的差估计](odd-star-perimeter-mean-support-gap.md)使用的是不同归一化和范数。

## 3. 逼近最坏情况的凸体长什么样？

[固定三角形](disk-triangle-near-extremizer-profile.md)的极值归一形变有三处导数跳跃。[直径及联合高阶极限](disk-odd-star-joint-hausdorff-limit.md)则收敛到同一个奇频形变：在 0≤θ≤π 上是 cos θ+(2θ−π)sin θ，按偶性和 π 反周期延拓。近饱和序列对齐后强 H¹ 收敛。这些折点属于归一化的极限形变，并不意味着逼近它的实际凸体有折角。

**English abstract.** The triangle–pentagram identification is a direct special case of Fierobe’s two-mark theorem. Finitely many readings do not determine an arbitrary convex body. Imposing fixed area instead gives sharp Hausdorff stability around a disk. For each fixed odd winding star the sharp small-deficit coefficient is explicit. In the joint limit of high odd order and small relative excess the best coefficient is 1, with no scale restriction. Analytic constant-width bodies attain the limit for any prescribed joint rates. All claims here are internally checked, not externally reviewed.
