# 临界区间的近等号刚性与小错配的精确极限

沿用 [NOISE](NOISE.md) 的归一化。$s=2^d$，$M_{k,d}(e)$ 是固定错配率 $e$ 的最小超额单色概率乘 $2^{\binom k2}$，$D_R$ 是固定非常量误差模式的归一化红团增量。令 $\pi_i$ 为 [NOISE (9)](NOISE.md) 中的极限分布。

**定理（工作稿）。** 任意固定 $0<\lambda\le1/14$，沿任意 $d\to\infty$、$k\ge\lambda s$ 的序列，均有
$$
 \boxed{\displaystyle
 \lim\frac{M_{k,d}(\lambda/k)}{D_R}
 =\sum_{i\ge0}\pi_i\frac{1-\exp(-\lambda 2^i)}{2^i}
 =:\mathcal L(\lambda).}\tag{1}
$$
[NOISE §6](NOISE.md) 中只在一个最大全奇异子空间的正交补内加噪声的构造达到该极限。若一列规则的归一化损失趋于这一极限，则条件于发生错配，标签的分布到这类正交补的某个陪集上的均匀分布的总变差距离趋于零。陪集可随参数而变，奇异性相对于所选最近椭圆型而言。

先固定 $\lambda$ 取上述大维数极限，随后令 $\lambda\downarrow0$，有
$$
 \mathcal L(\lambda)=\lambda-\frac34\lambda^2+\frac12\lambda^3+O(\lambda^4).
$$
这里给出的是一个保守的小区间，不能由此断言 $\lambda=1$ 时该构造仍最优。这里也未将两个极限交换。

## 1　近等号时的几何结构

记 $q=(-1)^Q$ 为最近椭圆型的符号，去掉整体反转。以 $f$ 表示逐标签错配概率，$\rho(x)=f(x)/(s^2e)$ 为发生错配时的标签分布。本节可令 $\rho$ 为任何概率质量函数。记
$$
 R=s\sum_x\rho(x)^2,\quad U(z)=\sum_x\rho(x)q(x+z),\quad
 h=-\mathbb E_\rho U,\quad w=R-h,\quad
 \eta=\frac14-\frac R2+2w.
$$
此处 $R$ 表示碰撞量。由 [TRIANGLE](TRIANGLE.md)，$\eta\ge13w/12\ge0$。记 $\mathcal D$ 为所有 $U_0^\perp$ 的陪集，其中 $U_0$ 是 $d-1$ 维全奇异子空间。我们证明下述有显式常数的结论。若 $\eta\le1/115$，则有某个 $D\in\mathcal D$ 满足
$$
 \rho(D^c)\le2.3\eta,\qquad
 2\|\rho-\operatorname{Unif}(D)\|_{\rm TV}\le2.3\eta+\sqrt{9\eta} .\tag{2}
$$

### 1.1　成对比较排除中等大小的 Fourier 系数

有 $R=1/2+4w-2\eta$，$h=1/2+3w-2\eta$，特别地 $|R-1/2|\le2\eta$，$0.48<h<0.52$。用 $A,B,C$ 表示三个独立 $\rho$ 样本，写 $V=\operatorname{Var}_\rho U$，$p_2,p_3$ 为三角形中指定两边、全部三边的 $q$ 符号都为一的概率。保留 [TRIANGLE §3](TRIANGLE.md) 推导中被略去的 $8(p_2-p_3)$，得到
$$
 9w-6\eta+2V+8(p_2-p_3)
 \le T'-T=(1+h)(2h-1)+2V+8(p_2-p_3)
 \le(2+h)w+V/(1+h).
$$
这里 $\lvert U+h\rvert\le1+h$ 只需 $h\ge0$，所以最后一式仍可用。置
$$
 M_u=\mathbf1_{q(u)=1}\Pr(A+B=u),\qquad b_u=1-|\widehat\rho(u)|,\qquad
 p=\sum_u M_u=\frac{1-h}2 .
$$
条件于 $A,B$，有 $\mathbb E_C q(A+C)q(B+C)=q(A)q(B)\widehat\rho(A+B)$。故
$$
 B_0=\sum_u M_u b_u
 \le2\Pr(q(A+B)=1,\ q(A+C)\ne q(B+C))
 =4(p_2-p_3)\le3\eta-3w .
$$

我们断言没有 $v$ 使 $b=b_v\in[1/4,1/2]$。否则按 $u,z=u+v$ 配对，置 $x=b_u,y=b_z$。每个字符偏离其主要符号的概率为相应 $b_u/2$，所以三者两两之和不小于第三者。设
$$
 C_b=\max\{4-2b,\ 2/b-2+3b/2\}.
$$
则有逐对不等式
$$
 \frac Rs[(1-x)^2+(1-y)^2]\ge
 (M_u+M_z)[1+(1-b)^2]-C_b(M_u x+M_z y).
$$
由 Cauchy，$0\le M_u,M_z\le R/s$，只需检查矩形四个顶点。只有 $M_u$ 非零时，用 $y\le b+x$ 和平方函数在 $x=0,y=b$ 的切线，代价系数 $4-2b$ 足够。只有 $M_z$ 非零时交换两个指标。两者皆取最大值时令 $a=x+y\ge b$，只需 $2-2a+a^2/2+C_b a\ge2[1+(1-b)^2]$。左侧对 $a$ 递增，在 $a=b$ 代入 $C_b$ 的第二个候选式恰好取等。

由 Parseval，求和得到 $p(1-b)^2\le R^2-p+C_b B_0$。代入 $R,p$，用 $|4w-2\eta|\le2\eta$ 及 $5.5-3C_b+1.5(1-b)^2<0$，得
$$
 (1/4+\eta)(1-b)^2\le(3C_b-3)\eta+4\eta^2.
$$
这与 $\eta\le1/115$ 矛盾。确实，只需把 $\eta$ 增到 $1/115$，左减右乘以 115 得
$$
 \frac{119}{4}(1-b)^2-3C_b+3-\frac4{115}.
$$
取 $C_b$ 的第一个表达式时这是递减函数，在 $1/2$ 仍为正。取第二个表达式时先乘 $b$ 得到凹三次式，在 $1/4$ 和 $1/2$ 均为正。

### 1.2　恢复陪集

令 $W=\{u:b_u<1/4\}$。由三角不等式和刚证明的禁区，$W$ 是子空间。对 $W$ 外的频率有 $b_u>1/2$，所以
$$
 \frac{s(p-2B_0)}R
 \le |\{u\in W:q(u)=1\}|\le |W|\le\frac{sR}{(3/4)^2}.
$$
右端来自 Parseval，严格小于 $s$。而 $p-2B_0\ge1/4-5\eta$，故左端大于 $3s/8$。因此 $|W|=s/2$，$Q$ 在 $W$ 上超过四分之三的点取零，故在 $W$ 上恒为零。理由是 $\mathbb F_2$ 上一个非零且次数至多二的多线性多项式至少在四分之一的输入上非零，固定一个最高次平方自由单项式以外的变量，再对该项的变量求和模二即知。

$W$ 上 $\widehat\rho$ 的符号是一个字符。若三个和为零的频率的主要符号乘积为负，则三个字符中必有一个偏离主要符号，但这三个事件的概率和至多为 $3/8$。取表示此字符的点 $z$，置 $D=z+W^\perp$。由正交关系，
$$
 \rho(D^c)=\frac2s\sum_{u\in W} b_u .
$$
而
$$
 \begin{aligned}
 (R/s)\sum_W b_u
 &\le\sum_W M_u b_u+\tfrac14\left(R/2-p+\sum_{u\notin W}M_u\right)\\
 &\le\tfrac14(R/2-p)+B_0\le\tfrac52\eta .
 \end{aligned}
$$
所以 $\rho(D^c)\le5\eta/R\le10.4\eta$，这里 $R\ge1/2-2/115$。

### 1.3　控制陪集外的质量

记 $\tau=\rho(D^c)$，$\nu=\rho-\operatorname{Unif}(D)=\nu_i+\nu_o$，两个下标分别指限制到 $D$ 内、外。记 $R_j=s\sum_x\nu_j(x)^2$ 以及 $h(\nu)=-\sum_{x,y}\nu(x)\nu(y)q(x+y)$。因为与 $D$ 上均匀分布卷积后，$q$ 正好变为 $-\mathbf1_D/2$（在外部沿 $W$ 某方向平移会反转符号），展开得
$$
 \eta=\tau/2+1.5(R_i+R_o)-2h(\nu).
$$
$D$ 分成四个 $W$ 陪集，同一陪集内两点的 $q$ 符号为正，异陪集间为负。因此 $h(\nu_i)$ 等于 $\tau^2$ 减去这四个有符号质量的平方和的两倍，至多为 $\tau^2/2$。记 $Z_0$ 为 $D$ 外所有 $W$ 陪集质量的平方和。由非负性 $h(\nu_o)\le\tau^2-2Z_0$，又 $R_o\ge2Z_0$。

对混合项，在 $D$ 上求和时，$q(x+y)q(x+z)$ 在 $y+z\notin W$ 时总和为零，因为它是常数乘以非平凡字符。故
$$
 \sum_{x\in D}\left(\sum_y\nu_o(y)q(x+y)\right)^2\le 2s Z_0 .
$$
由 Cauchy，
$$
 \eta\ge\tau/2-3\tau^2+7Z_0+1.5R_i-4\sqrt{2Z_0 R_i}
 \ge \tau/2-3\tau^2.
$$
已知 $\tau\le10.4\eta<0.091$。当 $0<\eta\le1/115$ 时，凹函数 $t/2-3t^2$ 在 $2.3\eta$ 和 $0.091$ 两端都严格大于 $\eta$，故 $\tau\le2.3\eta$。$\eta=0$ 时直接用初始界。最后
$$
 \sum_{x\in D}|\rho(x)-1/(2s)|
 \le\sqrt{2(R-1/2+\tau)}\le\sqrt{9\eta},
$$
证明了 (2)。

## 2　保留三阶以上的凸余项

固定 $e=\lambda/k$ 和 $k\ge\lambda s$。在均匀拉格朗日陪集 $A$ 上令 $p_A$ 为调整后的最近椭圆符号，记
$$
 X=k\mathbb E_{x\in A}f(x)=\lambda s\,\rho(A),\qquad
 Y=k|\mathbb E_{x\in A}p_A(x)f(x)|.
$$
沿用 [CRITICAL](CRITICAL.md) 的局部红团值 $T_A$ 和系数 $C$。置
$$
 g(z)=1-\exp(-z)-z+z^2/2 \quad(z\ge0).
$$
这是凸的非减函数，且 $0\le g'(z)\le z^2/2$。令 $g_k$ 在 $[0,k/16]$ 等于 $g$，其后用该端点的切线延拓。则 $g_k$ 仍凸且非减。我们有一致的估计
$$
 \frac32\left(T_A/C-1/3\right)
 \ge X-X^2/2+2Y^2+g_k(X)-o(1).\tag{3}
$$
在 $X\le k/8$ 时，这就是 [CRITICAL (2)](CRITICAL.md)，因为 $g_k\le g$。当 $X>k/8$ 时，$g''(z)=1-\exp(-z)$ 在 $z\ge k/16$ 上最终至少为 $3/4$，所以
$$
 X-X^2/2+g_k(X)\le1-\frac38(X-k/16)^2\le1-\frac{3}{32}X^2.
$$
若 $Y\le X/5$，加上 $2Y^2$ 后右端仍趋于负无穷。若 $Y>X/5$，则 $2Y/k>1/20$，由 [STABILITY (3)](STABILITY.md) 的凸性余量，左端至少指数增长，仍有 (3)。

对 (3) 求平均。由 [TRIANGLE](TRIANGLE.md) 的矩公式，
$$
 \mathbb E(X-X^2/2+2Y^2)
 =\lambda+\lambda^2\frac{s}{s+1}\left(-\frac34+\eta\right).
$$
又 $k\ge\lambda s$ 使蓝团最终消失，$R_*/C\to1/3$，$D_R/C\to2/3$。为避免对无界损失乘相对误差，以下始终先估计 $\frac32(R_{\rm red}/C-1/3)$，最后只在损失有界的子列上转回 $D_R$ 的单位。极小规则确实满足此条件，由 [NOISE §6](NOISE.md) 的上界即知。

## 3　正交补上的切线

先考虑 $\eta\le1/115$，取 (2) 中给出的 $D$，置
$$
 Z=s\,\operatorname{Unif}(D)(A)=|A\cap D|/2,\qquad X_D=\lambda Z .
$$
沿 $D$ 的方向平移不改变 $Z$，所以对所有 $x\in D$，$\mathbb E_A[\mathbf1_{x\in A}g_k'(X_D)]$ 相同，此处 $\mathbb E_A$ 表示在全部陪集上平均。利用 $g_k'\ge0$ 和切线不等式，
$$
 \begin{aligned}
 \mathbb E g_k(X)
 &\ge\mathbb E g_k(X_D)+\mathbb E[(X-X_D)g_k'(X_D)]\\
 &\ge\mathbb E g_k(X_D)-\rho(D^c)\mathbb E[X_Dg_k'(X_D)]\\
 &\ge\mathbb E g_k(X_D)-1.15\eta\lambda^3\mathbb E Z^3 .
 \end{aligned}\tag{4}
$$
第二步只舍去了 $D$ 外的非负项，$D$ 内的平均系数恒定。这一步使损失与 $\eta$ 成正比，而无需用总变差距离代替 $\rho(D^c)$。

给定 [NOISE (9)](NOISE.md) 的交维数 $I=i$，随机变量 $Z$ 以概率 $2^{-i}$ 取 $2^i$，其余取零。由该式的可和上界，$Z$ 的任意固定阶矩一致有界。$\mathbb E Z=1$，$\mathbb E Z^2\to3/2$，$\mathbb E Z^3\to3$。后两式也可直接令 $J=2^I-1$，对 $U_0$ 内的非零向量和不同非零有序向量对计数，得到
$$
 \mathbb E J=\frac{s/2-1}{s+1}\to\frac12,\qquad
 \mathbb E J(J-1)=\frac{2(s/2-1)(s/2-2)}{(s+1)(s+2)}\to\frac12 .
$$
故 $\mathbb E g_k(X_D)\to\mathcal L(\lambda)-\lambda+3\lambda^2/4$，用 $0\le g_k(\lambda Z)\le(\lambda Z)^2/2$ 即可交换和与极限。

在 $\eta\le1/115$ 时，将 (4) 代回 (3) 的平均，因 $1.15\lambda\,\mathbb E Z^3\to3.45\lambda\le3.45/14$，得
$$
 \frac32(R_{\rm red}/C-1/3)\ge \mathcal L(\lambda)+\tfrac1{100}\lambda^2\eta-o(1).
$$

### 3.1　远离等号时换用另一条切线

对任意固定的 $\lambda>0$，写 $H(z)=(1-\exp(-z))/z$，在 $t=3\lambda/2$ 处取切线 $a-bz$。由 [CRITICAL (2)](CRITICAL.md) 得
$$
 \tfrac32(T_A/C-1/3)\ge aX-bX^2+2Y^2-o(1).
$$
这里 $X>k/8$ 的情形也一致成立。若 $Y\le\sqrt b X/2$，右边至多为 $aX-bX^2/2$，否则 $2Y/k>\sqrt b/8$，由 [STABILITY (3)](STABILITY.md) 得到指数下界。取平均，用 $0<b\le1/2$，得到
$$
 \begin{aligned}
 \tfrac32(R_{\rm red}/C-1/3)
 &\ge \lambda H(t)+\lambda^2\frac{s}{s+1}\left(2b\eta+(2-4b)w\right)-o(1)\\
 &\ge \lambda H(t)+2b\lambda^2\frac{s}{s+1}\eta-o(1).
 \end{aligned}\tag{5}
$$
设 $I\sim\pi$，$M_j=\mathbb E\,2^{jI}$。由 [NOISE (9)](NOISE.md)，$i\ge1$ 时 $(2^i-1)\pi_i=\pi_{i-1}/2$，故 $M_{j+1}=(1+2^{j-1})M_j$。前五个矩为 $1,3/2,3,9,45$。对 $1-\exp(-z)$ 的上界展开至五次，下界展开至四次，Taylor 余项的符号在 $z\ge0$ 时确定。因此
$$
 \mathcal L(\lambda)-\lambda H(t)
 \le\lambda^3\left(\frac18-\frac{15}{64}\lambda+\frac38\lambda^2\right).
$$
当 $\eta>1/115$ 且 $0<\lambda\le1/14$，有 $2b=2\int_0^1u\exp(-tu)\,du\ge1-\lambda$。又
$$
 1-\lambda-115\lambda(1/8-15\lambda/64+3\lambda^2/8)>0.02 ,
$$
因为左侧递减且在 $1/14$ 成立。代回 (5)，对所有充分大的 $d$ 得
$$
 \tfrac32(R_{\rm red}/C-1/3)\ge
 \mathcal L(\lambda)+\tfrac1{100}\lambda^2\eta-o(1).
$$
两种情况下余项均对规则一致。与 [NOISE §6](NOISE.md) 结合即得 (1)。达到同一极限的规则必须有 $\eta\to0$，故由 (2) 得到条件错配分布的刚性。最后对 $1-\exp(-\lambda Z)$ 展开到三阶，利用四阶矩有界得到所述小 $\lambda$ 展开。

## 4　对 $\lambda=1$ 的推论

这一节取 $k=s,e=1/k$。当 $\eta\le1/115$，在 (4) 第二行直接估计切线斜率。由于 $g_k'\le g'$，有
$$
 \mathbb E[Zg_k'(Z)]\le\mathbb E[Z^2-Z+Z\exp(-Z)]
 \longrightarrow 1/2+\sum_i\pi_i\exp(-2^i)<0.782 .
$$
这里用 $\pi_0<0.63$，其余指数至多为 $\exp(-2)$。只保留这个上界，已能得到所需的数值结论。若在 (4) 第一行还保留 $D$ 外的斜率，则可证明上述构造在 $\eta\le1/115$ 的范围内渐近最优。

具体地，$D=z+W^\perp$。给定 $x\notin D$，在含 $x$ 的随机拉格朗日陪集 $A=x+U$ 上，$I=\dim(U\cap W)$ 仍有 [NOISE (9)](NOISE.md) 的分布。条件于 $I=i$，交空间在 $W$ 的 $i$ 维子空间中均匀，因先选交空间的计数与其位置无关。此时 $A$ 与 $D$ 相交等价于 $x-z$ 与 $U\cap W$ 正交。因 $x-z$ 在 $W$ 上给出非零线性形式，相交概率为
$$
 \frac{2^{d-1-i}-1}{2^{d-1}-1}\longrightarrow 2^{-i}
$$
（对固定 $i$）。这由计数包含给定子空间的超平面得到。相交时 $Z=2^i$，否则 $Z=0$。因此 $D$ 外每点在 (4) 的一阶项中的系数
$$
 s\,\mathbb E_A[\mathbf1_{x\in A}g_k'(Z)]
 \longrightarrow \lim \mathbb E_A g'(Z)=1-\mathcal L(1)>0.45297.
$$
这里用 $0\le g_k'(Z)\le Z$ 及 (9) 的可和上界。故 (4) 中的实际损失至多为 $(0.782-0.45297)\rho(D^c)+o(1)$，配合 (2)、(3) 得
$$
 \tfrac32(R_{\rm red}/C-1/3)\ge\mathcal L(1)+0.24\eta-o(1)
 \qquad(\eta\le1/115).
$$
这说明想严格改进此构造，需要离开上述邻域。
当 $\eta>1/115$，(5) 给出下极限至少为
$$
 H(3/2)+2(-H'(3/2))/115>0.52132.
$$
按两个范围分别取子列可得
$$
 0.52132<\liminf\frac{M_{s,d}(1/s)}{D_R}
 \le\limsup\frac{M_{s,d}(1/s)}{D_R}
 \le\mathcal L(1)<0.54703.
$$
严格数值比较见[有理数验算](noise_check.py)。结合[四阶矩估计](HERMITE.md)可将这里的下界进一步提高到 $0.54558$。两个极限是否相等仍未确定。
