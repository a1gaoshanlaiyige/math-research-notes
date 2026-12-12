# 从第四列的秩分布得到十维下界

沿用[一阶矩手稿](ASYMPTOTIC.md)的假设。$T^r\to X\to B$ 是主丛，$B$ 为连通有限 CW 复形，满足十维有理 Poincaré 对偶和 $H^1(B;\mathbb Q)=0$。假设 $r\ge1$ 个陈类有理线性无关。记

$$
(n,m,\ell,s)=(b_2,b_3,b_4,b_5)(B),\qquad
A=\ell-n-m+s/2,\qquad b=2^{-r}b(X).
$$

**定理（工作稿）。** 沿任意 $r\to\infty$ 的序列，若

$$
\boxed{ A\le \frac{14.9n+3.3s}{\sqrt r} },
$$

则充分大的项都有 $b>1$。更精确地，若 $A\le o(n/\sqrt r)$，则 $\liminf b\ge 10.28$。没有对 $b_3,b_5$、陈类乘法秩或 $n$ 的增长速度加额外限制。

还有两条必要条件。若 $b$ 有界，则

$$
\boxed{\displaystyle
\limsup\frac{s\sqrt{\log r}}{n\sqrt r}\le1,\qquad
\limsup\frac{\log n}{r}\le 0.02719.}
$$

第 3 节给出有限秩的直接下界，第 4、5 节证明上述极限，第 6 节在[切片秩](TRACES.md)较大时进一步放宽 $A$ 的限制。第 7 节利用[相邻列的密度估计](DENSITY.md)加强远端下界，后续见[多节点估计](SHADOWS.md)。所有对数取自然对数。任意陈类秩的推广见[有限覆盖归约](EIGHT.md)。

## 1　消去五组微分

用 $C_q=\binom rq$，约定越界为零，记 $\langle D\rangle=2^{-r}\sum_q D_q$。保留[一阶矩手稿式 (5)、(6)](ASYMPTOTIC.md)的全部记号。$V_q$ 为 $d_2^{4,q}$ 的秩，$F_i$ 为第 $i$ 列的最终维数序列。令

$$
P_2=C^++G+H+F_2,\qquad P_3=G^*+Z+F_3,\qquad C_q^+=C_{q+1}\quad(0\le q\le r).
$$

$G,H,Z$ 分别指从第二列发出的 $d_5,d_6$ 和从第三列发出的 $d_4$ 的秩，星号表示对偶。$\langle F_i\rangle=f_i$，$F=f_2+f_3$，故 $b/2=2^{-r}+F+f_4+f_5/2$。

取任意满足 $h(r-q)=h(q)$ 的有界实序列。定义 $h_i(q)=h(q-i)$、$\Sigma_i=\langle Ch_i\rangle$、$H_i=-\Sigma_i$。有

$$
\boxed{\displaystyle
nH_2+(m-\ell)H_1+\frac s2\Sigma_0
=\langle Vh\rangle-\langle P_2 h_2+P_3 h_1\rangle
 +\langle F_4 h_1+F_5 h/2\rangle .} \tag{1}
$$

只须给第二至第五列的维数恒等式依次乘 $-h_2,-h_1,h_1,h/2$ 后求和。$2\to4$ 的两端用相同权重异号抵消，$2,3\to5$ 的两支各与一对中列项抵消。$2,3\to6$ 的两支则与从第四列发出的对偶箭头抵消。例如 $d_4^{2,q}$ 的对偶源纤维次数为 $r+3-q$，有 $h_1(r+3-q)=h_2(q)$。最后 $V_q=V_{r+1-q}$ 给出 $\langle Vh_1\rangle=\langle Vh\rangle$。这一步完全消去了前篇中心格检验中出现的 $2\to4$ 的秩。

## 2　有界总维数时的辅助估计

这一节单列出可与其他乘法估计组合的结果。第 3 节起的有限不等式也可以直接从 (1) 推出。

令 $P=P_2+P_3$，$\nu=\langle P\rangle$，$v=\langle V\rangle$，则由 (1) 取 $h=1$，

$$
v-\nu=A-f_4-f_5/2 . \tag{2}
$$

令 $\sigma(q)=\operatorname{sgn}(q-r/2)$，$\Delta=(\sigma-\sigma_3)/2$，$\kappa=2^{-r}C_{\lfloor r/2\rfloor}$，$\eta=\langle C\Delta\rangle=3\kappa+O(\kappa/r)$。由于 $P_2/C,P_3/C$ 非增（逐格取比值），$D_0=-\langle \sigma P\rangle\ge0$。每一对 $G,G^*$ 及两个自配序列 $H,Z$ 的反射下标和至少是 $r+3$，故在权重 $\sigma-\Delta$ 下的加权和非负。于是

$$
D_0+\langle\Delta P\rangle\le F+\langle(\Delta-\sigma)C^+\rangle\le F+5\kappa. \tag{3}
$$

末步用 $\Delta-\sigma\le1$、$\langle \Delta C^+\rangle\le3\kappa$ 和 $-\langle\sigma C^+\rangle\le2\kappa$。另有 $\langle\Delta P\rangle\ge\eta(\nu-D_0)$。事实上以 $C(1+\sigma)$ 归一化作概率权重，$\Delta/(1+\sigma)$ 在支撑上非增，和 $P/C$ 的协方差非负。若 $b$ 有界，则 $D_0=O(1)$、$\nu=O(\sqrt r)$，故

$$
D_0+3\kappa\nu\le F+o(1). \tag{4}
$$

各取 $P_i/C$ 关于二项分布的中位数 $c_i$。按中心左右分开求和如[前篇式 (14)](ASYMPTOTIC.md)，可得

$$
\sum_{i=2,3}\langle |P_i-c_iC|\rangle=D_0,\qquad c_2+c_3\le\nu+D_0. \tag{5}
$$

因此，若 $\Sigma_0=0$、$H_1,H_2=O(1/r)$ 且 $\|h\|_\infty=O(1)$，代回 (1) 有

$$
nH_2+(m-\ell)H_1
\le\langle Vh\rangle+\|h\|_\infty(b/2-3\kappa\nu)+o(1). \tag{6}
$$

这些估计不需要 $h$ 光滑。

## 3　任意秩的有限证书

以下取 $h$ 在 $[0,r]$ 外为零，$\|h\|_\infty\le1$。记 $B_q=C_q+C_{q-1}$，$M_q=rC_q-C_{q+1}$，$\theta(q)=\operatorname{sgn}(2q-r-3)$。令 $e_q=1$ 对 $0\le q<r/2$，偶数秩时另有 $e_{r/2}=1/2$。要求三种前缀和条件，

$$
\begin{aligned}
\sum_{q=0}^j e_q B_q h(q)&\le0 &&(0\le j\le\lfloor r/2\rfloor),\\
\sum_{q=0}^j M_q(h_2(q)-\theta(q))&\ge0 &&(0\le j\le r),\\
\sum_{q=0}^j C_q(h_1(q)-\theta(q))&\ge0 &&(0\le j\le r).
\end{aligned}\tag{7}
$$

设 $\lambda=\max_q h(q)$，包含区间外的零值。则

$$
\boxed{\begin{aligned}
\frac b2-2^{-r}\ \ge\ F+\lambda(f_4+f_5/2)
\ \ge\ \mathcal L(h)
&:=n(\Sigma_1-\Sigma_2)+\frac s2(\Sigma_0-\Sigma_1)\\
&\quad + A\Sigma_1+\Sigma_3.
\end{aligned}}\tag{8}
$$

**第一种前缀。** $V_q/C_q$ 非减，由对偶 $V_q/C_{q-1}$ 对 $q\ge1$ 非增。故 $(V_q+V_{q+1})/B_q$ 非增，这是后一个比值相邻两项的加权平均，$q=0$ 只用 $V_1/C_0$。利用 $V_{r-q}=V_{q+1}$，

$$
\langle Vh\rangle=2^{-r}\sum_{q\le r/2}e_q (V_q+V_{q+1}) h(q)\le0.
$$

**后两种前缀。** $P_2-C^+$ 是第五页第二列，$P_3$ 是第四页第三列。前者除以 $M_q$ 在 $q\ge1$ 非增，后者除以 $C_q$ 非增，证明见[第三列与第二列的收缩](NINE.md)，再对第二列的下一页核重复一次即可。$q=0$ 处 $M_0=0$，但 $h_2(0)-\theta(0)=1$。于是由 (7) 分部求和得到

$$
\langle(P_2-C^+)h_2+P_3h_1\rangle
\ge\langle\theta(P-C^+)\rangle\ge-F.
$$

最后一步是因为 $\theta(q)+\theta(r+i-1-q)\ge0$ 对 $i\ge4$ 成立，故 $G,G^*,H,Z$ 在这里的合计贡献非负。将此与 $\langle C^+h_2\rangle=\Sigma_3$ 代入 (1) 得证。

**一组可直接使用的权重。** 取 $0\le j<r/2$，只在左边的 $[0,j]$ 和其镜像上赋非零权重。按 $B_q$ 加权，前一半质量给 $-1$，后一半给 $+1$，跨越中位数的单个格子取使总和为零的值。第一种前缀自动满足，后两种由脚本逐一检查。下表取 $n=r,s=0$，给出 (8) 保证 $b>1$ 的整数 $A$ 上限。其他参数可直接代入 (8)。

| $r$ | $j$ | 覆盖所有 $A$ 不超过 |
|---:|---:|---:|
| 25 | 9 | 32 |
| 26 | 10 | 33 |
| 30 | 12 | 37 |
| 40 | 16 | 48 |
| 50 | 21 | 58 |
| 100 | 44 | 98 |
| 200 | 92 | 157 |
| 400 | 189 | 241 |

## 4　两段权重在中心区间的极限

以下按 $r\to\infty$ 讨论。记 $z_q=(r-2q)/\sqrt r$，$\varphi$ 为标准正态密度，$\overline\Phi(a)=\int_a^\infty\varphi(z)\,dz$。固定 $a>0$，在第 3 节末的构造中取 $j=\lfloor(r-a\sqrt r)/2\rfloor$。令 $u>a$ 满足 $\overline\Phi(u)=\overline\Phi(a)/2$。写

$$
L_1=4\varphi(u)-2\varphi(a),\qquad
L_2=4u\varphi(u)-2a\varphi(a).
$$

则

$$
\sqrt r\,\Sigma_i\to -L_1,\qquad
r(\Sigma_0-\Sigma_i)\to 2i^2 L_2\qquad(0\le i\le3).
\tag{9}
$$

**证明。** 左边由 $B_q$ 加权的分割点在 $z$ 坐标上趋于 $u$，因为 $2^{-r-1}B_q$ 是第 $r+1$ 行的二项分布，单点质量趋于零。于是 $h$ 在 $z\ge0$ 的极限函数依次为 $0,+1,-1$，切换点为 $a,u$。对 $Q\sim\operatorname{Bin}(r,1/2)$，由二项分布的中心极限定理，

$$
\mathbb E[|z_Q|h(Q)]\to -L_1,\qquad
\mathbb E[(1-z_Q^2)h(Q)]\to L_2.
$$

这里第一式是两端积分，第二式用 $(z\varphi(z))'=(1-z^2)\varphi(z)$。$L_1>0$ 也可由两段质量相等而外侧 $|z|$ 更大看出。

为避免对阶跃函数直接作 Taylor 展开，只展开二项式比值。对固定整数 $i$，在 $|z_q|\le\log r$ 上，

$$
\frac{C_{q+i}}{C_q}
=1+\frac{2iz_q}{\sqrt r}+\frac{2i^2(z_q^2-1)}r+
O_i\left(\frac{1+|z_q|^3}{r^{3/2}}\right).
\tag{10}
$$

这是将相邻比值 $(r-q)/(q+1)$ 的有限乘积或倒数展开所得。区间外各固定平移的二项概率比任一负次幂都小，可用 $\mathbb E e^{t z_Q}=\cosh(t/\sqrt r)^r\le e^{t^2/2}$。这也保证上述积分所需的一致可积性。

左边 $B$ 加权和为零，故 $\Sigma_0$ 等于左边 $h(q)(C_q-C_{q-1})$ 的归一化和。用 (10) 得到 $\sqrt r\,\Sigma_0$ 的极限。再将 $\Sigma_i$ 写成 $\langle h(q) C_{q+i}\rangle$，奇函数项因对称消去，得到 (9)。

**核对 (7)。** 当 $r$ 足够大，$h_1,h_2$ 在 $\theta=0$ 的位置均为零。在此位置之前，两个前缀和只能上升，之后只能下降。故只需检查最后一项。直接在中心求和有 $\langle C\theta\rangle=-3\kappa+O(\kappa/r)$。用 $M/r$ 替换 $C$ 对有界权重产生的误差至多为 $1/r$。由 (9)、$0<L_1\le 2\varphi(0)$ 及 $\sqrt r\,\kappa\to2\varphi(0)$，两个末项均为正。

**代回下界。** 取 $a=1.04$。有

$$
1.442469<u<1.442470,\qquad
6L_2-14.9L_1>0.502,\qquad L_2-3.3L_1>0.0025 .
$$

[复算程序](profile_check.py) 用指数函数的交替级数夹住这三个数。因 $\Sigma_1<0$，在 (8) 中用 $(14.9n+3.3s)/\sqrt r$ 替换 $A$ 只会减小下界。于是

$$
\mathcal L(h)\ge
(6L_2-14.9L_1+o(1))\frac nr+
(L_2-3.3L_1+o(1))\frac sr+o(1).
$$

用 $n\ge r$ 得到 $b>1$。若 $A$ 的正部是 $o(n/\sqrt r)$，同理对任一固定 $a>0$ 得到 $\liminf b\ge12L_2$。最后令 $a\downarrow0$，$u$ 趋向标准正态的上四分位点，得到 $12L_2>10.28$ 的极限下界。

## 5　远离中心时反例的两个增长限制

对 $q<r/2$ 置

$$
D_q=\frac{n(C_{q+1}+C_{q-1}-C_{q+2}-C_{q-2})
+\tfrac s2(2C_q-C_{q+1}-C_{q-1})+A(C_{q+1}+C_{q-1})}{B_q}.
\tag{11}
$$

于是对避开中心点的对称 $h$，有 $\mathcal L(h)=\Sigma_3+2^{-r}\sum_{q<r/2} B_q h(q)D_q$。若令左边一段权重为负，再向中心方向取一段正权重使 $B$ 加权和为零，第一种前缀自动成立。以下讨论有界 $b$ 的序列。由[一阶矩必要条件](ASYMPTOTIC.md)可用 $\ell+3|m-s/2|\le3n+o(n)$，故

$$
|A|=O(n),\qquad A\le2n+o(n).
$$

### 5.1　奇次维数的增长

取 $a=\sqrt{\log r-4\log\log r}$，只用足够大的 $r$。在 $a\le z_q\le a+1/a$ 给正常数权重，在 $a+2/a\le z_q\le a+3/a$ 给负常数权重。让两段 $B$ 加权质量的绝对值相等，且权重的最大绝对值为 1，再对称延拓。

当 $|z_q|=O(\sqrt{\log r})$ 时，Stirling 公式给出一致估计

$$
2^{-r}C_q=(1+o(1))\,2\varphi(z_q)/\sqrt r .
\tag{12}
$$

具体地，把二项熵在 $1/2$ 展到二次，指数中的余项为 $O((1+z_q^4)/r)$。故每一段归一化加权质量的绝对值均为 $\Theta(\varphi(a)/a)$。由于两段抵消且 (10) 给出固定平移后与 $B_q/2$ 的相对误差为 $O(a/\sqrt r)$，有 $|\Sigma_i|=O(\varphi(a)/\sqrt r)=o(\kappa)$。因此 (7) 的末两项按第 4 节同样成立。

由 (10)，在这两段内，

$$
D_q=A\left(1+\frac{z_q}{\sqrt r}
+O\left(\frac{1+a^2}{r}\right)\right)
+\frac{6n+s}{r}\left(1-z_q^2+
O\left(\frac{1+a^3}{\sqrt r}\right)\right).
$$

设 $z_1$ 在正段而 $z_2$ 在负段，记 $\delta=z_2-z_1$。有 $1/a\le\delta\le3/a$。相应的 $D$ 之差（正段减负段）为

$$
\frac{\delta}{\sqrt r}
\left[-A+o(n)+(2+o(1))\frac{as}{\sqrt r}\right].
$$

所有余项一致，因为 $a^4/\sqrt r\to0$。若沿某个子列有 $s\sqrt{\log r}/(n\sqrt r)\ge1+\varepsilon$，则括号至少为 $\varepsilon n$。用各段的加权平均代回 (8)，得到下界的主项至少是正的常数乘

$$
\frac{n\varphi(a)}{a^2\sqrt r}\ \longrightarrow\ \infty .
$$

这与 $b$ 有界矛盾，从而证明第一条增长限制。由 $|m-s/2|=O(n)$，相应的 $m$ 上极限至多为 $1/2$。

### 5.2　二次上同调的增长

固定 $0<t<1/2$，取 $q=\lfloor tr\rfloor$，只在左侧的 $q,q+1$ 给权重 $-1,B_q/B_{q+1}$，再反射。固定平移的支撑质量指数小，故 (7) 的末两项仍成立。由 (8)，

$$
b/2\ge 2^{-r}B_q(D_{q+1}-D_q)+\Sigma_3.
\tag{13}
$$

令 $\lambda=(1-t)/t$。把 (11) 写成变量 $q/r$ 和 $1/r$ 的有理函数，各项系数在 $(t,0)$ 的邻域光滑。令 $1/r=0$ 后得到

$$
G(t)=\frac{\lambda}{1+\lambda}
\left[(n+A-s/2)(\lambda+\lambda^{-1})-
n(\lambda^2+\lambda^{-2})+s\right].
$$

所以 $r(D_{q+1}-D_q)=G'(t)+O_t((n+|A|+s)/r)$，求导时保持 $n,A,s$ 不动。$A$ 的系数为 $(\lambda^2+1)/(1+\lambda)$，关于 $t$ 严格递减。$s$ 的系数为 $-(\lambda-1)^2/[2(1+\lambda)]$，关于 $t$ 严格递增。因此对下界可把 $A$ 换成 $2n+o(n)$，把 $s$ 换为零。余项为 $o(n)$，见第 5.1 节。

该替换后的 $G'(t)/n$ 为正（略去 $o(1)$）恰在

$$
2\lambda^5-6\lambda^3+3\lambda^2-2\lambda-1>0
$$

成立时。此多项式在 $\lambda>1$ 只有一个根 $\lambda_*$，将 $\lambda=1+x$ 展开用符号变化次数即可。设 $t_*=1/(1+\lambda_*)$，则 $t_*\simeq0.38394237$。对每个 $t<t_*$，(13) 给出 $n\,2^{-r}B_q/r=O_t(1)$。由 Stirling 公式并令 $t\uparrow t_*$，

$$
\limsup\frac{\log n}{r}\le
t_*\log(2t_*)+(1-t_*)\log(2-2t_*)<0.02719.
$$

## 6　允许更大的第四列

写 $o_B=2m+s$，记 $d$ 为[全上同调乘法的实切片秩](TRACES.md)，即 $W\otimes H^*(B;\mathbb R)\to H^*(B;\mathbb R)$ 的切片秩，$W$ 是陈类空间。

**推论。** 若下列条件之一成立，则充分大的项均有 $b>1$。

1. 对某个常数 $K$，有 $A\le K n/\sqrt r$，并且 $o_B/d\to0$、$d\ge c(\log r)^4$，其中 $c>0$ 固定。
2. 存在固定 $0<\delta\le1$ 和 $0<\varepsilon<6$，使得

$$
\frac{o_B}d=O(r^{-\delta}),\qquad
A\le(6-\varepsilon)n\sqrt{\frac{2\delta\log r}{r}} . \tag{14}
$$

这里不预设 $n$ 的增长率。

### 6.1　让正权重趋于零

对一个参数 $a\ge1$，取 $j=\lfloor(r-a\sqrt r)/2\rfloor$。左半边 $q\le j$ 处赋权 $-1$，其余处赋权 $\lambda>0$，镜像延拓。在 $[0,r]$ 外赋零。选 $\lambda$ 使 $\sum_{q\le r/2} e_q B_q h(q)=0$，即

$$
\rho=\frac{\sum_{q=0}^j B_q}{\sum_{q\le r/2}e_q B_q},
\qquad \lambda=\frac{\rho}{1-\rho}.
$$

分母为 $2^r(1-\eta_1)$，其中 $\eta_1=2^{-r}\sum_{q\le r/2}e_q(C_q-C_{q-1})\le\kappa$。

若 $a\to\infty$ 且 $a=O(\sqrt{\log r})$，则

$$
\begin{aligned}
\lambda&=O(\varphi(a)/a),\\
-\Sigma_1&=(2+o(1))\,\varphi(a)/\sqrt r,\qquad
|\Sigma_3|=O(\varphi(a)/\sqrt r),\\
\Sigma_0-\Sigma_i&=(4i^2+o(1))\,a\varphi(a)/r
\qquad (i=1,2).
\end{aligned}\tag{15}
$$

给出逐项验证。记 $c_q=2^{-r}C_q$。由 (12)，$c_j\sim2\varphi(a)/\sqrt r$。由尾部相邻比值至多 $j/(r+1-j)$，得到 $\rho=O(\varphi(a)/a)$。把 $h$ 写成常数 $\lambda$ 减去两端尾部示性函数的 $1+\lambda$ 倍，在 $[0,r]$ 外仍取零。利用左边的 $B$ 加权和为零，以及 $C_q-C_{q-1}$ 的望远镜求和，得到

$$
\Sigma_0=\lambda\eta_1-(1+\lambda)c_j .
$$

向任一方向平移 $i$ 格时，一端多出、另一端失去 $i$ 个格子。于是

$$
\Sigma_0-\Sigma_i=
(1+\lambda)\sum_{k=1}^i (c_{j+k}-c_{j+1-k})
+O_i(r^i2^{-r}).
$$

由于差的主项是 $(2k-1)(2a/\sqrt r)c_j$，得到 (15)。显然 $0<\lambda<1$ 对充分大的 $r$ 成立。前缀条件 (7) 也成立。最后两种前缀在 $\theta=-1$ 时非减，在 $\theta=1$ 时非增，若存在 $\theta=0$ 的中心格，则此处两个平移权重均为正。最后一项由 $\langle C\theta\rangle\sim-3\kappa$ 和 (15) 得到。

### 6.2　小 $F$ 的矛盾

反设有无穷多项 $b\le1$。先说明 $A=O(n\sqrt{\log r/r})$ 的上界（即只限制正部）已经迫使 $n$ 至多为多项式量级。取 $a=L\sqrt{\log r}$，其中常数 $L$ 足够大，使 $A\le5an/\sqrt r$。由 (8)、(15) 有

$$
1/2\ge\mathcal L(h)\ge a\varphi(a)n/r .
$$

这给出所需限制。于是 $N=n+m$ 也至多按多项式增长，见第 5.1 节。

纯偶情形在独立秩大于 5 时已由[取等判据](MODULES.md)给出严格结论，可设 $o_B\ge1$。在两组条件下，[四阶部分迹的高次矩](TRACES.md)第 6.3 节均给出

$$
F=O(o_B/d)+O(r^{-2}).
$$

事实上将其中的 $f$ 与 $F$ 比较，只遗漏至多 $2^{-r}(n+m)(1+r)$。若 $f\ge r^{-2}$，在该节的 $\widetilde H_p$ 中取 $p=\lceil\log r\rceil$。$\beta\to1/2$，分母有界，因为 $d\ge c'(\log r)^4$，故 $\widetilde H_p$ 至少是 $df$ 的一个正常数倍。又 $b\le1$ 蕴含 $\widetilde H_p\le o_B$。

在条件 1 中选 $a\to\infty$ 足够慢，使 $F=o(a\varphi(a))$ 且 $a\le\sqrt{\log r}$。这样的选择可行，因为 $F\to0$，而 $a\varphi(a)$ 从 $a=1$ 起连续递减至零。在条件 2 中取

$$
a=\sqrt{2\delta\log r-4\log\log r},
$$

同样有 $F=o(a\varphi(a))$。两种情形都存在固定 $\varepsilon'>0$ 使 $A\le(6-\varepsilon')an/\sqrt r$。由 (8)、(15)，

$$
o(a\varphi(a))=F+\lambda(f_4+f_5/2)
\ \ge\ \mathcal L(h)
\ \ge\ \varepsilon' a\varphi(a)n/r ,
$$

与 $n\ge r$ 矛盾。

### 6.3　与小切片秩结合

设 $n\le(4-\varepsilon_0)r$，其中 $\varepsilon_0>0$ 固定。下表不再要求切片秩条件，均对充分大秩推出 $b>1$。

| 奇次总维数 | 假设 $A\le C n\sqrt{\log r/r}$ 中允许的固定 $C$ |
|---|---|
| $2m+s=o(\log r)$ | $C<6\sqrt2$ |
| $2m+s\le(\log r)/32$ | $C<4\sqrt3$ |

令 $d_2$ 表示限制在 $W\otimes R^2\to R^4$ 的切片秩，故 $d_2\le d$。第一行取 $0<\delta<\gamma<1$ 使 $C<6\sqrt{2\delta}$。在 $d_2\le r^\gamma$ 的子列用[小切片秩判据](LOWSLICE.md)，在其余子列则 $o_B/d=O(r^{-\delta})$，应用 (14)。第二行取 $\gamma=2/3$ 同理。

## 7　用相邻列的密度加强远端下界

这节与第 6 节的切片秩条件无关。只要求 $r\to\infty$、$n\ge r$、$\ell\le3n+o(n)$、$m+s=o(n)$。取

$$
t=0.4065,\qquad \mathcal I(t)=t\log(2t)+(1-t)\log(2-2t).
$$

**命题。** 沿上述序列有

$$
\boxed{\displaystyle
 b=\frac{b(X)}{2^r}\ \gg\ n r^{-3/2}\exp[-r\mathcal I(t)] .}
\tag{16}
$$

这里 $\mathcal I(t)<0.017588$。不假设 $b$ 有界，且可将丛替换成[少数实陈类的 Hirsch 复形](ACTIVE.md)第 5 节所用的模型。后者仍有对偶、收缩和同一第二页微分，以下引用的[相邻列密度估计](DENSITY.md)仅涉及这条微分的线性代数。对 $b$ 有界、$m+s=o(n)$ 的主丛序列，(16) 特别给出 $\limsup(\log n)/r\le \mathcal I(t)$。

### 7.1　保留原不等式中的秩差

写 $q=\lfloor tr\rfloor$、$e=r-q$、$j=q+3$。反设 (16) 不成立，由 Stirling 公式可取子列使

$$
 b=o\left(\frac{n B_q}{r\,2^r}\right),\qquad \ell/n\to L\in[0,3].
\tag{17}
$$

令 $w_i=V_i/(nC_i)$、$a_i=T_i/(nC_i)$，$0\le i\le r$。两序列均非减，且 $0\le a_i\le1$。写

$$
S_i=\frac{V_i+V_{i+1}}{nB_i},\qquad
D_i'=\frac1n\left(D_i+\frac{C_{i+3}+C_{i-3}}{B_i}\right),
$$

其中 $D_i$ 见 (11)。设 $\rho=t/(1-t)$，以 $\lambda=(1-t)/t$ 定义

$$
G_L(t)=\frac{\lambda}{1+\lambda}
   \left[L(\lambda+\lambda^{-1})-(\lambda^2+\lambda^{-2})\right].
$$

如第 5.2 节，固定平移后的二项式比值都是 $i/r,1/r$ 的光滑有理函数，系数 $A/n\to L-1$、$s/n\to0$、$1/n\to0$。所以

$$
D_{q+1}'\to G_L(t),\qquad r(D_{q+1}'-D_q')\to G_L'(t).
$$

在 (13) 的推导中保留 $\langle Vh\rangle$ 对应的项。所用权重仍是 $q,q+1$ 处取 $-1,B_q/B_{q+1}$ 再反射。后两种前缀的验证只用 $t$ 固定在 $(0,1/2)$，无需 $b$ 有界。由第 3 节的证明以及 (17)，

$$
D_{q+1}'-D_q'+S_q-S_{q+1}\le\frac{2^r b}{2nB_q}=o(1/r).
\tag{18}
$$

由 $V_i=V_{r+1-i}$，$S_q$ 是 $w_{e+1},w_e$ 分别以 $q/(r+1), (e+1)/(r+1)$ 为权的平均。相减得

$$
S_q-S_{q+1}
=\frac q{r+1}(w_{e+1}-w_e)+\frac e{r+1}(w_e-w_{e-1}).\tag{19}
$$

还需要 $S_{q+1}$ 本身的下界。在 (1) 中仅给 $q+1$ 及其镜像取权 1，其余取零。把 $P_2$ 中的 $C^+$ 移到左边，余下的 $P_2-C^+,P_3$ 在右边贡献非正，$F_4,F_5$ 至多贡献 $b/2$。由 (17) 和相邻二项式可比，得

$$
 w_{e+1}\ge w_e\ge S_{q+1}\ge D_{q+1}'-o(1/r).
$$

因此令 $Z=L-G_L(t)$，有 $\ell/n-w_i\le Z+o(1)$ 对 $i=e,e+1$ 成立。

### 7.2　第二列在低端的秩

先说明 $P_2(j)=o(n C_j)$。由第 2 节式 (3) 和其后的 $\langle\Delta P\rangle\ge\eta(\nu-D_0)$，

$$
\eta\nu\le F+5\kappa,\qquad
\nu=O(1+b\sqrt r)=o(n),
$$

最后一步用 (17)。因 $P_i/C$ 非增且二项分布至少有一半质量在左半边，$P_i(h)\le2\nu C_h$ 对 $h>r/2$ 成立。$P_2(j)$ 中的 $G_j,H_j$ 分别等于 $G^*_{e+1},H_{e+2}$，故由此高端估计及固定平移的二项式可比性，两者都是 $o(n C_j)$。余下的 $C_{j+1},F_2(j)$ 也满足该界，后者由 (17) 得到。又 $X_j\le s C_{j-2}$，故第二列的恒等式给出

$$
Y_j/(nC_j)=1-a_j+o(1).
$$

在第四列第 $e$ 格保留入射 $T_{e+1}$ 和出射 $Y^*_e=Y_j$。因为 $e+1\ge j$ 对充分大 $r$ 成立，

$$
Z+o(1)\ge\frac{\ell}n-w_e
\ge \rho a_{e+1}+\rho^{-3}(1-a_j)+o(1)
\ge \rho a_j+\rho^{-3}(1-a_j)+o(1).
$$

因此

$$
a_j\ge A_t-o(1),\qquad
A_t=\frac{1-\rho^3 Z}{1-\rho^4} .
\tag{20}
$$

### 7.3　把第二列的秩变成第四列的斜率

分别取 $i=e,e+1$，在[密度估计式 (6)](DENSITY.md)中用第 4 列、外次数 $i$ 和唯一的节点 $j$。为明确 $n>r$ 时的误差，写

$$
R_{ij}=\frac{M_{i+1}}{C_i M_j},\qquad
x_{ij}=R_{ij} C_{j-1},\qquad
c_i=\frac{r}{i(r-i+1)} .
$$

其中 $M_h=rC_h-C_{h+1}$。该式的折线斜率降幅是 $c_i/(1-c_i+c_i x_{ij})$。除以 $n$ 得

$$
w_i-w_{i-1}\ge\frac{c_i}{1-c_i+c_i x_{ij}}\left[
 R_{ij} C_j a_j+\frac{n-r}{n}
 \left(\frac{C_{i+1}}{C_i}-R_{ij}C_j\right)
 -x_{ij}(\ell/n-w_i)\right].
$$

两处都有 $R_{ij} C_j=\rho+O(1/r)$、$x_{ij}=\rho^2+O(1/r)$、$C_{i+1}/C_i=\rho+O(1/r)$，且 $r c_i\to1/[t(1-t)]$。由 (20) 得

$$
r(w_i-w_{i-1})\ge\frac{A_t-\rho Z}{(1-t)^2}-o(1).
$$

代回 (18)、(19) 必须有

$$
0\ge G_L'(t)+\frac{A_t-\rho Z}{(1-t)^2} .\tag{21}
$$

在 $t=0.4065$，右侧关于 $L$ 是仿射函数，斜率小于 $-3.2$，在 $L=3$ 时仍大于 $0.009$。由于 $L\le3$，得到矛盾，证明 (16)。

[profile_check.py](profile_check.py) 复核有限前缀、加权恒等式和正文中的数值界，包括 (21) 中的斜率、余量及 $\mathcal I(t)$ 的上界。程序不替代谱序列的收缩论证，也没有给出各渐近推论的统一起始秩。

