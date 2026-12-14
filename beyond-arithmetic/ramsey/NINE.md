# 辛配对着色的九点极值与两个奇度顶点的消去

**定理（工作稿）。** 沿用 [EIGHT](EIGHT.md) 的模型和记号。均匀独立地抽取 $X_i\in\mathbb F_2^{2d}$，每个标签按同一条件分布独立抽取一位 $S_i$，边色为 $B(X_i,X_j)+S_i+S_j$。若 $p_*$ 为椭圆二次型规则的单色九团概率，则对任意条件分布都有

$$
 \boxed{\quad 2^{35}(p_M(9)-p_*)\ \ge\ \frac{\Delta}{2s}\qquad(d\ge8).\quad} \tag{1}
$$

这里 $s=2^d$，$N=s^2$。取 $q(x)=(-1)^{Q(x)}$ 为椭圆型符号，$z(x)=\mathbb E[(-1)^S\mid X=x]$，$y=qz$，$a_w=\widehat y(w)=\mathbb E_x y(x)(-1)^{B(w,x)}$。对正偶数 $t$ 记

$$
 S_t=\sum_w a_w^t,\qquad \Gamma_t=\sum_w q(w)a_w^t,\qquad \Delta=1-\Gamma_4 .
$$

下文的 $S_t$ 表示幂和，与翻色位区分。由 [EIGHT](EIGHT.md) 的等号刻画及 [SEVEN](SEVEN.md) 的低维分类，**九点极值已覆盖全部 $d\ge1$，极小者恰为椭圆规则及其全局反转**。极小值可按 [NOTE 命题 1](NOTE.md) 的红团计数和 [SECOND §4](SECOND.md) 的蓝团计数 $A_8$ 求出。结论限于上述模型，未查定优先权。

选使 $|\mathbb E y|$ 最大的椭圆规则，按需整体反转 $z$，令 $m=\mathbb E y\ge0$，$\delta=1-m$。由 [EIGHT (8)](EIGHT.md)，

$$
 \Delta\ \ge\ \Phi(m)=(1-m^2)\max(1,2m)\ \ge\ \delta . \tag{2}
$$

按 [EIGHT §1–2](EIGHT.md)，$2^{35}p_M(9)$ 是九点偶边数图的 $F_G(y)$ 之和。记二元拉普拉斯矩阵为 $L$，$R=\operatorname{rank}L$，$r(I,J)=\operatorname{rank}L_{I,J}$，奇度、偶度顶点集分别为 $T,E$，$t=|T|\le8$。以下把 $F_G(1)-F_G(y)$ 称为损失。我们需要把总损失控制在严格负的范围，除非 $\Delta=0$。

## 1　一次项的加强

沿用 [EIGHT (4)](EIGHT.md) 的指数 $e$。对一个实现 $e$ 的划分 $T=A\sqcup D$，记

$$
 W=[9]\setminus A,\qquad
 \rho_A=2r(W,[9])-r(W,W),\qquad
 \alpha_A=\max(e,\rho_A)
$$

并对 $D$ 同样定义。记 $\theta_0=(-1)^{\mathcal Q_L}$，$f,g$ 分别为 $A,D$ 上各个 $y$ 的乘积。先对 $W$ 的变量求和，则

$$
 \mathbb E_{x_A}\left|\mathbb E_{x_W}\theta_0\right|=s^{-\rho_A}.
$$

事实上，将 $L_{W,W}$ 的非退化部分和根基分开。非退化部分上可平移以消去所有线性项，再按 [EIGHT (3)](EIGHT.md) 取绝对值，得到 $s^{-r(W,W)}$。根基则要求 $x_A$ 满足 $r(W,[9])-r(W,W)$ 个独立的向量方程，每个贡献 $s^{-2}$。绝对值权重对同时平移不变，故每个坐标在加权后仍均匀。于是

$$
 |\mathbb E\theta_0(f-1)|\le |A|\delta\,s^{-\rho_A}.
$$

与 [EIGHT §2.2](EIGHT.md) 的一次项估计取较小者，可将指数换成 $\alpha_A$。另一个一次项同理。交叉项仍用 $2\sqrt{|A||D|}\delta\,s^{-e}\le t\delta\,s^{-e}$。结合绝对值界，对于余下需要逐图估计的项有

$$
\begin{aligned}
 s(F_G(1)-F_G(y))&\le\min(U_G,V_G\delta),\\
 U_G&=s^{1-e}+s^{1-R},\\
 V_G&=t s^{1-e}+\min_{A,D}\left(|A|s^{1-\alpha_A}+|D|s^{1-\alpha_D}\right).
\end{aligned} \tag{3}
$$

最小值仅遍历实现 $e$ 的划分。程序在 $e\ge5$ 时直接用较松的 $V_G=2t s^{1-e}$。

## 2　消去两个奇度顶点

这是本篇的主要改进。有些图按奇度顶点划分时秩很低，但其中两个顶点可以直接作字符变换。两个变换值可能完全相关，二次矩仍然足够。

先按 [EIGHT (6)](EIGHT.md) 消去偶度顶点，得到

$$
 F_G(y)=s^{-r_0-2h}
 \mathbb E_{Hx_T=0}(-1)^{\mathcal Q_K(x_T)}\prod_{i\in T}y(x_i).
$$

这里 $r_0=r(E,E)$，$h=\operatorname{rank}H=r(E,[9])-r_0$。$K$ 对角全为一，因为消去交替块不改变对角。设 $i,j\in T$ 不同，$H$ 的第 $i,j$ 列为零，且 $K_{ij}=0$。记 $W=T\setminus\{i,j\}$，令

$$
 u_i=\sum_{\ell\in W}K_{i\ell}x_\ell,\qquad
 u_j=\sum_{\ell\in W}K_{j\ell}x_\ell .
$$

这两行在 $W$ 上各有奇数个一。事实上，条件支撑和相位在同时平移下不变，而 $x_i$ 可自由选择。将每个坐标同时加 $v$，相位指数之差中依赖 $x_i$ 的一项为 $(\sum_\ell K_{i\ell}) B(v,x_i)$，故全行和为零，去掉对角的一即得。$j$ 同理。因此 $u_i,u_j$ 在同时平移时也各加 $v$，边缘分布均匀。

定义

$$
 b(u)=-s q(u)\widehat z(u),\qquad
 \mathbb E b=m,\quad
 \mathbb E b^2=\mathbb E z^2\le1,\quad
 \mathbb E(b-1)^2\le2\delta .
$$

这些等式来自 $\widehat q=-q/s$ 和字符正交性。在椭圆规则下 $b=1$。分别对 $x_i,x_j$ 求平均，因 $q y=z$，得到

$$
 F_G(y)=s^{-r_0-2h-2}
 \mathbb E_{H_Wx_W=0}\vartheta\, b(u_i)b(u_j)\prod_{\ell\in W}y(x_\ell),
 \quad
 \vartheta=(-1)^{\mathcal Q_{K_{W,W}}}q(u_i)q(u_j). \tag{4}
$$

$\vartheta$ 仍在同时平移时不变，因为它等于对 $x_i,x_j$ 平均原相位后乘 $s^2$。

将两行 $K_{i,W},K_{j,W}$ 添到 $H_W$ 下方得到 $\widetilde H$。对 $W=A\sqcup D$，取 $K_{A,D}$ 限制在 $\ker\widetilde H_A\times\ker\widetilde H_D$ 后的秩，令 $\nu$ 为各划分中的最大值。程序按下式计算每个限制秩

$$
 \operatorname{rank}
 \begin{pmatrix}0&\widetilde H_D\\ \widetilde H_A^\mathsf T&K_{A,D}\end{pmatrix}
 -\operatorname{rank}\widetilde H_A-\operatorname{rank}\widetilde H_D .
$$

在实现 $\nu$ 的划分上，给定 $u=(u_i,u_j)$ 后，对任意两侧的函数有

$$
 |\mathbb E[\vartheta fg\mid u]|
 \le s^{-\nu}\|f\|_{2\mid u}\|g\|_{2\mid u}. \tag{5}
$$

事实上，此时 $\widetilde Hx_W$ 已确定，再固定 $\widetilde H_Ax_A$，两侧就在各自仿射纤维上独立均匀。$q(u_i)q(u_j)$ 为常数，可直接使用 [EIGHT §2.2](EIGHT.md) 的算子范数证明。对 $u$ 再用柯西不等式，(5) 去掉全部条件 $u$ 仍成立。

**引理。** 令 $e'=r_0+2h+2+\nu$，则

$$
 |F_G(y)-F_G(1)|\le30\delta s^{-e'}. \tag{6}
$$

取 $f,g$ 为两侧的 $y$ 乘积，写 $a=|A|$，$c=|D|$，$n=a+c=t-2\le6$，$\tau_i=b(u_i)-1$，对 $j$ 同理。在 (4) 中去掉共同系数，将差值的因子展开成

$$
 (fg-1)+(\tau_i+\tau_j)+(\tau_i+\tau_j)(fg-1)+\tau_i\tau_jfg .
$$

四项均乘 $\vartheta$ 再平均，分别估计如下。

1. 对第一项用去掉条件的 (5) 和相位平移不变性，照 [EIGHT §2.2](EIGHT.md) 分成两个一次项及交叉项，至多 $2n\delta s^{-\nu}$。
2. 同时平移所有变量并对平移量平均，给出 $\mathbb E\vartheta\tau_i=-\delta\,\mathbb E\vartheta$。故第二项至多 $2\delta s^{-\nu}$。
3. 在 $fg-1=(f-1)g+(g-1)$ 中用 (5)，再对 $u$ 取柯西不等式。由 $\|\tau_i\|_2\le\sqrt{2\delta}$，$\|f-1\|_2\le\sqrt{2a\delta}$ 和 $\|g-1\|_2\le\sqrt{2c\delta}$，第三项至多 $4(\sqrt a+\sqrt c)\delta s^{-\nu}$。
4. 对末项先用 (5)，然后用 $\mathbb E|\tau_i\tau_j|\le2\delta$，上界为 $2\delta s^{-\nu}$。

系数和至多 $2n+4+4\sqrt{2n}\le16+4\sqrt{12}<30$，即得 (6)。程序只在 $e=3,4$ 且能选出 $i,j$ 使 $e'\ge e+1$ 时使用这条估计。

## 3　保留有利的图

余下的估计沿用 [EIGHT §3–4](EIGHT.md) 的分类，省略孤立点。凡 $R=e$ 为奇数的图，损失均非正。其中另取出下列几类。

- $K_4$ 有 126 个，各贡献增量 $\Delta/s$。$K_8$ 有 9 个，各贡献增量 $(1-\Gamma_8)/s\ge\Delta/(2s)$。这是因为 $\Gamma_8\le\sum_{q(w)=1}a_w^4$，而 $S_4\le1$。
- 记 $P_t$ 为 $R=e=3$，$r_0=2$，$H=0$，且 $K$ 为全一矩阵的图，限 $t=2,4,6$。其贡献恰为 $-\Gamma_t/s^3$。因此 $P_4$ 每个贡献增量 $\Delta/s^3$，另两类分别至少贡献 $(1-S_t)/s^3$。

对 $Y_t$ 类，每个损失恰为 $(1-S_t)/s^2$。当 $t=2,4$ 时 $1-S_t\le\Delta$，而

$$
 1-S_6\le\tfrac32(1-S_4)\le\tfrac32\Delta.
$$

事实上，令 $f(x)=3x^2-2x^3$，则 $f(x+y)-f(x)-f(y)=6xy(1-x-y)\ge0$ 对 $x,y\ge0$ 且 $x+y\le1$ 成立。将 $a_w^2$ 逐个合并得 $\sum_w f(a_w^2)\le f(S_2)\le1$。

对 $Z_t$、两个完全图，分别用 $(t/2)\Delta/s^t$、$4\Delta/s^2$。对两个星形、四团接叶子，两类都用 $20\delta/s^3$。为核对这里较小的 $\delta$，注意 [EIGHT §4.3](EIGHT.md) 中单边的差值满足

$$
 (1-\Gamma_2)/s\le 2(1-m^2)/s\le4\delta/s .
$$

其余星形的差值在该节已用 $\delta$ 估计。两星乘积的三种情形中，叶数 $(1,3),(1,5),(3,3)$ 的差值分别至多为 $8\delta/s^3,10\delta/s^3,8\delta/s^4$。四团接叶子用 [EIGHT §4.4](EIGHT.md) 两步合计至多 $18\delta/s^3$。

## 4　穷尽与合计

在本目录运行 `python3 nine_check.py`，需同目录的 `eight_check.py`。只用 Python 标准库，按标号重数加总，所有系数均为精确有理数。

| 图的类别 | 同构类数 | 标号图数 |
|---|---:|---:|
| 无奇度顶点 | 1024 | 134217728 |
| $K_4,K_8$ | 1，1 | 126，9 |
| $P_2,P_4,P_6$ | 27，34，24 | 193536，619920，303744 |
| 其余 $e=R$ 且 $R$ 为奇数 | 37324 | 9316055844 |
| $Y_2,Y_4,Y_6$ | 4，4，4 | 2304，7560，5376 |
| $Z_4,Z_6,Z_8$ | 6，4，3 | 8064，5376，576 |
| 两个完全图 | 3 | 945 |
| 两个星形 | 3 | 11592 |
| 四团接叶子 | 2 | 7560 |
| (6) 改进 $e=3$ | 229 | 6450696 |
| (6) 改进 $e=4$ | 930 | 101441088 |
| 剩余，用 (3) | 97725 | 24800406324 |
| 合计 | 137352 | 34359738368 |

**为何只需增加最大度顶点。** 同构归并与 [EIGHT §5](EIGHT.md) 一致，但每一步只保留新顶点达到最大度的扩展，允许并列。在 $j$ 点图的某个同构类中，若有 $\ell$ 个最大度顶点，则恰有 $\ell/j$ 的标号图在标签 $j$ 处达到最大度。各标号地位相同即得此比例。对任一父图，重标号只会置换允许的邻集，故每个扩展继承父图的标号重数再乘 $j/\ell$ 即可恢复全体标号图计数。程序用公共分母求和并逐层检验整除性和总数，只有最后一层要求偶数条边。

**代数检查。** 全部损失先乘 $s$。取 $\lambda=1$ 当 $s=256$，更大的 $s$ 取 $\lambda=0$。仅在前一种情形计入 $P_t$ 的有利项，把 $P_2,P_6$ 分别与 $Y_2,Y_6$ 合并后再估计。记

$$
\begin{aligned}
 L_s&=126+\tfrac92+\lambda\,619920/s^2,\\
 D_s&=\left(\frac{2304}{s}-\lambda\frac{193536}{s^2}\right)
       +\frac{7560+4\cdot945}{s}
       +\frac32\left(\frac{5376}{s}-\lambda\frac{303744}{s^2}\right)\\
 &\quad+\frac{2\cdot8064}{s^3}+\frac{3\cdot5376}{s^5}+\frac{4\cdot576}{s^7}.
\end{aligned}
$$

此处两处括号均为正，$L_s-D_s>64+\tfrac12$。只需验证 $s=256,512$，之后 $L_s$ 恒定而 $D_s$ 递减。对 (6) 的两行及两个星形、四团接叶子定义

$$
 W_s=\frac{20(11592+7560)}{s^2}
     +\frac{30\cdot6450696}{s^3}+\frac{30\cdot101441088}{s^4}.
$$

程序确认剩余图均满足 $R\ge e\ge2$。于是 (3) 的各项及 $W_s$ 在 $s\ge256$ 时都不增，代入 $s=256$ 给出

$$
 \sum_{\rm rest}U_G=\frac{30185749964198937}{1125899906842624}<27,\qquad
 \sum_{\rm rest}V_G=\frac{99948325614666039}{562949953421312}<178,\qquad
 W_{256}=\frac{606933495}{33554432}<19 .
$$

由此

$$
 s\,2^{35}(p_M(9)-p_*)\ \ge\
 (L_s-D_s)\Delta-19\delta-\min(27,178\delta).
$$

最后，$\Phi$ 在 $[0,1/2]$ 和 $[1/2,17/20]$ 两段上分别为凹函数。在 $m=0,1/2,17/20$ 均有 $19(1-m)+27<64\Phi(m)$，故整段 $[0,17/20]$ 成立。对 $m\ge17/20$ 则有 $19+178<64\cdot 2m(1+m)$。结合 (2)，总共需扣除至多 $64\Delta$，从而得到 (1)。

程序穷尽的是九点图，任意条件翻色分布和无穷多个维数均由解析不等式处理。本文为工作稿，未经过外部同行评审。
