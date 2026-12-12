# 十维的中列与一条可计算的充分条件

**后续进展。** 第 3 节末列出的 24 个空档现已由[交换迹](MODULES.md)覆盖。包含奇次上同调时，见[独立秩至 23 的推导](RELAXATION.md)、[秩 24 的证明](FRONTIER.md)及[旗标估计与秩 25](FLAG.md)。

本页研究陈类独立的主 $T^r$ 丛，$r\ge1$。底空间 $B$ 为连通有限 CW 复形，满足十维有理 Poincaré 对偶与 $H^1(B;\mathbb Q)=0$。记

$$
(n,m,\ell,s)=(b_2,b_3,b_4,b_5)(B),\quad C_j=\binom rj,\quad
H=C_{\lfloor r/2\rfloor},\quad R=r+1.
$$

**一个可直接使用的结论。** 若

$$
\chi(B)\ge 8n+2+\frac{2^r}{H},
$$

则 $b(X)\ge 2^r$。下面给出更精细的界和未覆盖的参数。十维的一般情形尚未解决。本文是接续[八维](EIGHT.md)、[九维](NINE.md)的工作稿，未查定优先权。

## 1　先去掉中列参与的配对

沿用前两篇的约定。零列和顶列留下单位和顶格。底次数 $2,3,4$ 称为左侧，$6,7,8$ 称为右侧。用 $j$ 标记左侧的总次数 $4+j$。记 $F_j$ 为该总次数左侧的最终维数之和，$k_j$ 为第 5 列纤维次数 $j$ 的最终维数，故

$$
b(X)=2+2\sum_{j=-2}^r F_j+\sum_{j=0}^r k_j .
$$

越界格、箭头、二项式均按零处理。两侧内部的微分只有 $2\to4$ 及其对偶。中列只能接收 $3\to5$ 和 $2\to5$，发出它们的对偶。分别记 $2\to4,3\to5,2\to5$ 的秩为 $t_q,u_q,x_q$，其中 $q$ 是源的纤维次数。置

$$
a_q=nC_q-C_{q+1}-t_q,\quad A_q=a_q-x_q,\quad b_q=mC_q-u_q
\quad(0\le q\le r).
$$

这是第二列在 $E_3,E_4$ 和第三列在 $E_3$ 的维数。令 $Y_j=x_{j+2}+u_{j+1}$，则

$$
k_j=sC_j-Y_j-Y_{r-j}.
$$

把左侧的初始格子扣去零列入射、左侧内部和流向中列的配对，暂不扣横跨两侧的箭头。这样做仅对各页实际秩分类相加，不调换微分的次序。对 $0\le j\le R$ 得到

$$
\begin{aligned}
U_j&= A_{j+2}+b_{j+1}+\ell C_j-t_{j+1}\\
&=a_{j+1}+a_{j+2}+(m-n)C_{j+1}+\ell C_j+C_{j+2}-Y_j.
\end{aligned}
$$

从左侧总次数 $4+j$ 跨到右侧的每个箭头，其对偶从左侧总次数 $10+r-(5+j)=4+R-j$ 出发。这两类箭头的秩和相同，故 $F_j-F_{R-j}=U_j-U_{R-j}$。

## 2　反射时留下的一项

设 $W_j=a_{j+1}+A_{j+1}+b_j$，记 $\Delta_i(j)=C_{j+i}-C_{j-1-i}$。直接展开有

$$
\begin{aligned}
2(F_j-F_{R-j})-(k_j-k_{R-j})
 &= W_j-W_{R-j}+W_{j+1}-W_{R+1-j}+Q_j,\\
Q_j&=(2\ell-s-m)\Delta_0(j)+(m-2n)\Delta_1(j)+2\Delta_2(j).
\end{aligned}\tag{1}
$$

核对时可先计算 $2U_j-k_j-W_j-W_{j+1}$。除三项二项式外仅余 $Y_{j-1}+Y_{r-j}$，在 $j\leftrightarrow R-j$ 下消失。

由[九维第 2 节](NINE.md)，$a_q/M_q,A_q/M_q,b_q/C_q$ 均非增，其中 $M_q=(r+1)qC_q/(q+1)$，只在分母非零处使用。对 $0\le j\le\lfloor r/2\rfloor$，两项 $W$ 差都非负。第一项正是九维的比较，第二项还可直接用

$$
\frac{M_{r+3-j}}{M_{j+2}}
=\frac{(j-2)(j-1)j(j+1)(j+3)}
{(r+4-j)(r+2-j)(r+1-j)(r-j)(r-1-j)}
\quad (j\ge3).
$$

将分子、分母的因子各自从小到大排列，逐项比较即得比值至多为一。高端越界时用零。对 $b$ 项直接用 $C_{j+1}\ge C_{r+2-j}$。因各 $j$ 占用不同的左侧格子与中列格子，(1) 给出

$$
\boxed{\displaystyle b(X)\ge 2+\sum_{j=0}^{\lfloor r/2\rfloor}\max(0,Q_j).}\tag{2}
$$

确实，由 (1) 得到 $2F_j+k_{R-j}\ge\max(0,Q_j)$。记 $a=\lfloor r/2\rfloor$。将三个差分分别从 0 累加到 $a$，第一项和为 $H$，第二项和在 $[0,3H]$，第三项和非负。利用 $\chi(B)=2+2n-2m+2\ell-s$，得到 $\sum Q_j\ge(\chi(B)-2-8n)H$，从而证明开头的充分条件。保留 $m$ 的贡献还能放宽到

$$
\chi(B)\ge 2+2n-m+3\max(0,2n-m)+\frac{2^r-2}{H}.
$$

## 3　把核的最低维数也算进去

当第四列很小时，单用 (2) 会丢掉很多信息。写 $[x]_+=\max(x,0)$，对 $0\le i\le r$ 置

$$
\begin{aligned}
p_i&=[nC_{i+1}-C_{i+2}-\ell C_i]_+,\\
p'_i&=[p_i-sC_{i-1}]_+,\qquad v_i=[mC_i-sC_{i-1}]_+.
\end{aligned}
$$

用三个箭头各自的目标维数估计秩，即有 $a_{i+1}\ge p_i,A_{i+1}\ge p'_i,b_i\ge v_i$。对 $(i,h)=(j,R-j),(j+1,R+1-j)$，由同一组非增比值，

$$
W_i-W_h\ge L(i,h)=
(p_i+p'_i)\left(1-\frac{M_{h+1}}{M_{i+1}}\right)+v_i\left(1-\frac{C_h}{C_i}\right).
$$

$M_{i+1}=0$ 时第一项略去。于是 (2) 的正部内可把 $Q_j$ 替换为 $Q_j+L(j,R-j)+L(j+1,R+1-j)$。

例如 $r=n=20,m=s=0$，精确计算表明加强式覆盖 $0\le\ell\le29$ 以及 $\ell\ge54$。对 $\ell=30,\ldots,53$，这条估计低于 $2^{20}$，并不意味着有反例。[ten_check.py](ten_check.py) 验算反射式和该区间，大参数尾部由篇首的 Euler 示性数条件控制。下一步需要同时利用 $2\to4$ 的乘法与 $4\to6$ 的配对，例如检验给定的近极端秩表能否来自同一个结合代数。
