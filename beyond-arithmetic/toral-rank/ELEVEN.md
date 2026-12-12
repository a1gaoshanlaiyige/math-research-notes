# 十一维底空间的两个充分条件

设 $T^r\to X\to B$ 是主丛，$B$ 为连通有限 CW 复形，满足十一维有理 Poincaré 对偶和 $H^1(B;\mathbb Q)=0$。先设 $r\ge1$ 个陈类有理线性无关，记

$$
(n,m,\ell,s)=(b_2,b_3,b_4,b_5)(B),\qquad n\ge r.
$$

只用 Leray–Serre 谱序列中落在纤维次数零的三个微分，定义

$$
e=\operatorname{rk}d_2^{2,1},\qquad
d=\operatorname{rk}d_2^{3,1}+\operatorname{rk}d_3^{2,2}.
$$

**命题（工作稿）。** 以下任一条件都推出 $b(X)\ge 2^{r+1}$。

1. $e+d\le 3n/5$。特别地，$\ell+s\le 3n/5$ 即可，因为 $e\le\ell$ 且 $d\le s$。
2. $\displaystyle\ell\ge m+2n+\frac{2^r}{\binom{r+1}{\lfloor(r+1)/2\rfloor}}$。此条件不限制 $s$。

若只有 $r'$ 个独立陈类，对秩 $r'$ 的部分使用命题，再按[八维第 1 节](EIGHT.md)乘上 $2^{r-r'}$ 即可。$r'=0$ 时直接用 $b(B)\ge2$。本页将[九维的错位求和](NINE.md)与[十维的反射比较](TEN.md)结合，未解决一般十一维情形，未查定优先权。

## 1　左侧四列的反射

记 $C_i=\binom ri$。越界二项式、格子和箭头的秩均取零。与八维相同，零列与顶列只余单位和顶格，各页互补箭头互为带符号转置。称底次数 $2,3,4,5$ 为左侧，$6,7,8,9$ 为右侧。令 $F_j$ 为左侧总次数 $5+j$ 上的最终维数之和。由对偶性，

$$
\frac{b(X)}2=1+\sum_{j=-3}^r F_j,\qquad F_{-3}=n-r .
$$

左侧内部只有 $2\to4,3\to5,2\to5$ 三类箭头，分别记其秩为 $t_q,u_q,x_q$，下标是源的纤维次数。记 $A_q=\dim E_4^{2,q}$、$b_q=\dim E_3^{3,q}$。在 $0\le q\le r$ 上有

$$
A_q=nC_q-C_{q+1}-t_q-x_q,\qquad b_q=mC_q-u_q.
$$

令 $V_i=A_{i+1}+b_i$。从初始维数中扣除零列入射及所有左侧内部箭头的两端，暂不扣跨到右侧的箭头。对 $-2\le j\le r+2$，所得数为

$$
\begin{aligned}
U_j&=A_{j+3}+b_{j+2}+\ell C_{j+1}-t_{j+2}
                  +sC_j-u_{j+1}-x_{j+2}\\
   &=V_{j+1}+V_{j+2}+(\ell-m)C_{j+1}-nC_{j+2}+C_{j+3}+sC_j .
\end{aligned}
$$

以上仅分类求和各页的实际秩。每个从总次数 $5+j$ 跨到右侧的箭头，互补箭头从总次数 $11+r-(6+j)=5+r-j$ 出发。故 $F_j-F_{r-j}=U_j-U_{r-j}$。写 $\Delta_k(j)=C_{j+k}-C_{j-k}$，便有

$$
F_j-F_{r-j}
=(\ell-m)\Delta_1(j)-n\Delta_2(j)+\Delta_3(j)
+\sum_{k=1}^2(V_{j+k}-V_{r-j+k}). \tag{1}
$$

第五列贡献的 $sC_j$ 在此消去。

设 $a=\lfloor(r-1)/2\rfloor$，从现在起取 $-2\le j\le a$。对 $k=1,2$，写 $i=j+k,h=r-j+k$。由[九维第 2 节](NINE.md)，$A_q/M_q$ 与 $b_q/C_q$ 在分母非零处非增，其中 $M_q=rC_q-C_{q+1}$ 对 $1\le q\le r$ 定义，其余取零。因 $i<h$、$i+h=r+2k$，若 $0\le i<r$，则 $C_i\ge C_h$，且

$$
\frac{M_{i+1}}{C_i}=\frac{(r+1)(r-i)}{i+2}
$$

随 $i$ 递减。故 $V_i\ge V_h$，高端越界时同样成立。$i=-1$ 只出现一次，此时差为 $n-r$。

写 $S_k=\sum_{v=a-k+1}^{a+k}C_v$。将 $\Delta_1,\Delta_2,\Delta_3$ 从 $j=-2$ 加到 $a$，依次得到 $S_1,S_2,S_3-1$。由 $F_j\ge F_j-F_{r-j}$ 及 (1) 得

$$
\frac{b(X)}2\ge 2(n-r)+(\ell-m)S_1-nS_2+S_3. \tag{2}
$$

这里 $S_1=\binom{r+1}{\lfloor(r+1)/2\rfloor}$，且 $S_2\le2S_1$，命题的第二个条件即得证。

## 2　用最低格控制全部内部箭头

对 $q\ge0$ 有

$$
t_{q+1}\le e C_q,\qquad u_{q+1}+x_{q+2}\le d C_q. \tag{3}
$$

第一式来自 $d_2$ 的像在外代数收缩下封闭。第二式需要把两页放在一起。在 $E_2^{5,q}$ 内取 $\ker d_2$ 中所有在 $E_3$ 上落入 $\operatorname{im}d_3^{2,q+2}$ 的向量。所得空间维数为 $u_{q+1}+x_{q+2}$，因为取原像时加回了 $\operatorname{im}d_2^{3,q+1}$。由主丛作用诱导的收缩与各页微分按符号交换，这族空间同样在收缩下封闭。对任一这样的子空间族 $L_q\subset H\otimes\Lambda^qW$，逐个抽取外幂基单项式的系数即得 $L_q\subset L_0\otimes\Lambda^qW$。这就证明了 (3)。

以下设 $r\ge4$。略去上节中 $i=-1$ 的一项，余下均有 $0\le i<r$。置

$$
\alpha_{jk}=1-\frac{M_{h+1}}{M_{i+1}},\qquad
\beta_{jk}=1-\frac{C_h}{C_i}.
$$

上节的比值比较给出 $1\ge\alpha_{jk}\ge\beta_{jk}\ge0$。于是省略下标时，

$$
\begin{aligned}
V_i-V_h&\ge\alpha A_{i+1}+\beta b_i\\
&\ge\alpha\left(\frac nr M_{i+1}-e C_i-d C_{i-1}\right)+\beta m C_i .
\end{aligned} \tag{4}
$$

这里用到 $nC_{i+1}-C_{i+2}\ge(n/r)M_{i+1}$，以及 $\alpha x_{i+1}+\beta u_i\le\alpha d C_{i-1}$。最后一项同时控制两种损失，无须重复扣除第五列。

在上述 $(j,k)$ 范围内求和，定义

$$
T=\sum\alpha_{jk}M_{i+1},\qquad E=\sum\alpha_{jk}C_i,\qquad D=\sum\alpha_{jk}C_{i-1}.
$$

则 $\sum\beta_{jk} C_i=S_1+S_2$。又有

$$
T=r(S_2+S_3)-S_3-S_4+2. \tag{5}
$$

事实上，将 $M_{i+1}-M_{h+1}$ 展开为 $r\Delta_{k+1}(j)-\Delta_{k+2}(j)$，所略的 $i=-1$ 在展开式中恰为零。$\Delta_4$ 的和是 $S_4-1-r$。代入 (1) 即得可逐例计算的界

$$
\boxed{\displaystyle\frac{b(X)}2\ge 2(n-r)+\ell S_1+(m-n)S_2+S_3+\frac nr T-eE-dD.} \tag{6}
$$

## 3　全秩估计

设 $e+d\le 3n/5$。记 $P=\max(0,E-S_1,D)$，$L_r=S_3-rS_2+T-3rP/5$。用 $\ell\ge e$、$m\ge0$，(6) 给出

$$
\frac{b(X)}2\ge L_r+(n-r)\left(2+\frac{L_r-S_3}{r}\right).
$$

因 $S_3\le2^r$，只要 $L_r\ge2^r$ 即可。对 $6\le r\le255$，由 [eleven_check.py](eleven_check.py) 用有理数逐一验算，$L_r/2^r$ 的最小值为 $23359/20480$，出现在 $r=7$。

对 $r\ge256$，由 $i\le(r+3)/2$，

$$
\frac{\max(C_i,C_{i-1})}{M_{i+1}}
=\frac{i+2}{(r+1)(r-i)}\max\left(1,\frac{i}{r+1-i}\right)
\le\frac{(r+7)(r+3)}{(r+1)(r-3)(r-1)}\le\frac{1.06}{r}.
$$

记 $H=C_{\lfloor r/2\rfloor}$。由 (5) 知 $T\le r(S_2+S_3)\le10rH$，故 $E\le10.6H$。以下需要更细的差值估计

$$
T-rP\ge8.5\cdot2^r-55H. \tag{7}
$$

记 $G=\sum\alpha_{jk}C_{i+1}$、$K=\sum\alpha_{jk}C_{i+2}$，故 $T=rG-K$。对 $0\le i\le a$，每个 $i$ 在两种 $k$ 中各出现一次。因 $C_h=C_{i-2k}\le C_{i-2}$，有

$$
\begin{aligned}
\alpha_{jk}(C_{i+1}-C_{i-1})
&\ge \left(1-\frac{C_{i-2}}{C_i}\right)(C_{i+1}-C_{i-1})\\
&=\frac{(r+1)^2(r-2i+2)(r-2i)C_i}
{(i+1)(r-i+1)^2(r-i+2)}\\
&\ge \frac{8.5}{r^2}(r-2i)^2 C_i.
\end{aligned}
$$

最后一步将分母放大到 $(i+1)(r-i+2)^3\le27(r+3)^4/256$，再用 $r\ge256$。按二项分布方差及对称性，$2\sum_{i=0}^a(r-2i)^2C_i=r2^r$。余下 $i>a$ 至多三项，$0\le2i-r\le3$，故

$$
0\le C_{i-1}-C_{i+1}
=\frac{(r+1)(2i-r)}{(i+1)(r-i+1)}C_i\le 12H/r.
$$

所以 $r(G-D)\ge8.5\cdot2^r-36H$。另有 $E-D\le2H$，因为每个 $k$ 上的正差分之和至多 $H$。故 $P\le D+2H/r$，这里用 $S_1\ge2H-2H/r$。同理 $K-E\le4H$，将跨两格的差拆成两个单格差即可。结合 $K\le14.6H$ 即得 (7)。

$S_3$ 比 $S_2$ 多出的两个系数各至少为 $(1-36/r)H$，因为它们距峰值至多三格，且 $((r-5)/(r+7))^3\ge1-36/r$。所以

$$
\begin{aligned}
L_r&=r(0.4S_3-0.6S_2)+0.6S_3-0.4S_4+0.8+0.6(T-rP)\\
&\ge -28.8H-3.2H+5.1\cdot2^r-33H\\
&=5.1\cdot2^r-65H\ge2^r .
\end{aligned}
$$

末步用 $H/2^r\le1/\sqrt{r+1}\le1/16$。前一个不等式由偶数行从零归纳即得，因为从 $2v$ 到 $2v+2$，归一化峰值乘 $(2v+1)/(2v+2)$，其平方不超过 $(2v+1)/(2v+3)$。奇数行的归一化峰值与下一行相同。

**小秩。** 总次数不超过四的左侧格子不能跨到右侧。直接取前三项，有

$$
\frac{b(X)}2\ge 1+n-r+nr-C_2-e+m+nC_2-C_3-re-d+\ell-e .
$$

这是因为 $F_{-2}=A_1+b_0$，$F_{-1}=A_2+b_1+\ell-e$，且 $t_2\le re$。用 $e+d\le\lfloor 3n/5\rfloor$、$\ell\ge e$，所得下界

$$
1+n-r+nr-C_2+nC_2-C_3-(r+1)\lfloor 3n/5\rfloor
$$

关于 $n$ 非减。在 $n=r=1,3,4,5$ 分别得到 $2,11,21,38$，均至少为 $2^r$。

$r=2$ 时，单用 $1+F_{-3}+F_{-2}$ 就够，唯一待查的是 $n=2,e=1,m=0$，此时 $d=0$，已得 3。若 $\ell\ge2$，则 $F_{-1}\ge1$。若 $s>0$，则 $(5,0)$ 没有入射损失且不能外出。只余 $\ell=1,s=0$，此时 $(4,2)$ 在 $E_3$ 上为一维，唯一可能的损失是 $d_3$ 到 $(7,0)$。源的总次数为六，由导子公式及对偶，$\langle d_3x,y\rangle=-\langle d_3y,x\rangle$，一维交替型为零。故总能再加一，第一条充分条件得证。

程序还将所有允许的微分秩按转置成对，逐个测试独立形式变量，检查 $1\le r\le25$ 的反射式。它不检验主丛作用的自然性，也不要求形式秩表能由真实主丛实现。
