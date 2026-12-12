# 从相邻微分的像读出核的增长，十维独立秩 39

设 $T^r\to X\to B$ 是主丛，底空间连通、有限 CW，满足十维有理 Poincaré 对偶和 $H^1(B;\mathbb Q)=0$。令 $a$ 为陈类在有理数上张成的维数，$b(X)$ 为总有理 Betti 数。

**命题（工作稿）。** 若 $a\le39$，则 $b(X)\ge 2^r$。当 $25\le a\le39$ 时为严格不等式。奇次总维数为 2 时还有[进一步结论](PAIRS.md)。

用[独立陈类归约](EIGHT.md)后记 $r=a$。秩 25 及以下见[旗标估计](FLAG.md)。本文给出不带秩限制的线性不等式，再用有限有理证书处理 $26\le r\le39$。先前的逐列估计允许第四列的归一化出射秩在很长一段保持常数。这里说明，若前一列在一些较低外次数已有足够大的像，第四列就不能有这样的平台。第六列同理。

## 1　把收缩稳定的空间按系数密度分层

以下取实系数。记 $W$ 为 $r$ 维陈类空间，$C_j=\binom rj$，越界取零。设 $Z_i\subset A\otimes\Lambda^i W$ 在所有外幂坐标收缩下保持，即每个收缩都把 $Z_i$ 映入 $Z_{i-1}$。置 $h_i=\dim Z_i/C_i$。固定 $2\le e<r$，定义

$$
c=\frac r{e(r-e+1)},\qquad
\psi(b)=\frac{cb(1-b)}{1-c+cb},\qquad
z(P)=\frac{\dim(Z_e\cap(P\otimes\Lambda^e W))}{C_e},\quad P\subset A .
$$

这里 $0<c<1$。存在有限个正整数 $a_\nu$ 和 $1\ge\rho_1\ge\cdots\ge\rho_u\ge0$，使
$\sum a_\nu=\dim A,\ \sum a_\nu\rho_\nu=h_e$，并且

$$
\begin{aligned}
h_{e-1}-h_e&\ge\sum_\nu a_\nu\psi(\rho_\nu),\tag{1}\\
\sum_\nu a_\nu(\rho_\nu-b)_+
&\le\max_{P\subset A}(z(P)-b\dim P)\qquad(0\le b\le1).\tag{2}
\end{aligned}
$$

**证明。** 从 $P_0=0$ 开始，在严格包含 $P_{\nu-1}$ 的子空间里取 $P_\nu$，使
$(z(P_\nu)-z(P_{\nu-1}))/(\dim P_\nu-\dim P_{\nu-1})$ 最大。维数对有限，故极大值存在。记这个比值为 $\rho_\nu$，分母为 $a_\nu$。相邻两步合并的比值是加权平均，故斜率非增。式 (2) 左边在最后一个 $\rho_\nu>b$ 的前缀取到，无正项则用 $P_0$。

在 $i=e,e-1$ 两层，把 $Z_i$ 与 $P_\nu\otimes\Lambda^iW$ 相交再投到 $P_\nu/P_{\nu-1}$，记所得空间为 $L_i$。收缩包含关系仍成立。每个系数子空间 $S$ 在 $L_e$ 中的交维数不超过 $\rho_\nu C_e\dim S$，这是将 $S$ 拉回 $P_\nu$ 后使用极大性。按[边缘矩阵引理及收缩谱隙](KOSZUL.md)第 2.1、2.3 节，可在该商空间变基，使 $L_e$ 的正交投影 $\Pi$ 沿外幂的部分迹至多 $(\rho_\nu+\eta)C_e I$，其中 $\eta>0$ 任意。同步变换 $L_{e-1}$。

具体地，令 $\Psi(\Pi)=\sum_i\iota_i\Pi\iota_i^*$，其迹为 $e\dim L_e$，像落在 $L_{e-1}$。沿外幂的标量部分平方范数至多为 $(\rho_\nu+\eta)\dim L_e$，其正交补上的平方算子范数比 $e(r-e+1)$ 至少小 $r$。因此

$$
(e\dim L_e)^2\le \dim L_{e-1}
  [e(r-e+1)-r(1-\rho_\nu-\eta)]\dim L_e .
$$

令 $\eta\to0$，代入 $\dim L_e/C_e=a_\nu\rho_\nu$，得到
$\dim L_{e-1}/C_{e-1}\ge a_\nu\rho_\nu/(1-c+c\rho_\nu)$。当 $\dim L_e=0$ 时亦成立。减去 $a_\nu\rho_\nu$ 后相加，即得 (1)。

## 2　每个系数商都能看见前一列的像

写 $R=H^*(B;\mathbb R)$，$n=b_2(B),\ m=b_3(B),\ \ell=b_4(B),\ 2k=b_5(B)$。对 $p=4,6$，考虑原丛第二页相邻两个微分。下标标记源的外次数，

$$
T_j=\operatorname{rank} d_2^{p-2,j},\qquad V_i=\operatorname{rank}d_2^{p,i}.
$$

本节两字母随 $p$ 改变。上一节取 $A=R^p$，$Z_i=\ker d_2^{p,i}$，于是 $h_i=\ell-V_i/C_i$。对于任意 $P\subset A$，将第一个微分的目标系数投到 $A/P$，记投影后的秩为 $T_j^P$。由于 $d_2^2=0$，

$$
h_e-z(P)\ge T^P_{e+1}/C_e,\qquad
T^P_j\ge T_j-C_{j-1}\dim P.\tag{3}
$$

第一式只用了原来的像落在核内。无须假设后一个微分能在 $A/P$ 上定义。

置
$$
(S_j,u)=
\begin{cases}
(rC_j-C_{j+1},n-r)&p=4,\\
(C_j,0)&p=6 .
\end{cases}
$$

对 $1\le j\le e$，有
$$
T^P_{e+1}\ge (S_{e+1}/S_j)T^P_j+
u\left(C_{e+1}-(S_{e+1}/S_j)C_j\right).\tag{4}
$$

当 $p=6$，第一个微分投影后的核对所有收缩封闭，核维数除以 $C_j$ 非增。当 $p=4$，零列的像仍落在投影后的核内，维数为 $C_{j+1}$。对这个核模去零列的像应用[投影收缩引理](EIGHT.md)第 2 节，得
$(S_j+u C_j-T^P_j)/S_j$ 非增。投影目标不改变该证明中的源、零列像和收缩关系。两种情况分别整理即得 (4)。尤其当 $n>r$，式 (4) 中乘 $u$ 的项不可直接省略。

把 (3)、(4) 合并。令
$$
w_j=\frac{S_{e+1}}{C_e S_j},\quad
b_j=w_j C_{j-1},\quad
L_j=w_j T_j+u(C_{e+1}/C_e-w_j C_j).
$$
于是 $z(P)-b_j\dim P\le h_e-L_j$。由 (2)，
$$
\sum_\nu a_\nu\big(\min(\rho_\nu,b_j)-b_j\rho_\nu\big)
\ge L_j-b_j h_e .\tag{5}
$$

## 3　可直接加入秩表的线性式

任取严格递增的 $j_1,\ldots,j_d$，其值在 $1,\ldots,e$。令 $x_0=0,\ x_i=b_{j_i},\ x_{d+1}=1$。这些节点严格递增，因为 $p=4$ 时 $b_j=(r-e)(j+1)/[(e+2)(r-j+1)]$，$p=6$ 时 $b_j=(r-e)j/[(e+1)(r-j+1)]$。令

$$
s_i=\frac{\psi(x_{i+1})-\psi(x_i)}{x_{i+1}-x_i}\quad(0\le i\le d).
$$

则
$$
\boxed{\displaystyle
\frac{V_e}{C_e}-\frac{V_{e-1}}{C_{e-1}}\ \ge\
\sum_{i=1}^d(s_{i-1}-s_i)\left(L_{j_i}-x_i\left(\ell-\frac{V_e}{C_e}\right)\right).}\tag{6}
$$

事实上 $\psi''(b)=-2c(1-c)/(1-c+cb)^3<0$。其折线插值在图像之下，且等于
$\sum_{i=1}^d(s_{i-1}-s_i)(\min(b,x_i)-x_i b)$，因为两者端点都为零且每个节点的斜率降幅相同。代入 (1)、(5) 即可。节点组可以重复选取，同一组秩同时满足所有这些不等式。增加节点时右边个别下界可能很弱，因此保留旧行有用。

## 4　从线性式到独立秩 39

使用[秩表模型第 1、4 节](RELAXATION.md)的非负、对偶和五种归一化约束。每个 $p=4,6$ 都按下表加入两组 (6)，端点全含。第一行由 `strengthen` 生成，第二行由 `extra_knots` 生成。

| $e$ | 节点 $j$ |
|---|---|
| $\lfloor r/3\rfloor,\ldots,r-1$ | $\lfloor r/5\rfloor,\ldots,\min(e,\lfloor9r/20\rfloor)$ |
| $\lfloor r/2\rfloor,\ldots,r-1$ | $2,\ldots,\min(e,\lfloor9r/20\rfloor)$ 若 $p=4$，终点改成 $\min(e,\lfloor2r/3\rfloor)$ 若 $p=6$ |

$k=m=0$ 时由[交换迹的取等判据](MODULES.md)得到严格不等式。$36\le r\le39$ 且 $m+k=1$ 时单独使用[两个奇次类的推导](PAIRS.md)。后者只调用本篇 (6) 及上表第一行，逻辑上不依赖本节的有限秩结论。

以下分支覆盖其余情况，记 $L=b(X)$、$Q=2^r$。

- $k=0$ 时取 $m\ge1$，若 $r\ge36$ 则取 $m\ge2$。另有一支取 $k\ge6$，不限制 $m$。
- 固定 $k=1,\ldots,5$，加入[各向同性约束](RELAXATION.md) $d_{3,q,2}\le m(C_q-\binom{r-k}q)$。分别取 $m\le k$ 和 $m\ge k+1$。
- 当 $r\ge36,k=1,m\le1$，前文已处理 $m=0$。余下 $m=1$ 时，取第三次上同调生成元 $z$。若 $Wz=0$ 则 $d_{3,q,2}=0$。若 $Wz\ne0$，则是单个非零收缩，$d_{3,q,2}=\binom{r-1}{q-1}$。

**最后一支。** 只在 $r=39,m=k=1,Wz\ne0$ 时再按[支撑及小理想估计](PAIRS.md)分支。沿用该文的 $F,J,S_U,h$，其中 $J$ 的系数向下取成 $1/50$ 的整数倍。令 $\bar R=R/R^{10}$。若对每个 $U\subset W$ 都有 $\dim(\bar R U)\ge14\dim U-317$，则在反设 $L\le Q$ 下有

$$
(2r+2)(L-Q)+8Q\ge 4(14F+J-317h).
$$

这里 $8$ 来自 $b(B)-\chi(B)=4(m+k)$。把 $h$ 分别换成以下五个数之一，其中至少一个是它的上界。

1. 最大值在 $t=\dim U\ge34$ 处取得时，取 $F/34$。
2. 当 $t\le30$ 时，取 $(n+m)2^{30}/30$。
3. 当 $t=31,32,33$ 时，分别按[支撑上界式 (1)](PAIRS.md)在 $q\le15$ 取二项式项、$q>15$ 取永久格项，将所得和除以 $t$。

若增长条件失败，三个乘法像维数满足 $a'+b'+c'\le13t-318$，故 $25\le t\le39$。逐个 $t$ 加入[小理想的秩上界](FRONTIER.md)和[第二、四、六列零化子分层](PAIRS.md)。于是这一支拆成 $5+15=20$ 支。

**复算结果。** 用 [density_check.py](density_check.py) 从这些约束生成整数行。按[整数对偶复验](PAIRS.md)第 3 节，SciPy 仅用来选权重，取整后逐坐标验证下界。下表为每个秩最小的证书下界乘 $10000/Q$ 再向下取整的读数。不同求解器版本选出的权重可能不同。

| 秩 | 证书数 | 读数 | 秩 | 证书数 | 读数 |
|---:|---:|---:|---:|---:|---:|
| 26 | 12 | 13450 | 33 | 12 | 11094 |
| 27 | 12 | 12718 | 34 | 12 | 10523 |
| 28 | 12 | 12618 | 35 | 12 | 10544 |
| 29 | 12 | 12118 | 36 | 13 | 10539 |
| 30 | 12 | 11855 | 37 | 13 | 10476 |
| 31 | 12 | 11603 | 38 | 13 | 10027 |
| 32 | 12 | 11126 | 39 | 32 | 10014 |

共 191 支。最接近目标的一支在 $r=39$，对应 $h\le F/34$，本次下界为

$$
\frac{2100291032574556245065728}{3814697265625}>549755813888=2^{39}.
$$

每支都排除了 $L\le Q$。部分约束依赖反设，故表中读数不直接给出实际主丛的统一余量。以上还未处理 $a\ge40$ 且底空间奇次总维数至少为 4 的一般情形。

在仓库根目录运行 `python3 beyond-arithmetic/toral-rank/density_check.py` 和 `python3 beyond-arithmetic/toral-rank/pairs_check.py`。两者均可在命令末尾加单个或多个秩。有限计算负责核对秩表上的有理不等式，拓扑归约与线性代数引理仍需人工审阅。

