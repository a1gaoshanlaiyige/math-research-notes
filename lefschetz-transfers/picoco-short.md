# Picoco 问题的 Hilbert 函数短证与临界分类

*研究手稿，待独立审阅。主证明只有第 1 节。第 2 节给出对 [投影稿](projection.md) 定理 P 的另一条证明，第 3 节处理临界点数。第 4 节的加强可用于检查接近临界值的数值候选。应用见 [消去辅助纤维](uniform-quadratic.md)。*

在代数闭特征零域上，令 $P\subset\mathbf P^N$ 是非空互异点集，$N\ge2$，$d=|P|$。给定 $k\ge1$，若没有次数 $k$ 的齐次式只在 $P$ 的一个点上非零，就称 $P$ 满足 $\mathrm{CB}(k)$。曲线允许可约，取约化纯一维。记 $H(j)$ 为齐次坐标环的 Hilbert 函数，$H(-1)=0$。

[Picoco，Question 1.1](https://arxiv.org/pdf/2201.01665#page=2) 询问，若 $h\ge2$ 且
$$
d<h(k+3-h),
$$
能否用次数 $h-1$ 的曲线包含 $P$？亦见 [Levinson–Stapleton–Ullery，Question 0.2](https://arxiv.org/pdf/2304.09963#page=2)。下文给出肯定答案的证明稿。思路来自 [Yunlei Wang，Lemma 5.6](https://arxiv.org/pdf/2608.01673#page=23) 用 Hilbert 函数中相邻的相等项找曲线并排除孤立点的论证。此处逐项比较两个有限等比和的乘积，得到问题原来的常数。未作优先权判断。

## 1　逐项下界

**命题 A。** 设 $P$ 满足 $\mathrm{CB}(k)$，$1\le r\le q$，$r+q=k+3$。若没有次数小于 $r$ 的曲线包含 $P$，则
$$
a_j:=H(j)-H(j-1)\ \ge\
b_j:=\min(j+1,r,k+2-j),\qquad 0\le j\le k+1. \tag{1}
$$
因此 $d\ge rq$。取 $r=\min(h,k+3-h)$ 即得 Picoco 所问结论。若 $h\ge k+3$，严格界无实例。若需要次数恰为 $h-1$，可添一般直线。

**证明。** 取不穿过 $P$ 的线性式 $L$。在齐次坐标环中 $L$ 是非零因子，所以 $a_j$ 是模 $L$ 的标准分次代数的 Hilbert 函数。它的正项没有空隙，总和为 $d$。由 $\mathrm{CB}(k)$ 得 $H(k)<d$，故直到 $a_{k+1}$ 都为正。

若某个 $a_j<b_j$，则 $j\ge1$ 且 $a_j\le j$。由 Macaulay 增长定理，一旦 $0<a_j\le j$，从这一项起序列非增，因为该项的 Macaulay 后继等于自身。从 $j$ 至 $k+1$ 有 $k+2-j>a_j$ 个正项，故必有
$$
a_i=a_{i+1}=s,\qquad j\le i\le k,\qquad 0<s\le a_j<r,\qquad s\le i.
$$

据 Bigatti–Geramita–Migliore 定理，$P$ 的消失理想中次数不超过 $i$ 的部分生成一个饱和理想，对应次数 $s$ 的约化曲线 $V$，允许另带孤立点，且理想层 $i$-正则。这里不要求一致位置。两次引用分别见 [Migliore，Theorem 2.6、Remark 4.4](https://arxiv.org/pdf/math/0502145#page=4) 及 [Theorem 5.3(a)](https://arxiv.org/pdf/math/0502145#page=18)。

若 $p\in P$ 是 $V$ 的孤立点，则它是开闭的约化分量。在该点取 $L^i$、其余分量取零，得到 $\mathcal O_V(i)$ 的截面。正则性给出 $H^1(\mathbf P^N,\mathcal I_V(i))=0$，故它能提升为次数 $i$ 的齐次式。再乘 $L^{k-i}$ 就分离了 $p$，矛盾。因此 $V$ 的纯一维部分已包含 $P$，与 $s<r$ 矛盾。

最后 $b_j$ 是
$$
(1+z+\cdots+z^{r-1})(1+z+\cdots+z^{q-1})
$$
的系数。在 $z=1$ 处求值得 $d\ge rq$。$\square$

## 2　从截断理想读出最小曲线

设 $d<h(k+3-h)$，写 $E=h-1$，仍取上述 $r,q$。必有 $r\ge2$，因为 $d\ge k+2$。按第 1 节直接挑一个 $a_j<b_j$ 和随后的一对相等项，得到 $i,s,V$。这个步骤可只用有限个评价矩阵完成。

事实上 $V$ 没有孤立点。已知 $P$ 都在纯一维部分 $C$ 上。由 [Migliore，Theorem 5.3(b)](https://arxiv.org/pdf/math/0502145#page=18)，此时 $\langle (I_P)_{\le i}\rangle=I_C$。也可用以下分离论证。任何次数 $s$ 的约化曲线与曲线外一个点，可通过一般平面投影由次数至多 $s$ 的方程分离。若 $C$ 有一个多余分量，去掉它仍包含 $P$，在被去掉的分量上选一点避开其余分量。这样得到次数 $\le s\le i$ 的式子，在 $P$ 上为零却未在 $V$ 上恒为零，矛盾。故每个分量都有私有点，即只位于该分量的点。

写 $c=\deg C=s\le r-1$，则
$$
c\le\min(E,k-E+1,\lceil k/2\rceil),\qquad k-c+3\ge E+2.
$$
对任一次数 $e$ 的分量 $B$，其私有点集 $P_B$ 满足
$$
|P_B|\ge e(k-c+3). \tag{2}
$$
为完整起见，一般投影至平面，保次数、各分量双有理到不同的像，并避开把私有点投上其他分量的坏中心。投影保留 $\mathrm{CB}(k)$。乘上其余分量的方程，私有点满足 $\mathrm{CB}(k-c+e)$。令 $n=k-c+e$，以 $B$ 仍记所得平面整曲线。平面次数 $n$ 的式子满射到 $H^0(B,\mathcal O_B(n))$，故 $H^1(B,\mathcal I_{P_B/B}(n))\ne0$。Serre 对偶给出非零同态
$$
\mathcal I_{P_B/B}\longrightarrow\mathcal O_B(e-3-n).
$$
两边无挠秩一，故为单射。比较 Euler 示性数即得 (2)，允许私有点为曲线的奇点。参见 [曲线族篇引理 1](slope.md) 和 [Wang，§5.4](https://arxiv.org/pdf/2608.01673#page=24)。

求和有 $d\ge c(k-c+3)$。每个分量上私有点数严格超过 $eE$，故 Bézout 迫使任一包含 $P$ 的次数 $\le E$ 的曲线包含它。这个论证在一般投影后也成立，故投影点集的最低平面曲线次数正是 $c$。尤其各次合格的相等项所给曲线相同。若 $P$ 是特征零域上的几何点集且整体在该域上有定义，则截断理想也在原域上有定义，直接给出下降。

## 3　临界值恰为平面完全交

**命题 B。** 若 $d=rq$ 且没有次数 $<r$ 的曲线包含 $P$，则 $P$ 是一个平面内次数 $r,q$ 的约化完全交。反之这种完全交满足这些条件。

由 (1)，必须逐项取等号，且 $a_j=0$ 对 $j>k+1$。若 $r=1$，$a_1=1$，点集共线，结论直接成立。以下 $r\ge2$，于是 $a_1=2$，$P$ 张成平面。在平面坐标环内工作。

以下给出不依赖临界分类定理的论证。用 $L$ 作仿射平凡化，令 $U_j\subset\mathbf k^d$ 为次数 $j$ 的评价像，$U_{-1}=0$。这些空间递增，逐点乘法满足 $U_iU_j\subset U_{i+j}$。因 $H(k)=d-1$，唯一到标量的评价关系 $w$ 各项都非零，否则余维一的 $U_k$ 包含某个坐标向量，违反 $\mathrm{CB}(k)$。用 $\sum w_\nu x_\nu y_\nu$ 作配对。

对 $0\le j\le k+1$，有 $U_j^\perp=U_{k-j}$。包含由乘法给出，维数相等来自 $a_j=a_{k+1-j}$。故
$$
U_j/U_{j-1}\ \times\ U_{k+1-j}/U_{k-j}
\longrightarrow U_{k+1}/U_k\simeq\mathbf k
$$
是完美乘法配对。左边各分次块正是平面坐标环模 $L$ 的分次块。这个 Artin 商 $A$ 因此只有一维底座 $\operatorname{soc} A=A_{k+1}$。

把 $A$ 写成 $\mathbf k[x,y]/J$。对 $x,y$ 的 Koszul 复形取同调，$H_2$ 是底座（略去移位），$H_0$ 一维。Euler 示性数为零，故 $H_1$ 二维。又 $H_1\simeq J/(x,y)J$，所以 $J$ 有两个极小生成元。由 $L$ 在点集坐标环上正则，平面理想模 $L$ 等于 $J$（核为 $L I_P$），分次 Nakayama 引理将两生成元提升。高度为二，故为正则序列。比较 Hilbert 级数的分子 $(1-z^r)(1-z^q)$ 确定两次数。

反向由平面完全交的 Cayley–Bacharach 定理及其理想的初始次数得到。空间中次数 $<r$ 的曲线也不能包含这些点，否则一般投影到该平面会给出次数 $<r$ 的平面方程。两个一般曲线的横截交给出每对次数的实例。$\square$

## 4　张成维数与接近临界的情形

保留命题 A 的无低次曲线假设。设 $0\le l\le\lfloor k/2\rfloor$。则
$$
d\ge rq+2\sum_{j=0}^{l}(a_j-b_j). \tag{3}
$$
事实上，$U_k$ 的零化空间对每个坐标都有非零投影，底域无限，可取全非零权重。故 $\dim U_l+\dim U_{k-l}\le d$。将 $H(k-l)$ 写为 $H(l)+\sum_{l<j\le k-l}a_j$，中间部分用 (1)，两端用 $b_j$ 的对称性，即得 (3)。

特别地，若 $r\ge2$ 且 $k\ge2$，写 $n=\dim\langle P\rangle$，则
$$
d\ge rq+2(n-2).
$$
所以即使只知 $d=rq+1$，一旦点集不共面，就已能找到次数 $<r$ 的曲线。此处没有假定一致位置或点集为单个 Galois 轨道。
