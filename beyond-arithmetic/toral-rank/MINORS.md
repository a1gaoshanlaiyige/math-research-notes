# 用最大子式比较删去一组陈类前后的总维数

设 $T^r\to X\to B$ 是连通有限 CW 复形上的主丛，$B$ 满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$，陈类有理线性无关。取 $R=H^*(B;\mathbb R)$，用 $W\subset R^2$ 表示陈类空间。记

$$
N=2^r,\qquad b=\frac{\dim H^*(X;\mathbb R)}{N},\qquad
b_B=\dim R,\qquad s=\dim R^5 .
$$

任取实直和分解 $W=U\oplus P$，令 $u=\dim U$。按[大切片秩手稿第 2 节](HIGHSLICE.md)的模型，只保留 $U$ 中的陈类，所得上同调的总维数除以 $2^u$ 记为 $b_U$。允许 $U$ 没有有理基，此时只用实系数复形。以 $p_i$ 为 $P$ 的一组基，令 $\iota_i$ 表示沿相应对偶基的收缩，定义

$$
T_P=\sum_i (p_i\cdot-)\otimes\iota_i:
R^2\otimes\Lambda P\longrightarrow R^4\otimes\Lambda P,
\qquad \delta=2^{-\dim P}\operatorname{rank}T_P.
$$

**定理（工作稿）。** 总有

$$
\boxed{\displaystyle
 b_U\le b+8\delta+16+8s+
  2b\sqrt{\frac{(r-u)\log(b_B/b)}{2}} .}
\tag{1}
$$

若 $K\subset R^2$、$I\subset R^4$ 满足 $PK\subset I$，则可取
$\delta\le\operatorname{codim}_{R^2}K+\dim I$。事实上限制到系数 $K$ 后的像包含于 $I\otimes\Lambda P$，加上其余源的维数即可。特别地，沿 $r\to\infty$ 的序列，若 $b=O(1)$、$b_B$ 至多按 $r$ 的多项式增长，则

$$
b_U=O\big(1+\delta+s+\sqrt{r\log r}\big).
$$

在 (1) 中，只有最终上同调的维数 $b$ 乘上了根号。下面的证明把高次微分保留在原矩阵中，通过对行集合与列集合分别指定数量，控制它们对秩的影响。

## 1　沿删去的坐标计数

用有限维模型 $\mathcal C=R\otimes\Lambda W$，记微分为 $D=\sum_{\nu\ge2}D_\nu$。由[模型中的有限逆公式](HIGHSLICE.md)，$D_\nu$ 升底次数 $\nu$，且是以底空间线性映射为系数的 $(\nu-1)$ 重收缩的和。$D_2$ 用杯积作为系数，$D$ 从零列出发时只有 $D_2$。所有单收缩均与 $D$ 反交换。

给 $U,P$ 及各次系数空间选择正交归一基，给 $\mathcal C$ 赋相应的内积。在外幂基上，用 $w$ 标记单项式含有的 $P$ 坐标数。把 $D$ 的每个非零元乘以 $z^{w_{\rm col}-w_{\rm row}}$，得到多项式矩阵 $D(z)$。由于每一项只用收缩，指数非负。$D(0)$ 正是只保留 $U$ 的模型张量 $\Lambda P$。这是因为有限逆公式的每个单项式按使用的收缩展开，删去用到任一 $P$ 方向的项恰好等于在同一组底代表和同伦上只用 $U$。特别地，

$$
 \frac{b_U-b}{2}
 =\frac{\operatorname{rank}D-\operatorname{rank}D(0)}{N}.
\tag{2}
$$

固定一个非零的最大阶子式，即其阶数为矩阵的秩。对 $D(z)$，该子式一定是单项式，次数为相应列标之和减行标之和。把列逐个写成常数项加上含 $z$ 的部分，任取超过 $\operatorname{rank}D(0)$ 个常数列就必然相关。因此每个非零最大子式均满足

$$
 \sum_{\rm col} w-\sum_{\rm row} w\ge\operatorname{rank}D-\operatorname{rank}D(0).
\tag{3}
$$

置 $t=\dim P=r-u$。令 $N_P$ 是对角元为 $w$ 的算子，对任意子空间 $S$ 写

$$
 A_P(S)=N^{-1}\operatorname{tr}\big(\Pi_S (N_P-t/2)\big),
$$

其中 $\Pi_S$ 为正交投影。该量在正交直和下可加，在完整系数空间张量 $\Lambda W$ 上为零。若 $S$ 对所有 $P$ 收缩封闭，则 $A_P(S)\le0$。确实，利用 $\iota_i^*\iota_i+\iota_i\iota_i^*=1$ 和 $(1-\Pi_S)\iota_i\Pi_S=0$，有

$$
 -2N A_P(S)=\sum_i\|\Pi_S\iota_i(1-\Pi_S)\|_{\rm HS}^2 .
\tag{4}
$$

## 2　单独控制左右两块

按底次数 $\le5$ 与 $\ge6$ 将 $\mathcal C$ 分为 $\mathcal L\oplus\mathcal R$，写

$$
 D=\begin{pmatrix} A&0\\ C&B' \end{pmatrix}.
$$

用 $B'$ 区分右下块与底空间 $B$。对 $M=A,B'$ 记

$$
 V_M=\operatorname{im}M,\qquad U_M=\operatorname{im}M^*=(\ker M)^\perp .
$$

两个对角块仍与单收缩反交换，故 $\ker M,V_M$ 都对收缩封闭。由 (4)，

$$
 A_P(U_M)\ge0,\qquad A_P(V_M)\le0.
$$

对 $M$ 的非零最大子式按绝对值平方加权并归一化。行的入选概率是 $\Pi_{V_M}$ 的对应对角元，列的入选概率是 $\Pi_{U_M}$ 的对应对角元。具体地，写 $M=Q_1 H Q_2^*$，其中 $H$ 可逆而两个 $Q_i$ 都具有标准正交列，则每个权重因式分解为 $|\det H|^2$ 乘两个满列子式的平方。由 Cauchy–Binet，每一边平方和为 1。删去 $Q_i$ 的某一行 $v$ 后，剩余平方和为 $\det(1-v^*v)=1-\|v\|^2$。这也说明行列的选择相互独立。零秩时取空子式。

因此各子式次数的加权平均为 $N(A_P(U_M)-A_P(V_M))$。这给出

$$
\begin{aligned}
 -A_P(V_A)&\le A_P(U_A)-A_P(V_A)\le 1+2s+\delta,\\
 A_P(U_{B'})&\le A_P(U_{B'})-A_P(V_{B'})\le 3+\delta .
\end{aligned}
\tag{5}
$$

分别核对最后两个上界。

- 在 $A$ 的子式中，先按来自底次数零的列展开。至多 $N$ 列，每个条目的 $P$ 次数至多为 1。再按底次数 5 的行展开。至多 $sN$ 行，余下可能入射的底次数为 2 或 3，故次数至多为 2。剩下唯一的非零块是 $2\to4$。它是常数项加 $z$ 乘以 $T_P$ 在完整外代数上的延拓，后者的秩为 $\delta N$。逐列展开，任何取到多于 $\delta N$ 个一次项的子式项都因列相关而消失。
- 在 $B'$ 中，先按底次数 10 的行展开。至多 $N$ 行，源底次数至少为 6，故次数至多为 3。由 $R^9=0$，剩下唯一的非零块是 $6\to8$。它的一次项的秩仍为 $\delta N$。底空间乘法 $6\to8$ 与 $2\to4$ 互为转置，外代数用互补次数的顶次配对时收缩亦与自身互为带符号转置。每个外次数上的符号只依赖次数，故总秩相同。

上述次数上界用的是行列式展开后的多项式次数，故无需假设 $T_P$ 的非零元集中于少数坐标行或列。

## 3　按行、列分别固定左右块的数量

对 $D$ 的最大子式加两个条件。

1. 在 $\mathcal L$ 中恰好选 $\operatorname{rank}A$ 个行指标。
2. 在 $\mathcal R$ 中恰好选 $\operatorname{rank}B'$ 个列指标。

取所有满足条件的非零最大子式，按绝对值平方加权并归一化。我们证明该族非空，且按此分布，行和列的入选概率依次是下列两个空间的正交投影对角元，

$$
\begin{aligned}
 S_{\rm row}&=V_A\oplus E_R,\qquad &&E_R=\operatorname{im}D\cap\mathcal R,\\
 S_{\rm col}&=E_L\oplus U_{B'},\qquad &&E_L=\operatorname{im}D^*\cap\mathcal L .
\end{aligned}
\tag{6}
$$

先看行。$\operatorname{im}D$ 在 $\mathcal L$ 上的投影为 $V_A$，投影的核为 $E_R$。以 $E_R$ 的基向量作最后几列，前面取 $V_A$ 的一组基在 $\operatorname{im}D$ 内的任意提升。所得列基矩阵形如

$$
 \begin{pmatrix} Q_A&0\\ *&Q_R\end{pmatrix},
$$

其中 $Q_A,Q_R$ 可以各自取标准正交列。和 $\operatorname{im}D$ 的标准正交基矩阵相比，所有满列子式仅相差同一个非零因子。按第一个条件取行后，每个子式等于 $Q_A,Q_R$ 相应子式的乘积，故所需行选择存在，归一化后的行分布恰为 $S_{\rm row}$ 的投影所给。对 $D^*$ 调换左右后同理，因为它的像投到 $\mathcal R$ 后为 $U_{B'}$。由第 2 节的因式分解，两个限制各自只改变一边的分布，故 (6) 成立。

由 $D^2=0$ 有 $E_R\subset\ker B'$、$E_L\subset\ker A^*$。定义正交差空间

$$
 H_R=\ker B'\ominus E_R,\qquad H_L=\ker A^*\ominus E_L.
$$

这两个空间总维数正好为 $bN$。事实上 (6) 给出
$\dim E_R=\operatorname{rank}D-\operatorname{rank}A$、
$\dim E_L=\operatorname{rank}D-\operatorname{rank}B'$，故

$$
\dim H_L+\dim H_R=\dim\mathcal C-2\operatorname{rank}D=bN .
$$

对 (3) 按限制后的分布求平均。行列数相同使中心化常数消去。利用 $\ker A^*=V_A^\perp$、$\ker B'=U_{B'}^\perp$ 以及 (5)，可得

$$
\begin{aligned}
 \frac{b_U-b}{2}
 &\le A_P(S_{\rm col})-A_P(S_{\rm row})\\
 &=-2A_P(V_A)+2A_P(U_{B'})-A_P(H_L)+A_P(H_R)\\
 &\le 4\delta+8+4s-A_P(H_L)+A_P(H_R).
\end{aligned}
\tag{7}
$$

这里没有对跨块 $C$ 的高次项逐个计秩，也没有假设正交投影保持 $P$ 外次数。

## 4　仅对剩下的 $bN$ 维作尾部估计

在 $\mathcal L$ 的基上取权值 $-(w-t/2)$，在 $\mathcal R$ 的基上取权值 $w-t/2$，合记为 $a_i$。令 $p_i$ 是到 $H_L\oplus H_R$ 的投影对角元，则 $0\le p_i\le1$ 且 $\sum_i p_i=bN$。对 $\lambda>0$ 用 Jensen 不等式，

$$
\begin{aligned}
\exp\left(\frac{\lambda}{b}[-A_P(H_L)+A_P(H_R)]\right)
&\le \frac1{bN}\sum_i p_i e^{\lambda a_i}\\
&\le \frac{b_B}{b}\cosh(\lambda/2)^t
\le \frac{b_B}{b}\exp(t\lambda^2/8).
\end{aligned}
$$

第二个不等式用了每一份外代数上 $w$ 都按 $\operatorname{Bin}(t,1/2)$ 分布。取对数并对 $\lambda$ 优化，

$$
 -A_P(H_L)+A_P(H_R)\le b\sqrt{(t/2)\log(b_B/b)}.
$$

若 $t=0$ 或 $b=b_B$，取极限也成立。代入 (7) 即得 (1)。

[复算程序](minors_check.py) 用精确有理数枚举小复形的受限最大子式，检查 (3)、(6)、(7) 的行列分布及迹恒等式。一般的拓扑模型和渐近应用仍依赖证明。

