# Koszul 收缩矩阵在一般超平面上的秩

以下为实数域上的工作稿。证明只需无限域。设 $\dim W=n\ge2$，给定任意线性映射 $M:W\to\operatorname{Hom}(A,B)$。定义

$$
 D_j(W):A\otimes\Lambda^j W\longrightarrow B\otimes\Lambda^{j-1}W,\qquad
 D_j(W)=\sum_i M(e_i)\otimes\iota_{e_i^*},
 \qquad V_j=\operatorname{rank}D_j(W).
$$

$e_i$ 是任一组基，$\iota$ 是外代数收缩。对 $P\subset W$，用 $M|_P$ 定义 $V_j(P)$。越界及 $V_0$ 均为零。无须乘法结合律、对偶性或 $D^2=0$。

**超平面定理。** 对一般超平面 $P$ 和 $1\le q<n$ 有

$$
\boxed{\displaystyle
 n(n+1)V_q(P)\ \ge\
 (n-q)(n-q+1)V_q+q(q+1)V_{q+1}.}\tag{1}
$$

一般指在非空 Zariski 开集上，可同时取所有次数的最大秩。对任取的特殊超平面不成立。例如 $A=B$ 为一维，$M$ 为非零泛函，取其核即可。

**凹性。** 令 $v_q=V_q/\binom nq$，$\beta_q=q/(n-q+1)$。连接点 $(\beta_q,v_q)$，$0\le q\le n$，所得折线是凹函数。等价地，

$$
\boxed{\displaystyle
 2q(n-q+1)V_q\ \ge\
 q(q+1)V_{q+1}+(n-q+1)(n-q+2)V_{q-1}.}\tag{2}
$$

事实上，将 $\Lambda^q W$ 按是否含有一个补方向分成两块，$D_q(W)$ 是对角块为 $D_q(P),\pm D_{q-1}(P)$ 的三角分块矩阵。故 $V_q\ge V_q(P)+V_{q-1}(P)$。在 $q$ 和 $q-1$ 分别使用 (1) 相加，便得 (2)。$q=1$ 时补上 $0=0$。除以 $q\binom nq$，可写成
$$
 (n-q+2)(v_q-v_{q-1})\ge(n-q)(v_{q+1}-v_q).
$$
再用 $\beta_q-\beta_{q-1}=(n+1)/((n-q+1)(n-q+2))$ 即可。

## 1　将超平面放在完全图的边上

将 $W$ 认作 $\mathbb F^{n+1}$ 中坐标和为零的子空间，$\mathbb F$ 为系数域。取 $n+1$ 个不同标量 $t_0,\dots,t_n$，令

$$
 b_i=\left(\prod_{j\ne i}(t_i-t_j)\right)^{-1},\qquad
 P_{ij}=\ker(\alpha_{ij}:W\to\mathbb F),\qquad
 \alpha_{ij}=e_i^*-e_j^*\quad(i<j).
$$

此处 $e_i^*$ 为环境坐标。超平面无需一般位置。令 $S_d$ 为两个变量 $x,y$ 各自次数均小于 $d$、交换变量不变的多项式空间，维数为 $d(d+1)/2$。写 $\mathrm{ev}_{ij}$ 为代入 $(t_i,t_j)$。对 $a=q,q-1$ 将构造两条短正合列，

$$
 0\longrightarrow S_q\otimes\Lambda^{a+1}W
 \xrightarrow{\ J_a\ } \bigoplus_{i<j}\Lambda^a P_{ij}
 \xrightarrow{\ K_a\ } S_{n-q}^*\otimes\Lambda^a W
 \longrightarrow 0. \tag{3}
$$

对取外幂值的多项式 $Z$ 以及边上的向量族 $Y$，给出

$$
 (J_a Z)_{ij}=\iota_{\alpha_{ij}} Z(t_i,t_j),\qquad
 K_a Y=\sum_{i<j} b_i b_j(t_i-t_j)\,\mathrm{ev}_{ij}\otimes Y_{ij}.
$$

第一式中的收缩值落在 $\Lambda^a P_{ij}$，第二式把各边外幂自然包含进 $\Lambda^a W$。因 $\alpha_{ij}$ 作用在 $W$ 上，两式完全由这些公式确定。

## 2　复合为零

给第二个映射的靶配任一 $f\in S_{n-q}$。令 $Z=g\otimes z$，$g\in S_q$。复合映射配对后的值为
$$
 \sum_{i<j} b_i b_j(t_i-t_j)(fg)(t_i,t_j)
 \left(\iota_{e_i^*}-\iota_{e_j^*}\right)z .
$$
因 $fg$ 对称，收集第 $i$ 个收缩的系数得到
$$
 b_i\sum_{j=0}^n b_j(t_i-t_j)(fg)(t_i,t_j)=0 .
$$
这是 Lagrange 插值。对固定 $i$，多项式 $(t_i-y)(fg)(t_i,y)$ 的次数至多 $1+(n-q-1)+(q-1)=n-1$。比较它在 $n+1$ 个点的插值公式中 $y^n$ 的系数即可。故 $K_aJ_a=0$。

## 3　单射的插值证明

更一般地，设 $1\le d\le p\le n$。若 $Z\in S_d\otimes\Lambda^p W$ 满足所有
$$
 \iota_{\alpha_{ij}} Z(t_i,t_j)=0 ,
$$
则 $Z=0$。首先将外幂向量写在环境空间的坐标中，用 $Z_{i_1\ldots i_p}(x,y)$ 表示交替系数，若有重复下标则为零。

固定有序的 $p-1$ 元组 $J$，令 $g_i(y)=Z_{iJ}(t_i,y)$。收缩条件与 $Z$ 的双变量对称性给出
$$
 g_i(t_j)=g_j(t_i)
$$
对全部 $i,j$ 成立，包括有下标落入 $J$ 的情形。取前 $d$ 个点，以它们的 Lagrange 基 $l_i$ 置
$$
 F_J(x,y)=\sum_{i=0}^{d-1} l_i(x)g_i(y).
$$
对任一 $j$，有 $F_J(x,t_j)=g_j(x)$，因为在前 $d$ 个横坐标处相等。在前 $d$ 个点的方格上，由对称性可知 $F_J(x,y)=F_J(y,x)$，这里两边在每个变量上都小于 $d$ 次，故这是多项式恒等式。于是 $F_J(t_i,y)=g_i(y)$ 对所有 $i$ 成立。若 $i\in J$，此值为零。

这些 $F_J$ 随 $J$ 交替，构成环境空间中的 $p-1$ 次外幂值多项式 $F$。令 $u=\sum_{i=0}^n e_i$。对任一无重复的有序 $p$ 元组 $I$ 有
$$
 Z_I(x,y)=\sum_{a=1}^p(-1)^{a-1} F_{I\setminus i_a}(x,y)=(u\wedge F)_I(x,y).
$$
确实，当 $x=t_{i_a}$ 时，右边只余第 $a$ 项，按交替性正好为左边。横坐标已有 $p\ge d$ 个点，足以判定相等。因此 $Z=u\wedge F$。

在实数域上，$u\notin W$，从 $\Lambda^pW\cap (u\wedge\Lambda^{p-1}\mathbb F^{n+1})=0$ 得 $Z=0$。若系数域的特征整除 $n+1$，只须从第 1 节起改取 $W$ 为 $u$ 的任意补空间，保持各坐标泛函的限制不变。每个 $\alpha_{ij}$ 消去 $u$ 且非零，故在该补空间上仍非零，证明逐字成立。

取 $d=q,p=a+1$，得到 $J_a$ 单射。

## 4　满射与维数

取 $W$ 上的非零顶外积来识别 $(\Lambda^a W)^*$ 与 $\Lambda^{n-a}W$。在这个配对下，限制泛函到 $\Lambda^a P_{ij}$ 后为零，等价于其对应向量落在 $\Lambda^{n-a}P_{ij}$，亦即被 $\iota_{\alpha_{ij}}$ 消去。这可以沿 $P_{ij}$ 的一个补方向分解外幂直接看出。

因此 $K_a^*$ 的核由 $Z\in S_{n-q}\otimes\Lambda^{n-a}W$ 满足 $\iota_{\alpha_{ij}}Z(t_i,t_j)=0$ 的元素组成，各权重 $b_i b_j(t_i-t_j)$ 均非零。因 $n-a\ge n-q$，上节给出该核为零，故 $K_a$ 满射。

对 $a=q-1,q$ 都有
$$
 \binom{n+1}{2}\binom{n-1}a
 =\binom{q+1}{2}\binom n{a+1}
 +\binom{n-q+1}{2}\binom na .
$$
结合复合为零、单射和满射，两行 (3) 均正合。

## 5　把矩阵系数带入正合列

将 (3) 的 $a=q$ 行张量 $A$，$a=q-1$ 行张量 $B$。中间竖向映射为各边 $D_q(P_{ij})$ 的直和。它与 $K$ 交换，因为在子空间上收缩就是环境收缩的限制。它与 $J$ 反交换，因为两次收缩反交换。故在第一项上诱导 $-1\otimes D_{q+1}(W)$，在第三项上诱导 $1\otimes D_q(W)$。

一个保持子空间的线性映射，其秩至少是限制和商映射两者秩之和。于是得到更具体的结论
$$
 \boxed{\displaystyle
 \sum_{i<j} V_q(P_{ij})\ge
 \binom{q+1}{2}V_{q+1}+\binom{n-q+1}{2}V_q.} \tag{4}
$$

左边每项均至多是一般超平面上的秩，这就证明了 (1)。当 $M$ 为一维靶的同构 $W\to A^*$ 时，$D_q$ 满射，(1) 对所有 $q$ 取等。对偶例子 $M:W\to B$ 为同构、$A$ 一维时，$D_q$ 单射且同样取等。两组系数同时匹配了这两种极端情形。

## 6　有向边给出多种收缩次数混合时的估计

这一步允许高阶项。设 $A=\bigoplus_{p=0}^D A^p$，$D\ge2$，记
$$
 C^j(U)=\bigoplus_p A^p\otimes\Lambda^{j-p}U,\qquad
 d_j(U):C^j(U)\to C^{j+1}(U),\qquad R_j(U)=\operatorname{rank}d_j(U).
$$

要求各映射是 $W$ 上映射的限制，且与单收缩反交换，收缩在系数次数 $p$ 上带 $(-1)^p$。例如 $d$ 可以从 $A^p$ 跳到 $A^{p+\nu}$，并同时在外幂上用 $\nu-1$ 重收缩。采用张量积的分次符号就有上述反交换性。此处仍不需 $d^2=0$。

**混合次数定理。** 对 $D-2\le j\le n-1$，$P$ 为一般超平面时有

$$
\boxed{\displaystyle n(n+1)R_j(P)\ \ge\
 (n-j)(n-j+D-1) R_j(W)
 +(j+2-D)(j+1) R_{j+1}(W).}\tag{5}
$$

**证明。** 改用 $n(n+1)$ 条有向边 $(a,b)$，$a\ne b$。两个方向允许放不同向量，尽管 $P_{ab}=P_{ba}$。记 $S_{u,v}$ 为双次数分别小于 $u,v$ 的多项式，不要求对称。任一上界为零时空间为零。令
$$
 G=S_{j+2-D,j+1},\qquad F=S_{n-j+D-1,n-j}.
$$
在任一次数 $i$ 使用
$$
 G\otimes C^{i+1}(W)\xrightarrow{J_i}
 \bigoplus_{a\ne b} C^i(P_{ab})\xrightarrow{K_i}
 F^*\otimes C^i(W).
$$
$J_i$ 仍是在 $(t_a,t_b)$ 代值后收缩 $\alpha_{ab}$，包括系数次数带来的符号。$K_i$ 仍为加权的包含，权重改为 $b_a b_b$，不再乘 $t_a-t_b$。两个变量上，$G,F$ 的次数上界之和均为 $n+1$，即乘积的实际次数各至多 $n-1$。求复合时可补上 $a=b$ 的项，因为 $\alpha_{aa}=0$。因此，固定第一端点对第二端点求和，以及反过来固定第二端点对第一端点求和，都用第 2 节的插值得零。故 $K_i J_i=0$。

只需 $J_{j+1}$ 单射、$K_j$ 满射。为说明这一点，把第 3 节的插值改为下述形式。若 $Z\in S_{u,v}\otimes\Lambda^pW$，$u,v\le n+1$ 且 $\min(u,v)\le p$，由全部有向边的 $\iota_{\alpha_{ab}} Z(t_a,t_b)=0$ 仍可推出 $Z=0$。可设 $u\le p$，因为交换变量只会互换有向边。对固定 $J$，按 $a$ 插值
$$
 F_J(t_a,y)=Z_{aJ}(t_a,y)
$$
先只要求在前 $u$ 个点成立。对每个 $b$，由边条件 $Z_{aJ}(t_a,t_b)=Z_{bJ}(t_a,t_b)$，可知 $F_J(x,t_b)=Z_{bJ}(x,t_b)$，在 $a=b$ 处等式本身成立。再用全部 $n+1$ 个纵坐标插值，便知上式对所有横坐标 $t_a$ 成立。第 3 节的外乘论证照搬即得结论。

在 $J_{j+1}$ 的源，外次数为 $j+2-p\ge j+2-D$。对 $K_j$ 的对偶，互补外次数为 $n-j+p\ge n-j$。因此上述插值分别给出所需的单射和满射。这里仅考虑非零外幂分量。

令 $T$ 是各有向边的 $d_j(P_{ab})$ 直和。由限制和反交换性，
$$
 K_{j+1} T=(1\otimes d_j(W))K_j,\qquad
 T J_j=-J_{j+1}(1\otimes d_{j+1}(W)).
$$
前式给出投影后像的秩为 $\dim F\cdot R_j(W)$。后式给出投影核内另有 $\dim G\cdot R_{j+1}(W)$ 维的像。两者相加即得 (5)，这里不需要中间正合。$D=2$ 时权重正好退化为 (1) 的两项。

[复算程序](hyperplane_check.py)用有限域上的行消元检验 (3) 的两端和复合，另在混合次数上检验有向边的插值映射。任意维数由上面的多项式证明给出。

