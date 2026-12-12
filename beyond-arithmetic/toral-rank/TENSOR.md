# 用辅助张量因子放大伴随丛的收缩矩阵

沿用[幂次估计第 1 节](POWER.md)中补齐陈类后的设定。底空间 $B$ 连通、有限 CW，满足十维有理 Poincaré 对偶与 $H^1(B;\mathbb Q)=0$。取实系数，$R=H^*(B;\mathbb R)$，$n=\dim W$，$W=R^2$，陈类为 $W$ 的一组基。记

$$
 N=2^n,\qquad H=H^*(X;\mathbb R),\qquad
 (m,\ell,s)=(b_3,b_4,b_5)(B),\qquad Y=(X\times X)/T^n_{\rm diag}.
$$

**命题（工作稿）。** 固定 $0\le\gamma<a<1$ 与 $c>1/\log 2$。沿 $n\to\infty$ 的序列，假设

$$
 \dim R=O(n),\qquad \dim H\ge c_0N,\qquad
 \operatorname{rank}d_2(Y\to B)=O(n^\gamma N),
\tag{1}
$$

其中 $c_0>0$ 固定。对充分大的 $n$，不能通过独立选择三个因子的基，使乘法 $W\otimes R^2\to R^4$ 的切片矩阵 $\mu_i:R^2\to R^4$ 同时满足

$$
\begin{gathered}
 \sum_i\mu_i^*\mu_i\le I,\qquad \sum_i\mu_i\mu_i^*\le I,\qquad
 \operatorname{tr}(\mu_i^*\mu_j)=\alpha_i\delta_{ij},\\
 \sigma=\sum_i\alpha_i\ge n^a/3,\qquad
 0\le\alpha_i\le\frac{\sigma}{c\log n}.
\end{gathered}
\tag{2}
$$

对 $W\otimes R\to R$ 的任意固定源限制和目标投影，结论也成立，只要相应的收缩矩阵仍是 $d_2(Y\to B)$ 的限制与投影。下文用 $A,B_1$ 标记外侧的源、靶系数空间，用 $\Lambda W$ 和 $H$ 标记内侧空间。所有对数均为自然对数。

**思路。** 只用一组矩阵，复制到多个不同的辅助因子上。各次复制都使用同一个内侧外代数，两个不同因子上的收缩矩阵自动反交换。由此构造的小次数同调，一方面可由谱估计在自由模上控制，另一方面允许把 $H$ 上的共同核条件传回自由模。这个方法允许多组算子使用完全相同的收缩方向。

## 1　把两侧系数空间压缩到相同的维数

反设在某个子列上 (1)、(2) 都成立。置 $k=\lceil\sigma\rceil$，故 $n^a/3\le k=O(n)$。对 $\mu_i$ 同时左乘、右乘固定的矩阵，并作公共的标量缩放后，可以把 $A,B_1$ 都换成 $k$ 维。再对 $W$ 作正交变基，所得矩阵 $T_i:A\to B_1$ 满足

$$
\begin{gathered}
 \sum_i T_i^*T_i\le I,\qquad \sum_i T_i T_i^*\le I,\qquad
 \operatorname{tr}(T_i^*T_j)=\beta_i\delta_{ij},\\
 h=\sum_i\beta_i,\qquad h/k\gg(\log n)^{-2},\qquad
 \max_i\beta_i\le\frac{h}{c'\log n}
\end{gathered}
\tag{3}
$$

其中 $1/\log 2<c'<c$ 固定。这些变换在伴随丛上只会使矩阵的秩保持或下降。特别地，$W$ 的变基需要同时对内侧收缩用对偶基。

### 1.1　一个高斯矩阵估计

先说明所用的矩估计。若 $Z=\sum_j g_j D_j$，其中 $g_j$ 为独立标准实高斯，$D_j$ 为自伴 $d$ 阶矩阵且 $\sum_j D_j^2\le v I$，则对整数 $p\ge1$ 有

$$
 \mathbb E\operatorname{tr} Z^{2p}\le d(2p-1)!!\,v^p.
$$

确实，将第一个 $Z$ 展开，对每个高斯变量分部积分，可得

$$
 \mathbb E\operatorname{tr} Z^{2p}
 =\sum_j\sum_{u+w=2p-2}\mathbb E\operatorname{tr}(D_j Z^u D_j Z^w).
$$

$p=1$ 时结论直接成立。对 $p\ge2$，在 $Z$ 的特征基中，每一项由矩阵元绝对值平方乘 $x^u y^w$ 组成。以 $(u|x|^{2p-2}+w|y|^{2p-2})/(2p-2)$ 控制乘积，求和后得到至多 $(2p-1)v\mathbb E\operatorname{tr}Z^{2p-2}$，归纳即可。矩形矩阵 $D_j$ 可换为以 $D_j,D_j^*$ 为非对角块的自伴矩阵。此时只要 $\|\sum D_j^*D_j\|,\|\sum D_jD_j^*\|\le v$ 即可。若两个维数均为 $O(n^2)$，取 $p=\lceil\log n\rceil$，由 Markov 不等式，以趋于 1 的概率有

$$
 \left\|\sum_j g_j D_j\right\|_{\rm op}^2=O(v\log n).
\tag{4}
$$

### 1.2　对一个因子作随机线性映射

对三阶张量，把每个指标作为行、另两个指标合为列得到的矩阵乘以自身的转置，分别记为 $G_A,G_B,G_W$。三者的迹相同。先压缩 $A$。令 $S$ 是 $k$ 行、原 $A$ 维数列的矩阵，各元独立服从 $\mathcal N(0,1/k)$，把 $\mu_i$ 换成 $\mu_i S^*$。新矩阵的 Gram 矩阵用撇号表示。

先设 $\|G_A\|,\|G_B\|\le v$，共同的迹为 $h_0\le2k$，$v\ge1$。对以新 $A$ 为行的展开，(4) 所需的两个平方和分别是 $(h_0/k)I_k$ 与旧展开的转置乘其本身。对以 $B_1$ 为行的展开，两者是 $G_B$ 和 $k^{-1}I_k\otimes G_W$，后一个等式允许重排指标。这些公式可直接由高斯协方差得到，因为两个平方和就是随机矩阵乘其转置及反序乘积的期望。于是以趋于 1 的概率，

$$
 \|G'_A\|,\|G'_B\|=O(v\log n).
$$

同时，

$$
 \mathbb E\|G'_W-G_W\|_{\rm HS}^2\le 2h_0^2/k,\qquad
 \mathbb E|\operatorname{tr}G'_W-h_0|^2\le2h_0^2/k .
\tag{5}
$$

事实上，$(i,j)$ 元是 $k$ 个独立的 $x^*\mu_i^*\mu_jx$ 的平均，$x$ 是标准高斯列。对任意实矩阵 $F$，$\mathbb E x^*Fx=\operatorname{tr}F$，方差为 $2\|(F+F^*)/2\|_{\rm HS}^2$，可由对角化及一维高斯四阶矩 3 得到。再用 $\|\mu_i^*\mu_j\|_{\rm HS}^2\le\|\mu_i\|_{\rm HS}^2\|\mu_j\|_{\rm HS}^2$ 求和。迹的方差则用 $F=G_A$。

由 (5)，可同时令两个误差各至多 $h_0 k^{-1/4}$。先压缩 $A$，再交换 $A,B_1$ 的角色压缩 $B_1$。初始共同迹为 $\sigma$，故第二次前仍满足 $h_0\le2k$。最终 $G_A,G_B$ 的算子范数均为 $O((\log n)^2)$，$G_W$ 的迹为 $(1+o(1))\sigma$，最大特征值至多为

$$
 \frac{\sigma}{c\log n}+O(\sigma k^{-1/4}).
$$

因 $k\ge n^a/3$，最后的误差是 $o(\sigma/\log n)$。把张量除以足够大的常数乘 $\log n$，并对 $G_W$ 正交对角化，即得 (3)。

## 2　辅助复形及其低阶拉普拉斯算子

记 $E=\Lambda W^*$，通过收缩作用于 $\Lambda W$ 和 $H$。令

$$
 L=\lceil(\log n)^5\rceil .
$$

对任意有限维 $E$ 模 $V$，给定 $J\subset\{1,\ldots,L\}$，令 $Z_J$ 为 $L$ 个有序系数因子的张量积，在 $J$ 中放 $B_1$，其余位置放 $A$。定义复形

$$
 \mathcal A^j(V)=\bigoplus_{|J|=j}Z_J\otimes V,\qquad
 \partial|_{Z_J\otimes V}=\sum_{i\notin J} C_i,\qquad
 C_i=\sum_{a=1}^n T_a^{(i)}\otimes\iota_a .
\tag{6}
$$

这里 $T_a^{(i)}$ 表示只在第 $i$ 个位置施以 $T_a$，对应分量落在 $J\cup\{i\}$，$\iota_a$ 为第 $a$ 个外生成元在 $V$ 上的作用。系数因子不带符号。不同位置的系数映射交换，收缩反交换，故 $\partial^2=0$。记该复形的同调为 $\mathcal H^j(V)$。短正合列的每一项经过 $\mathcal A^j$ 后仍然正合，因此有通常的同调长正合列。

**自由模估计。** 存在固定 $\varepsilon>0$，使得对 $j=0,1,2$ 有

$$
 \dim\mathcal H^j(\Lambda W)\le k^L N\, n^{-1-\varepsilon}.
\tag{7}
$$

这里 $\Lambda W$ 在收缩下是自由秩一的 $E$ 模，取任一非零顶外积为生成元即可。第 2、3 节证明 (7)。

令 $V=\Lambda W$，给各空间标准内积。记 $C=\sum_a T_a\otimes\iota_a$，其在位置 $i$ 上作用就是 $C_i$。第 $j$ 层的拉普拉斯算子为 $\mathcal L_j=\partial^*\partial+\partial\partial^*$，其核与 $\mathcal H^j(V)$ 同构，因为每个循环模边界有唯一垂直于边界的代表。我们有

$$
 \mathcal L_j\ \ge\
 \bigoplus_{|J|=j}\left(\sum_{i\notin J} C_i^* C_i\right)-jI .
\tag{8}
$$

确实，对角块除右边直和中的项外，还有 $\sum_{i\in J} C_i C_i^*\ge0$。从 $J$ 删去 $i$ 并加上 $l\notin J$ 的非对角块为

$$
 C_i^* C_l+C_l C_i^*
 =\sum_{a=1}^n (T_a^*)^{(i)}T_a^{(l)}\otimes I,
$$

这里用了 $\iota_a^*\iota_b+\iota_b\iota_a^*=\delta_{ab}I$。其余非对角块均为零。对每个 $|J_0|=j-1$，将 $J_0\cup\{i\}$ 的各分量按下式合成一个映射，

$$
 (v_i)_{i\notin J_0}\ \longmapsto\
 \left(\sum_{i\notin J_0}(T_a^*)^{(i)}v_i\right)_{a=1}^n .
$$

这些映射的 Gram 矩阵相加，非对角项恰是上述非对角块。每个 $J$ 在对角线上多出的项为 $\sum_{i\in J}\sum_a (T_aT_a^*)^{(i)}\le j I$，故 (8) 成立。$j=0$ 时直接成立。

## 3　对许多位置上的正算子之和估计低端谱

### 3.1　先截断单个位置的高谱

令 $Z=C^*C$，$\mathbb E_A=k^{-1}\operatorname{Tr}_A$ 表示对单个 $A$ 因子的归一化部分迹。由 (3)，

$$
 \mathbb E_A Z=k^{-1}\sum_a\beta_a\iota_a^*\iota_a .
$$

在标准外幂基上，其特征值按 $k^{-1}\sum_a \beta_a X_a$ 分布，其中 $X_a$ 为独立公平的 $0,1$ 变量。取 $b_0=h/(c'\log n)$。对 $t>0$ 和 $0\le x\le1$，凸性给出

$$
 \log\left(\frac{1+e^{-t x}}{2}\right)
 \le x\log\left(\frac{1+e^{-t}}{2}\right).
$$

将 $x=\beta_a/b_0$ 代入并用指数矩，有

$$
 \Pr\left(\sum_a\beta_a X_a\le\theta h\right)
 \le n^{\,c'\left(t\theta+\log((1+e^{-t})/2)\right)} .
$$

因 $c'\log 2>1$，先固定充分大的 $t$，再固定充分小的 $\theta>0$，可使右侧至多 $n^{-1-3\varepsilon}$，其中 $0<\varepsilon<1/4$ 固定。

另一方面，由[收缩算子的矩估计](TRACES.md)式 (2)，

$$
 \operatorname{tr}(Z^p)\le \frac N2 h (2p-1)!! .
$$

该文第 2 节的证明仅用 $\sum_aT_a^*T_a,\sum_aT_aT_a^*\le I$ 和平方范数和为 $h$，不需要 $\beta_a\le1$。取 $p=\lceil\log n\rceil$，$M=2e^{20}p$，用谱函数置 $Z'=\min(Z,M I)$。因为 $(2p-1)!!\le(2p)^p$，

$$
 \operatorname{tr}\mathbb E_A(Z-Z')
 \le\frac{\operatorname{tr}Z^p}{kM^{p-1}}
 \le N(h/k)\,n^{-10}
$$

对充分大的 $n$ 成立。于是存在 $V_0\subset\Lambda W$，其余维为 $O(N n^{-1-3\varepsilon})$，使得

$$
 \left.\Pi_0\mathbb E_A Z'\right|_{V_0}
 \ \ge\ \frac{\theta h}{2k}I_{V_0},\qquad
 \Pi_0=\Pi_{V_0}.
\tag{9}
$$

只须把 $\mathbb E_A Z$ 的不低于 $\theta h/k$ 的谱空间，与 $\mathbb E_A(Z-Z')$ 的不高于 $\theta h/(2k)$ 的谱空间取交。两者不必交换。

### 3.2　逐个去掉辅助因子

先给出所用的 Golden–Thompson 不等式的一个证明。对自伴矩阵 $F,G$，

$$
 \operatorname{tr}e^{F+G}\le\operatorname{tr}(e^F e^G).
\tag{10}
$$

事实上，对任意矩阵 $Q$ 和正整数 $v$，有
$|\operatorname{tr}Q^{2v}|\le\operatorname{tr}(Q^*Q)^v$。取复数域上的酉三角化，先用对角元的绝对值不超过对应列范数，再对 $Q^*Q$ 用标量凸性，即得该式。对 $Q=e^{F/2^m}e^{G/2^m}$ 取 $2v=2^m$，循环移位后右侧恰为 $\operatorname{tr}(e^{F/2^{m-1}}e^{G/2^{m-1}})^{2^{m-1}}$。反复应用并让 $m\to\infty$ 即得 (10)。这里乘积公式由
$e^{F/q}e^{G/q}=e^{(F+G)/q}+O(q^{-2})$
及取 $q$ 次幂时的望远镜估计直接得到。

固定 $J$，把 $Z'$ 在第 $i\notin J$ 个因子及公共的外代数因子上作用，再压缩到 $Z_J\otimes V_0$，记为 $X_i$。由 (9) 和标量弦线界
$e^{-x}\le1-(1-e^{-1})x$ 对 $0\le x\le1$ 成立，

$$
 0\le X_i\le M I,\qquad
 \mathbb E_{A_i} e^{-X_i/M}
 \le\exp\left(-\frac{(1-e^{-1})\theta h}{2kM}\right)I .
$$

对 $-\sum_{i\notin J} X_i/M$ 的指数迹用 (10)，每次把一个 $X_i$ 分出去。其余项在第 $i$ 个系数因子上都是恒等张量，故可只对分出的指数作该因子的归一化部分迹。逐个重复，得到

$$
 \frac{\operatorname{tr}\exp(-\sum_{i\notin J}X_i/M)}
 {k^L\dim V_0}
 \le \exp\left(-\frac{(L-j)(1-e^{-1})\theta h}{2kM}\right).
$$

这里没有要求 $X_i$ 相互交换。由 (3) 及 $L=\lceil(\log n)^5\rceil$，指数的绝对值至少为固定正常数乘 $(\log n)^2$。因此 $\sum_{i\notin J}X_i$ 在 $[0,j]$ 内的特征值数至多为 $n^{-10}k^L N$，只须把右侧乘 $e^{j/M}$。

原来的 $\sum_{i\notin J} C_i^*C_i$ 在 $Z_J\otimes V_0$ 上的二次型支配此和。故在该分量中，至多去掉

$$
 k^L\operatorname{codim}V_0+n^{-10}k^LN
$$

维就能使原来的二次型严格大于 $j I$。对所有 $\binom Lj$ 个分量取直和，应用 (8)，拉普拉斯算子的核维数至多为总共去掉的维数。由于 $j\le2$ 且 $L$ 只是对数的固定次幂，得到 (7)。


## 4　处理零列的像及第二、三列

以下回到[有限维模型](HIGHSLICE.md)第 2 节，记为 $(\mathcal C,D)=(R\otimes\Lambda W,D)$。收缩在 $\mathcal C$ 上包含底次数的符号，诱导的 $H$ 上算子确为环面作用的一次系数。因为单收缩与 $D$ 反交换，在 (6) 中把 $V$ 换为 $\mathcal C$ 并将 $D$ 逐分量延拓时，有

$$
 D\partial+\partial D=0.
$$

底次数过滤记为 $\mathcal F^p H$。记

$$
 \Delta=\dim(H/\mathcal F^4H),\qquad
 G=\dim(\mathcal F^4H/\mathcal F^6H).
$$

由互补列对偶，$G\ge\dim H/2-\Delta$。另记
$\mathcal C_p=R^p\otimes\Lambda W$。模型中 $D$ 至少升底次数 2，且在 $\mathcal C_0$ 上只有由陈类给出的 $\delta:\mathcal C_0\to\mathcal C_2$。因陈类独立，$\ker\delta$ 只含标量。置

$$
 B_2=\operatorname{im}\delta,\qquad
 Q=(\mathcal C_2/B_2)\oplus\mathcal C_3 .
$$

任何边界的第二次分量均属于 $B_2$，第三次分量为零。另有 $DB_2=0$。注意这里所有收缩方向都可使用，没有预留不参与收缩的坐标。

**低阶同调上界。** 对 $j=0,1$ 有

$$
 \dim\mathcal H^j(Q)=O(n^{-\varepsilon} k^L N).
\tag{11}
$$

确实，利用短正合列

$$
 0\to B_2\to\mathcal C_2\oplus\mathcal C_3\to Q\to0,\qquad
 0\to\mathbb R\to\mathcal C_0\xrightarrow{\delta}B_2\to0 .
$$

第二列中的 $\delta$ 与各收缩反交换，在辅助复形第 $j$ 项改用 $(-1)^j\delta$ 即为链映射。对 $\mathcal C_p$ 的收缩仅比标准收缩多一个系数 $(-1)^p$，不影响同调维数。由两条长正合列，

$$
\begin{aligned}
 \dim\mathcal H^j(Q)
 &\le (n+m)\dim\mathcal H^j(\Lambda W)+\dim\mathcal H^{j+1}(B_2)\\
 &\le (n+m)\dim\mathcal H^j(\Lambda W)
  +\dim\mathcal H^{j+1}(\Lambda W)+\binom L{j+2}k^L .
\end{aligned}
$$

用 (7)、$n+m=O(n)$ 即得 (11)。

## 5　比较自由模上的同调与实际收缩的共同核

记

$$
 \rho=\operatorname{rank}\big(\partial:\mathcal A^0(H)\to\mathcal A^1(H)\big),
 \qquad K=\ker\big(\partial:\mathcal A^0(H)\to\mathcal A^1(H)\big).
$$

第 $i$ 个分量是压缩后的收缩矩阵在 $H$ 上的 $k^{L-1}$ 份直和。由[伴随丛微分公式](MODULES.md)，这个矩阵是 $d_2(Y\to B)$ 限制源并投影目标的结果，底次数带来的统一符号可吸收到源中。故由 (1) 和 $k\ge n^a/3$，

$$
 \frac{\rho}{k^L N}=O(L n^{\gamma-a}).
\tag{12}
$$

### 5.1　先把低列维数压小

对 $K$ 中每个向量线性选取代表 $x\in\mathcal A^0(\mathcal C)$，其分量是 $D$ 闭元素。$\partial x$ 是逐分量的 $D$ 边界。于是 $x$ 的第二、三次分量在 $\mathcal A^0(Q)$ 中的像属于 $\mathcal H^0(Q)$。零次分量至多给出 $k^L$ 维，因为闭代表的零次分量必落在 $\ker\delta$。若两者都消失，减去逐分量的零列边界，即可使代表从底次数 4 开始。由此，$K$ 在 $\mathcal A^0(H/\mathcal F^4H)$ 中的像维数至多为 $k^L+\dim\mathcal H^0(Q)$。

另一方面，取 $K$ 只施加了 $\rho$ 个线性条件，故同一个像的维数至少为 $k^L\Delta-\rho$。由 (11)、(12)，

$$
 \Delta/N=O(L n^{\gamma-a}+n^{-\varepsilon}),\qquad
 L^2\Delta/N\longrightarrow0 .
\tag{13}
$$

### 5.2　再把第四、五列的条件传回原空间

将 $K$ 与 $\mathcal A^0(\mathcal F^4H)$ 取交。在该交上，线性选择从底次数 4 开始的闭代表 $x$，并线性选取 $y\in\mathcal A^1(\mathcal C)$ 使得

$$
 \partial x=D y .
$$

因为 $\partial^2=0$，所以 $D\partial y=0$。至多再施加 $\binom L2 k^L\Delta$ 个标量线性条件，便可使 $\partial y$ 各分量的上同调类都属于 $\mathcal F^4 H$。于是 $\partial y$ 的第二次分量属于 $B_2$，第三次分量为零。故 $y$ 的第二、三次分量在 $\mathcal A^1(Q)$ 中的像 $\bar y$ 是 $\partial$ 循环。

再施加至多 $\dim\mathcal H^1(Q)$ 个线性条件，便可令 $\bar y=\partial\bar z$，其中 $\bar z\in\mathcal A^0(Q)$。取只含第二、三次分量的线性提升 $z$。此时 $y-\partial z$ 的第二次分量属于 $B_2$，第三次分量为零。第零次分量被 $D$ 消去，因为 $D y=\partial x$ 不含第二次分量，且 $D$ 从零列出发只有 $\delta$。第一次分量自动为零。故

$$
 \partial(x+D z)=D(y-\partial z)
$$

从底次数 6 开始。修正后的代表仍从底次数 4 开始，其第四、五次分量在 $\mathcal A^0(\mathcal C_4\oplus\mathcal C_5)$ 中属于 $\partial$ 的核。若这两个分量都为零，原类逐分量落入 $\mathcal F^6H$。

现在比较该交投到 $\mathcal A^0(\mathcal F^4H/\mathcal F^6H)$ 中的像维数。由取核的余维及刚才的线性条件数，

$$
 k^L G-\rho\le
 \binom L2 k^L\Delta+\dim\mathcal H^1(Q)
       +(\ell+s)\dim\mathcal H^0(\Lambda W).
$$

除以 $k^LN$，由 (7)、(11)、(12)、(13) 得 $G/N\to0$。但由 (1) 与对偶，$G/N\ge c_0/2-\Delta/N$，矛盾。命题得证。

[复算脚本](tensor_check.py) 以小型矩阵核对 (6) 的符号、(8) 的 Gram 分解和 (11) 所用的同调维数不等式。这些检查不承担高斯压缩、低端谱估计或拓扑模型的证明。


## 6　补充的定量范围

主命题不需要固定幂次之间的间隙。保留 $\dim R=O(n)$、$\dim H\ge c_0N$、$c>1/\log 2$、(2) 中两个算子范数上界和切片正交、$\max\alpha_i\le\sigma/(c\log n)$。仅将 $\sigma$ 和伴随丛微分秩的幂次条件换成

$$
 \frac{\sigma}{(\log n)^4}\to\infty,\qquad
 \frac{\operatorname{rank}d_2(Y\to B)}{N}
 =o\left(\frac{\sigma}{(\log n)^{12}}\right).
\tag{14}
$$

这些条件仍不可能同时成立。特别地，任一固定 $d>0$ 下，$\sigma\ge n/(\log n)^d$ 和 $\operatorname{rank}d_2(Y\to B)/N=o(\sigma/(\log n)^{15})$ 也已经足够导出矛盾。

确实，第一项保证 $k^{-1/4}=o(1/\log n)$，第 1 节的压缩和 (3) 均保持不变。令 $L=\lceil C(\log n)^4\rceil$，其中 $C$ 充分大且固定。第 3.2 节负指数的绝对值至少为正常数乘 $C\log n$，这里的正常数只来自 (3)、$\theta$ 和 $M/\log n$ 的界。故可使其至少为 $12\log n$，(7) 与 (11) 仍成立。记 $R_0=\operatorname{rank}d_2(Y\to B)/N$，将 (12) 的右侧换成 $L R_0/k$。由 (14) 有 $L^3 R_0/k\to0$，故 (13) 的第二个结论保持，最后的矛盾不变。
