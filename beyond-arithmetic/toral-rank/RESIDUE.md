# 从六变量常数项到带系数的收缩估计

沿用[六方向手稿](SIX.md)和[矩阵代入手稿](LINEAR.md)。前者把底空间的次数上界转成链方程，后者用交换平方零变量把任意矩阵系数放入链方程。这里改变从方程读出秩的办法。

**命题（工作稿）。** 设 $T^r\to X\to B$ 是主丛，底空间连通、有限 CW 且 $H^{>10}(B;\mathbb R)=0$。令 $H=H^*(X;\mathbb R)$，$W=H^1(T^r;\mathbb R)$，$I_\xi$ 为环面作用对应于 $\xi\in W^*$ 的收缩。则对任意六个独立方向，

$$
 \dim H\le \frac{823}3\sum_{i=1}^6\operatorname{rank}I_{\xi_i} .\tag{1}
$$

给定线性映射 $\mu:W\to\operatorname{Hom}(A,D_0)$，在基 $u_i$ 下记 $\mathcal M=\sum_i\mu(u_i)\otimes I_{u_i^*}$。若有 $\lambda_1,\ldots,\lambda_6\in W$ 和 $v_1,\ldots,v_k\in A$ 使 $6k$ 个向量 $\mu(\lambda_j)v_b$ 线性无关，则

$$
 \boxed{\displaystyle
 k\dim H\le\frac{335951768}{3289}\operatorname{rank}\mathcal M
 \le102145\operatorname{rank}\mathcal M.}\tag{2}
$$

对比 [SIX 第 7 节](SIX.md) 的 $31752$ 与 [LINEAR 第 2.1 节](LINEAR.md) 的 $168396360$。两个新值都是可用上界，未论证最优性。以下所有秩都在实数域上计算。

## 1　用六次幂的 Koszul 复形提取一个常数项

先在 [SIX 第 6 节](SIX.md)的纯代数设定下工作。记 $S=\mathbb R[x_1,\ldots,x_6]$，$\mathfrak m=(x_1,\ldots,x_6)$。取 $S/\mathfrak m^6$ 的极小分次自由分解 $P_\bullet$。其第 $j\ge1$ 项的生成元内部次数都是 $5+j$，微分记为 $d_j$。变量在本篇一律按多项式次数 1 计算。设有限维空间 $V$ 上的矩阵幂级数 $D$ 满足 $D(0)=0,D^2=0$，存在矩阵行 $p_j$ 满足

$$
 \delta_j(D)p_j=p_{j-1}d_j,\qquad
 \delta_j(T)v=Tv-(-1)^j vT\qquad (1\le j\le6).
$$

记 $Q_\bullet$ 为 $x_1^6,\ldots,x_6^6$ 的 Koszul 复形，在第 $j$ 项用 $j$ 元子集 $I$ 标记基向量，次数为 $6j$。取保持内部次数的链映射 $Q_\bullet\to P_\bullet$，在第零项为恒等。它可以逐次构造。第一项选取对应纯六次幂的生成元，以后每次将已知循环在 $P_\bullet$ 取同次原像即可。故 $j\ge1$ 时，$I$ 对应的比较映射列 $c_I$ 的系数齐次次数为 $5(j-1)$。置

$$
 q_\varnothing=p_0,\qquad q_I=\frac{p_j c_I}{\prod_{i\in I}x_i^6}.
$$

这些 Laurent 级数只有 $I$ 中的变量允许出现负幂。每项总次数至少为 $-5-j$。由于比较映射的系数是标量，有

$$
 \delta_j(D)q_I=\sum_{a=1}^j (-1)^{a-1}q_{I\setminus\{i_a\}},
 \qquad I=\{i_1<\dots<i_j\}. \tag{3}
$$

令 $D_j=D(x_1,\ldots,x_j,0,\ldots,0)$，$D_0=0$，写

$$
 L_j=\delta_1(D_1)\cdots\delta_j(D_j),\qquad L_0=1.
$$

由 $D_i^2=0$ 得 $\delta_i(D_i)\delta_{i+1}(D_i)=0$，故可从右向左依次将每个 $D_i$ 换成 $D_i-D_{i-1}$ 而不改变 $L_j$。于是 $L_j$ 的每项都被 $x_1\cdots x_j$ 整除。

记 $\operatorname{CT}$ 为所有变量的常数项，$[j]=\{1,\ldots,j\}$。在 $\operatorname{CT}L_j q_{[j]}$ 中，可以把最右侧的 $D_j$ 换成 $D$，因为 $q_{[j]}$ 在其余变量没有极点。用 (3) 展开，删去 $i_a<j$ 的每一项都因 $L_{j-1}$ 含因子 $x_{i_a}$ 而无常数项。只剩下

$$
 \operatorname{CT} L_j q_{[j]}
   =(-1)^{j-1}\operatorname{CT} L_{j-1}q_{[j-1]}.
$$

置

$$
 \frac{D_j-D_{j-1}}{x_j}=A_j+B_j,\qquad A_j=[x_j]D,\qquad
 Q=x_1\cdots x_6 q_{[6]} .
$$

每个 $B_j$ 只有前 $j$ 个变量且没有常数项，$Q$ 每项的总次数至少为 $-5$。迭代上述恒等式给出

$$
 \boxed{\displaystyle p_0(0)=-\operatorname{CT}
    \left(\delta_1(A_1+B_1)\cdots\delta_6(A_6+B_6) Q\right).} \tag{4}
$$

所有级数的负幂在每一变量上都有界。提取常数项只涉及有限求和。特别地，不需要把变量代入某个收敛区域。

## 2　只计整个乘积的系数

(4) 中若六个位置均选 $B_i$，则总次数至少为 1，无常数项。按照从左到右第一个选中 $A_j$ 的位置分组。对前 $j-1$ 个位置展开左右乘法。若 $A_j$ 在左边作用，设 $S=\{s_1<\cdots<s_a\}\subseteq[j-1]$ 是此前也在左边作用的位置。则对应项的左端为

$$
 B_{s_1}\cdots B_{s_a} A_j.
$$

其余 $j-1-a$ 个位置每个至少消耗一次，所以前面这个 $B$ 乘积只须取次数 $a\le t\le a+6-j$ 的系数。用有序表 $\alpha=(\alpha_1\le\cdots\le\alpha_t)$ 标记单项式 $x_{\alpha_1}\cdots x_{\alpha_t}$。若 $a=0$，只取空表。若 $a>0$，只须计

$$
 1\le \alpha_i\le s_a,\qquad
 \alpha_b\le s_b\quad(1\le b\le a). \tag{5}
$$

这是因为前 $b$ 个因子合计至少给出 $b$ 个下标不超过 $s_b$ 的变量。

记 $B_{S,\alpha}$ 为整个乘积的这个系数。把同一单项式的所有来源先相加，则上述各项的像均包含在相应 $\operatorname{im}(B_{S,\alpha} A_j)$ 的和中。若 $A_j$ 在右边作用，同理限制对偶像，用的是 $(A_j B^{\rm rev}_{S,\alpha})^*$，其中 $\mathrm{rev}$ 代表将因子次序颠倒后再取系数。于是每个三元组 $(j,S,\alpha)$ 在每侧最多付出一次 $\operatorname{rank} A_j$。这只用到矩阵之和的像包含于各像之和，不要求左右因子可交换。

以 $c_j$ 记固定 $j$ 时满足上述范围及 (5) 的二元组数。按子集大小 $a$ 枚举得

| $j$ | $a=0$ | $1$ | $2$ | $3$ | $4$ | $5$ | $c_j$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | | | | | | 1 |
| 2 | 1 | 5 | | | | | 6 |
| 3 | 1 | 18 | 14 | | | | 33 |
| 4 | 1 | 31 | 56 | 28 | | | 116 |
| 5 | 1 | 30 | 93 | 107 | 42 | | 273 |
| 6 | 1 | 15 | 70 | 140 | 126 | 42 | 394 |

所以 $\operatorname{rank}p_0(0)\le2\sum_j c_j \operatorname{rank}A_j$。对任意变量置换，纯六次幂 Koszul 复形的基也可按新次序重排，故这个不等式对六个位置的任意排序均成立。取平均得

$$
 \operatorname{rank}p_0(0)\le\frac{2\cdot823}6\sum_j\operatorname{rank} A_j.
$$

按 [SIX 第 1–3 节](SIX.md)，对给定六个方向可取 $V=H,p_0(0)=1_H,A_j=-I_{\xi_j}$，这就给出 (1)。

## 3　用中间次数抵消平方零变量引起的损失

采用 [LINEAR 第 1 节](LINEAR.md)中的源限制和目标投影，取 $K=\mathbb R^k$，得到 $M_{ij}:K\to K$，满足

$$
 \sum_i\lambda_{ai}M_{ij}=\delta_{aj}1_K,\qquad
 \operatorname{rank}
 \begin{pmatrix}
  \sum_i M_{i1}\otimes I_{u_i^*}\\[-2pt]
  \vdots\\
  \sum_i M_{i6}\otimes I_{u_i^*}
 \end{pmatrix}\le \operatorname{rank}\mathcal M .
$$

这里 $\lambda_a=\sum_i\lambda_{ai}u_i$。第二式保留了六块的联合映射。

令 $m=53$，取 $Z=\mathbb R[z_1,\ldots,z_m]/(z_1^2,\ldots,z_m^2)$，$l=\sum z_s$。在 [SIX 第 3.1 节](SIX.md) 的全部变量方程中作代入

$$
 t_i\ \longmapsto\ \sum_{s=1}^m z_s\sum_{j=1}^6 x_j M_{ij}^{(s)}
 \quad\text{作用于}\quad V=H\otimes K^{\otimes m}\otimes Z.
$$

不同位置的矩阵交换，同一位置的乘积附带 $z_s^2=0$，因此代入合法。$\lambda_a(t)$ 变成 $lx_a$。与 [LINEAR 第 2 节](LINEAR.md) 相同，令代入后的 $p_0$ 再乘 $l^{11}$，其余 $p_j$ 再乘 $l^{6-j}$，带入第 1 节的链方程。以下均用 $D,p_j$ 表示代入及上述修正后的数据，故 $p_0(0)$ 为 $l^{11}$ 乘恒等。$D$ 的每个 $x$ 次数为 $u$ 的系数使 $z$ 次数增加 $u$。特别地，每个 $A_j$ 增加 1，而 $B_{S,\alpha}$ 及其反序版本都增加 $d=a+t$。

记 $V_b=H\otimes K^{\otimes m}\otimes Z_b$，下标是 $z$ 次数。从 $V_b$ 到 $V_{b+1}$，全部 $A_j$ 的联合映射的秩至多为

$$
 m\binom{m-1}{b} k^{m-1}\operatorname{rank}\mathcal M. \tag{6}
$$

事实上，按位置求和前每一项有 $m-1$ 个恒等的 $K$ 因子，$Z_b$ 中只有未含该变量的单项式会保留，六个分量共用同一位置，再用上面的联合映射界即可。

把 (4) 的源限制到 $V_{21}$，目标投影到 $V_{32}$。左端秩为 $\binom{53}{21} k^{53}\dim H$。为说明这点，只需验证 $l^{11}:Z_{21}\to Z_{32}$ 可逆。令 $e$ 为乘 $l$，$f$ 为在平方自由单项式正交标准基下的转置，则 $fe-ef$ 在 $Z_b$ 上是 $(53-2b)1$。若 $v\in Z_i\cap\ker f$，直接归纳得

$$
 f e^u v=u(53-2i-u+1)e^{u-1}v .
$$

由 $Z_b=eZ_{b-1}\oplus(Z_b\cap\ker f)$ 递推，$Z_{21}$ 由 $e^{21-i}v$ 张成。$f^{11}e^{11}$ 在这些向量上均按非零标量作用，因此满射，从而 $e^{11}$ 单射。两个次数的维数相同，得到可逆性。

## 4　左右两侧的计数

在第 2 节的左乘情形，最终的像投影到 $V_{32}$，故只须算 $A_j$ 在 $V_{31-d}$ 上的秩，对每个三元组各用一次 (6)。右乘时源限制到 $V_{21}$，故只用到 $A_j$ 在 $V_{21+d}$ 上的秩。并且固定 $(S,\alpha)$ 后，$B^{\rm rev}_{S,\alpha}$ 与 $j$ 无关，因此右乘各项的对偶像之和可用 $A_j$ 的联合映射估计，每个二元组只需用一次 (6)。两侧相应的二项式系数相同，因为 $(31-d)+(21+d)=52$。

下表中 $L_d$ 计三元组，$R_d$ 计忽略 $j$ 后互异的二元组。它们只使用 (5) 和 $a\le t\le a+6-j$。

| $d=a+t$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $L_d$ | 6 | 0 | 35 | 35 | 133 | 91 | 213 | 86 | 154 | 28 | 42 |
| $R_d$ | 1 | 0 | 15 | 20 | 85 | 69 | 169 | 77 | 140 | 28 | 42 |

综合即得

$$
 \binom{53}{21} k^{53}\dim H
 \le 53 k^{52}\operatorname{rank}\mathcal M
       \sum_{d=0}^{10}(L_d+R_d)\binom{52}{21+d}.
$$

约去公因子得到 (2)。这个证明中的 $K^{\otimes 53}$ 只在维数不等式中使用，无需构造对应矩阵。

[整数复核](residue_check.py)验证两张计数表、常数、有限次数交换子及辅助次数的选择。链映射提升及对任意矩阵的论证依赖正文。
