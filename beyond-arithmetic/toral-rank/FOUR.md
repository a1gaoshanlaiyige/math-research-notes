# 四个方向上的带系数收缩与十维主丛的两侧估计

设 $T^r\to X\to B$ 是主丛，底空间是连通有限 CW 复形，满足十维有理 Poincaré 对偶和 $H^1(B;\mathbb Q)=0$。写 $b$ 表示总有理 Betti 数，令
$$
 n=b_2(B),\quad m=b_3(B),\quad \ell=b_4(B),\quad s=b_5(B),\quad
 h=2m+s,\quad E=2+2n+2\ell .
$$

**定理（工作稿）。** 若 $n\ge6$，则
$$
\boxed{\begin{aligned}
 h\ge300000 n &\quad\Longrightarrow\quad b(X)/2^r>1+4\cdot10^{-6},\\
 0<h\le7\cdot10^{-5}n &\quad\Longrightarrow\quad b(X)/2^r>1+10^{-6},\\
 h=0 &\quad\Longrightarrow\quad b(X)/2^r>1+5\cdot10^{-6}.
\end{aligned}}\tag{1}
$$

陈类允许相关。[补齐陈类](JOINT.md)后只需证明 $r=n$ 且陈类为基的情况，以下都采用这个设定。主要改进是只用**四个方向**做矩阵代入，从而只需删去至多三个方向。直接在 Hirsch 模型中写下 Laurent 级数，无需寻找杯积五次式的线性零空间。对于固定的中间上同调次数，所有可能带来较大极点的系数都必须包含额外的微扰因子。这是本文计数的关键。

## 1　矩阵结论

令 $W=H^1(T^n;\mathbb C)$，$H=H^*(X;\mathbb C)$，用 $u_i$ 表示 $W$ 的基，$I_i$ 表示在 $H$ 上沿对偶方向的收缩。定义
$$
 H_*=\bigoplus_{13\le d\le n-3}H^d,\qquad b_*=\dim H_*/2^n,\qquad b_X=\dim H/2^n .
$$
空区间按零空间处理。给定任意有限维复矩阵族 $\mu:W\to\operatorname{Hom}(A,D_0)$。记
$$
 \mathcal M=\sum_i\mu(u_i)\otimes I_i,\qquad
 L_3=\min_{\operatorname{codim}P\le3}
 2^{-\dim P}\operatorname{rank}\sum_j\mu(p_j)\otimes\iota_{p_j^*},
$$
最后一式在 $\Lambda P$ 上使用子空间 $P$ 的任一基 $p_j$，取遍复子空间。

**引理。** 有
$$
 \boxed{\displaystyle
 \left(L_3-9\right)\dim H_*\le16828\operatorname{rank}\mathcal M .}\tag{2}
$$
若 $J_q:H\to H^{\oplus q}$ 表示任意 $q$ 个独立收缩的联合映射，这里靶为 $q$ 份整个 $H$ 的直和，则
$$
 \boxed{\displaystyle
 \dim H_*\le 70\operatorname{rank}J_4,\qquad
 \dim H\le314\operatorname{rank}J_5.}\tag{3}
$$

特别地，第二个估计不需第六个收缩来选取零点。这里 $n\ge6$ 仍然必要，五份 Hopf 丛的乘积在 $n=5$ 时所有一次收缩都为零。

## 2　将有极点的乘法直接传到上同调

采用[十维截断模型](ISOTROPIC.md)第 1.2 节的交换微分分次代数 $\mathcal A$。有 $\mathcal A^0=\mathbb C,\ \mathcal A^1=0,\ \mathcal A^{10}=\mathbb C\omega,\ \mathcal A^{>10}=0$，其中 $\omega$ 代表顶类。写 $c:W\to\mathcal A^2$ 为闭陈类代表的线性选取。在
$$
 C=\mathcal A\otimes\Lambda W,\qquad du_i=c(u_i)
$$
上取上同调代表 $i:H\to C$、投影 $\pi:C\to H$ 和同伦 $g$，使 $dg+gd=1-i\pi$，$gi=\pi g=g^2=0$，$\pi i=1$。用边界、代表、闭向量补空间的分解即可构造。

有两个限制。

* 除了单位，$i(H^{>0})$ 的底次数至少为 2。事实上循环的底次数零分量被每个收缩消去，这是比较微分的底次数 2 并用陈类独立得到的。
* $\pi(\omega\otimes\Lambda W)\subset H^{n+10}$。若外单项式 $\gamma$ 缺第 $j$ 个方向，取八次闭代表 $\xi_j$ 使 $\xi_jc(u_i)=\delta_{ji}\omega$。由顶次模型这是链级等式，于是 $\omega\otimes\gamma=d(\xi_j\otimes u_j\wedge\gamma)$。

取中心变量 $t_i$，置 $\theta=-\sum_i t_i\iota_i$，其中 $\iota_i$ 是 $C$ 上消去 $\mathcal A$ 的外收缩。令
$$
 i_t=(1+g\theta)^{-1}i,\qquad
 \pi_t=\pi(1+\theta g)^{-1},\qquad
 D=\pi\theta i_t=\pi_t\theta i .
$$
逆由有限和给出。按 [SIX 第 1 节](SIX.md)，$(d+\theta)i_t=i_tD,\ D^2=0$，一次项为 $-\sum t_i I_i$。同样 $\pi_t(d+\theta)=D\pi_t$，可把 $\pi_t=\pi-\pi_t\theta g$ 代入左端，得到 $D\pi-\pi_t(d+\theta)\theta g$。这里用到 $d\theta+\theta d=\theta^2=0$。$i_t,\pi_t$ 的 $t$ 次数为 $e$ 的系数降原复形次数 $2e$，$D$ 的对应系数降 $2e-1$。

取 $q=4$ 或 5，取独立的 $\lambda_1,\ldots,\lambda_q\in W$，置 $a_j=c(\lambda_j)$。以下线性代入的系数可在任意交换复代数中，要求
$$
 t_i=\sum_j N_{ij}x_j,\qquad
 \lambda_j(t)=l x_j ,
$$
其中 $l$ 与所有 $N_{ij}$ 交换，甚至可为幂零元。这里 $\lambda_j(t)$ 以 $\lambda_j$ 在 $u_i$ 下的坐标为系数。对 $I=\{i_1<\cdots<i_j\}\subseteq[q]$，令 $\lambda_I$ 表示这些外生成元的顺序乘积，$m_z$ 表示在 $C$ 上左乘 $z$。定义
$$
 Q_I=(-1)^j\sum_{\substack{\beta\in\mathbb N^I\\|\beta|\le5}}
 l^{q+5-j-|\beta|}
 \frac{\pi_t\,m_{\lambda_I a^\beta}\,i_t}
 {\prod_{a\in I}x_a^{1+\beta_a}},
 \qquad a^\beta=\prod_{b\in I}a_b^{\beta_b}.
 \tag{4}
$$
从不需要除以 $l$。特别地 $Q_\varnothing(0)=l^{q+5}1_H$。写 $\delta_j(T)Z=TZ-(-1)^jZT$，则
$$
 \delta_j(D)Q_I=\sum_{v=1}^j(-1)^{v-1}Q_{I\setminus\{i_v\}} . \tag{5}
$$
事实上交换子在中间的乘法上作用为微分 $d+\theta$。每个外生成元 $\lambda_b$ 产生 $a_b-lx_b$，其中 $a_b$ 的贡献与 $\beta_b$ 增加 1 后的 $-lx_b$ 贡献相消。边界 $|\beta|=5$ 时六重杯积严格为零，另一边只余 $\beta_b=0$ 的 $-lx_b$ 贡献，恰为 (5)。

写 $D_j=D(x_1,\ldots,x_j,0,\ldots,0)$，$D_0=0$，令
$$
 (D_j-D_{j-1})/x_j=A_j+B_j,\qquad A_j=[x_j]D .
$$
这里 $B_j$ 只有前 $j$ 个变量且无常数项。由 (5) 与[常数项提取](RESIDUE.md)第 1 节得到
$$
 l^{q+5}1_H=(-1)^{q(q-1)/2}
 \operatorname{CT}
 \left[\delta_1(A_1+B_1)\cdots\delta_q(A_q+B_q)
        (x_1\cdots x_q Q_{[q]})\right].
 \tag{6}
$$
具体地，在 $\delta_1(D_1)\cdots\delta_j(D_j)$ 中可从右向左依次用 $D_i-D_{i-1}$ 替换 $D_i$，因为 $D_{i-1}^2=0$。该乘积含因子 $x_1\cdots x_j$。作用于 $Q_{[j]}$ 后取常数项时，最右的 $D_j$ 可改为 $D$，因 $Q_{[j]}$ 在其余变量无极点。代入 (5) 后，删去 $i_v<j$ 的项都因外部含因子 $x_{i_v}$ 而消失，故每步只留下 $(-1)^{j-1}$ 倍的前一式。

## 3　为什么四个位置就足够

对 (6) 中固定 $\beta$ 的一项，令 $e$ 为中间 $\pi_t,i_t$ 的 $x$ 次数之和，$b$ 为外部全部 $B$ 的 $x$ 次数之和。要有常数项必须 $b+e=|\beta|$。

在 $q=5$ 时，$|\beta|=5$、$e=0$ 的中间因子 $\pi m_{\lambda_{[5]}a^\beta}i$ 恒为零。它只能从单位出发，且 $\omega$ 配五个外方向是边界。故 $b\le4$。

在 $q=4$ 时，将 (6) 的源和靶都限制到 $H_*$，即预合成包含、后合成齐次投影。此时有更强的
$$
 b\le3 .\tag{7}
$$
逐项验证如下。

* $|\beta|=5,e=0$ 时仍为零。
* $|\beta|=4,e=0$ 时，$m_{\lambda_{[4]}a^\beta}$ 的底次数为 8。作用在正次数代表上只有顶次底系数能留下，故中间因子只有从单位出发或到达 $H^{n+10}$ 的块。
* $|\beta|=5,e=1$ 时，若一次项在 $\pi_t$，中间因子只能从单位出发。若一次项在 $i_t$，则只能到达 $H^{n+10}$。

后两种情况 $b=4$，外部四个 $D$ 系数的原多项式次数总和为 $4+b=8$，合计只降上同调次数 $2\cdot8-4=12$。左右任何一侧均至多降 12，因而从 $H_*$ 无法到达单位，从顶次数也无法回到 $H_*$。这证明 (7)。本步并未删去 $|\beta|=4,5$ 的全部项，代入仍须保留 $l^9$。

由于 $b\le q-1$，每个有贡献的乘积至少有一个 $A_j$。按从外向内第一个选取 $A_j$ 的位置分组。照[常数项计数](RESIDUE.md)第 2 节，若该因子左乘，令 $S=(s_1<\cdots<s_a)$ 为此前也在左侧的 $B$ 位置。只计整个左乘积 $B_{s_1}\cdots B_{s_a}$ 的单项式系数。次数 $t$ 及其非降下标表 $\alpha$ 满足
$$
 a\le t\le a+q-j,\quad
 \alpha_b\le s_b\ (1\le b\le a),\quad
 1\le\alpha_i\le s_a
$$
（$a=0$ 只取空表）。记 $d=a+t$。左乘时每个 $(j,S,\alpha)$ 计一次像空间，右乘时按 $(S,\alpha)$ 合并对偶像，用全部 $A_j$ 的联合映射计一次。对于 $q=4$，两种计数为

| $d$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $L_d$ | 4 | 0 | 10 | 5 | 13 | 3 | 5 |
| $R_d$ | 1 | 0 | 6 | 4 | 11 | 3 | 5 |

和为 $40+30=70$。五个位置同理为 $177+137=314$。给定独立收缩，取其对偶的 $\lambda_j$，以收缩方向的坐标作标量 $N_{ij}$，$l=1$，就得到 (3)。

## 4　矩阵代入与方向选取

设有 $k$ 个共同源向量 $v_b$ 使 $\mu(\lambda_j)v_b$ 共 $4k$ 个像独立。置 $K=\mathbb C^k$，限制源到这些向量并投影靶到 $K^4$，使第 $j$ 组像成为第 $j$ 个坐标块的标准基。记投影后 $\mu(u_i)$ 的第 $j$ 块为 $M_{ij}$。于是
$$
 \sum_i\lambda_{ai}M_{ij}=\delta_{aj}1_K,\qquad
 \operatorname{rank}\left(\sum_i M_{ij}\otimes I_i\right)_{j=1}^4
 \le\operatorname{rank}\mathcal M ,
$$
其中括号表示纵向堆叠。取
$$
 Z=\mathbb C[z_1,\ldots,z_{35}]/(z_s^2:1\le s\le35),\quad
 l=\sum_s z_s,\qquad
 N_{ij}=\sum_s z_s M_{ij}^{(s)}
$$
在 $K^{\otimes35}\otimes Z$ 上作用，上标指对应的张量位置。不同位置交换，同一位置乘积含 $z_s^2$，故 $N_{ij}$ 两两交换，满足第 2 节代入条件。

按 [RESIDUE 第 3 节](RESIDUE.md) 的升降算子公式，$l^9: Z_{13}\to Z_{22}$ 是同构。四个 $A_j$ 从第 $f$ 层到第 $f+1$ 层的联合映射秩至多为
$$
 35\binom{34}{f}k^{34}\operatorname{rank}\mathcal M .
$$
这是因为分位置相加时只用不含该 $z_s$ 的源单项式。左乘积 $B_{S,\alpha}$ 增加 $d$ 层，故只用 $f=21-d$ 的块，右乘只用 $f=13+d$ 的块。二者的二项式系数相同。在 (6) 中取 $H_*$ 和上述两层，按第 3 节的表有
$$
 k\dim H_*\le C\operatorname{rank}\mathcal M,\qquad
 C=\frac{35\sum_d(L_d+R_d)\binom{34}{13+d}}{\binom{35}{13}}
 =\frac{228855}{68} . \tag{8}
$$

最后使用[总像切空间](ISOTROPIC.md)第 4 节的选取论证。给出简证以明确这里余维只到 3。若 $\dim H_*>0$，令 $k=\lfloor C\operatorname{rank}\mathcal M/\dim H_*\rfloor+1$。对 $1\le t\le\min(4,k)$ 及独立 $t$ 元组 $\mathbf w$，置
$$
 B_{\mathbf w}:A^t\to D_0,\quad B_{\mathbf w}(\mathbf a)=\sum_i\mu(w_i)a_i,
 \quad U=\operatorname{im}B_{\mathbf w},\quad u=\dim U .
$$
称 $u<tk+t(4-t)$ 的元组为坏元组，令
$$
 T=\{\mathbf z\in W^t:B_{\mathbf z}\ker B_{\mathbf w}\subseteq U\}.
$$

必有一个坏元组使 $\operatorname{codim}T\le t(4-t)$。否则一般的四维子空间不含任何坏元组。理由是按固定秩分层后，秩子式的微分给出切空间条件 $T$，所以各坏层局部包含在余维大于 $t(4-t)$ 的光滑子流形中。在四维子空间中选 $t$ 维子空间只有 $t(4-t)$ 个参数，固定其局部规范基后，从四标架取该基对应的 $t$ 元组是浸没。由维数比较，坏标架为零测集。在这样的好四维空间中，若 $k$ 个源向量给出的 $4k$ 个像相关，就有非零关系 $\sum_{b=1}^k\mu(\lambda'_b)v_b=0$。若 $\lambda'_b$ 张成 $t$ 维，模掉共同倍数后有 $t(4-t)+tk-1$ 个参数，关系对 $(v_b)$ 的秩至少 $tk+t(4-t)$。故一般的 $k$ 个源向量没有这种关系，与 (8) 矛盾。

取上述坏元组，令 $U_i=\sum_{a\le i}\mu(w_a)A$，$U_0=0$，$K_i=\mu(w_i)^{-1}U_{i-1}$，并令 $P_i$ 为 $T$ 中前 $i-1$ 坐标为零时第 $i$ 坐标的取值空间。逐次投影得
$$
 \sum_i\operatorname{codim}P_i=\operatorname{codim}T,\qquad
 \sum_i\operatorname{codim}K_i=u,\qquad \mu(P_i)K_i\subseteq U .
$$
最后一式用 $\mathbf z$ 在 $i$ 前为零及 $\mathbf a\in\ker B_{\mathbf w}$ 在 $i$ 后为零配对即得。若 $\operatorname{codim}P_i\le3$，限制到 $P_i$，再把源限制到 $K_i$ 且靶模掉 $U$，所得矩阵族为零，因此 $L_3\le u+\operatorname{codim}K_i$。若 $t=1,3,4$，所有 $P_i$ 余维都不超过 3，取平均得 $L_3\le(1+1/t)u\le5(k-1)+9$。若 $t=2$，两个余维之和至多 4，至少一个余维至多 2。只用这个指标得 $L_3\le2u\le4(k-1)+10\le5(k-1)+9$，最后用 $k\ge t=2$。因 $5C<16828$，得到 (2)。$\dim H_*=0$ 时该式自动成立。

## 5　中间次数占比与三个方向的损失

以下用 [BOTH 第 1 至 3 节](BOTH.md) 和 [ASYMPTOTIC 第 2 至 3 节](ASYMPTOTIC.md) 的记号及谱序列等式。反设 $b_X\le1+\eta$，其中 $0\le\eta\le5\cdot10^{-6}$。本节各小写秩均按对应外代数的总维数归一化。具体地，在主丛的谱序列中，$t,u,v$ 为 $d_2$ 从第 $2,3,4$ 列出发的秩，$x,w$ 为 $d_3$ 从第 $2,3$ 列出发的秩，$y,z$ 为 $d_4$ 从第 $2,3$ 列出发的秩，$g,h_6$ 为 $d_5,d_6$ 从第 2 列出发的秩。$F_i(j)$ 是第 $i$ 列外次数 $j$ 的最终维数，$f_i$ 是该列归一化总维数，$F=F_2+F_3+F_4$。对 $p$ 个方向的谱序列记 $A(F)=2^{-p}\sum_j(j-p/2)F(j)$。

在完整的 $W$ 上，$t\le n-1+2^{-n}$，$-A(F)\le n b_X/4$。由 BOTH (7) 得
$$
 \ell\le3(n-1+2^{-n})+2+(n+1)b_X/2,\qquad E\le9.2n.
$$
由 ASYMPTOTIC (10) 的中心绝对偏差估计，写 $\kappa=2^{-n}\binom n{\lfloor n/2\rfloor}$，有
$$
 \kappa s\le2n+2+n b_X/2+(\sqrt n/2+1)b_X\le4n.
$$
又 $m\le s/2+\tfrac23(n+1+n b_X/4)+b_X/2\le s/2+2n$，且 $\kappa\ge1/(n+1)$。因此
$$
 h\le8n(n+1)+4n,\qquad E+h\le15n^2. \tag{9}
$$

当 $n\ge100$ 时，总空间也有对偶，谱序列初页给出
$$
 b_X-b_*\le 2(E+h)\,2^{-n}\sum_{i=0}^{12}\binom ni<10^{-8}.
 \tag{10}
$$
以 $15n^2$ 代入，右端在 $n=100$ 时小于 $3\cdot10^{-10}$。以后相邻两项的比不超过 $(1+1/n)^2 (n+1)/(2(n-11))<1$。在 (1) 的三种假设中，交换迹给出 $b_X\ge|E-h|/(E+h)$，故 $n\ge100$ 时均有 $b_*>0.999$。

对于 $n\ge28000$ 还可得 $E\le8.1n$。事实上 $F(j)\le15n^2\binom nj$ 且其归一化质量 $d\le b_X/2<1$，由 [BOTH 第 7 节](BOTH.md) 的指数矩估计，
$$
 -A(F)\le d\sqrt{n\log(15n^2/d)/2}
 \le\sqrt{n\log(30n^2)/2}<0.021n .
$$
代入 $\ell\le3(n-1+2^{-n})+2-2A(F)+b_X/2$ 即得。质量为零时按零处理。上述指数矩右侧关于 $d$ 递增，由 $d^2\log(M/d)$ 的导数即可验证。

对任一余维至多 3 的 $P\subset W$，置 $p=\dim P$。若 $n\ge100$，迭代 [BOTH (5)](BOTH.md) 的 Jordan 链比较可得
$$
 b_P\le 4^3b_X+2^{1-p}(1+2+4)<65 . \tag{11}
$$
这里 $b_P$ 是仅保留 $P$ 后的上同调总维数除以 $2^p$。这些论证适用于复子空间，如 BOTH 第 7 节所述。以下只对 $n\ge100$ 的情况使用 $P$。

## 6　证明两侧估计

若 $\mu$ 为第 2 或 3 列的杯积，则 $\mathcal M$ 与其对偶都是伴随丛第二页的不同块。由 [BOTH (3)–(4)](BOTH.md) 的交换迹比较和 (2)，有
$$
 \frac{4(L_3-9)b_*}{16828}
 \le 4\operatorname{rank}\mathcal M/2^n
 \le 2\min(E,h)+\eta(E+h). \tag{12}
$$

**奇次占优。** 取 $\eta=4\cdot10^{-6}$。由 (9)，$h\ge300000n$ 要求 $n\ge37000$。对每个 $P$，第 3 列杯积的归一化外收缩秩 $u$ 满足 [BOTH (8)](BOTH.md) 的估计
$$
 h-4u\le 2n+4/3+(p/3+1)b_P\le26n .
$$
所以 $4L_3\ge h-26n$。将 (12) 除以 $h$，左端至少
$$
 \frac{0.999}{16828}
 \left(1-\frac{26}{300000}-\frac{36}{300000\cdot37000}\right)
 > 5.93\cdot10^{-5}.
$$
右端至多 $16.2/300000+4\cdot10^{-6}(1+8.1/300000)<5.81\cdot10^{-5}$，矛盾。

**奇次稀少。** 取 $\eta=10^{-6}$。由 $h\ge2$ 得 $n\ge28572$。对每个 $P$，$n+m+\ell\le6n$，$F$ 和 $F_2+F_3$ 的归一化质量均不超过 $32.5$。同上，两者的负一阶矩均至多
$$
 M=32.5\sqrt{n\log(6n/32.5)/2}<0.40n .
$$
由 ASYMPTOTIC (8) 及 BOTH (7)，$5h_6/2\le1+M$ 且 $3(y+g+h_6)\le t+1+M+h_6/2$。再用 $x\le s/2$，得第 2 列杯积的秩
$$
 4t\ge3n-3-\tfrac32s-3 f_2-\tfrac65(1+M) .
 \tag{13}
$$
代入 $s\le7\cdot10^{-5}n,\ f_2\le32.5$ 得 $L_3\ge0.628n$。于是 (12) 左端除以 $n$ 后大于 $1.49\cdot10^{-4}$，右端至多 $1.4\cdot10^{-4}+8.2\cdot10^{-6}$，仍矛盾。

**纯偶。** 取 $\eta=5\cdot10^{-6}$，此时 $b_X\ge1$。若 $6\le n<100$，伴随丛 $0\to2$ 块秩按 (3) 至少为 $\dim H/314$，连同对偶块得 $4/314\le9.2\cdot100\eta$，矛盾。若 $100\le n<1200$，改用四个方向得 $4\cdot0.999/70\le9.2\cdot1200\eta$，同样矛盾。若 $n\ge1200$，前一段中的 $M<1.55n$，由 (13) 得 $L_3\ge0.26n$，于是 (12) 左端除以 $n$ 大于 $5.9\cdot10^{-5}$，右端至多 $9.2\eta$，再次矛盾。

[复核程序](four_check.py)逐项核对 Laurent 恒等式中的消项和端点范围、位置计数、选取时的余维例外及各段有理数界。一般链模型、秩子式论证及外部引用的谱序列等式仍需数学审阅。本文没有排除奇次与偶次总维数接近时的反例。
