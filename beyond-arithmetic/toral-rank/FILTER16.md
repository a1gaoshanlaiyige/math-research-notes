# 只在一个子空间上三角化的宽矩阵

给定一族线性矩阵 $\mu:W\to\operatorname{Hom}(A,Y)$，把每个条目 $\xi\in W^*$ 换成主环面丛总空间上同调 $H$ 上的实际收缩 $I_\xi$。所得矩阵记作 $\mathcal M$，$N=\dim H$。以下在复数域工作，$\log$ 表示自然对数。

**结论概览。** 在第 1 节的线性增长情形下，设 $\dim W=n$，且只在一个子空间 $P\subset W$ 上能抽出 $k=O(n)$ 阶上三角矩阵，对角元在 $P^*$ 中独立。则
$$
 \boxed{\displaystyle
 \operatorname{codim}P=o(n/\log^2 n)
 \quad\Longrightarrow\quad
 \operatorname{rank}\mathcal M\ge(k/2-o(n))N .} \tag{1}
$$
这允许在 $\operatorname{codim}P$ 个方向上加任意满秩矩阵，扰动可连接所有系数块。$P$ 可以事先指定，甚至可以随丛变化。这里和下文的 $H$ 始终取自完整的丛。

**十维推论。** 设 $T^u\to X\to B$ 为任意主丛，$B$ 连通、有限 CW，满足十维有理 Poincaré 对偶与 $H^1(B;\mathbf Q)=0$。令 $W=H^2(B;\mathbf C)$，$n=b_2(B)$，$h=2b_3(B)+b_5(B)$。若 $n\to\infty$，有如上余维的 $P$，使复杯积的对偶
$$
 (H^4(B;\mathbf C))^*\longrightarrow\operatorname{Sym}^2 P^*
$$
的像包含 $\xi_1^2,\dots,\xi_k^2$，其中 $\xi_i$ 线性无关，$k\ge h+\varepsilon n$，$0<\varepsilon\le1$ 固定，则充分大时
$$
 \boxed{\displaystyle b(X)>(1+\varepsilon/12)2^u .} \tag{2}
$$
$u$ 和原陈类映射的秩都不受限。第 4 节给出有限参数的充分条件，允许余维达到 $c_\varepsilon n/\log^2 n$。与[全空间平方条件](DIRECTIONAL.md)相比，这里只检验限制后的二次型。

## 1　由外指标数得到的过滤

先考虑一般主 $T^n$ 丛，底连通、有限 CW，底上同调在 $D\ge2$ 以上消失，陈类独立。用陈类把 $W=H^1(T^n;\mathbf C)$ 与其像等同。令 $H$ 为总上同调，记
$$
 b_*=N/2^n,\qquad \beta=b(B)/b_*,\qquad
 \ell_*=\big((D-1)^2+1\big)\beta+
       \left(\sqrt{2n(1+\log(2\beta))}+D\right)^2 .
$$
线性增长情形指 $D$ 固定且 $\beta=O(n)$，此时 $\ell_*=O(n\log n)$。

写 $d=\operatorname{codim}P$，任取分解 $W=P\oplus U$。在[有限维模型](HIGHSLICE.md)第 2 节的 $C=H^*(B)\otimes\Lambda W$ 中，令 $C_j$ 由至多用 $j$ 个 $U$ 外指标的项张成。微分由带系数的多重收缩组成，所以各 $C_j$ 都是子复形。置
$$
 F_j=\operatorname{im}\big(H^*(C_j)\to H\big),\quad F_{-1}=0,\qquad
 G_j=F_j/F_{j-1},\qquad G=\bigoplus_{j=0}^d G_j .
$$
单收缩保持过滤，若 $\xi$ 在 $P$ 上为零则严格降层。因此 $G$ 上的诱导算子 $J_{\xi|P}$ 只依赖限制，仍反交换、平方为零。对任意矩阵，按过滤取伴随分次只能减小秩，故
$$
 \operatorname{rank}\mathcal M\ge
 \operatorname{rank}\sum_i\mu(p_i)\otimes J_{p_i^*}, \tag{3}
$$
其中 $p_i$ 是 $P$ 的基。此处不能将 $G$ 直接换成只保留 $P$ 中陈类所得丛的上同调。

由于 $G_j$ 是 $C_j/C_{j-1}$ 的子商，有
$$
 \dim G_j\le\beta N\,2^{-d}\binom dj .
$$
固定 $0<\alpha<1$，置
$$
 q=\left\lceil\sqrt{(d/2)\log(2\beta/\alpha)}\right\rceil,\qquad l=2q+1 .
$$
在 $|j-d/2|\le q$ 的至多 $l$ 层以外，总维数至多为 $\alpha N$。这由公平二项分布尾界直接得到，也可对中心化的指数矩使用 $\cosh(x)\le e^{x^2/2}$ 后优化。$d=0$ 时直接保留唯一一层。

## 2　所有低秩方向的张成空间

取 $0<\eta<1/2$，令
$$
 Z_\eta=\operatorname{span}\{\zeta\in P^*:
       \operatorname{rank}J_\zeta\le(1/2-\eta)N\}.
$$
则
$$
 \boxed{\displaystyle
 \dim Z_\eta=O_\eta\big((1+\sqrt{d\log(2\beta)})\sqrt{\ell_*}\big).} \tag{4}
$$
隐常数与补空间选择无关。具体地，取
$$
 t=\lceil1/\eta\rceil,\quad
 \alpha=2^{-t-3},\quad
 k_0=2^{2t+8}l^2 .
$$
只要正整数 $m$ 满足
$$
 m\ge4k_0+2t,\qquad m^2\ge8k_0\ell_* , \tag{5}
$$
就有 $\dim Z_\eta<m$。

### 2.1　在各层上用同一批差向量

反设可选出 $m$ 个独立的低秩方向 $\zeta_i$，任意提升到 $W^*$ 为 $\xi_i$。先剔除至多 $t$ 个指标，再均匀不放回抽取 $2k_0$ 个指标，按次序两两配对。令 $\lambda_a=\xi_{u_a}-\xi_{v_a}$，$K$ 为这些差向量张成的空间，$P'=K^\perp\subset W$。写 $w=b_{P'}/b_*$，其中 $b_{P'}$ 是只保留 $P'$ 的归一化同调维数。由[删方向稿](CURVATURE.md)第 6.1 节的有向边求和，
$$
 \mathbb E w\le\exp(4k_0\ell_*/m^2)\le e^{1/2}<2 .
$$
这里用的是原丛的估计。逐次删差向量时，其余未用的提升模掉已取差向量后仍独立，最后一步可用的有向边仍至少有 $m^2/4$ 条。

取 $V=\bigoplus V_j\subset G$，$V_j\subset G_j$ 分别对所有 $J$ 稳定。要求 $V$ 在抽取配对之前已固定。每个 $V_j$ 都是 $H$ 中两个稳定子空间之商，分子为它在 $F_j$ 中的原像，分母为 $F_{j-1}$。在[删方向稿](CURVATURE.md)第 4 节的自由收缩模型
$$
 H^*(X_{P'})\otimes\Lambda K^*
$$
中，把分子和分母都拉回到循环空间。它们给出维数为 $wN$ 的自由收缩模里的一对稳定子空间 $T_j\supset S_j$，商正是 $V_j$ 上这批差向量的作用。无需为该自由模型另选与 $C_j$ 相容的同伦。

对固定配对和固定层，用该稿式 (16) 的单方向版本，
$$
 \frac1{k_0}\sum_a\operatorname{rank}
 (J_{\lambda_a|P}|V_j)
 \ge\frac{\dim V_j}2-\frac{wN}{2\sqrt{k_0}}. \tag{6}
$$
具体地，按这批差向量选正交外幂坐标。秩在 $T_j$ 上至少为对应外指标出现投影在 $T_j$ 上的压缩迹。取商的损失至多为外指标缺失投影在 $S_j$ 上的压缩迹，因为收缩像全在该指标缺失的空间内。两个投影各自求和后的谱均服从公平二项分布，正负偏差各至多为 $wN\sqrt{k_0}/4$。相减再除以 $k_0$ 即得 (6)。

只在中间层求和，其余层用零下界。每个配对位置的边缘分布相同，故对剩余指标中的一个均匀有序对 $(i,j)$，
$$
 \mathbb E\operatorname{rank}(J_{\zeta_i-\zeta_j}|V)
 \ge\tfrac12\dim V-e_0N,\qquad
 e_0=\alpha/2+l/\sqrt{k_0}=2^{-t-3}. \tag{7}
$$
如果把全部 $d+1$ 层逐一计入误差，这里只会得到线性依赖 $d$ 的估计。

### 2.2　回到预先指定的方向

记 $a_s$ 为均匀不放回选 $s$ 个指标的收缩乘积的平均秩乘 $2^s/N$，$a_0=1$。乘积像逐层分解，且对所有收缩稳定。条件于已选的 $s$ 个指标，对其乘积像上的另两个收缩 $A,B$ 使用
$$
 \operatorname{rank}A+\operatorname{rank}B\ge
 \operatorname{rank}(A-B)+2\operatorname{rank}(AB).
$$
这是[删方向稿式 (13)](CURVATURE.md)，可先裂去二元外代数的自由直和项，在剩余部分 $AB=0$。由 (7)，
$$
 a_{s+2}\le2a_{s+1}-a_s+2^{s+1}e_0,\qquad 0\le s\le t-2.
$$
两次求和给出
$$
 0\le a_t\le1-t(1-a_1)+2e_0(2^t-t-1)<0 ,
$$
最后一步用 $a_1\le1-2\eta$。这证明 (5) 的断言。因 $m\le n\le\ell_*$，第二个不等式换成 $m^2\ge16k_0\ell_*$ 时自动有 $m\ge16k_0$，也有 $m\ge4k_0+2t$。若 $(16k_0\ell_*)^{1/2}>n$ 则直接用维数上界 $n$。由此得到 (4)。

## 3　转回宽矩阵

由 (4)，在线性增长条件和 (1) 的余维范围内，每个固定 $\eta>0$ 都有 $\dim Z_\eta=o(n)$。若存在固定 $a_j\in A$ 和 $\varphi_i\in Y^*$ 使
$$
 \varphi_i\mu(w)a_j=0\quad(j<i,\ w\in P),\qquad
 \xi_i=\big[w\mapsto\varphi_i\mu(w)a_i\big]|_P
$$
线性无关，则在 (3) 的右边先限制源、投影靶，所得矩阵为块上三角形。按对角块的秩取下界，得
$$
 \frac{\operatorname{rank}\mathcal M}{N}
 \ge (1/2-\eta)(k-\dim Z_\eta). \tag{8}
$$
先令 $n\to\infty$，再令 $\eta\downarrow0$ 即得 (1)。若对角元能分成 $b$ 个独立组，(8) 中只须减去 $b\dim Z_\eta$。也可先把 $P$ 上的矩阵写成上三角分块，再对每一块使用[矩阵代入判据](DIRECTIONAL.md)第 6 节。在该判据中把 $\mu$ 换成 $\mu|_P$，将 $I_\xi$ 换成 $J_\xi$。只需所选方向各自的权重一致有界、分成有界多个独立组，权重之和为 $O(n)$，便得到以权重和代替 $k$ 的 (1)。这是因为该稿式 (7) 仅用线性限制及投影。

**例子。** 在 $k$ 阶方阵上令
$$
 \mu(w)=\operatorname{diag}(x_1,\ldots,x_k)+z_1 B_1+\cdots+z_d B_d ,
$$
其中 $x_i,z_j$ 是独立坐标，$k\ge2$，$B_1$ 可取所有元素均非零的可逆矩阵，例如单位阵加全一矩阵，其余 $B_i$ 任意。在 $z_1=\cdots=z_d=0$ 上得到 (8)。然而不存在使全族上三角的两组固定源、靶基。否则必有一条源直线的所有像落入同一条靶直线。由各对角坐标可知该源直线只能是一个坐标轴，靶直线也必须为同一坐标轴，和 $B_1$ 的作用矛盾。这里举的是抽象线性矩阵族。

## 4　平方条件和显式余维

现在回到篇首十维设定。设 $n\ge6$，令
$$
 \begin{gathered}
 t=\lceil 8/\varepsilon\rceil,\qquad \alpha=2^{-t-3},
 \qquad m_0=\lceil\varepsilon n/4\rceil,\\
 l_0=1+2\left\lceil\sqrt{(d/2)\log(78n/\alpha)}\right\rceil,
 \qquad k_1=2^{2t+8}l_0^2 .
 \end{gathered}
$$
以下两个可直接检验的不等式足以推出 (2)，
$$
 m_0\ge4k_1+2t,\qquad
 m_0^2\ge8k_1 n\big(3402+4\log(78n)\big). \tag{9}
$$
特别地，固定 $\varepsilon$ 后，充分大的 $n$ 可以取
$$
 d\le c_\varepsilon\, n/\log^2 n,\qquad c_\varepsilon=\varepsilon^2\,2^{-2t-19}.
$$
因为此时 $k_1=o(n)$，且第二个右端除以 $n^2$ 后的上极限至多为 $2^{2t+14}c_\varepsilon=\varepsilon^2/32$。

**证明。** 先按[补齐比较](JOINT.md)补齐陈类至 $W$ 的基，以 $H$ 表示补齐后的总上同调，有 $b_*=N/2^n\le b(X)/2^u$。反设 $b_*\le1+\varepsilon/12$。记 $E=2+2n+2b_4(B)$。由于 $h\le n$，由[全空间平方稿](DIRECTIONAL.md)第 4 节所列一阶矩及交换迹估计，
$$
 E\le12n,\qquad b_*\ge(E-h)/(E+h)\ge1/3,\qquad
 \beta\le39n,\qquad \ell_*\le n\big(3402+4\log(78n)\big).
$$
令 $\eta=\varepsilon/8$。(9) 保证 (5) 能用于 $m=m_0$，于是 $\dim Z_\eta<m_0$，即 $\dim Z_\eta<\varepsilon n/4$。

令 $\mu(w)a=wa$ 是二次类之间的杯积。选取各 $\xi_i^2$ 的原像 $\varphi_i$，在 $P$ 内取 $\xi_i(a_j)=\delta_{ij}$。此时 $\varphi_i\mu(w)a_j=\delta_{ij}\xi_i(w)$ 对 $w\in P$ 成立。由 (8)，伴随丛 $Y$ 的第二页微分只计此块和它的对偶块已有
$$
 \operatorname{rank}d_2(Y)/N\ge 2\operatorname{rank}\mathcal M/N
 \ge(1-\varepsilon/4)(k-\varepsilon n/4)
 \ge h+\varepsilon n/2.
$$
最后一步用了 $k\le n$。[交换迹不等式](MODULES.md)给出
$$
 E-h\le b_*(E-h-\varepsilon n).
$$
若括号非正，已矛盾。否则 $b_*\ge1+\varepsilon n/(E-h-\varepsilon n)>1+\varepsilon/12$，仍矛盾。

相同证明允许把平方条件换成 $\mu|_P$ 具有第 3 节所述的 $k$ 阶三角抽取，且 $k\ge h+\varepsilon n$。没有对任意宽矩阵给出 (1)，也没有对一般十维底证明环面秩猜想。

[有限复算](filter16_check.py)检查混合微分模型中诱导过滤的取商、实际矩阵秩与逐层秩、差向量不等式，以及 (9) 的一批有限参数。它不验证渐近证明。
