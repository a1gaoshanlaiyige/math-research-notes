# 杯积像、Koszul 核的收缩与四阶迹

本文给出不依赖秩上限的三个约束。第 1 节由结合律和对偶排除了[旧稿第 5 节](RELAXATION.md)的两张形式表。第 2 节用杯积像的维数加强原始列的收缩不等式。第 3 节给出伴随丛的一条四阶迹估计。三项约束可分别使用，尚未覆盖所有十维底空间。

沿用[十维设定](TEN.md)。底空间有十维有理 Poincaré 对偶且 $H^1(B)=0$，$r$ 个陈类独立。以下扩域到实数，不改变秩。写 $R=H^*(B;\mathbb R)$，$W\subset V=R^2$ 为陈类空间，$n=\dim V$，$\ell=\dim R^4$，$C_q=\binom rq$。记 $\iota_i$ 为纤维外代数的坐标收缩，$\varepsilon_i$ 为相应外乘。

## 1　相邻两次乘法须用同一个零化子

令 $t_q,v_q$ 分别为 $d_2^{2,q},d_2^{4,q}$ 的秩，记

$$
K=\{y\in R^4:Wy=0\},\qquad
D=\{x\in V:W^2 x=0\},\qquad d=\dim(V/D).
$$

由对偶，$\dim K=\ell-v_1$，$d=\dim(W^2 R^4)$。则对 $r\ge2$ 有

$$
\boxed{\quad v_2\le r v_1-d,\qquad
v_q\le (v_1-d/r) C_{q-1}\quad(2\le q\le r).\quad} \tag{1}
$$

**证明。** $d_2^{4,r-1}$ 在 $K\otimes\Lambda^{r-1}W$ 上为零，故可从 $(R^4/K)\otimes\Lambda^{r-1}W$ 出发。其秩按对偶是 $v_2$。来自 $d_2^{2,r}$ 的像投到这个商以后仍在核内。固定一个非零顶外积 $\omega$，复合映射为

$$
x\longmapsto\sum_i (xe_i\bmod K)\otimes\iota_i\omega .
$$

这里 $e_i$ 是一组陈类基。核恰为 $D$，故还需扣去 $d$ 维。对第二式，像 $\operatorname{im}d_2^{4,q}$ 在外次数 $q-1$，且受收缩保持。因此 $v_q/C_{q-1}$ 非增。证毕。

若 $n=r$，则 $V=W$。由交换律，乘法模掉 $K$ 后经 $\operatorname{Sym}^2(V/D)$ 分解。因此

$$
\binom{d+1}{2}\ge\dim((WV+K)/K)\ge t_1+v_1-\ell .
$$

这已经排除了两张通过整数性、逐列收缩和单项式影子检查的形式表。

| $r$ | $\ell=t_1$ | $v_1$ | $d$ 至少 | (1) 给出的 $v_2$ 上限 | 表中 $v_2$ |
|---:|---:|---:|---:|---:|---:|
| 17 | 40 | 32 | 8 | 536 | 544 |
| 20 | 48 | 38 | 9 | 751 | 760 |

这个排除只用了偶次乘法和对偶，对 $m=b_3$ 与 $s=b_5$ 均没有要求。

## 2　从乘法像的增长得到严格收缩

先给出纯线性代数结论。设 $A,L$ 为有限维空间，$\mu:W\otimes A\to L$，$A_i=\mu(e_i,-)$，$r\ge2$。写

$$
D_q=\sum_i A_i\otimes\iota_i:
A\otimes\Lambda^q W\to L\otimes\Lambda^{q-1}W.
$$

考虑任何 $Z_q\subseteq\ker D_q$，要求 $(1\otimes\iota_i)Z_q\subseteq Z_{q-1}$。置 $f_q=\dim Z_q/C_q$。对实数 $\beta>0$，定义

$$
\Delta_\beta=\max_{P\subseteq A}
  \left(\dim P-\frac{\dim\mu(W,P)}{\beta}\right),\qquad
\theta_q(\beta)=\frac{\beta(r-1)}{(r-q+1)((q-1)\beta+r-q)}.
$$

**命题。** 对 $1\le q\le r$ 有

$$
\boxed{f_q\le(1-\theta_q(\beta)) f_{q-1}+
                 \theta_q(\beta)\Delta_\beta.} \tag{2}
$$

例如若每个 $P$ 都有 $\dim\mu(W,P)\ge\dim P$，则 $f_q/(r-q)$ 在 $0\le q<r$ 非增，且 $f_r=0$。对一般 $\beta$，还可取普通收缩界 $f_q\le f_{q-1}$ 与 (2) 的较小值。应用到主丛时取 $A=R^p$，$L=R^{p+2}$。可选 $Z_q=\ker d_2^{p,q}$ 或后续页的循环拉回到原始列。特别是 $p=2$ 时必须把零列入射的 $C_{q+1}$ 维也计入 $Z_q$。

### 2.1　一个子空间的边缘矩阵

设 $S\subset E\otimes F$，对每个 $P\subset E$ 有

$$
\dim(S\cap(P\otimes F))\le c\dim P.
$$

对任意 $\eta>0$，可选可逆 $g:E\to E$，使变换后子空间 $(g\otimes I)S$ 的正交投影 $\Pi$ 满足 $\operatorname{Tr}_F\Pi\le(c+\eta)I$。这里 $\operatorname{Tr}_F$ 是沿 $F$ 的非归一化部分迹。

取等距包含 $J:S\to E\otimes F$，在 $0<X\le I$ 上极小化

$$
\log\det[J^*(X\otimes I)J]-(c+\eta)\log\det X .
$$

将 $X$ 的特征值按 $\lambda_1\le\cdots\le\lambda_e$ 排列。按特征基将 $J$ 的行分块，从最后一块往前贪心选取独立行，直到得到满秩方阵。前 $i$ 块选取的行数等于 $S$ 与前 $i$ 个特征方向张量 $F$ 的交维数，故至多 $ci$。所选各行对应特征值之积至少为 $(\det X)^c$，这是对 $\log\lambda_i$ 分部求和的结果。该子式的绝对值在特征基的某邻域内仍有正下界，且所选行号及前缀计数不变。由正交群紧性取有限覆盖，再由 Cauchy–Binet 展开，第一项的行列式至少是常数乘 $(\det X)^c$。故极小点存在。

取 $g=X^{1/2}$。把 $X$ 换成 $g\exp(-t uu^*)g$，其中 $\|u\|=1,\ t\ge0$。目标在零处的右导数是 $c+\eta-u^*(\operatorname{Tr}_F\Pi)u$，给出所需上界。

### 2.2　先估计核在任意系数子空间中的密度

先设 $\Delta_\beta=0$。任取 $P\subseteq A$，$a=\dim P>0$。把 $P$ 由 $x\mapsto\sum_i A_i x\otimes e_i$ 嵌入 $L\otimes W$。像与任一 $L'\otimes W$ 的交维数至多 $\dim L'/\beta$。用上节改变 $L$ 的基，再选择 $P$ 的基使嵌入等距，得到限制矩阵 $B_i$ 满足

$$
P_0=\sum_i B_i^* B_i=I,\qquad
Q_0=\sum_i B_i B_i^*\le(\beta^{-1}+\eta)I .
$$

对 $D_q$ 在 $P\otimes\Lambda^qW$ 上的限制用这组基计算秩，记其矩阵为 $M$。收缩与外乘满足 $\iota_j\varepsilon_k+\varepsilon_k\iota_j=\delta_{jk}$，故

$$
\begin{aligned}
\operatorname{tr}(M^*M)&= C_q\frac qr\operatorname{tr}P_0,\\
\operatorname{tr}((M^*M)^2)
&= C_q\frac{q}{r(r-1)}
  \left((q-1)\operatorname{tr}P_0^2+(r-q)\operatorname{tr}Q_0^2\right).
\end{aligned}
$$

第二式中 $\varepsilon_i\iota_j\varepsilon_k\iota_l$ 的迹等于
$\delta_{ij}\delta_{kl}\binom{r-2}{q-2}+\delta_{il}\delta_{jk}\binom{r-2}{q-1}$，按外幂基是否含给定坐标即可计算。对非零奇异值平方用 Cauchy 不等式，再令 $\eta\downarrow0$，可得

$$
\operatorname{rank}M\ge a C_q g_q,\qquad
g_q=\frac{q(r-1)\beta}{r((q-1)\beta+r-q)}.
$$

因此 $Z_q$ 与任一 $P\otimes\Lambda^qW$ 的交维数至多 $a C_q(1-g_q)$。再用一次 2.1 节，这次在 $A$ 上变基，同时变换 $Z_q$ 和 $Z_{q-1}$。收缩包含关系仍成立。可使 $Z_q$ 的正交投影 $\Pi$ 满足

$$
\rho=C_q^{-1}\operatorname{Tr}_{\Lambda^qW}\Pi\le(1-g_q+\eta)I .
$$

### 2.3　收缩的谱隙

在 $\operatorname{End}(\Lambda^qW)$ 上使用 Hilbert–Schmidt 内积。令 $\Psi_q(T)=\sum_i\iota_i T\varepsilon_i$。由反交换关系直接展开，

$$
\Psi_{q+1}\Psi_{q+1}^*-\Psi_q^*\Psi_q=(r-2q)I .
$$

$\Psi_q$ 和其伴随都将标量映到标量、无迹部分映到无迹部分。$\Psi_q^*\Psi_q$ 在标量上的特征值为 $q(r-q+1)$。在无迹部分的算子范数至多为 $q(r-q+1)-r$。事实上 $\Psi_1$ 在无迹部分为零，逐次用上式及 $TT^*,T^*T$ 的相同非零谱即可归纳。

沿 $A$ 的矩阵元逐项使用这个谱隙。记 $N_q=\dim Z_q$，省略 $\Psi_q$ 的恒等张量因子。投影 $\Pi$ 的外幂标量部分是 $\rho\otimes I$，平方范数为 $C_q\operatorname{tr}\rho^2\le (1-g_q+\eta)N_q$。故

$$
\|\Psi_q(\Pi)\|_{\rm HS}^2
 \le [q(r-q+1)-r(g_q-\eta)]N_q .
$$

另一方面，$\Psi_q(\Pi)$ 半正定，迹为 $qN_q$，像在 $Z_{q-1}$ 中。因此 $(qN_q)^2\le N_{q-1}\|\Psi_q(\Pi)\|_{\rm HS}^2$。代回并令 $\eta\downarrow0$，即得 $\Delta_\beta=0$ 时的 (2)。

### 2.4　有小乘法像时

在 $A$ 中取非零子空间 $P_1$ 极小化 $\dim\mu(W,P_1)/\dim P_1$。再在商 $A/P_1\to L/\mu(W,P_1)$ 上重复，得到旗标 $0=P_0\subset\cdots\subset P_b=A$。记每块的维数为 $a_j$，乘法像增量除以 $a_j$ 为 $\beta_j$。这些比值非减，因为若下一块更小，把两块合并就违反前一步的极小性。

在 $P_j\otimes\Lambda^qW$ 内取 $Z_q$ 的交，再投到第 $j$ 个相邻商，得到该块的收缩稳定核子空间。记其归一化维数为 $f_{j,q}$，于是 $f_q=\sum_j f_{j,q}$。对每块应用 2.3 节，若 $\beta_j=0$ 就用普通收缩并置 $\theta_q(0)=0$。当 $0\le\beta_j\le\beta$ 时，$\theta_q(\beta_j)\ge\theta_q(\beta)\beta_j/\beta$。结合 $f_{j,q-1}\le a_j$ 得

$$
f_q\le(1-\theta_q(\beta))f_{q-1}+
\theta_q(\beta)\sum_{\beta_j<\beta}a_j(1-\beta_j/\beta).
$$

末项的和在旗标中某个前缀处取到，故不超过 $\Delta_\beta$，证毕。

### 2.5　不引入新变量的线性约束

对每个 $1\le j\le r$，记 $h_j=\dim(\ker D_j)/C_j$，这是完整的原始核。对任何 $P\subseteq A$，$D_j$ 把 $P\otimes\Lambda^jW$ 送入 $\mu(W,P)\otimes\Lambda^{j-1}W$。因此

$$
h_j\ge\dim P-\frac{j}{r-j+1}\dim\mu(W,P).
$$

取 $\beta=(r-j+1)/j$，再对 $P$ 取最大值，就得到 $\Delta_\beta\le h_j$。代入 (2) 后，对全部 $1\le q,j\le r$ 同时有

$$
\boxed{\displaystyle
f_q\le(1-\lambda_{qj}) f_{q-1}+\lambda_{qj} h_j,\qquad
\lambda_{qj}=\frac{(r-1)(r-j+1)}
{(r-q+1)((q-1)(r-j+1)+(r-q)j)}.} \tag{2a}
$$

例如原丛的第 $p$ 列上，$h_j=b_p(B)-d_{p,j,2}/C_j$。若 $Z_q$ 取第 $u$ 页微分的核拉回到原始列，则 $f_q=b_p(B)-\sum_{i=2}^u d_{p,q,i}/C_q$，秩记号见[前篇](RELAXATION.md)，越界项为零。拉回时保留全部已入射的像，因而只扣出射秩。代入后 $b_p(B)$ 消去，可直接把 (2a) 写成秩表中的有理线性约束。右侧的 $h_j$ 始终用第二页的原始核，不可任意换成较小的后续循环。

## 3　伴随丛的四阶迹下界

[切片秩估计](TRACES.md)给出了任意高阶矩的方法。这里保留四阶矩在外代数上的算子结构，可以利用永久格具体的纤维次数。只看伴随丛 $(X\times X)/T\to B$ 的底次数 $2\to4$ 和原丛的第二列。写

$$
F_q=\dim E_\infty^{2,q},\qquad
F=\sum_{q\ge2}F_q,\qquad S=\sum_{q\ge2}qF_q,\qquad
J=\sum_{q\ge2}(q-1/q)F_q.
$$

考虑乘法 $W\otimes V\to R^4$，独立选择三个因子的内积。这里 $V$ 是伴随丛底空间上的系数。在原丛的第二列另用一份 $V$，可在其上取使 $W\subset V$ 等距的内积。假设选出的乘法切片满足

$$
\operatorname{tr}(A_i^* A_j)=\delta_{ij},\qquad
P=\sum_i A_i^* A_i\le K_0 I,\qquad Q=\sum_i A_i A_i^*\le K_0 I .
$$

只要 $W\to\operatorname{Hom}(V,R^4)$ 单射，就可先取切片的 Gram 矩阵为 $W$ 上的内积，再计算 $K_0$。例如若在适当基下每个切片仅有一个非零元 1，且这些非零元位于两两不同的行和列，就可取 $K_0=1$。置 $c=(\operatorname{tr}Q^2-\operatorname{tr}P^2)/4$。若 $F>0$，则有

$$
\boxed{\displaystyle b(B)b(X)\ge 2^r\chi(B)+
\frac{4J^2}{K_0 S+c F+(K_0/2)\sqrt{r n\,2^r F}}.} \tag{3}
$$

特别地，若 $n=O(r)$，$K_0$ 有统一上界，且 $F\ge\epsilon 2^r$ 对某个固定 $\epsilon>0$ 成立，则 (3) 右端新增项至少是某个正常数乘 $r2^r$，对充分大的 $r$ 成立。事实上 $F_q\le n C_q$，而 $\sum_{q<r/4}C_q\le 3^{r/4}(4/3)^r=o(2^r/r)$，故 $J$ 至少是 $rF$ 的常数倍，分母至多是 $rF$ 的常数倍。于是这样的族若 $2m+s=o(r)$，就满足环面秩下界。

### 3.1　保留第二列所对应的投影

记 $M=\sum_i A_i\otimes\iota_i:V\otimes\Lambda W\to R^4\otimes\Lambda W$。原丛的第二列按[八维第 2 节](EIGHT.md)取与零列入射正交的代表，令 $\Pi_F$ 为投影到 $q\ge2$ 的永久格代表之和的正交投影。伴随丛的微分在原丛的伴随分次上先作用 $M$（原丛系数 $V$ 上恒等），再在目标的原丛第二列中取商，见[秩 24 第 2 节](FRONTIER.md)。把该限制和投影后的映射记为 $M_F$。由切片正交性及八维收缩范数公式，

$$
\operatorname{tr}(M_F^*M_F)\ge J .
$$

确实，固定一个永久格正交基元 $x$，对伴随丛底次数 2 的正交基求和，交叉项的系数为 $\operatorname{tr}(A_i^*A_j)$，余下的收缩范数平方和至少为 $q-1/q$。第二列在 $E_3$ 后没有入射，因此只需扣除零列入射的投影。

取 $T=\operatorname{Tr}_{V}((M^* M)^2)$，这里部分迹沿伴随丛的底系数。目标投影及源压缩均不会增大相应的平方迹，故

$$
\operatorname{tr}((M_F^* M_F)^2)
\le \operatorname{tr}(\Pi_F(I_V\otimes T)).
$$

具体地，目标投影先使 $M_F^*M_F$ 在半正定序下变小，正算子的平方迹也变小。再用 $(\Pi H\Pi)^2\le\Pi H^2\Pi$ 去掉两次 $H$ 之间的源投影。

### 3.2　外代数上的四阶余项

在复化外代数的算子空间上用 $\tau=2^{-r}\operatorname{tr}$。令 $u_i=\varepsilon_i+\iota_i,\ w_i=\mathrm i(\varepsilon_i-\iota_i)$。这 $2r$ 个算子各自平方为 1，彼此反交换。按固定顺序取不同算子的乘积，所得单项式在 $\tau$ 下正交归一。因为任意非空单项式可经某个生成元共轭变号，所以其迹为零。

对生成元的线性组合，用 $x_1\wedge\cdots\wedge x_j$ 记算子乘积的反对称化，除以 $j!$。从上面的正交基可见，换成正交归一基 $\sqrt2\,\varepsilon_i,\sqrt2\,\iota_i$ 后，相应的外积仍正交归一。设 $t_{ijkl}=\operatorname{tr}(A_i^* A_j A_k^* A_l)$。展开得到

$$
\begin{aligned}
T&=cI+\sum_{i,j}\operatorname{tr}(A_i^* A_jP)\varepsilon_i\iota_j+U,\\
U&=\sum_{i,j,k,l}t_{ijkl}
  \,\varepsilon_i\wedge\iota_j\wedge\varepsilon_k\wedge\iota_l .
\end{aligned}
$$

为核对符号，记 $X_{ij}=\varepsilon_i\iota_j-\delta_{ij}/2$。一个四次乘积去掉四阶外积后的部分是

$$
\frac{\delta_{ij}X_{kl}+\delta_{kl}X_{ij}
+\delta_{jk}X_{il}-\delta_{il}X_{kj}}{2}
+\frac{\delta_{ij}\delta_{kl}+\delta_{il}\delta_{jk}}4 I .
$$

按 $t_{ijkl}$ 加权后，含 $Q$ 的两个二次项相消。将 $X$ 换回外乘与收缩，标量项就为 $cI$。

二次项的系数矩阵不超过 $K_0 I$，故该项在外次数 $q$ 上至多为 $K_0 q I$。每个非零四阶外积的平方范数为 $1/16$，同一基元至多来自四个排列。因而

$$
\tau(U^*U)\le \frac14\sum_{i,j,k,l}|t_{ijkl}|^2
\le\frac14\sum_{j,k,l}\|A_j A_k^* A_l\|_{\rm HS}^2
\le\frac14 K_0^2 r .
$$

中间用到切片正交，最后先对 $j,l$ 求和，用 $P,Q\le K_0 I$ 和 $\sum_k\operatorname{tr}(A_k^*A_k)=r$。于是

$$
\operatorname{tr}(\Pi_F(I_V\otimes T))\le
 K_0 S+c F+(K_0/2)\sqrt{r n\,2^r F}.
$$

对 $M_F$ 的奇异值平方用 Cauchy 不等式即得 (3) 分式中未乘 4 的秩下界。按对偶，第八列的互补箭头再贡献同样的秩，每个秩使总维数减少两维，用交换超迹即证 (3)。

**复算。** [koszul_check.py](koszul_check.py) 使用标准库，对旧形式表核对 (1)，在坐标乘法模型上核对 (2)，并独立计算收缩及四阶迹的系数恒等式。程序仅检验这些有限运算。
