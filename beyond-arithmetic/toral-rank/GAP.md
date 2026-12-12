# 从微分秩抽取系数子空间，沿有限个陈类方向消元

沿用[一阶矩手稿](ASYMPTOTIC.md)的设定。$B$ 为连通有限 CW 复形，满足十维有理 Poincaré 对偶，$H^1(B;\mathbb Q)=0$。主丛 $T^r\to X\to B$ 的 $r$ 个陈类独立，$r\ge2$。扩域到实数，记 $R=H^*(B;\mathbb R)$，$W\subset R^2$ 为陈类空间，置

$$
(n,m,\ell,s)=(b_2,b_3,b_4,b_5)(B),\qquad p=m-s/2.
$$

本篇给出两条对任意秩有效的结构约束，再与[中心区间估计](PROFILE.md)合用。假设有一列丛满足 $r\to\infty$ 且 $b(X)\le2^r$。

- 若 $\ell+3|p|=3n+o(n)$，则有 $P_i\subset R^i$，$i=2,3$，满足
  $$
  \dim P_2=(-p)_++o(n),\qquad \dim P_3=p_++o(n),
  \qquad \dim WP_2+\dim WP_3=o(n).
  $$
- 对任意 $b$ 维子空间 $E\subset W$，用 $E$ 中的方向计算 $4\to6$ 这一条 Koszul 微分。记它在所有外次数上的秩之和除以 $2^b$ 为 $v_E$。当 $1\le b\le8$ 时，充分靠后的所有项都必须满足
  $$
  \boxed{\displaystyle \ell> n+p+v_E+c_b\,n/\sqrt r .} \tag{1}
  $$

| $b$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $c_b$ | 3.67 | 2.44 | 1.15 | 0.92 | 0.32 | 0.25 | 0.07 | 0.05 |

$b=1,2$ 时，$v_E=\dim(E R^4)/2$。第一项只需一张杯积矩阵，第二项用两张矩阵像之和。如果 $n/r\to\infty$，或者原丛第二、三列的永久格总维数为 $o(2^r)$，那么对每个 $1\le b\le16$，(1) 中 $c_b$ 可替换为任意固定正常数。

第 5 节还给出带两个对数项的定量版本，包括 $E=0$ 的情形。第 6 节去掉对 $A-v_E$ 的限制，证明每个固定 $0<t<0.31195$、$q=\lfloor tr\rfloor$ 都有
$F_{2,q+2}+F_{3,q+1}\ge c(t)n\binom rq$，其中 $F_{i,j}=\dim E_\infty^{i,j}$，$c(t)>0$。这些是沿序列的必要条件，未给出统一有效起始秩。$E$ 在每一项可以重新选择。

## 1　把严格收缩对所有外次数加权

对于支撑在 $0,\ldots,r$ 上的序列 $D$，写

$$
C_q=\binom rq,\qquad
\langle D\rangle=2^{-r}\sum_q D_q,\qquad
A(D)=2^{-r}\sum_q(q-r/2)D_q .
$$

越界的二项式及秩一律为零。设 $D_q$ 是任意双线性映射 $W\otimes A_0\to L$ 在外次数 $q$ 上的 Koszul 微分秩，$N=\dim A_0$。不要求核与相邻列配对。

**抽取引理。** 存在 $P\subseteq A_0$，使

$$
\boxed{\displaystyle
0\le N-\langle D\rangle-\dim P+\dim WP,\qquad
N-\langle D\rangle-\dim P+2\dim WP\le 3A(D).} \tag{2}
$$

特别地，$\dim WP\le3A(D)$ 且 $|\dim P-(N-\langle D\rangle)|\le3A(D)$。

**证明。** 取 $P$ 极大化 $\Delta=\dim P-2\dim WP$。把输入限制在 $P$ 上再按目标维数估计，得到 $D_q\le(N-\dim P) C_q+\dim WP\,C_{q-1}$，从而有 (2) 的第一式。

令 $Q\sim\operatorname{Bin}(r,1/2)$，$f_q=N-D_q/C_q$，$h_q=(f_q-\Delta)_+$。取[严格收缩式 (2)](KOSZUL.md)中的 $\beta=1/2$，得到

$$
h_q\le (1-\theta_q)h_{q-1},\qquad
\theta_q=\frac{r-1}{(r-q+1)(2r-q-1)}.
$$

取等号递推且 $B_0=1$ 的解为

$$
B_q=\frac{(r-q)(2r-1)}{r(2r-q-1)} .
$$

$h_r=B_r=0$，$h_q/B_q$ 在 $q<r$ 非增。因此按 $B_q C_q$ 加权，对 $q$ 和这个非增比值用协方差不等式，得到

$$
\mathbb E[(r/2-Q)h_Q]\ge G\mathbb E h_Q,
\qquad G=\frac{\mathbb E[(r/2-Q)B_Q]}{\mathbb E B_Q}.
$$

同时 $f_q-h_q=\min(f_q,\Delta)$ 非增，故左端至多为 $A(D)$。记 $\mathbb E_B$ 为以 $B_q C_q$ 归一化的期望。由 $q C_q=(r-q+1)C_{q-1}$，

$$
G=\frac{\sum_{q=1}^r q C_q(B_{q-1}-B_q)}{2\sum_q C_q B_q}
=\frac{r-1}{2}\mathbb E_B\frac1{2r-Q-2}
\ge\frac{r-1}{3r-4+2G}.
$$

这里 $\mathbb E_B$ 只取 $q<r$。代入 $G=1/3$ 时 $G(3r-4+2G)=r-10/9<r-1$，故 $G>1/3$。再用 $\mathbb E h_Q\ge N-\langle D\rangle-\Delta$ 即得 (2)。

### 1.1　靠近参数区间上端时

沿用[一阶矩手稿式 (5) 至 (9)](ASYMPTOTIC.md)的记号。$T,U,V$ 依次为 $d_2$ 从第 2、3、4 列出发的秩序列。$X',W'$ 为 $d_3$ 从第 2、3 列出发的秩，$Y$ 为 $d_4$ 从第 2 列出发的秩。相应的小写 $t,u,v,x,w,y$ 表示归一化总和。

在 $b(X)\le 2^r$ 的序列上，前篇第 6 节给出的误差均为 $o(n)$。由其式 (7)、(9)，

$$
\begin{aligned}
n&=t+x+y+o(n),& m&=u+w+o(n),\\
p&=w-x+o(n),& \ell&=t+v+w+y+o(n),\\
v/2+2w+3y+A(T)+A(T+X')+A(U)&=t+o(n).
\end{aligned}\tag{3}
$$

于是

$$
3n-\ell-3|p|=
6\min(x,w)+8y+2[A(T)+A(T+X')+A(U)]+o(n).
$$

右侧方括号中的三项分别非负。若左侧为 $o(n)$，则 $A(T)+A(U)=o(n)$，$n-t=(-p)_++o(n)$，$m-u=p_++o(n)$。分别对 $T,U$ 用 (2)，得到篇首第一条必要条件。这里没有要求 $m=O(n)$。

## 2　沿 $E$ 消元后还能保留什么

固定 $b=\dim E\ge1$，取 $W=E\oplus W'$。记 $D$ 为 $R^4\otimes\Lambda W\to R^6\otimes\Lambda W$ 的 Koszul 微分。只使用 $E$ 的部分记作 $D_E$，在 $\Lambda^j E$ 上的秩为 $z_j$。令

$$
v_E=2^{-b}\sum_j z_j,\qquad
U^E_q=\sum_j z_j\binom{r-b}{q-j},\qquad
R_q^{\rm rem}=V_q-U^E_q .
$$

以下缩写 $R_q^{\rm rem}$ 为 $R_q'$。$R'$ 非负，且有

$$
R_q'=R_{r+1-q}',\qquad
\frac{R_q'}{\binom{r-b}q}\text{ 在 }0\le q\le r-b\text{ 非减} .\tag{4}
$$

**证明。** 在 $\Lambda E$ 各次上分别选取 $D_E$ 的核补与像补，再张量 $\Lambda W'$。从核补到像的方块中，$D_E$ 可逆，余下各项严格降低 $W'$ 外次数。因此该块仍可逆，秩为 $U^E_q$。把这个块消去，得到从 $\ker D_E\otimes\Lambda W'$ 到 $\operatorname{coker}D_E\otimes\Lambda W'$ 的 Schur 补，秩即 $R_q'$。这里 $\ker D_E$ 和余核只在 $E$ 的外代数上取。

沿 $W'$ 的单坐标收缩与原微分反交换。选取的投影保持 $E$ 次数，故与这些收缩交换。可逆块的逆也与收缩反交换，于是 Schur 补仍与收缩反交换。将其源按 $E$ 次数 $j$ 逐项加入，每次把目标模去此前的像。新核受 $W'$ 上的收缩保持，故该步秩增量除以 $\binom{r-b}{q-j}$ 后非减。这是原始外代数上的普通收缩界。再用 $\binom{r-b}{q-j}/\binom{r-b}q$ 非减，得到 (4) 的第二式。第一式由对偶 $z_j=z_{b+1-j}$ 和 $V_q=V_{r+1-q}$ 推出。

### 2.1　同一消元也限制 $2\to4$

记

$$
K=\{z\in R^4:Ez=0\},\quad d=\ell-\dim K=z_1,\qquad
P=\{x\in R^2:E^2x=0\},\quad a=n-\dim P .
$$

则

$$
\boxed{\displaystyle t\le\ell-d+a+b\,2^b(v-v_E).}\tag{5}
$$

事实上，Schur 补的 $E$ 次数 $0\to0$ 方块恰是把 $D$ 的系数目标模掉 $E R^4$ 后，沿 $W'$ 取的 Koszul 微分。因为任何用到一次逆的修正项都会升高 $E$ 次数，而 $W'$ 各项保持它不变。再用对偶，$R^6/E R^4$ 的对偶为 $K$，所以该方块的总秩等于 $D$ 在 $K\otimes\Lambda W'$ 上的总秩。$E$ 消去 $K$，扩充到整个 $\Lambda W$ 时总秩乘 $2^b$。所以 $D$ 限制到 $K$ 后的归一化总秩至多为 $2^b(v-v_E)$。

现将 $2\to4$ 的微分限制到 $P$，并把目标模掉 $K$。用一组基 $e_1,\ldots,e_b$ 乘上去，可以把这个目标嵌入 $b$ 份 $R^6\otimes\Lambda W$。第 $i$ 个分量是先乘 $e_i$ 再使用 $D$，因为杯积结合。又 $e_iP\subseteq K$，故各分量的秩都可由上一段估计。加回目标中的 $K$ 及源中的 $a$ 个补方向，即得 (5)。

根据[相邻零化子估计 (1)](KOSZUL.md)在 $E$ 上的版本，$z_2\le bd-a$（$b\ge2$）。置

$$
M_j=\min\left(\binom bj,\binom b{j-1}\right),\quad
\rho_b=2^{-b}\sum_{j=1}^b M_j,\quad
\eta_b=\frac1{b\,2^b}\sum_{j=2}^{b-1} M_j .
$$

因 $z_j/\binom b{j-1}$ 非增，再用反射，对 $2\le j\le b-1$ 有 $z_j\le(d-a/b)M_j$。两端为 $d$，$b=1$ 时只计一次。因此

$$
v_E\le \rho_b d-\eta_b a
\le \rho_b\ell-\eta_b t+\eta_b b\,2^b(v-v_E).\tag{6}
$$

最后一步用了 (5)、$d\le\ell$ 及 $\rho_b\ge\eta_b$。

### 2.2　把局部秩的分布也计入

令

$$
g_j=\frac{b-(2j-b)^2}{4},\quad
\gamma_E=2^{-b}\sum_j g_j z_j,\qquad
\gamma_b^*=\frac{\sum_j g_j M_j}{\sum_j M_j}.
$$

则 $\gamma_E\le\gamma_b^*v_E$。这是因为在左半边 $z_j/M_j$ 非增，而
$(g_j+g_{b+1-j})/2=(b-1-(2j-b-1)^2)/4$ 非减。将两边按 $j\leftrightarrow b+1-j$ 配成对，再用反向单调的协方差不等式即可。以上三个系数 $\rho_b,\eta_b,\gamma_b^*$ 只依赖 $b$。

## 3　消元后的有限不等式

设 $r>2b+2$，记 $A=\ell-n-p$，$B_X=2^{-r}b(X)$。取 $h$ 关于 $q\leftrightarrow r-q$ 对称，区间外为零，$|h|\le1$。写 $h_i(q)=h(q-i)$，$\Sigma_i=\langle C h_i\rangle$，$\lambda=\max h$。采用[中心区间手稿式 (7)](PROFILE.md)的后两条前缀条件，但把第一条换成

$$
h(q)\le0\quad(0\le q<b),\qquad
\sum_{q=b}^j e_q\binom{r-b+1}{q-b}h(q)\le0
\quad(b\le j\le\lfloor r/2\rfloor).
$$

这里 $e_q=1$，但当 $q=r/2$ 时取 $1/2$。则有

$$
\begin{aligned}
B_X/2-2^{-r}&\ge F+\lambda(f_4+f_5/2)\\
&\ge n(\Sigma_1-\Sigma_2)+\tfrac{s}{2}(\Sigma_0-\Sigma_1)
 +(A-v_E)\Sigma_1+\Sigma_3\\
&\hspace{25mm}+v_E\Sigma_1-\langle U^E h\rangle .
\end{aligned}\tag{7}
$$

$F=f_2+f_3$，$f_i$ 是第 $i$ 列最终维数之和除以 $2^r$。证明沿用该文式 (8)，只须将 $\langle Vh\rangle\le0$ 换成 $\langle Vh\rangle\le\langle U^E h\rangle$。事实上，由 (4) 及反射，
$R'_q/\binom{r-b}{q-b-1}$ 在 $b+1\le q\le r$ 非增。于是

$$
\frac{R_q'+R_{q+1}'}{\binom{r-b+1}{q-b}}
$$

在 $b\le q\le\lfloor r/2\rfloor$ 非增。分母是相邻两个分母之和，首项 $q=b$ 还可多出非负的 $R'_b$。分部求和后，前缀条件给出 $\langle R'h\rangle\le0$，证毕。

### 3.1　双段权重

固定 $0<x<u$，满足 $\overline\Phi(u)\le\overline\Phi(x)/2$，其中 $\overline\Phi$ 是标准正态的右尾，密度为 $\varphi$。置

$$
\lambda_*=\frac{\overline\Phi(u)}{\overline\Phi(x)-\overline\Phi(u)},\quad
L_1=2[(1+\lambda_*)\varphi(u)-\lambda_*\varphi(x)],\quad
L_2=2[(1+\lambda_*)u\varphi(u)-\lambda_* x\varphi(x)].
$$

在左半边 $0\le q\le\lfloor(r-x\sqrt r)/2\rfloor$，按 $\binom{r-b+1}{q-b}$ 加权，给前 $\lambda_* /(1+\lambda_*)$ 比例的质量取权重 $-1$，其余取 $\lambda_*$。跨越切点的一格取使总和为零的中间值。最左边 $q<b$ 取 $-1$。向右反射，未赋值处取零。由中心极限定理，记 $z=(r-2q)/\sqrt r$，则正半轴上从内到外的两个切点趋于 $x,u$。

若 $(b+1)L_1<6\varphi(0)$，则充分大的 $r$ 满足 (7) 所需全部前缀条件，且

$$
\begin{aligned}
\sqrt r\,\Sigma_i &\longrightarrow -(b+1)L_1,\qquad
r(\Sigma_0-\Sigma_i)\longrightarrow 2 i^2 L_2,\quad 0\le i\le3,\\
\langle U^E h\rangle &=v_E\Sigma_0+
                  \frac{2L_2}{r}\gamma_E+o(\ell/r).
\end{aligned}\tag{8}
$$

为说明这些极限，只需对[双段权重的计算](PROFILE.md)稍作补充。固定非负整数 $a,j$，$0\le j\le a$，二项式比值在 $|z|\le\log r$ 上有

$$
\frac{2^a\binom{r-a}{q-j}}{\binom rq}
=1+\frac{(a-2j)z}{\sqrt r}
 +\frac{((a-2j)^2-a)(z^2-1)}{2r}
 +O_{a,j}\!\left(\frac{1+|z|^3}{r^{3/2}}\right).
$$

这是 $2^a(q)_{\underline j}(r-q)_{\underline{a-j}}/(r)_{\underline a}$ 的展开，横线表示下降阶乘。对前缀中的 $\binom{r-b+1}{q-b}$，取相邻两项 $\binom{r-b}{q-b}+\binom{r-b}{q-b-1}$ 的平均比值，第二项还需平移一格。等价地，直接在上式中允许 $j=a+1$，将负长度的下降阶乘解释成 $(r-q)_{\underline{-1}}=1/(r-q+1)$。这一平均比值的一阶项为 $-(b+1)z/\sqrt r$。因左边前缀的加权和为零，$\sqrt r\,\Sigma_0$ 的极限就是 $(b+1)$ 乘 $\mathbb E[|z|h]$ 的极限，即 $-(b+1)L_1$。其余 $\Sigma_i$ 用固定平移的展开，$\mathbb E[(1-z^2)h]$ 的极限为 $L_2$。对 $U^E$ 则取 $a=b$，一次项由对称性抵消，留下所列的二次项。所有期望按 $q\sim\operatorname{Bin}(r,1/2)$ 计算，区间外各固定平移的尾概率比任何负次幂都小。

末两条前缀同样只须检查最后一项，因为在中心附近权重恒为零，对应差分的符号先非负后非正。按[前篇第 4 节](PROFILE.md)，右边的中心符号函数的归一化均值是 $-3\kappa+O(\kappa/r)$，$\sqrt r\,\kappa\to2\varphi(0)$。因此 $(b+1)L_1<6\varphi(0)$ 足够。第一条前缀由构造满足。

## 4　把局部数据代入极限

反设在 $B_X\le1$ 的序列上，沿某子列有 $A-v_E\le c n/\sqrt r$，$c$ 为某个固定正常数。由[中心区间手稿式 (2)、(4)](PROFILE.md)，$v-A=O(\sqrt r)$。因 $v\ge v_E$ 且 $n\ge r$，得到

$$
v-v_E=o(n),\qquad (A-v_E)/n\to0.
$$

按[一阶矩手稿](ASYMPTOTIC.md)，$\ell+3|p|\le3n+o(n)$。再取子列，使 $(p,\ell,v_E,t)/n$ 分别趋于 $P,L,V_0,T_0$。由 (3)、(6) 得到

$$
L\le3-3|P|,\quad V_0=L-1-P,\quad
T_0\ge V_0/2+2P_+,\quad
V_0\le\rho_b L-\eta_b T_0 .
$$

由 $s/2=m-p\ge(-p)_+$ 及第 2.2 节，

$$
\liminf\frac{3n+s/2-v_E-\gamma_E}{n}
\ \ge\ 4+P_+-L-\gamma_b^* V_0\ \ge\ D_b,
$$

其中对 $1\le b\le16$ 可取

$$
P_b=\left(\frac{2+\eta_b-3\rho_b}{4-3\rho_b}\right)_+,\qquad
D_b=1+4P_b-\gamma_b^*(2-4P_b).
$$

事实上，除了 $L\le3-3|P|$，还有

$$
L\le\frac{(1+\eta_b/2)(1+P)-2\eta_b P_+}{1+\eta_b/2-\rho_b}.
$$

在上述 $b$ 的范围内，$\gamma_b^*\ge0,\ 2\eta_b<\rho_b<1$。第二条上界关于 $P$ 的两段斜率均大于 1。将两个上界的较小者代入 $4+P_+-L-\gamma_b^*(L-1-P)$，负半轴和第二条上界有效的正半轴上函数递减；正半轴上第一条上界有效时递增。极小点在 $P_b$。

取 $u$ 满足 $\overline\Phi(u)=\overline\Phi(x)/2$，于是 $\lambda_*=1$。由 (8) 有 $\Sigma_1<0$。在 (7) 中用 $c n/\sqrt r$ 替换 $A-v_E$，并乘 $r/n$。只要 $L_2>0$，取极限就得到

$$
\frac12\ \ge\ 2L_2 D_b-c(b+1)L_1.\tag{9}
$$

这里 $s$ 若大于 $O(n)$，可先在正系数 $\Sigma_0-\Sigma_1$ 前把 $s/2$ 换成 $(-p)_+$。下表给出各组违反 (9) 的参数。

| $b$ | $D_b$ | $x$ | $c$ |
|---:|---:|---:|---:|
| 1 | $9/5$ | 0.80 | 3.67 |
| 2 | $9/5$ | 0.80 | 2.44 |
| 3 | $112/85$ | 0.63 | 1.15 |
| 4 | $112/85$ | 0.63 | 0.92 |
| 5 | $269/341$ | 0.34 | 0.32 |
| 6 | $256/341$ | 0.31 | 0.25 |
| 7 | $46/93$ | 0.37 | 0.07 |
| 8 | $46/93$ | 0.45 | 0.05 |

这就证明了 (1)。若 $n/r\to\infty$，则 (9) 左侧可换成 0。若 $F=o(1)$，则由 (7) 的第一行，左侧可换成 $\lambda_*/2$。两种情形都可统一使用左端 $\lambda_*/2$。固定 $x=1$，允许 $u$ 充分大，由 $\overline\Phi(u)\le\varphi(u)/u$ 得 $\lambda_*=O(\varphi(u)/u)$，$L_1\sim2\varphi(u)$，$L_2\sim2u\varphi(u)$。因所有 $b\le16$ 均有 $D_b>0$，对任意固定 $c$ 都能先选 $u$ 使 $(b+1)L_1<6\varphi(0)$ 且 (9) 右端严格超过 $\lambda_*/2$，再令 $r\to\infty$ 得到矛盾。$b=17$ 时此估计的 $D_b$ 已为负，论证在这里停止。

## 5　两个尾段给出的增长率

以下仍假设 $B_X\le1$。允许 $0\le b\le16$，其中 $b=0$ 表示 $E=0$，取 $v_E=\gamma_E=0$，$D_0=3$。此时 (7) 就是[中心区间手稿的有限不等式](PROFILE.md)，且 $3n+s/2\ge3n$，无须 (6)。写

$$
\delta=\frac{A-v_E}{n},\qquad H=\log\frac{n}{rF},\qquad J=\log\frac nr,
$$

$F=0$ 时暂取 $H=+\infty$。所有对数为自然对数。

**推论。** 若 $\delta\to0$ 且 $H\to\infty$，则 $F$ 最终为正，$H=o(r)$，并且

$$
\boxed{\displaystyle
\delta\sqrt r\ \ge\
\left(\frac{2D_b}{b+1}-o(1)\right)
\left(\sqrt{2H}+\sqrt{2J}\right).} \tag{10}
$$

这里 $H\to\infty$ 允许 $n/r$ 和 $1/F$ 的增长相互补偿。证明先取一个尾段，用它限制 $H$，再把正权重也移到尾段，以得到 $\sqrt{2J}$。

### 5.1　任意次线性偏移的计算

取任意 $a\to\infty$、$a=o(\sqrt r)$，令
$j=\lfloor(r-a\sqrt r)/2\rfloor$，$c_a=2^{-r}C_j$。记 $I_a$ 为 $[0,j]\cup[r-j,r]$ 的示性函数。在 $[0,r]$ 内取

$$
h^{(a)}=\lambda_a-(1+\lambda_a) I_a,
$$

区间外为零。用 $w_q=2^{-(r-b+1)}\binom{r-b+1}{q-b}$，令 $K=\sum_{q\le r/2}e_q w_q$，$K_a=\sum_{q\le j}w_q$，$\lambda_a=K_a/(K-K_a)$。这样第一个前缀的末项为零。有

$$
K=1/2+O(r^{-1/2}),\qquad
K_a\sim\frac{\sqrt r}{2a}c_a,\qquad
\sqrt r\,c_a=\exp\big(-(1+o(1))a^2/2\big).\tag{11}
$$

第一式来自对称二项分布的中心移动了固定格数，第三式来自 Stirling 公式，指数中的误差为 $O(1+a^4/r)$。第二式中，$w_j\sim c_a$，相邻比值 $w_{q-1}/w_q$ 在支撑内随 $q$ 非减，在 $j-L\sqrt r/a\le q\le j$ 上一致为 $1-(2+o(1))a/\sqrt r$，其中 $L$ 固定。用整段的几何级数上界和这段的几何级数下界，再令 $L\to\infty$ 即可。

以下记 $\Sigma_i^{(a)}=\langle C h^{(a)}_i\rangle$，其中 $h^{(a)}_i(q)=h^{(a)}(q-i)$。则

$$
\begin{aligned}
\Sigma_i^{(a)}&=-(b+1+o(1))c_a &&(0\le i\le3),\\
\Sigma_0^{(a)}-\Sigma_i^{(a)}&=(2i^2+o(1))a c_a/\sqrt r &&(1\le i\le3),\\
\langle U^E h^{(a)}\rangle-v_E\Sigma_0^{(a)}
&=(2\gamma_E+o(\ell))a c_a/\sqrt r. &&
\end{aligned}\tag{12}
$$

先证第一式的 $i=0$。写 $c_q'=2^{-r}C_q$。当 $b\ge1$ 时，$w$ 是 $\operatorname{Bin}(r-b+1,1/2)$ 平移 $b$ 格，$c'$ 则是同一分布平移独立的 $\operatorname{Bin}(b-1,1/2)$ 格。在 $j$ 附近任意固定格的前一分布质量均为 $(1+o(1))c_a$，所以
$K_a-\sum_{q\le j}c_q'=-(b+1+o(1))c_a/2$。$b=0$ 时由 $w_q=(c'_q+c'_{q-1})/2$ 同样成立。因 $K_a/\sqrt r=o(c_a)$，代入

$$
\Sigma_0^{(a)}=(1+\lambda_a)\left(K_a/K-2\sum_{q\le j}c_q'\right)
$$

即得所需。固定平移 $i$ 格使差值成为

$$
(1+\lambda_a)\sum_{k=1}^i(c'_{j+k}-c'_{j+1-k})+O_i(r^i2^{-r}).
$$

相邻比值给出每一差项为 $(2k-1)(2+o(1))a c_a/\sqrt r$，得到前两式。

最后取 $Y\sim\operatorname{Bin}(r-b,1/2)$。对 $0\le l\le b$，$Y+l$ 落在两个尾段的概率为

$$
\begin{aligned}
\Pr(Y\le j-l)+\Pr(Y\le j-b+l)
&=2\Pr(Y\le j)-b\Pr(Y=j)\\
&\quad+\big[l(l-1)+(b-l)(b-l-1)+o(1)\big]\frac{a c_a}{\sqrt r}.
\end{aligned}
$$

这是把 $\Pr(Y=j-k)/\Pr(Y=j)=1-(2k+o(1))a/\sqrt r$ 对固定个数的项求和。减去按 $l\sim\operatorname{Bin}(b,1/2)$ 的平均，方括号主项之差为 $-2g_l$。把概率换为 $h^{(a)}$ 的期望，再以 $2^{-b} z_l$ 加权即得 (12)。

因 $\lambda_a\sim c_a\sqrt r/a=o(1)$，$c_a=o(r^{-1/2})$，后两种前缀由第 3.1 节的符号论证成立。可能出现的 $\theta=0$ 处，两个平移都取正权重。

### 5.2　先让中心承担正权重

由第 4 节可知 $\delta\sqrt r\to\infty$。事实上，如有一个子列上 $\delta\sqrt r$ 有固定上界，则再取子列使 $n/r\to\infty$ 或 $n/r$ 有界而 $F\to0$，均与第 4 节矛盾。$b=0$ 时第 3.1、4 节同样适用，第一前缀用 $\binom{r+1}q$。

又因 $\delta\to0$，仍有 $v-v_E=o(n)$，故第 4 节的 $D_b$ 下界成立。取固定 $\epsilon>0$，令

$$
a=(1+\epsilon)\frac{b+1}{2D_b}\delta\sqrt r .
$$

在 (7) 中代入 (12)，用 $\ell=O(n)$，并同样在正系数前将 $s/2$ 换为 $(-p)_+$，得到

$$
F+\lambda_a(f_4+f_5/2)\ \ge\left(2D_b-(b+1)\frac{\delta\sqrt r}{a}+o(1)\right)\frac{n a c_a}{\sqrt r}.
$$

括号的极限严格为正。因 $n\ge r$，$\lambda_a=o(n a c_a/\sqrt r)$，故 $F$ 最终为正，(11) 给出 $H\le (1+o(1))a^2/2=o(r)$。再令 $\epsilon\downarrow0$，即得 (10) 去掉 $\sqrt{2J}$ 的版本。

### 5.3　将正权重移向第二个尾段

因 $0\le J\le H$，只需在 $J/H\to\xi>0$ 的子列证明 (10)。固定 $0<\epsilon<1/2$，取

$$
a=(1-\epsilon/2)\sqrt{2H},\qquad x=(1-\epsilon)\sqrt{2J}.
$$

则 $x/a$ 趋向 $(0,1)$ 中的数。按 (11) 有 $K_a=o(K_x)$。取

$$
h=-I_a+\lambda(I_x-I_a),\qquad
\lambda=\frac{K_a}{K_x-K_a}\sim\frac{x c_a}{a c_x}.
$$

第一前缀由构造满足。因 $\lambda\to0$，其余两种前缀仍可用第 3.1 节检查，所需 $\Sigma_i=o(r^{-1/2})$ 也可由下式直接看出。利用恒等式

$$
h=\frac{1+\lambda}{1+\lambda_a} h^{(a)}
-\frac{\lambda}{1+\lambda_x} h^{(x)},
$$

在 (12) 第一行右端将 $c_a$ 换成 $c_a(1-x/a)$，其余两行将 $a c_a$ 换成 $a c_a(1-x^2/a^2)$，即得 $h$ 的展开，误差阶不变。由 (11) 及两个切点的选择，

$$
F+\lambda/2=o(n a c_a/\sqrt r).
$$

确实，$F$ 除以右边尺度为 $e^{-H}/(a\sqrt r c_a)$，$\lambda$ 除以该尺度为 $O(e^{-J}/(a\sqrt r c_x))$，两者均趋于零。于是 (7) 给出

$$
o(1)\ \ge\ (2D_b+o(1))(1-x^2/a^2)
-(b+1+o(1))\frac{\delta\sqrt r}a(1-x/a).
$$

约去 $1-x/a$ 后令 $\epsilon\downarrow0$，得到 (10)。

## 6　逐格定位第二、三列的永久类

本节回到 $E=0$，不再假设 $\delta\to0$ 或 $H\to\infty$。写

$$
B_q=C_q+C_{q-1},\qquad
\mathcal D_q=\frac{
 n(C_{q+1}+C_{q-1}-C_{q+2}-C_{q-2})
 +\tfrac s2(2C_q-C_{q+1}-C_{q-1})
 +A(C_{q+1}+C_{q-1})+C_{q+3}+C_{q-3}
}{B_q}.
$$

**单格不等式。** 对任何 $r\ge2$、$0\le q<j\le\lfloor r/2\rfloor$ 有

$$
\boxed{\displaystyle
\frac{F_{2,q+2}+F_{3,q+1}}{B_q}
+\frac{F_{4,j+1}+F_{4,r-j+1}+F_{5,j}}{B_j}
\ge\mathcal D_j-\mathcal D_q .} \tag{13}
$$

特别地，$2j=r$ 时上式明确计入两份 $F_{4,j+1}$。这里没有假设 $B_X\le1$。

### 6.1　反射等式消去低端的非永久项

沿用[中心区间手稿第 1、3 节](PROFILE.md)的 $P_i$，写 $Q_2=P_2-C^+$，$Q_3=P_3$。定义

$$
L_q=Q_{2,q+2}+Q_{3,q+1},\quad
I_q=F_{2,q+2}+F_{3,q+1},\quad
J_q=F_{4,q+1}+F_{4,r-q+1}+F_{5,q}.
$$

在该文式 (1) 中取权重 $\mathbf1_{\{q\}}+\mathbf1_{\{r-q\}}$，若两点重合仍相加。由 $F_{5,q}=F_{5,r-q}$，得

$$
B_q\mathcal D_q=V_q+V_{q+1}-(L_q+L_{r-q})+J_q.\tag{14}
$$

$L_q-I_q$ 只有来自 $G,G^*,H,Z$ 的四项。两条 $d_5$ 对偶，$d_6,d_4$ 各自对偶，因此

$$
L_q-I_q=L_{r+1-q}-I_{r+1-q}.
$$

例如 $G_{q+2}$ 配对 $G^*_{r-q+2}$，$H_{q+2}$ 配对 $H_{r-q+3}$。这给出 $L_q\le I_q+L_{r+1-q}$。

另一方面，$Q_2/M$ 在正下标非增，$Q_3/C$ 非增，$M_i=rC_i-C_{i+1}$。由

$$
\begin{aligned}
\frac{M_{r-q+2}}{B_q}&=\frac{q(q-1)}{r-q+3},&
\frac{M_{r-q+3}}{B_q}&=\frac{q(q-1)(q-2)}{(r-q+2)(r-q+4)},\\
\frac{C_{r-q+1}}{B_q}&=\frac q{r+1},&
\frac{C_{r-q+2}}{B_q}&=\frac{q(q-1)}{(r+1)(r-q+2)}
\end{aligned}
$$

可知 $(L_{r-q}+L_{r+1-q})/B_q$ 在 $0\le q\le r/2$ 非减。越界的项从零开始。又 $M_{j+2}\ge M_{r-j+3}$，$C_{j+1}\ge C_{r-j+2}$，故 $L_j\ge L_{r+1-j}$。其中第一个比较可将左端除以 $B_j$ 写成
$(r-j+1)(r-j)(r-j-1)/((j+1)(j+3))$，与上列第二个式子比较。

于是

$$
\frac{L_q+L_{r-q}}{B_q}
\le\frac{I_q}{B_q}+\frac{L_{r+1-j}+L_{r-j}}{B_j}
\le\frac{I_q}{B_q}+\frac{L_j+L_{r-j}}{B_j}.
$$

利用 $(V_q+V_{q+1})/B_q$ 非增，将 (14) 在两点相减，略去 $-J_q/B_q$，即得 (13)。

这个推导还简化了一类有限证书。若 [PROFILE 式 (7)](PROFILE.md) 的第一种前缀满足且末项为零，则把每个正的 $e_j B_j h(j)$ 用此前的负项逐个抵消，按抵消量对 (13) 求和即可得到该文式 (8)，无须后两种前缀。注意这一简化只针对 $B_q$，不能直接搬到第 3 节消元后的权重。

### 6.2　逐格下界和两个增长率的联立限制

令 $0<t<u\le1/2$，记

$$
\lambda=\frac{1-t}t,\qquad
G(t)=\frac{\lambda}{1+\lambda}
\left[3(\lambda+\lambda^{-1})-(\lambda^2+\lambda^{-2})\right],\qquad
\mathcal I(t)=t\log(2t)+(1-t)\log(2-2t).
$$

以下再假设 $B_X\le1$ 且 $r\to\infty$。取 $q=\lfloor tr\rfloor$，$j=\lfloor ur\rfloor$。则

$$
\frac{I_q}{nB_q}+\frac{J_j}{nB_j}\ge G(u)-G(t)-o(1).\tag{15}
$$

事实上固定平移的二项式比值给出
$\mathcal D_q/n$ 的常数项为 $G(t)$ 中将 $3$ 替换为 $1+A/n$ 后的表达式，另有 $s/n$ 乘的项，其系数趋于 $-(\lambda-1)^2/[2(1+\lambda)]$。这个系数随 $t$ 严格递增，故取差后 $s/n$ 项可以整个略去，无须假设 $s/n$ 有界。$A/n$ 的系数趋于 $(\lambda^2+1)/(1+\lambda)$，随 $t$ 严格递减。再用 $A/n\le2+o(1)$ 得 (15)。

取 $u=1/2$，此时 $J_j\le 2^r$，$nB_j/2^r\to\infty$。由

$$
G(t)-G(1/2)=-\frac{(\lambda-1)(\lambda^3-2\lambda^2-1)}{\lambda(1+\lambda)}
$$

可知，若 $\lambda_0>1$ 为 $\lambda^3-2\lambda^2-1$ 的唯一正根，$t_0=1/(1+\lambda_0)\simeq0.311957055$，则每个固定 $0<t<t_0$ 都有

$$
\liminf\frac{F_{2,\lfloor tr\rfloor+2}+F_{3,\lfloor tr\rfloor+1}}
{n\binom r{\lfloor tr\rfloor}}
\ \ge\ \frac{G(1/2)-G(t)}{1-t}>0 .
$$

因此 $F>0$ 最终成立。由 Stirling 公式，$2^{-r}B_q=\exp[-r\mathcal I(t)+o(r)]$，让 $t\uparrow t_0$ 得到

$$
\boxed{\displaystyle \limsup\frac1r\log\frac n{rF}\ \le\
\mathcal I(t_0)<0.07249 .}\tag{16}
$$

还可同时利用两个增长率。沿任意使 $H/r\to h$、$J/r\to j_0$ 的子列，$0\le j_0\le h\le\mathcal I(t_0)$。若 $\mathcal I(t)<h$ 且 $\mathcal I(u)<j_0$，则 (15) 左边两项都趋于零，故 $G(t)\ge G(u)$。第二个条件也可替换成 $u=1/2$。令 $\tau$ 为 $\mathcal I$ 在 $(0,1/2]$ 上的反函数。对 $h>j_0$，令 $t\downarrow\tau(h)$、$u\downarrow\tau(j_0)$，若 $j_0=0$ 则保持 $u=1/2$。由连续性得到

$$
G(\tau(h))\ge G(\tau(j_0)).
$$

$h=j_0$ 时显然也成立。并且 $G$ 在 $[\tau(j_0),1/2]$ 非增，这与[中心区间手稿第 5.2 节](PROFILE.md)给出的 $j_0<0.02719$ 一致。

[gap_check.py](gap_check.py) 用有理数复核 (2) 的递推、低秩矩阵消元与收缩、局部峰值系数、表中全部严格不等式、双尾测试、单格比较和熵常数。极限推导仍须数学审阅。
