# 四次 K3 的标点对应对所有正次数光滑截面都整

*研究补稿。保留[四次曲面篇](quartic.md)的几何假设。本章只处理从无序点对映射出发的构造、迹和分裂。小次数时任意非零迹对应是否来自这一构造，是另一个问题。*

## 1　结论

设 $T\subset\mathbf P^3$ 是光滑四次曲面，$\operatorname{Pic}(T)=\mathbf Zh$。令 $M=T^{[2]}$，$2\epsilon$ 为 Hilbert–Chow 例外除子，$A$ 由 $h$ 诱导，$L=A-\epsilon$。按[几何实例第 2 节](geometry.md)，用一般非退化交替形式 $\lambda$ 给出光滑 Plücker 截面 $j:X\hookrightarrow M$。固定 $T$ 上的非零二形式 $\eta$，记相应的辛形式为 $\sigma$，$\omega=j^*\sigma$。取

$$
N\ge2,\qquad m\ge1,\qquad H=NA-\epsilon,\qquad
r=4N-1,\qquad n=mr,\qquad i:S_m\hookrightarrow X,\quad S_m\in|mH|.
$$

对任一像为三维的有理映射 $f:X\dashrightarrow M$，在一般点写 $f(x)=\{u,v\}$。由[四次曲面篇第 4 节](quartic.md)，$f^*\sigma=n_f\omega$，且 $n_f$ 是非零整数。其证明只用 $X,M,f$，与 $N,m$ 及截面无关。记

$$
C_u=\overline{\{\{u,z\}:z\ne u,\ \lambda(u,z)=0,\ z\in T\}}\subset X.
$$

**定理 U。** 对所有上述 $N,m,f$，若 $S_m$ 光滑，则

$$
(\Gamma_f)_{\bar x}=(C_u\cap S_m)\ \sqcup\ (C_v\cap S_m)
\tag{U1}
$$

给出双支配的**一条整对应**，其第一投影的几何泛纤维有 $2n$ 个不同点，并且

$$
\deg(\Gamma_f/X)=2m(4N-1),\qquad
\Gamma_f^*i^*\omega=m(4N-2)n_f\,\omega .
\tag{U2}
$$

更精确地，令 $P_f$ 为给 $f$ 的一般值标记其中一点得到的双覆盖，令 $\mathcal D_m$ 为 $S_m$ 上的标点双覆盖。二者都向 $T$ 映出标记点。则

$$
\mathbf C(P_f)\otimes_{\mathbf C(T)}\mathbf C(\mathcal D_m)
\simeq\mathbf C(\Gamma_f)
\tag{U3}
$$

是域。结论也适用于整、正规且至多有典范奇点的 $S_m$。

当 $m=1$ 且 $4N-1$ 是素数时，对 $S_1$ 只需假设整，甚至不要求正规。特别地，这处理了 $N=2,m=1$ 的七点情形。第 6 节说明去掉整性和放宽其他次数的奇点条件分别会遇到什么问题。

对光滑 $S_m$，定理 U 去掉了[四次曲面篇第 3 节反向构造](quartic.md)中的下界 $m>2(8N-2)-6$。对某个给定的 $m$，只要已用其他方法证明极小对应有 (U1) 的形状，就可以应用此处的整性与原文的正向恢复。这里不给没有形状定理的次数断言极小性。

## 2　两个标点覆盖

记

$$
\widetilde M=\operatorname{Bl}_\Delta(T\times T),\quad
\mathcal D=\widetilde M\times_M X,\quad a:\mathcal D\to X,\quad
b,c:\mathcal D\to T.
$$

$b,c$ 分别取第一个点和第二个点，在例外除子上取共同的支撑点。写 $\mathcal D_m=a^{-1}(S_m)$，限制映射带下标 $m$。$a$ 是有限平坦双覆盖，交换两点的对合记为 $\tau$。由[几何实例第 2 节](geometry.md)，$b$ 平坦且一般纤维是光滑整平面四次曲线

$$
J_u=T\cap\mathbf P(u^{\perp_\lambda}).
$$

**引理 U1。** 若 $S_m$ 整且正规，或 $S_m$ 整且 $m$ 为奇数，则 $\mathcal D_m$ 整，$b_m$ 的泛次数为 $n$。

**证明。** $S_m$ 与分歧曲面 $2\epsilon|_X$ 的类不同，故双覆盖在泛点可分且无分歧。有限平坦性说明只要泛纤维为域，整个 $\mathcal D_m$ 就整。正规时，[几何实例第 2 节](geometry.md)的消没
$H^0(S_m,\mathcal O_{S_m}(\epsilon))=0$
只用到 $X$ 上的消没及 Cartier 除子的限制列。分歧截面若有有理平方根，它在正规簇上必为正则截面，矛盾。

对奇数 $m$ 有另一种证明。写 $h_1,h_2$ 为从两因子拉回的类，$E$ 为吹起的例外除子。$\mathcal D$ 是 $\widetilde M$ 上的光滑充足除子，充足性来自有限态射拉回 $L$。由整弱 Lefschetz、吹起公式和 $H^1(T,\mathbf Z)=0$，

$$
\operatorname{Pic}(\mathcal D)
=\mathbf Zh_1\oplus\mathbf Zh_2\oplus\mathbf ZE,\qquad
[\mathcal D_m]=m\big(N(h_1+h_2)-E\big).
$$

这里 $H^1(\mathcal D,\mathcal O)=0$，而 $H^2$ 的整同构保持 Hodge 分解，所以确实得到 Picard 群的等式。若双覆盖分裂，则 $\mathcal D_m=F+\tau F$，两支在泛点重数一。右侧的 $E$ 系数为偶数，与 $-m$ 矛盾。最后 $H\cdot C_u=r$，故 $b_m$ 占优且泛次数为 $n$。$\square$

**引理 U2。** $P_f$ 整，记其到 $X$ 的映射为 $p$，到 $T$ 的标记映射为 $u$，交换标记的对合为 $\jmath$，另一个点给出 $v=u\circ\jmath$。两个映射 $u,v$ 都占优。若 $W$ 是光滑射影整曲面，且有占优有理映射

$$
P_f\dashrightarrow W\xrightarrow{\ \rho\ } T
$$

复合为 $u$，则 $p_g(W)=1$。此处 $\rho$ 也可为有理映射。

**证明。** 由[几何实例第 2 节](geometry.md)，$X$ 不占优有理映到正几何亏格曲面。故 $f$ 的像不可能是支配 $T$ 的例外除子。若双覆盖分裂，则 $u,v$ 各自由 $X$ 上的有理映射给出，像都至多一维，与 $\dim f(X)=3$ 矛盾。若 $u$ 不占优，$v$ 也不占优，同样矛盾。

记第一条有理映射为 $w$。在 $P_f$ 的一般点，$du,dv$ 的核线不同，因为 $(u,v)$ 的像三维。$\rho$ 泛有限且可分，故 $dw,d(w\circ\jmath)$ 的核线也不同。对任意非零二形式 $\xi\in H^{2,0}(W)$，$w^*\xi$ 与 $\jmath^*w^*\xi$ 在一般点有不同的核，故和非零。由

$$
p^*p_*w^*\xi=w^*\xi+\jmath^*w^*\xi
$$

知 $p_*w^*$ 单射。$h^{2,0}(X)=1$ 给出 $p_g(W)\le1$，而 $\rho^*\eta\ne0$ 给出反向不等式。这也解释了[有限覆盖篇第 3 节](families.md)中双覆盖判据在这里的用法，论证不要求 $u$ 的几何泛纤维整。$\square$

## 3　光滑截面上的几何泛点

本节及下一节先假设 $S_m$ 光滑，或整、正规且至多有典范奇点。记 $U=\mathbf C(T)$、$F=\mathbf C(\mathcal D_m)$、$R_f=\mathbf C(P_f)$。$R_f\otimes_U F$ 是有限可分 $R_f$ 代数。每个次数为 $s$ 的域因子给出 $P_f\times_T\mathcal D_m$ 的一个支配 $P_f$ 的分量。将它映入 $X\times S_m$，取约化闭包 $\Gamma$。它也支配 $S_m$，因为相应函数域包含 $F$。

在第一投影的几何泛点，$C_u$ 和 $C_v$ 上各有 $s$ 个点。事实上，标记点在 $T$ 上是泛点，故 $b_m$ 的一般纤维是 $n$ 个不同点。对每个标记，点及其标记能相互恢复。两组点不会相交，因为交点只能是 $\{u,v\}=f(x)$，而 $f$ 的三维像不在 $S_m$ 内。所以这里的联合像保留全部标记信息，映到 $\Gamma$ 的次数为一，$\deg(\Gamma/X)=2s$。不同域因子给出不交的泛点集，所有 $s$ 之和为 $n$。

由[几何实例式 (G10)](geometry.md)，这一整分量给出的 $2s$ 点满足 $\mathrm{CB}(m)$。即 $H$ 嵌入中的 $m$ 次式不能仅在其中一点非零。正规且至多有典范奇点时，先将 $\Gamma$ 的第二坐标提升至 $S_m$ 的解消。由于 $S_m$ 是 Cartier 除子，$K_{S_m}=(mH+L)|_{S_m}$。由典范奇点的非负差异，所有这些典范截面都拉回为解消上的正则二形式。一般点避开奇异集，再用无基点的 $L$ 截面相乘，仍得同样的 $\mathrm{CB}(m)$。同理，以下也可直接使用 $mH+L$ 的环境截面。

## 4　在一条标点曲线上分离私有点

令 $B_u=\mathcal O_{J_u}(Nh-u)$，次数 $r=4N-1$。把 $T$ 用 $|Nh|$ 嵌入，记像点为 $\nu_N(z)$。$H$ 的 Plücker 坐标在标点曲线上由

$$
\nu_N(u)\wedge\nu_N(z)
$$

给出。消去在 $z=u$ 处的公共零点后，所得为完整的 $|B_u|$。确实，对交替双线性形式固定第一个变量 $\nu_N(u)$ 得到所有在该点为零的线性式。平面上的 $N$ 次式满射到 $J_u$ 上的相应截面，这由平面四次曲线的理想层正合列给出。又因 $\deg B_u\ge7=2g(J_u)+1$，这个线性系很充足，故 $J_u\simeq C_u$。

令 $\alpha_v$ 为所有过 $\nu_N(v)$ 的射影直线在 Plücker 空间中形成的线性空间。过 $\alpha_v$ 的超平面包含 $C_v$。其在 $C_u$ 上的限制恰为

$$
H^0(J_u,B_u(-Z)),\qquad
Z=\begin{cases}
v& v\in J_u,\\
0& v\notin J_u.
\end{cases}
\tag{U4}
$$

因为在 $\nu_N(v)$ 上收缩为零的交替形式，和 $\nu_N(u)$ 收缩后恰给出同时消去这两个点的线性式。若 $v\notin J_u$，它不在该平面上，可用平面方程乘以 $N-1$ 次式来调整在 $v$ 的值。

**正规生成的核验。** 对光滑亏格三曲线上的任一线丛 $B$，若 $\deg B=r\ge7$，则所有 $H^0(B^m)$ 都由一次截面的乘积张成。取一般有效除子 $D$，次数 $r-4\ge3$。有 $H^1(D)=0$，且 $B(-D)$ 为无基点的非特殊次数四铅笔。事实上，次数至少三的 Abel 映射满射，故 $D$ 和 $B(-D)$ 各自一般。次数四线丛特殊只可能等于典范丛，非特殊但有基点则必形如 $K+p-q$，后者在三维 Picard 簇中至多二维。由无基点铅笔的评价正合列，$H^1(D)=0$ 给

$$
H^0(B(-D))\otimes H^0(B)\twoheadrightarrow H^0(B^2(-D)).
$$

$H^1(B(-D))=0$ 又使 $H^0(B)$ 满射到 $D$ 上，故乘积也给出 $B^2$ 在 $D$ 上的全部值，二次乘法满射。对于 $j\ge2$，在 $H^0(B)$ 中取无基点的二元子空间，利用 $H^1(B^{j-1})=0$ 及同样的正合列，知 $H^0(B)\otimes H^0(B^j)\to H^0(B^{j+1})$ 满射。

由正规生成及 (U4)，消去 $C_v$ 的 $m$ 次式在 $C_u$ 上至少包含

$$
H^0(J_u,B_u^m(-Z)).
$$

若 $Z=v$，选 $H^0(B_u)$ 的基，使仅有一个基向量在 $v$ 非零。一个在 $v$ 为零的 $m$ 次截面展开为基向量的乘积时，该向量的纯 $m$ 次幂系数必为零。因此每项都能把一个因子按 (U4) 提升，其余因子任意提升。

设 $Q$ 为上述一个域因子在 $C_u$ 上给出的 $s$ 个点，全部避开 $Z$。若上述截面在 $Q$ 上评价满射，就能分离 $2s$ 个点中的一个，矛盾。由评价列及 Serre 对偶得

$$
H^0(J_u,K_{J_u}\otimes B_u^{-m}(Z+Q))\ne0,\qquad
s\ge mr-4-\deg Z\ge n-5 .
\tag{U5}
$$

当 $n>10$ 时，每个因子都有 $s>n/2$，故只有一个。对 $N\ge2,m\ge1$，剩下的唯一情形为 $N=2,m=1$。

**七点情形。** 在 $C_u$ 上，$L$ 给出从 $u$ 投影的三次映射 $|h-u|:J_u\to\mathbf P^1$。$C_u\cap S_1$ 的七点在该投影下两两不同。事实上，$\mathcal D_1$ 整，故七点受 $\mathbf C(T)$ 上的 Galois 群传递置换。具有相同投影的等价类大小相等，必须整除七，又至多为三，故只能为一。这个结论在扩域后仍然成立。

若分裂，取一个 $s\le3$ 的因子。$Q$ 被 $H$ 的超平面分离。否则由 Serre 对偶，$\mathcal O_{J_u}(u+Q-h)$ 有非零截面，因次数非正，必有 $s=3$ 且 $u+Q\sim h$。于是三点在 $|h-u|$ 下同像，矛盾。

在 $L$ 所用的原始 Plücker 空间中，取含过 $v$ 的全部直线所构成的线性空间的超平面。其在 $C_u$ 上的截面可以选为非零，因为过 $u$ 的直线不全经过 $v$。这样的截面在 $Q$ 中至多消去一个点，因为它来自三次投影的目标上的一次式。若 $s\ge2$，取一个未消去的点，再乘一个 $H$ 截面分离该点。所得 $H+L$ 截面只在 $2s$ 点中的这一个点非零，违反第 3 节的典范截面条件。若 $s=1$，仅由 $H$ 很充足已得矛盾。

于是所有次数都只有一个域因子。由[几何实例第 3 节](geometry.md)的整条纤维迹计算，

$$
(b_m)_*a_m^*i^*\omega=m(4N-2)\eta,\qquad
p_*u^*\eta=f^*\sigma .
$$

沿两步逐支求和得到 (U2)，第 3 节的泛单射性给出 (U3)。定理 U 对光滑截面及至多有典范奇点的正规截面的主张得证。$\square$

## 5　附节。整截面的逐分量迹和两个整除条件

本节另作假设。$S_m$ 只要求整，另假设 $\mathcal D_m$ 整。引理 U1 说明在 $m$ 奇或 $S_m$ 正规时，后一条自动成立。此处不对 $S_m$ 使用典范截面的 Cayley–Bacharach 性质。对奇异 $S_m$，$\Gamma^*i^*\omega$ 的含义是在 $\Gamma$ 的解消上沿第二坐标到 $X$ 拉回 $\omega$，再沿第一坐标取迹。

沿用 $U,F,R_f$。第 3 节的第一段仍然适用。取 $F/U$ 的正规闭包 $\widetilde F\subset\overline{R_f}$，令 $G=\operatorname{Gal}(\widetilde F/U)$。$G$ 在 $n$ 元集合 $\Omega=\operatorname{Hom}_U(F,\widetilde F)$ 上忠实且传递。选定 $R_f\otimes_U F$ 的一个 $s$ 次域因子，它对应于 $\Omega$ 中一个在 $\operatorname{Gal}(\overline{R_f}/R_f)$ 下传递的 $s$ 元子集 $\Sigma$。记

$$
b_\Sigma=|G\cdot\Sigma|,\qquad e_\Sigma=\frac{r}{\gcd(r,s)} .
$$

**命题 U3。** 相应的双支配整对应 $\Gamma_\Sigma$ 满足

$$
\deg(\Gamma_\Sigma/X)=2s,\qquad
\Gamma_\Sigma^*i^*\omega=\frac{s(r-1)}r\,n_f\omega .
\tag{U6}
$$

每个因子单独给出非零迹，并且

$$
e_\Sigma\mid n_f,\qquad e_\Sigma^2\mid b_\Sigma .
\tag{U7}
$$

**证明。** 令 $G_\Sigma$ 为集合稳定子，$U_\Sigma=\widetilde F^{G_\Sigma}$。由于 $\operatorname{Gal}(\overline{R_f}/R_f)$ 的限制保持 $\Sigma$，故 $U_\Sigma\subset R_f$。取该域的光滑射影模型 $W$，得到

$$
P_f\dashrightarrow W\xrightarrow{\rho}T,\qquad\deg\rho=b_\Sigma .
$$

可解消至 $\rho$ 为态射。由引理 U2，$H^{2,0}(W)=\mathbf C\rho^*\eta$。

在 $W$ 上，$\Sigma$ 给出有 $s$ 个分支的对应，先取 $\mathcal D_m$ 上选中的点，再用 $c_m$ 映到 $T$，记由此得到的算子为 $\Psi^*$。具体可在 $W\times_T\mathcal D_m$ 的泛纤维取 $\Sigma$ 的分支并。它因 $G_\Sigma$ 不变而下降，在闭包的各分量上解消并推拉。因此 $\Psi^*$ 是整代数对应的算子，在 $\widetilde F$ 上有

$$
\Psi^*\eta=\sum_{\alpha\in\Sigma}\alpha(c_m^*\eta)
=\lambda_\Sigma\,\rho^*\eta .
\tag{U8}
$$

这里是在函数域的绝对二次微分上书写等式。对 $G$ 的所有元素平均，由传递性每个点出现的比例是 $s/n$，故

$$
\lambda_\Sigma\,\eta
=\frac{s}{n}(b_m)_*c_m^*\eta
=\frac{s}{n}\big(m(4N-2)-n\big)\eta
=-\frac{s}{r}\eta .
\tag{U9}
$$

其中第二步用到 $a_m^*i^*\omega=b_m^*\eta+c_m^*\eta$ 和[几何实例第 3 节](geometry.md)的基本类计算。这一计算只涉及在 $\mathcal D$ 中取 Cartier 除子 $\mathcal D_m$ 的类，故对这里的奇异整截面也成立。

将 (U8) 拉回 $P_f$，加上每个点对的第一个标记给出的 $s\,u^*\eta$，再由 $p$ 推至 $X$，即得 (U6)。该算子作用在 $H^2(X,\mathbf Z)$ 的自由商上是整算子，理由是沿 $\Gamma_\Sigma$ 解消后的两个到 $X$ 的态射作整上同调推拉。它在 $\omega$ 上的有理特征值必为整数，这证明第一条整除性。

再记
$\mathbb T_T=h^\perp\subset H^2(T,\mathbf Z)$。
由 (U8)–(U9)，

$$
\Psi^*|_{\mathbb T_T}
=-\frac{s}{r}\,\rho^*|_{\mathbb T_T}
\quad \text{在有理上同调中成立。}
\tag{U10}
$$

事实上，移项后这个有理 Hodge 映射在 $(2,0)$ 及其共轭上为零。其像只有 $(1,1)$ 型，而 $\mathbb T_{T,\mathbf Q}$ 由极化半单性及 Lefschetz $(1,1)$ 定理没有这样的非零商。$\Psi^*$ 整，故 $\rho^*\mathbb T_T$ 在 $H^2(W,\mathbf Z)$ 的自由商中可被 $e_\Sigma$ 整除。因而对任意 $x,y\in\mathbb T_T$，

$$
e_\Sigma^2\mid
\int_W\rho^*x\,\rho^*y
=b_\Sigma\int_Txy .
$$

$e_\Sigma$ 是奇数。对任一奇素数 $\ell$，$H^2(T,\mathbf Z_\ell)$ 因 Poincaré 对偶为自对偶格，且 $h^2=4$ 为单位，所以正交补 $\mathbb T_T\otimes\mathbf Z_\ell$ 也自对偶。故交数不全被 $\ell$ 整除。逐素数即得第二条整除性。$\square$

**推论。** 若 $m=1$，下列任一条件保证任意整 $S_1$ 都满足 (U1)–(U3)。

- $\gcd(n_f,r)=1$。
- $r$ 是素数。

第一种情形中，(U7) 迫使 $r\mid s$，而 $n=r$。第二种情形中，假设 $0<s<r$，则 $e_\Sigma=r$。但 $b_\Sigma$ 整除 $|G|$，后者整除 $r!$，与 $r^2\mid b_\Sigma$ 矛盾。这证明定理 U 的最后一项。$\square$

**另一个只看单值群的判据。** 若 $\mathbf Q[\Omega]$ 中系数和为零的子空间在 $G$ 下不可约，则 (U3) 对本节假设下的 $S_m$ 成立。事实上，若 $\Sigma$ 非空且真，其各共轭示性向量之差张成该子空间。由 (U8)，将坐标基向量送到 $\alpha(c_m^*\eta)$ 的线性映射消去所有这些差，故各 $\alpha(c_m^*\eta)$ 相等。由 (U9) 得

$$
c_m^*\eta=-\tfrac1r\,b_m^*\eta
$$

在 $\mathcal D_m$ 上成立。交换两标记后再代入，便有 $1=1/r^2$，矛盾。素数 $n$ 的情形也可如此看出，因为 $G$ 含一个 $n$ 循环，它在系数和为零的子空间上的特征多项式是不可约的第 $n$ 个分圆多项式。

## 6　附节。两个边界例子

**七点情形若允许可约截面。** $N=2,m=1$ 时 $H=A+L$。取一般 $S_A\in|A|$ 和 $S_L\in|L|$，则 $S_A+S_L\in|H|$。在一般标点曲线上，两部分分别给出四点和三点。两组在函数域上已经分开，故不能再有 (U1) 所说的单一整对应。另一方面，上一节证明任何整 $S_1$ 都没有这种问题，包括非正规整截面。

**偶数 $m$ 时整截面也可能分裂。** 写 $m=2k$，$k\ge1$。在 $\mathcal D$ 上取 $|a^*(kH)|$ 的一般成员 $F_0$。这是无基点的充足线性系，故一般成员光滑且整。由标点双覆盖的直和分解，它的截面空间有两个特征部分

$$
H^0(X,kH),\qquad H^0(X,kH-\epsilon).
$$

两个空间都非零，因为 $kH-\epsilon=(k(N-1)-1)A+(k+1)L$ 无基点。故一般 $F_0\ne\tau F_0$。取定义截面与其对合像的乘积，下降得到 $S_m\in|mH|$，并且

$$
a^*S_m=F_0+\tau F_0 .
$$

$S_m$ 的支集是整除子 $F_0$ 在有限映射下的像。拉回两支重数均为一，所以 $S_m$ 约化，因而整。由引理 U1 它必不正规。两支各以 $kr$ 的次数支配 $T$。取 $f=j$，此时 $P_f=\mathcal D$，而 $b:\mathcal D\to T$ 几何泛纤维整。故沿 $b$ 基变换后这两支仍分别给出整分量，在一般点的标记恢复又说明它们的联合像不同。这给出整而非正规截面上确实分裂的例子，说明第 5 节不能删去 $\mathcal D_m$ 整的假设。
