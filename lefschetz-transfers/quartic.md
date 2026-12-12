# 四次 K3 例的极小对应、迹的整数倍与次数间隔

*研究手稿。依赖[几何实例](geometry.md)中的命题 G 及其证明。下面的分类、次数间隔与刚性推论为本文推导，尚未经同行审阅。*

## 1　主张

沿用命题 G 的几何条件。$T\subset\mathbf P^3$ 为光滑四次曲面，$\operatorname{Pic}(T)=\mathbf Zh$，$M=T^{[2]}$，$2\epsilon$ 为例外除子，$A$ 由 $h$ 诱导，$L=A-\epsilon$。取一般非退化交替形式 $\lambda$ 定义的光滑 Plücker 截面 $j:X\hookrightarrow M$，记辛形式为 $\sigma$，$\omega=j^*\sigma$。取 $H=NA-\epsilon$，$N\ge2$，以及任意光滑 $i:S_m\hookrightarrow X$，$S_m\in|mH|$。记

$$
D=8N-2,\qquad E=12N-6,\qquad c_0=4N-2 .
$$

本章用 $D$ 表示最低曲线次数。[几何实例](geometry.md)中的标记双覆盖在这里记为 $\mathcal D\to X$，其在 $S_m$ 上的限制记为 $\mathcal D_m\to S_m$。对应均指实际的整子簇。令 $\Gamma\subset X\times S_m$ 双支配，$\dim\Gamma=3$，第一投影次数为 $d$。

**定理 Q。** 取任意整数 $b$ 满足

$$
D\le b\le E-1,\qquad m\ge b^2+b-2.
$$

则所有满足

$$
\Gamma^*i^*\omega\ne0,\qquad d<(b+1)(m-b+2)
\tag{Q1}
$$

的对应都恰好有 $d=Dm$。这些对应与像为三维的有理映射 $f:X\dashrightarrow M$ 一一对应。若在一般点写 $f(x)=\{u,v\}$，则

$$
(\Gamma_f)_x=(C_u\cap S_m)\ \sqcup\ (C_v\cap S_m),\qquad
C_u=\overline{\{\{u,z\}\mid z\ne u,\ \lambda(u,z)=0\}} .
\tag{Q2}
$$

每个这样的 $f$ 都有一个非零整数 $n_f$，满足

$$
f^*\sigma=n_f\omega,\qquad
\Gamma_f^*i^*\omega=mc_0 n_f\,\omega .
\tag{Q3}
$$

整数性只用到 $\operatorname{Pic}(T)=\mathbf Zh$，不要求超越 Hodge 结构的自同态域为 $\mathbf Q$。若 $f$ 是态射，或其像正规且至多有典范奇点，则 $f$ 只有 $j$ 和 $\iota\circ j$ 两种可能，其中 $\iota$ 是四次曲面的剩余对合。对应的整数分别为 $1$ 和 $-1$。一般有理映射的情形保留在分类中，没有假定其像具有良好奇点。

**数例。** $N=2$ 时最低次数是 $14m$，相应迹是 $6m$ 的非零整倍数。以下是定理适用的四个区间，右端一律取严格不等式。

| $b$ | 充分的 $m$ 下界 | 满足下式的非零迹对应全部具有最低次数 |
|---:|---:|---:|
| 14 | 208 | $d<15(m-12)$ |
| 15 | 238 | $d<16(m-13)$ |
| 16 | 270 | $d<17(m-14)$ |
| 17 | 304 | $d<18(m-15)$ |

例如 $m=208$ 时最低次数为 $2912$，对应的迹为 $1248 n_f$ 倍。所有次数介于 $2913$ 与 $2939$ 之间的整对应都不能给非零迹。此处没有声称次数 $2940$ 可以达到。

## 2　先确定曲线，再确定无序对

**从点到曲线。** (Q1) 的次数界比 $bm$ 略大。为此重新核对[几何实例第 6.2 节](geometry.md)的估计。一般纤维的点集满足 $\mathrm{CB}(m)$，因为 $\ker\omega$ 的一般叶不代数可积，所以可以在该方向上消掉所有全纯二形式的迹，见式 (G10)。若过点的约化曲线删去冗余分量后次数为 $t\le m$，同章式 (G12) 给出

$$
d\ge t(m-t+3),
$$

且每个次数 $s$ 的分量至少有 $s(m-t+3)$ 个点只落在该分量上。

平面中的最低曲线次数不超过 $\lceil m/2\rceil$，因为 $m>8(b+1)$ 且 $d<(b+1)m$，可作维数计数。在此区间 $t(m-t+3)$ 递增，故 (Q1) 强迫 $t\le b$。向高维归纳时，用[点集引理的双锥构造](slope.md)先得到 $t\le b^2$。在 $[b+1,b^2]$ 上比较凹函数的两个端点，

$$
b^2(m-b^2+3)-(b+1)(m-b+2)
=(b^2-b-1)(m-b^2-b+2)\ge0.
$$

故仍有 $t\le b$。每个分量上的独占点数超过 $sb$ 也超过 $3s$。由 Bézout 和[几何实例第 6.1 节](geometry.md)给出的三次方程，这条最小曲线唯一且位于 $X$ 内。几何泛纤维的点受 Galois 群传递置换，故曲线下降后的闭包是整四维簇 $Z\subset X\times X$。若第二投影只扫过 $S_m$，则在 $S_m$ 上移动的一般整曲线 $C$ 满足 $s=H\cdot C\le b$ 以及

$$
ms\le K_{S_m}\cdot C\le2p_a(C)-2\le s(s-3),
$$

矛盾。于是 $Z$ 双支配。截面切去一份 $\Gamma$ 后，第一投影剩余次数至多 $t(t-3)\le b(b-3)<m+2$。由 (G10)，其余分量不可能双支配。这些分量在二形式上作用为零，故

$$
\Gamma^*i^*\omega=mZ^*(H\cup\omega)\ne0 .
\tag{Q4}
$$

**从曲线到点对。** 对 $Z$ 几何泛纤维任一分量的一般成员 $C$，采用[几何实例第 7 节](geometry.md)的整数

$$
k=A\cdot C/4,\qquad k'=(4L-A)\cdot C/4,\qquad
H\cdot C=(4N-3)k+k'.
\tag{Q5}
$$

两者均为正，且各几何分量的 $(k,k')$ 相同。若几何泛纤维整，非零作用迫使 Hilbert 参数像至少三维，否则得到 $X$ 到带全纯二形式曲面的占优有理映射。应用命题 G 证明中第 4.1–4.2 节的分类，分别考察 $C$ 与 $\iota(C)$，便有 $k,k'\ge3$，故 $t\ge12N-6=E$，不合 $t\le b$。

若有至少两个分量而 $k\ge2$，则 $t\ge2(8N-5)>E-1$。因此 $k=1$，每个分量必是 $C_u$，次数为 $4N-1$。三个分量的总次数至少为 $12N-3>E-1$，所以恰有两个。一般纤维形如 $C_u\cup C_v$，$t=D$。

每个分量的固定点可唯一恢复。事实上，$C_u$ 中的一般点对都有一个固定的 $u$，另一个点在整平面四次曲线上变化。这个恢复与 Galois 作用相容，因而得到定义在 $\mathbf C(X)$ 上的无序对，亦即有理映射 $f:X\dashrightarrow M$。两支参数均支配 $T$，因为各分量给出的族扫过 $X$。这是从对应得到映射的唯一方式。

## 3　从映射恢复整对应

先从上节构造出的 $f$ 出发。对一般的 $u$，$\mathcal D_m\to T$ 在 $u$ 上的纤维即 $S_m\cap C_u$，标记为 $u$。该纤维有 $m(4N-1)$ 个相异点，因为这个映射占优且泛有限，底域特征为零。任何第一投影占优的截面分量上的第二坐标 $z$ 都使得 $(u,z)$ 或 $(v,z)$ 落在 $\mathcal D_m$ 上。由于标记点是 $T$ 的泛点，而 $\mathcal D_m\to S_m$ 有限，$z$ 也是 $S_m$ 的泛点。故 (Q4) 中的余项没有任何第一投影占优的分量，$d=Dm$。若两组点有共同点，则曲线交点处的截面循环会贡献至少两次。等价地，在带标记的两支上分别作交，若它们在泛点给同一像，则产生重复的双支配分量。这已被余项估计排除。

由[几何实例第 3 节](geometry.md)的计算，沿两支分别取迹有

$$
\Gamma^* i^*\omega=mc_0 (u^*\eta+v^*\eta)=mc_0 f^*\sigma .
\tag{Q6}
$$

这里 $u,v$ 在分离两支的开覆盖上理解，和值下降到 $X$，$\eta$ 是归一化 $\sigma$ 所用的 $T$ 上的二形式。于是 $f^*\sigma\ne0$。若 $f$ 的像不足三维，便或者拉回为零，或者在像的曲面解消上得到非零二形式，后者违反 $X$ 没有这种曲面商。因此 $\dim\overline{f(X)}=3$。

**反向。** 现在任取像为三维的 $f:X\dashrightarrow M$。辛四维空间中的三维子空间不可能全各向同性，故 $f^*\sigma\ne0$。像不能是例外除子，因为该除子支配 $T$。于是一般点是无序的不同点对 $\{u,v\}$。选取一个标记点给出的双覆盖 $P_f\dashrightarrow X$ 是整的。否则两点各自定义到 $T$ 的有理映射，二者的像都至多一维，无序对像便至多二维。由此也知标记映射 $P_f\dashrightarrow T$ 占优，否则两点均落在某个固定曲线上。

在一般点处取带标记的纤维积

$$
P_f\times_T\mathcal D_m .
$$

此处只考虑支配 $X$ 的分量。因为 $f$ 的像是三维的，一般 $f(x)$ 不属于 $S_m$，所以 (Q2) 右侧的两组点不交。总共有 $Dm$ 个不同的几何泛点。各分量的联合像均双支配，这是因为标记支配 $T$，而 $\mathcal D_m$ 有限覆盖 $S_m$。联合像在泛点保留全部标记信息，重数均为一。

为排除纤维积分裂，取任一整分量的点集。它在 $C_u$ 和 $C_v$ 上各有点，因为标记双覆盖整，交换两标记的 Galois 作用保持这个点集。该分量双支配，故满足 (G10)。直接在已知曲线 $C_u\cup C_v$ 上用 (G12)，不需再次投影，得该分量的第一投影次数至少

$$
D(m-D+3)>Dm/2.
$$

最后一个不等式只要求 $m>2D-6$，在定理的范围内自动成立。因此只有一个整分量，记联合像的闭包为 $\Gamma_f$。式 (Q6) 同样适用，已得所需非零迹。又 $Dm\le bm<(b+1)(m-b+2)$，所以它确实落在 (Q1) 范围。由第 2 节的唯一性，两个构造互逆。

**域的读法。** 对 $m>2D-6$，上面的反向论证已独立成立。此时 $\mathbf C(P_f)$ 与 $\mathbf C(\mathcal D_m)$ 在 $\mathbf C(T)$ 上的张量积是域，等于 $\mathbf C(\Gamma_f)$。这个线性无交结论来自点集次数估计，不能仅凭两个域都含有 $\mathbf C(T)$ 得出。

## 4　相似比为什么迫使迹为整数倍

设 $\mathbb T_M=\mathrm{NS}(M)_{\mathbf Q}^{\perp_q}$，其中 $q$ 是 Beauville–Bogomolov 型，用 $q(\alpha)$ 简记 $q(\alpha,\alpha)$。按 [Beauville，§6、§9](https://math.univ-cotedazur.fr/u/beauvill/pubs/jdg.pdf#page=11) 的归一化，

$$
H^2(M,\mathbf Z)=H^2(T,\mathbf Z)\perp\mathbf Z\epsilon,\qquad
q(A)=4,\quad q(\epsilon)=-2.
$$

在 $H^2(T)$ 上取曲面交型。$b_2(T)=22$，故 $\mathbb T_M$ 的维数为 $21$。弱 Lefschetz 给出整同构 $j^*:H^2(M,\mathbf Z)\simeq H^2(X,\mathbf Z)$。对四个二次类，极化的 Fujiki 关系是

$$
\int_M \alpha\beta\gamma\delta
=q(\alpha,\beta)q(\gamma,\delta)+q(\alpha,\gamma)q(\beta,\delta)
 +q(\alpha,\delta)q(\beta,\gamma).
\tag{Q7}
$$

在这里也可直接计算。把 $\alpha=\xi+t\epsilon$ 拉到有序对的吹起上，写 $s=\int_T\xi^2$。由 (G4) 所用的吹起公式，
$\int_M\alpha^4=(6s^2-24st^2+24t^4)/2=3(s-2t^2)^2$，极化即得 (Q7)。由此 $j^*\mathbb T_M$ 正是 $X$ 上用 $L$ 或 $H$ 定义的超越部分 $\mathbb T_X$。作为有理 Hodge 结构，$\mathbb T_M$ 单纯，因为 $h^{2,0}(M)=1$，任何非平凡的直和分解都会给出非零的纯 $(1,1)$ 型有理直和项，违反 Lefschetz $(1,1)$ 定理。

取 $f$ 的解消 $\mu:W\to X$ 和 $g:W\to M$，令

$$
F=(j^*)^{-1}\mu_*g^*:H^2(M,\mathbf Q)\longrightarrow H^2(M,\mathbf Q),
\qquad u=F|_{\mathbb T_M},\qquad R=g_*[W].
$$

$F$ 保持有理 Hodge 结构，且保持整格。由于解消可取为光滑中心的相继吹起，$H^2(W)$ 超出 $\mu^*H^2(X)$ 的部分由例外除子生成。由单纯性，$\mathbb T_M$ 到该部分或到除子格的 Hodge 映射都为零。于是

$$
u(\mathbb T_M)\subset\mathbb T_M,\qquad
g^*\alpha=\mu^*j^*u\alpha\quad(\alpha\in\mathbb T_M).
$$

不能把这条等式直接用于所有除子类，因有理映射在解消后可能出现额外的例外项。

取 $\alpha,\beta\in\mathbb T_M$ 和任一除子类 $P$。将 $\int_W g^*(\alpha\beta P)$ 分别沿 $\mu$ 和 $g$ 推下，并用 (Q7)，得到

$$
q(u\alpha,u\beta)\,q(FP,L)=q(\alpha,\beta)\,q(P,R).
\tag{Q8}
$$

取 $P=L$，$q(L,R)>0$，因 $\int_M RL^3=6q(L,R)>0$。$q(FL,L)>0$ 也成立。事实上，$L$ 无基点且充足，一般成员在 $f$ 的定义域上拉回非零有效除子，故 $\int_X \mu_*g^*L\cdot L^2=6q(FL,L)>0$。于是 $u$ 是相似比 $\rho=q(L,R)/q(FL,L)>0$ 的有理相似变换。

由 $\det(u)^2=\rho^{21}$，$\rho$ 是有理平方。写 $\rho=t^2$，$t\in\mathbf Q_{>0}$。奇维正交变换 $u/t$ 的特征根按倒数配对，故有特征根 $1$ 或 $-1$。相应核是非零有理 Hodge 子结构，单纯性迫使它等于整个 $\mathbb T_M$。因此 $u=n_f\,1$，其中 $n_f=\pm t$。$F$ 保持整格，$u$ 保持 $\mathbb T_M\cap H^2(M,\mathbf Z)$，所以 $n_f$ 是非零整数。这就证明了 (Q3)。同时 (Q8) 给出可另行检验的除子约束

$$
q(P,R)=n_f^2 q(FP,L)\qquad(P\in\mathrm{NS}(M)_{\mathbf Q}).
\tag{Q9}
$$

**整个超越作用。** 对任意 $\theta\in H^{2,0}(S_m)$，先把它拉到标记截面 $\mathcal D_m$ 再推到 $T$，所得是 $\eta$ 的某个倍数。第二步沿两支取迹时，$f$ 与 $j$ 给出的结果相差整倍数 $n_f$，故 $\Gamma_f^*\theta=n_f\Gamma_j^*\theta$。两个有理 Hodge 算子若在 $(2,0)$ 上相等，则其差在超越部分上为零。理由是差的像只有 $(1,1)$ 型，而超越部分没有这样的非零有理商。再用 $Z_0$ 的截面公式 (G5)，得到

$$
\begin{aligned}
\Gamma_f^*|_{\mathbb T_{S_m}}
 &= n_f\,\Gamma_j^*|_{\mathbb T_{S_m}}
 = c_0 n_f (H\cup-)^{-1}i_*|_{\mathbb T_{S_m}},\\
\Gamma_f^*i^*|_{\mathbb T_X}&=mc_0 n_f\,1 .
\end{aligned}
\tag{Q10}
$$

其中 $Z_0^*(H\cup-)$ 在 $\mathbb T_X$ 上等于 $c_0$ 倍恒等，且截到 $S_m$ 时第一投影占优的部分正好是 $\Gamma_j$，重数一。式 (Q10) 第一行的逆只表示已知的上同调逆。第二行还在整格 $H^2(X,\mathbf Z)_{\rm free}/\mathrm{NS}(X)_{\rm free}$ 上成立，因为两边均为整算子，而除子格饱和。至此低次数分类与整数性都不再需要对 $f$ 的像作任何附加假设。

## 5　正则映射的刚性

本节假设 $f:X\to M$ 处处正则，像为三维。在这种情形 $F=(j^*)^{-1}f^*$，可以对除子使用杯积的乘法性。对任意除子类 $P$，

$$
3q(FP)q(FP,L)=\int_X(f^*P)^3=\int_M P^3 R=3q(P)q(P,R).
$$

代入 (Q9) 后，在多项式环里约去非零线性式 $q(FP,L)$，得 $q(FP)=n_f^2 q(P)$。令 $t=|n_f|$，于是 $F/t$ 在 Néron–Severi 平面上是等距变换。

由[几何实例第 7 节](geometry.md)，$M$ 与 $X$ 的 nef 锥在 $j^*$ 下相同，边界射线由 $A$ 和 $A'=4L-A$ 给出。$M$ 上的这两条边也可见 [Boissière–Cattaneo–Nieper-Wißkirchen–Sarti，§6.1](https://sarti.pages.math.cnrs.fr/home/BCNS_Hilb2K3_22janv2015.pdf#page=11)。正则拉回保持 nef 性，所以 $F/t$ 把这个锥送入自身。锥与 $q=1$ 的正支交成一个有限闭区间。用坐标 $q=x^2-y^2$，$x=\cosh s$、$y=\sinh s$，两点的配对是 $\cosh(s_1-s_2)$，因此等距变换保持区间长度，必把整个区间映满。它只能保持或交换两端。按需后合 $\iota$ 后有

$$
f^*A=tA,\qquad f^*L=tL.
\tag{Q11}
$$

**一条例外直线检测 $t$。** 取[几何实例第 7 节](geometry.md)中 $X$ 上的一条例外直线 $\ell\subset B$，其中 $B$ 是光滑分歧曲面。则 $A\cdot\ell=0$、$L\cdot\ell=1$、$\epsilon\cdot\ell=-1$。由 $K_B=(L+2\epsilon)|_B$ 及曲面伴随有 $\ell_B^2=-1$。

$\omega|_B$ 是 $T$ 上的二形式沿支撑映射拉回的两倍。沿 $\ell$，支撑映射在 $B$ 上的微分秩至多一，故此处 $\omega$ 在 $T_B$ 上为零。三维空间上的秩二交替形式，其任一各向同性二维平面都含核线。因此特征线丛 $\mathcal F=\ker\omega$ 在 $\ell$ 上落在 $T_B|_\ell$ 内。又因 $\omega$ 在 $X$ 上处处秩二，$T_X/\mathcal F$ 行列式平凡，所以

$$
\mathcal F|_\ell\simeq K_X^{-1}|_\ell\simeq\mathcal O_{\mathbf P^1}(-1),
\qquad N_{\ell/B}\simeq\mathcal O_{\mathbf P^1}(-1).
$$

$\mathcal F|_\ell\to N_{\ell/B}$ 必为同构。若此映射为零，就有处处不消失的子丛嵌入 $\mathcal O(-1)\hookrightarrow T_\ell=\mathcal O(2)$，这要求 $\mathcal O(3)$ 有处处不消失的截面，不可能。两个同次线丛之间的非零映射便是同构。故 $T_\ell$ 处处横截 $\mathcal F|_\ell$。

由 (Q11)，$f(\ell)$ 被 Hilbert–Chow 映射收缩，却有正的 $L$ 次数。它只能是另一条例外射影直线，且 $f|_\ell$ 的次数为 $t$。由 $f^*\sigma=n_f\omega$ 有 $\ker df\subset\mathcal F$，故 $f|_\ell$ 处处无分歧。Riemann–Hurwitz 公式给出 $t=1$。

**恢复四次曲面上的自同构。** 对一般 $u$，在 $C_u$ 的正规化 $J_u=T\cap\mathbf P(u^{\perp_\lambda})$ 上考虑 $f$ 给出的点对，拉回 $M$ 的标记双覆盖得到曲线 $W_u$。这里 $J_u$ 光滑亏格三，(Q11) 给出点对的 $A$ 次数为四、$\epsilon$ 次数为一。由 (G7) 的双覆盖计算，

$$
p_a(W_u)=2\cdot3-1+1=6.
$$

若两个标记点都移动，则 $W_u\to T$ 有限。由于 $A$ 次数为四且 $\operatorname{Pic}(T)=\mathbf Zh$，它必有限双有理到一条平面四次曲线。后者算术亏格为三，与 $p_a(W_u)=6$ 矛盾。故 $f(C_u)$ 的点对有唯一一个固定点，记为 $g_0(u)$。唯一性给出有理映射 $g_0:T\dashrightarrow T$。

若 $g_0$ 的像为一点，则所有 $f(x)$ 都含该点，像至多二维。若像为曲线，则一般 $f(x)$ 恰好有一点在此曲线上，否则像仍至多二维。选择曲线外的另一个点会给出 $X\dashrightarrow T$ 的占优有理映射，同样不可能。因此 $g_0$ 占优。对一般 $\{u,v\}\in X$，有 $g_0(u)\ne g_0(v)$，因为 $g_0$ 在一般点的纤维有限，固定一般 $u$ 时 $v$ 仍可在整曲线上变化。于是

$$
f(\{u,v\})=\{g_0(u),g_0(v)\}.
$$

一般 $J_u$ 避开 $g_0$ 的有限不定点集。确实，对每个给定点 $z$，条件 $z\in J_u$ 只在 $T$ 上给出一个平面截面。限制到 $J_u$ 后，一个标记点固定，故 $(g_0^*h)\cdot h=A\cdot f_*C_u=4$，即 $g_0^*h=h$。四个独立的坐标截面拉回后，在移去固定部分的线性系中仍线性独立，因而张成整个 $|h|$。所以 $g_0$ 由射影自同构给出。由 [Debarre，命题 2.15](https://www.math.ens.psl.eu/~debarre/HKmanifolds.pdf#page=14)，$g_0=1$。这证明归一化后的 $f$ 就是 $j$。撤回可能使用的对合，原映射只能是 $j$ 或 $\iota\circ j$。剩余对合为反辛对合，参见 [Boissière 等，定理 1.1、§6.1](https://sarti.pages.math.cnrs.fr/home/BCNS_Hilb2K3_22janv2015.pdf#page=2)，故两者给出相反的迹。

## 6　像至多有典范奇点时

设有理映射 $f$ 的约化像 $V$ 正规且至多有典范奇点。由于 $V$ 是光滑四维簇上的素除子，$K_V=V|_V$ 为 Cartier 类。$V$ 不可能是 Hilbert–Chow 例外除子或其剩余对合像，因为两者都支配 $T$。写 $V\sim aA+b'\epsilon$。两族被 $A,A'$ 分别收缩的直线各自扫过相应例外除子。一般的这种直线不包含在 $V$ 中，所以

$$
-b'\ge0,\qquad 4a+3b'\ge0.
$$

故 $V$ 位于 $A,A'$ 张成的 nef 锥中。两条边均为正平方，故 $q(V)$ 为正偶数，$K_V$ 为 nef 且大。

取第 4 节的解消，记 $r=\deg(W\to V)$，$P=\mu^*K_X$，$Q=g^*V$。这两个类都是 nef 且大。典范奇点条件给 $K_W-Q$ 线性等价于有效除子。可先把 $W$ 再解消至映到 $V$ 的一个解消，拉回非负差异除子，再用光滑簇之间泛有限映射的分歧公式。另一方面，$K_W-P$ 是 $\mu$ 的例外除子。于是

$$
P^2 Q\le P^2 K_W=P^3=12,\qquad
Q^3=3r q(V)^2.
$$

由 $(P^2Q)^3\ge(P^3)^2 Q^3$ 得 $3r q(V)^2\le12$。这里的混合交不等式可对充足类分别在两类的一般高倍截面上用曲面 Hodge 指数定理，再取 nef 极限。因此 $r=1$ 且 $q(V)=2$。条件 $2a^2-(b')^2=1$ 与 $-4a/3\le b'\le0$ 给 $a=1,b'=-1$，即 $V\sim L$。

于是 $X$ 和 $V$ 双有理，都有充足的典范丛且至多有典范奇点。取公共解消，非负例外差异除子不改变多典范截面，故两者的典范环相同。对该环取 $\operatorname{Proj}$，可知原双有理映射是同构。第 5 节随即适用。$\square$

**边界。** 至此，任何不同于上述两条的极小对应都必须来自一个有不定点的有理映射，且其三维像不正规或有比典范奇点更差的奇点。这里没有排除这种映射。定理也没有把每个非零整数都实现为 $n_f$。

