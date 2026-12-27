# 由分歧交数保证有限覆盖上截面的整性

*研究补稿。给出有限覆盖上逆像截面保持整的充分条件，并计算一个标点构造推到联合像时的重数。本文不作优先权判断。*

## 1　整性界

设 $p:Y\to X$ 是光滑射影整复三维簇之间的有限满射，次数 $r\ge2$。令 $R$ 为 $Y$ 上由 Jacobian 行列式定义的分歧除子，$\Delta=p_*R$ 是 $X$ 上带重数的除子。取任意正规整充足 Cartier 除子 $i:S\hookrightarrow X$，写

$$
D=p^*S,\qquad
\delta_S=\frac{\Delta\cdot S^2}{S^3}.
$$

这里 $D$ 取概形逆像。分支除子的支集与 $\Delta$ 的支集相同，计算 $\delta_S$ 时不能把 $\Delta$ 换成约化支集。

**定理 B1。** 若 $S$ 不含于分支除子，写 $D=\sum_{\nu=1}^{t}D_\nu$ 为素分解，$d_\nu=\deg(D_\nu/S)$。则 $D$ 约化，$\sum d_\nu=r$，且

$$
\delta_S\ \ge\ r-\frac1r\sum_{\nu=1}^{t}d_\nu^2 .
\tag{B1}
$$

由此得到下列整性界。

1. 对任意有限覆盖，若 $\delta_S<1$，则 $D$ 整。若已知 $S$ 不含于分支除子，充分条件可放宽到 $\delta_S<2(1-1/r)$。
2. 若覆盖为 Galois，令 $p_0$ 为 $r$ 的最小素因子，则
   $$
   \delta_S<r(1-1/p_0)\quad\Longrightarrow\quad D\text{ 整}.
   \tag{B2}
   $$
   特别地，$2\Delta\cdot S^2<r S^3$ 总是充分的。这里不必事先排除分支。
3. 若覆盖为 Galois 且已知 $S$ 不含于分支除子，还可将 (B2) 的 $p_0$ 换为 Galois 群的真子群的最小指数。

**证明。** 有限性保证 $D$ 的每个素分量都支配 $S$。在 $S$ 泛点处，若各分歧指数为 $e_\nu$，则 $\sum e_\nu d_\nu=r$，$\Delta$ 在 $S$ 上的系数为 $\sum(e_\nu-1)d_\nu$。这可在 $S$ 和各 $D_\nu$ 的一般光滑点处用参数计算。横向参数的拉回是单位乘以局部参数的 $e_\nu$ 次幂，切向两个参数的拉回微分泛点独立，Jacobian 恰消失 $e_\nu-1$ 阶。若 $S$ 不是分支分量，则所有 $e_\nu=1$。$D$ 为光滑簇上的 Cartier 除子，无嵌入分量，故已约化。

先处理这个无泛分歧的情形。关键是对每个 $\nu$ 有

$$
R\cdot D_\nu\cdot D\ \ge\ (D-D_\nu)\cdot D_\nu\cdot D .
\tag{B3}
$$

在 $S$ 的光滑部分取局部坐标 $x_1,x_2,x_3$ 使 $S=(x_3=0)$，在 $Y$ 上写 $p^*x_3=f_\nu g$，其中 $f_\nu$ 定义 $D_\nu$，$g$ 定义 $D-D_\nu$。模 $f_\nu$ 有

$$
d(p^*x_1)\wedge d(p^*x_2)\wedge d(p^*x_3)
=g\,d(p^*x_1)\wedge d(p^*x_2)\wedge df_\nu .
$$

故 $R$ 在 $D_\nu$ 上的限制包含 $(D-D_\nu)|_{D_\nu}$。此处各限制在泛点均非零。正规曲面 $S$ 的奇异点只有有限个，其逆像也有限。为验证 (B3)，取 $D$ 的一般很充足倍数切割，避开这些点即可。该论证不要求 $D_\nu$ 正规。

$D$ 充足，Hodge 指数定理给

$$
D_\nu^2D\le\frac{(D_\nu D^2)^2}{D^3}
=\frac{d_\nu^2}{r}\,S^3 .
$$

可在 $D$ 的一般很充足倍数给出的光滑曲面上使用通常的交型不等式。把它代入 (B3)，再对 $\nu$ 求和，得到

$$
\Delta S^2=R D^2
 \ge\sum_\nu\big(D_\nu D^2-D_\nu^2D\big)
 \ge\left(r-\frac{\sum_\nu d_\nu^2}{r}\right)S^3,
$$

即 (B1)。

若 $t\ge2$，正整数 $d_\nu$ 的平方和至多为 $(r-1)^2+1$。这给出任意覆盖的第二个界。若 $\delta_S<1$，则 $S$ 根本不可能是 $\Delta$ 的分量，因为其余有效分量与 $S^2$ 的交数非负。第一项得证。

若 $p$ 为 Galois 覆盖，群在 $S$ 上方的素除子上传递。无泛分歧时 $d_\nu=r/t$，故 (B1) 给出

$$
\delta_S\ge r(1-1/t).
$$

若 $t>1$，则 $t$ 是真子群的指数，且至少为 $p_0$。若有泛分歧，则各分歧指数等于同一个 $e>1$，且 $e\mid r$，所以 $\Delta$ 在 $S$ 上的系数已达 $r(1-1/e)\ge r(1-1/p_0)$。这证明其余断言。$\square$

例如 $S\in|mH|$，则 $\delta_S=(\Delta H^2)/(mH^3)$。双覆盖的 $\Delta$ 正是底上的分支除子，此时得到[最小作用篇第 4 节](spectrum.md)的整性界。该文已将双覆盖判据用于 [Segre 割线构造](pencil.md)。

## 2　从整截面到一条整对应

以下设 $p$ 为有限 Galois 覆盖，群为 $G$。假定 $D=p^*S$ 整，可用定理 B1 验证。给定占优**态射** $q:Y\to T$ 到光滑射影整曲面，且几何泛纤维整。令

$$
\begin{aligned}
\Phi&=p_*q^*:H^{2,0}(T)\longrightarrow H^{2,0}(X),\\
h&=D\cdot [Y_t],\qquad Y_t=q^{-1}(t)\quad(t\in T\text{ 一般}),\\
J&=\{g\in G:qg=\bar g q\ \text{对某个 }\bar g\in\operatorname{Bir}(T)\},\\
K&=\{g\in G:qg=q\}.
\end{aligned}
$$

则 $K$ 是 $J$ 在 $T$ 上作用的核。由于 $D$ 充足，$h>0$，$q|_D$ 支配 $T$，泛次数为 $h$。在 $Y\times_TD$ 中取唯一支配 $T$ 的约化整分量 $V$。唯一性来自 $q$ 的几何整泛纤维对有限域扩张仍整。令 $\Gamma$ 是 $V$ 沿 $p\times(p|_D)$ 在 $X\times S$ 内的约化闭像。

**定理 B2。** 若 $p_g(T)>0$，则 $V\to\Gamma$ 的泛次数为 $|J|\,|K|$。$\Gamma$ 是双支配的整三维子簇，且

$$
\deg(\Gamma/X)=\frac{rh}{|J|\,|K|},\qquad
\Gamma^*i^*\big|_{H^{2,0}(X)}
=\frac{\Phi\Phi^\dagger}{|J|\,|K|}.
\tag{B4}
$$

其中伴随用 $X$ 上类 $[S]$ 的配对和曲面 $T$ 的交型定义。若 $\Phi\ne0$，则 $\Gamma$ 的作用非零。如果 $H^{2,0}(X)=\mathbf C\omega$，具体为

$$
\Gamma^*i^*\omega
=\frac{\|\Phi^\dagger\omega\|_T^2}
 {|J|\,|K|\,\|\omega\|_{X,[S]}^2}\,\omega .
\tag{B5}
$$

此处允许 $S$ 或 $D$ 有奇点。对 $\Gamma^*i^*$ 直接在 $\Gamma$ 的解消上沿第二坐标到 $X$ 拉回，再沿第一坐标取迹。

**证明重数。** $G$ 在 $Y$ 上正则作用，因为 $Y$ 是 $X$ 在其函数域中的正规化。$D$ 是整的概形逆像，故一般的 $z\in D$ 位于无分歧开集。$V$ 支配 $D$，也以次数 $h$ 支配 $Y$。所以 $V$ 的一般点 $(y,z)$ 在两边都位于自由作用的开集。为计算到联合像的次数，只须数满足

$$
q(gy)=q(kz),\qquad g,k\in G
\tag{B6}
$$

的有序对。一个固定的 $(g,k)$ 若在一般点满足等式，它就在 $V$ 上恒满足等式。求和中只有有限多个候选。

固定一般 $z$，令 $y$ 在 $q^{-1}(q(z))$ 上变化。由 (B6)，$qg$ 在 $q$ 的一般纤维上为常值，故 $g\in J$。这里利用了几何泛纤维整，沿纤维常值的函数属于 $\mathbf C(T)$。$g$ 的阶有限，诱导的子域嵌入自然是自同构。于是

$$
q(kz)=\bar g(q(z))=q(gz)
$$

在 $D$ 上的稠密开集成立。

这一步还需要排除两条纤维化只在 $D$ 上重合的可能。若 $k\notin J$，则 $qk$ 和 $qg$ 在 $Y$ 一般点的微分核线不同。否则 $qk$ 的有理坐标沿 $q$ 的几何泛纤维微分为零，特征零下它们代数于 $\mathbf C(T)$，由相对代数闭性属于 $\mathbf C(T)$，从而 $k\in J$。取 $0\ne\eta\in H^{2,0}(T)$，则

$$
\alpha=(qk)^*\eta-(qg)^*\eta
$$

因两条核线不同而非零。但它在 $D$ 的光滑稠密开集上限制为零，故拉回到 $D$ 的解消 $\widetilde D$ 后为零。因此

$$
0=\int_{\widetilde D}\alpha|_{\widetilde D}\wedge
         \overline{\alpha|_{\widetilde D}}
 =\int_Y[D]\wedge\alpha\wedge\bar\alpha>0 .
$$

末项严格正来自 $D$ 充足。这一矛盾证明 $k\in J$。因为 $D$ 支配 $T$，必有 $\bar k=\bar g$。反过来，同一作用下的任意两个元素在一般点对上都满足 (B6)，且将一般点送到唯一支配 $T$ 的分量 $V$。对每个 $g\in J$ 有恰好 $|K|$ 个 $k$，重数得证。$V$ 到 $X$ 的次数为 $rh$，除以该重数即得 (B4) 第一式。

**证明作用。** 记 $p_D:\widetilde D\to X$ 和 $q_D:\widetilde D\to T$ 为诱导态射。对 $\omega\in H^{2,0}(X)$，投影公式给

$$
(q_D)_*p_D^*\omega=q_*\big([D]\cup p^*\omega\big)=\Phi^\dagger\omega .
$$

配对约定及最后一个等号见[有限覆盖篇命题 A](families.md)。在 $q_D$ 有限 étale 的开集逐支求和，$V$ 给出的算子就是

$$
p_*q^*(q_D)_*p_D^*=\Phi\Phi^\dagger .
$$

两边都是全局正则二形式，故开集上的等式足够。再除以 $V\to\Gamma$ 的泛次数得到 (B4) 第二式。正定 Hermitian 空间中 $\Phi\Phi^\dagger$ 的秩等于 $\Phi$ 的秩，且在一维时其系数由与 $\omega$ 配对得到，故有 (B5)。$\square$

当 $p$ 为双覆盖且对合移动 $q$ 的纤维化时，$J=K=1$。[有限覆盖篇命题 B](families.md) 说明 $\Phi$ 自动单射。此时 (B4) 给出一条次数恰为 $2h$ 的整对应，整个正作用由这一条对应取得。若 $q$ 只给成有理映射，把它解消后 $p$ 可能失去有限性，所以上述整性和重数界不能不经检验地照搬。
