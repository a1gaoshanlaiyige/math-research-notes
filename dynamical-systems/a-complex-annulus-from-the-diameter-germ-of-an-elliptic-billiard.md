# A complex annulus from the diameter germ of an elliptic billiard
## Arbitrarily thin analytic strips, a quadratic projection, and a sparse-star gap under reflection of the width

*Research draft. Not externally refereed or formally verified. The sparse-data corollary uses the companion normal-form theorem [F]. No priority claim.*

> **导读**　已知一张桌子接近一张指定的非圆椭圆桌。最长直径附近的动力学，能告诉我们远处的桌边长什么样吗？这里从直径出发构造一个全纯圆环，沿圆环的两条边读桌边的支撑函数。把圆环从很小一直延续到接近短轴，就能控制桌边在两条轴下取平均的部分。这个估计不要求桌子有任何对称，也不再需要很宽的复解析带。
>
> 要认出整张桌子，还要把这个估计的符号与真实星形多边形的周长比较。二次型只有一个负方向，而且这个方向只看宽度里关于长轴反射变号的部分。若宽度关于长轴对称，哪怕桌子本身并不对称，只凭任意无穷子列的最长奇星周长也能局部认出这张椭圆。一般情形得到的是带宽度缺陷的估计，不是无条件的形状刚性。

### 1. Results

Use $`E(\phi)=(a\cos\phi,b\sin\phi)`$, $`a>b>0`$, and put $`c^2=a^2-b^2`$, $`e=c/a`$, $`A=\operatorname{arctanh} e`$. Write $`n_x=(\cos x,\sin x)`$, $`\tau_x=(-\sin x,\cos x)`$, and use the support functions
```math
 h_0(x)=\sqrt{a^2\cos^2 x+b^2\sin^2 x},\qquad h=h_0+v.
```
The boundary at normal angle $`x`$ is $`h n_x+h'\tau_x`$. All lengths use fixed units. Suppose $`v`$ is real on the real circle, $`2\pi`$-periodic, holomorphic and bounded by $`M`$ in $`|\operatorname{Im}x|<R`$. Write $`\varepsilon=\|v\|_\infty`$ on the **real** circle. Both $`R>0`$ and $`M<\infty`$ can be arbitrary, held fixed. For small $`\varepsilon`$ the curve is strictly convex and has a unique longest diameter with hyperbolic two-step return. Indeed, for fixed $`j`$,
```math
       \|v\|_{C^j}\le C_j\varepsilon(1+|\log\varepsilon|)^j,\qquad
       \|v\|_r\le M^{r/R}\varepsilon^{1-r/R}\quad(0<r<R),            \tag{1}
```
by three lines and Cauchy estimates, where strip norms have width subscripts. The diameter is the maximum width: maximize the projection of a chord first in the direction and then in the two points, or in reverse order. The unique maximum modulo $`\pi`$ of the reference width $`2h_0`$ is nondegenerate and persists. Hyperbolicity also persists; see §3.

In the comparison at equal diameters, **align the tips** on $`(\pm a,0)`$, so
```math
        v(0)=v(\pi)=v'(0)=v'(\pi)=0 .
```
The estimates are in this placement. For a nearby table initially unplaced, alignment requires a small translation and rotation by (1), so strip bounds still hold after reducing $`R`$ if needed, since $`h_0`$ itself is analytic in a fixed strip. Define
```math
 \begin{aligned}
 v_{\rm ev}(x)&=\tfrac14[v(x)+v(x+\pi)+v(-x)+v(\pi-x)],\\
 v_{\rm sk}(x)&=\tfrac14[v(x)+v(x+\pi)-v(-x)-v(\pi-x)] .
 \end{aligned}
```
Thus $`4v_{\rm sk}`$ measures the failure of the **width** $`h(x)+h(x+\pi)`$ to be invariant under reflection in the diameter line. For odd $`q\ge3`$ let $`L_q`$ be the maximal Euclidean perimeter of an inscribed $`q`$-gon with winding $`(q-1)/2`$, successive lifted normal increments in $`[0,2\pi]`$. Set
```math
             \Delta_*=\liminf_{\substack{q\to\infty\\ q\ {\rm odd}}}
                          [L_q(h)-L_q(h_0)].
```

**Theorem A.** Assume equal diameter lengths and formally symplectically conjugate two-step return germs at these diameters. For any $`\delta>0`$, any fixed nonnegative integer $`j`$, and $`\varepsilon>0`$ sufficiently small,
```math
 \begin{split}
       \|v_{\rm ev}\|_{C^j}&\le C_{j,\delta}\varepsilon^{2-\delta},\\
       \Delta_*&\ge c_*\frac{\varepsilon^2}{1+|\log\varepsilon|}
                     -C_\delta\varepsilon^{-\delta}\|v_{\rm sk}\|_\infty^2,
                       \qquad c_*>0.                                \tag{2}
 \end{split}
```
Constants and smallness thresholds may depend on $`E,R,M`$. Neither estimate assumes symmetry of the table. In particular for any fixed $`\nu>0`$ and $`C`$, the lower bound is strictly positive for small $`\varepsilon`$ if $`\|v_{\rm sk}\|_\infty\le C\varepsilon^{1+\nu}`$.

**Corollary B.** Let the width be reflection invariant as above, or satisfy the last quantitative condition after alignment. If along **any unbounded subsequence** of odd $`q`$
```math
               L_q(h)-L_q(h_0)=O_D(e^{-Dq})
                           \quad\text{for every }D>0,               \tag{3}
```
then for all sufficiently nearby such tables the table is congruent to the specified ellipse. Exact equality suffices. The strip width, however small, and the absolute strip bound are fixed independently of the table and the subsequence. No width *values* have to be known. Reflection invariance of the width allows arbitrary sufficiently small odd-under-antipodes perturbations of the support; the boundary itself need not have any axis of symmetry.

Indeed $`L_q/q`$ tends to the diameter, by alternating the tips with one repeated vertex and using the diameter upper bound. Now use [F, Theorem 1](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md) with the saddle of rotation $`1/2`$, reversing orientation for the left neighbors. Its analytic case does not require transverse connecting orbits. It supplies the common local normal form. Equation (2) gives the result.

**Inputs and comparison.** We use [W, Lemma 1 and §4](recognizing-an-ellipse-from-arbitrarily-sparse-stars-in-a-wide-analytic-strip.md) for parameter control of the hyperbolic normal form and the explicit elliptic polygons. The latter use the confocal calibration in [S, §2](which-inscribed-stars-single-out-an-ellipse.md). [W] has a gap without any symmetry assumption for a *wide* analytic strip in a particular chart. The new ingredient here is a critical value on holomorphic annuli and its continuation up to a power-small neighborhood of the minor axis. The proof is not a strip-width change in [W]. In particular we do not claim that the second inequality of (2) without its final term holds in general. For elliptic billiard coordinates see also [Huang, §2](https://arxiv.org/pdf/2610.24848v3); for the real chord estimate compare [the Lamé comparison, §2](a-lame-spectrum-for-elliptic-billiard-comparisons.md). The real estimate used here will be proved directly.

### 2. Lines and an action on holomorphic annuli

Use oriented lines with direction $`n_\alpha`$ and offset $`r=X\cdot\tau_\alpha`$ for any point $`X`$ of the line. With $`\sigma=+1,-1`$ put $`h_+(x)=h(x)`$, $`h_-(x)=h(x+\pi)`$. Near the major diameter, reflection at face $`\sigma`$ followed by reversing the direction gives an involution $`J_\sigma`$. In the following equations use the same contact $`x`$ for the input and output:
```math
 r=\sigma\big[h_\sigma'(x)\cos(\alpha-x)
                   -h_\sigma(x)\sin(\alpha-x)\big],\qquad
 \alpha'=2x-\alpha,\quad r'=r(\alpha',x).                           \tag{4}
```
Here the outward normal is $`\sigma n_x`$. The two-step billiard return in these coordinates is $`J_-J_+`$: after the first step we represent the physical reflected line with reversed orientation, which accounts for the second reversal. The local change from contact coordinates preserves the area form up to a fixed sign, the same on the two tables, since
$`d(X\cdot n_\alpha)=n_\alpha\cdot dX+r\,d\alpha`$. In (4) the form $`d\alpha\wedge dr`$ equals $`\sigma(h_\sigma+h_\sigma'')\cos(\alpha-x)\,d\alpha\wedge dx`$. Thus the involutions are anti-symplectic. Near the tips the holomorphic extension of $`J_\sigma`$ takes a point to its complex conjugate exactly on
```math
 \mathcal L_\sigma(h):\quad
 \alpha=x+i y,\qquad r=\sigma G_\sigma(\alpha),\qquad
 G_\sigma(x+i y)=h_\sigma'(x)\cosh y-i h_\sigma(x)\sinh y .          \tag{5}
```
In fact the angle equation forces real contact $`x=\Re\alpha`$. We use the parametrized real surfaces (5) globally in the indicated variables, **not** a global continuation assumption on the complex reflection map.

Write $`w=t+i u`$, with $`t`$ modulo $`2\pi`$. On the closed cylinder $`|u|\le T`$ consider holomorphic pairs $`(\alpha,r)`$, periodic in $`t`$, real in the sense
```math
           (\alpha,r)(\pi-\bar w)=\overline{(\alpha,r)(w)} ,
```
with boundary values on $`\mathcal L_\sigma(h)`$ at $`t+\sigma iT`$. Subscripts $`\sigma`$ on cylinder functions indicate these traces. Let brackets denote the average in $`t`$. Define
```math
   \mathcal V_{h,T}(\alpha)=
      \sum_{\sigma=\pm}\left\langle
             h_\sigma(\Re\alpha_\sigma)\cosh(\Im\alpha_\sigma)
                                \right\rangle .                     \tag{6}
```
This expression is linear in the support. At any such pair the first variation in a holomorphic angle $`B`$ is zero:
```math
 D\mathcal V_{h,T}(\alpha)B
       =\Re\sum_\sigma\sigma\langle r_\sigma B_\sigma\rangle=0,
```
by equality of the two boundary means of a holomorphic product. For a differentiable family solving (5), with $`h`$ fixed and $`T`$ varying, the critical value satisfies
```math
      \frac{d}{dT}\mathcal V_{h,T}(\alpha(T))=2\mathcal I,\qquad
                \mathcal I=i\langle r\alpha_t\rangle.               \tag{7}
```
The mean can be taken along the middle circle; it is real after multiplication by $`i`$ by the reality condition. Only the changes $`\sigma i\alpha_t`$ from the moving boundaries survive. This argument holds for the Sobolev traces below: the derivatives with the moving-boundary term removed are still holomorphic traces one derivative lower, as is seen mode by mode.

### 3. The reference annuli and the initial equality

Use Jacobi **parameter** $`s=\rho^2\in(0,1)`$, not modulus, and set
```math
 \begin{gathered}
 K=K(s),\quad k=2K/\pi,\quad
 D_*=F(\arcsin e\mid1-s),\quad T=D_*/k,\qquad
 I(s)=\frac c2\int_0^s k(v)\,dv,\quad
 \lambda=\sqrt{b^2+c^2s}.                                         \tag{8}
 \end{gathered}
```
Here $`K`$ and $`F`$ are the complete and incomplete elliptic integrals of the first kind. The numerator $`D_*`$ decreases strictly with derivative bounded away from zero and $`k`$ increases strictly, so $`T`$ decreases from $`A`$ to zero. We use $`T'=dT/dI`$. The holomorphic reference pair, written as a chart in $`(z,I)`$ and evaluated at $`z=w`$, is
```math
 \sin\alpha=\rho\,\operatorname{sn}(kz\mid s),\quad
 \cos\alpha=\operatorname{dn}(kz\mid s),\quad
 r=-ic\rho\,\operatorname{cn}(kz\mid s).                            \tag{9}
```
Choose $`\alpha(0)=0`$, $`\alpha_z=i k r/c`$. The angle is single valued and periodic, as follows from the real circle and $`D_*<K(1-s)`$. The functions have the required reality. Since $`s=\sin^2\alpha-r^2/c^2`$,
```math
                 d\alpha\wedge dr=-i\,dz\wedge dI .
```
Consequently $`i\langle r\alpha_t\rangle=I`$: differentiate in $`I`$ and integrate by parts, using zero limit at $`s=0`$.

Here and below let $`N(\phi)=(b\cos\phi,a\sin\phi)`$, $`D(\phi)=|N(\phi)|^2=b^2+c^2\sin^2\phi`$, $`x(\phi)=\arg N(\phi)`$. At real $`t`$ write
```math
  \sin\phi=\rho\,\operatorname{sn}(kt\mid s),\quad
  \cos\phi=\operatorname{dn}(kt\mid s),\qquad
  p=ic\rho\,\operatorname{cn}(kt\mid s).
```
Then on the two boundaries
```math
 \begin{aligned}
 n_{\alpha_\sigma}&=\frac{\lambda N(\phi)+\sigma p E'(\phi)}{D(\phi)},\\
 r_\sigma&=\frac{-\sigma\lambda c^2\sin\phi\cos\phi-pab}{D(\phi)}
             =\det(n_{\alpha_\sigma},\sigma E(\phi)).               \tag{10}
 \end{aligned}
```
These follow by Jacobi addition with imaginary shift $`\sigma iD_*`$; the complementary-parameter values at $`D_*`$ are $`e,b/a,\lambda/a`$ in order sn, cn, dn. See [DLMF §22.8](https://dlmf.nist.gov/22.8), [§22.6(iv)](https://dlmf.nist.gov/22.6#iv), [§22.4](https://dlmf.nist.gov/22.4). Thus $`\Re\alpha_\sigma=x(\phi)`$, $`\cosh(\Im\alpha_\sigma)=\lambda/\sqrt D`$, and (5) holds for $`h_0`$. The charts are used locally; injectivity on a full neighborhood of the cylinder image is not needed.

**From the diameter to small annuli.** At $`h_0`$ use linear canonical coordinates
```math
 X=\sqrt{c/2}(\alpha+r/c),\qquad Y=-\sqrt{c/2}(\alpha-r/c).
```
Linearizing (4), with $`dx=(\sigma\,dr+a\,d\alpha)/(b^2/a)`$ at the tips, gives $`X\mapsto-e^{-2\sigma A}Y`$, $`Y\mapsto-e^{2\sigma A}X`$. Hence the return has expanding multiplier $`e^{4A}`$. Use [W, Lemma 1] to put both real analytic return germs in canonical coordinates $`dX\wedge dY=d\alpha\wedge dr`$ with
```math
   (X,Y)\longmapsto(\Lambda(P)X,Y/\Lambda(P)),\qquad
            P=XY,\qquad\Lambda(0)=e^{4A}.
```
At the reference take the above linear part. The scalar is identical by hypothesis. On any sufficiently small fixed strip of width $`r_0`$ in the support variable set $`U=\|v\|_{r_0}`$. The two charts differ by $`O(U)`$ on smaller fixed boxes, since (4) is uniformly implicitly solvable near the tips with this control. The boxes can depend on $`r_0`$.

In each chart the reversors have the form
```math
        J_\sigma=(B_\sigma(P)Y,X/B_\sigma(P)),\qquad B_\sigma(0)<0.
```
Indeed $`P\circ J_\sigma`$ is invariant and therefore depends only on $`P`$, by Laurent weights $`i-j`$ on $`X^iY^j`$. The reversal equation implies that the first component has only weight $`-1`$, and the second only weight $`1`$: compare constant multipliers $`\Lambda(0)^m`$ in each weight. Anti-symplecticity gives $`(P\circ J_\sigma)'=1`$ in the scalar variable. Also $`B_-/B_+=\Lambda`$. By rescaling $`(X,Y)`$ to $`(q(P)X,Y/q(P))`$, $`q=(B_+B_-)^{-1/4}`$, we can and do arrange $`B_\sigma=-\Lambda^{-\sigma/2}`$. This keeps the reference linear part and the same comparison bounds: extracting a weight and dividing by its prefactor is bounded on smaller boxes by power series.

For small $`I>0`$ the resulting chart gives an annulus
```math
          X=-i\sqrt I\, e^{iw},\qquad Y=-i\sqrt I\, e^{-iw},
                   \qquad T_*=\tfrac14\log\Lambda(-I).              \tag{11}
```
Its boundaries satisfy $`J_\sigma(X,Y)=(\bar X,\bar Y)`$, so (5) holds, and its action $`\mathcal I=I`$ by local exactness of $`r\,d\alpha-Y\,dX`$. On the reference table it is precisely (9) with $`T_*=T(s)`$. To see this, put (9) into the canonical chart. The product $`P`$ is real along both edges by the reversor equation and hence constant throughout. The leading terms are $`X=-i\sqrt{c/2}\,\rho e^{iw}+O(\rho^2)`$, $`Y=-i\sqrt{c/2}\,\rho e^{-iw}+O(\rho^2)`$. Thus $`X`$ is nonzero with winding one. Its log modulus is constant on each boundary, since $`|X|^2=B_\sigma(P)P`$ there. Harmonicity makes the log modulus affine in $`\Im w`$; winding one gives $`X=C e^{iw}`$. Now $`\mathcal I=-P=I`$, the two boundary moduli give $`T=T_*`$ and $`|C|=\sqrt I`$, and reality and the leading sign fix $`C=-i\sqrt I`$.

Consequently the perturbed and reference critical values are equal for all small $`s`$: by (7) the derivatives in $`T`$ coincide, and both limiting values at $`s=0`$ are $`2a`$. Moreover the pairs differ by $`O(U)`$ with any fixed number of derivatives in $`t,\rho`$ on a sufficiently small fixed interval. This follows from the chart estimates on smaller boxes applied to (11), analytic also in $`\rho`$ through zero. The sign change of $`\rho`$ amounts to $`t\mapsto t+\pi`$ in each average.

### 4. Continuation by a real boundary problem

Fix $`s_0>0`$ small enough to overlap the preceding interval. Write $`(\alpha^0,r^0)`$ for (9), and $`d=1-s`$. The following estimates involve only a **finite** loss at $`d=0`$.

**Lemma 1.** There exist constants $`C,N`$ and a fixed integer $`m`$ such that wherever $`s_0\le s<1`$ and $`\eta=\|v\|_{C^m}\le C^{-1}d^N`$, there is a branch of solutions of (5) close to (9), real analytic in $`s`$ and agreeing with (11) on the overlap for $`U`$ small enough. In boundary $`H^3`$ traces, the difference is bounded by $`C d^{-N}\eta`$, also with one derivative in $`s`$. Subtracting the linear response to $`v`$ leaves a remainder bounded by $`C d^{-N}\eta^2`$. The linear response alone has norm at most $`C d^{-N}\|v\|_{C^m}`$.

*Proof.* Use pairs of holomorphic traces on the strip, with the stated reality. They are a closed real Hilbert space: identify a function with Fourier coefficients on the lower boundary for positive modes, upper for negative modes, and the common mean. The other end of each nonzero mode is obtained by the factor $`e^{-2|n|T}`$. In these coordinates the coefficients satisfy $`\bar a_n=(-1)^n a_n`$. This identifies all spaces at positive $`T`$ with one sequence space, real analytically in $`T`$ for the trace maps. The two residuals $`r_\sigma-\sigma G_\sigma(\alpha_\sigma)`$ are complex functions with $`b(\pi-t)=\overline{b(t)}`$ on each edge, with no cross-edge constraint.

Linearize at (9) for $`h_0`$ and fixed $`T`$. Write a holomorphic variation in (9) as $`(U_1,V_1)=(\delta z,\delta I)`$ via the differential of the chart. This is an isomorphism on holomorphic pairs, since the determinant is $`-i`$. The reality for $`U_1`$ has an extra minus sign; that for $`V_1`$ is unchanged. On edge $`\sigma`$ the real variables $`(t,I)`$ through $`z=t+\sigma iT(I)`$ parametrize the surface (5) locally. Indeed, putting $`y=\Im\alpha^0_\sigma`$ and $`R_0=h_0+h_0''`$, one has
```math
 \det\frac{\partial(x,y)}{\partial(t,I)}
             =\frac{\sigma}{R_0(x)\cosh y}.                        \tag{12}
```
This follows by restricting $`d\alpha\wedge dr=-i\,dz\wedge dI`$ to the surface in (5). Thus the linearized boundary condition, after a pointwise isomorphism of the output, prescribes
```math
 \Im V_{1,\sigma}=g_\sigma,\qquad
 \Im U_{1,\sigma}-\sigma T'\Re V_{1,\sigma}=f_\sigma .                \tag{13}
```
To make the isomorphism explicit, a residual $`b`$ can be represented by $`(\delta\alpha,\delta r)=(0,b)`$ modulo the surface tangents. It gives $`V_1=i\alpha_z b`$, $`U_1=-i\alpha_I b`$. Hence $`(g_\sigma,f_\sigma)=(\Re(\alpha_z b),-\Re((\alpha_I+\sigma iT'\alpha_z)b))`$, with determinant (12). In particular $`g_\sigma`$ is odd and $`f_\sigma`$ even under $`t\mapsto\pi-t`$.

A holomorphic periodic function with prescribed imaginary traces exists exactly when their means coincide, with the real mean free. For each nonzero frequency solve the harmonic Dirichlet problem for the imaginary part and use the Cauchy–Riemann equations; the real traces are obtained with multipliers of moduli $`\coth(2|n|T)`$ and $`\operatorname{csch}(2|n|T)`$, up to signs and phases. Apply this first to $`V_1`$, whose imaginary means vanish. Choose its real mean $`b_0`$ by
```math
                     2T'b_0=\langle f_- -f_+\rangle .
```
This makes the imaginary traces for $`U_1`$ compatible. Its real mean must be zero. Uniqueness with these means supplies the required reality, by reflection. This proves invertibility, equally in $`H^3`$ or $`L^2`$ traces.

Here are details on uniformity. Each fixed finite set of boundary derivatives in $`s,t`$ of (9) and its differential is bounded by a power of $`d^{-1}`$ on this interval. Indeed $`K=O(1+|\log d|)`$ by the elementary integral near $`\pi/2`$; its fixed-order derivatives have power bounds by differentiation in the integral. On the real line the three Jacobi functions are bounded and solve their polynomial first order system; parameter differentiation along $`|kt|\le4K`$, followed by the linear inhomogeneous estimate with bounded coefficients at each order, costs at most $`\exp(CK)`$ times a power of $`d^{-1}`$. Use (10) for the shifted values. Angle derivatives are recovered without singularity from the sine and cosine, and fixed-$`z`$ parameter derivatives at the boundary by subtracting the moving-boundary term. Also $`T^{-1}=O(k)`$ and $`1/|T'|=O(k^2)`$ by (8). Thus (12)–(13), including multiplication by the chart matrices in $`H^3`$, cost at most a fixed power of $`d^{-1}`$. Derivatives in $`s`$ of the trace identification have the same property by the exponential transfer factors.

For clarity, the nonlinear estimates do not require control of the complex continuation of the competitor out to the imaginary heights of (9). In (5) all support evaluations are at **real** angles. On a small fixed $`H^3`$ ball of trace differences from (9), the residual, its first two derivatives in the unknowns and one $`s`$ derivative of these expressions are bounded by a power of $`d^{-1}`$, and changing $`h_0`$ to $`h`$ costs an additional factor $`\eta`$ in the difference estimates. This follows by the product and chain rules: $`H^3`$ is an algebra, the reference imaginary parts are bounded by (10), and one may take $`m=10`$. For each positive $`d`$ the residual is real analytic on the real trace space locally, by Taylor expansion of the analytic supports at the reference real-valued arguments. For example derivatives of the Taylor coefficients up to order three in $`t`$ cost at most a polynomial in the expansion order times a geometric bound by Cauchy estimates; use the algebra norm on sufficiently small balls.

In fixed sequence coordinates translate the reference pair to zero. The constant residual is $`O(d^{-p}\eta)`$, the inverse reference derivative is $`O(d^{-p})`$, and the derivative variation on a ball of radius $`r`$ is $`O(d^{-p}(\eta+r))`$, with a common fixed $`p`$ after increasing it. Subtracting the residual multiplied by that inverse gives a contraction on a ball of radius $`C_1 d^{-2p}\eta`$ for sufficiently small $`\eta`$ compared with a fixed power of $`d`$. One can also use a larger uniqueness ball of radius $`c_1d^{2p}`$, leaving slack. Taylor's formula gives the quadratic remainder after the linear solution, with another power loss. Differentiating the equation with the reference subtracted gives the asserted derivative bound since the inverse remains bounded by twice the reference inverse bound. Taking one large $`N`$ suffices. Uniqueness and the analytic implicit function theorem glue these solutions on the interval; on a fixed initial overlap (11) is in the uniqueness ball by its $`O(U)`$ bound. This proves Lemma 1. $`\square`$

Take any sufficiently small **fixed** $`\gamma>0`$. By (1) and Lemma 1, for small $`\varepsilon`$ the critical values continue along $`0<s\le1-\varepsilon^\gamma`$. Their equality near zero gives on this whole interval
```math
            \mathcal V_{h,T}(\alpha^h)
                  =\mathcal V_{h_0,T}(\alpha^0),                    \tag{14}
```
where $`\alpha^h`$ denotes the continued solution. We need equality of this one real analytic function, not continuation of the local billiard conjugacy as a map.

### 5. The linear term all the way around the table

Consider the test, defined for **every** $`0<s<1`$,
```math
 \begin{split}
    F_v(s)&=\mathcal V_{v,T}(\alpha^0)
       =\frac{\lambda}{K}\int_{-\sqrt s}^{\sqrt s}
                 \frac{V(u)\,du}{\sqrt{1-u^2}\sqrt{s-u^2}},\\
    V(u)&=\frac{v_{\rm ev}(x(\arcsin u))}{\sqrt{b^2+c^2u^2}} .
 \end{split}                                                        \tag{15}
```
Indeed use (10) and change variables $`u=\rho\operatorname{sn}(kt\mid s)`$ over a period. Both signs of $`u`$ occur and the two contacts differ by $`\pi`$.

For every fixed $`s_1<1`$ and every $`\zeta>0`$ one has
```math
                  \|F_v\|_{C^1[0,s_1]}\le C\varepsilon^{2-\zeta}.    \tag{16}
```
On $`[s_0,s_1]`$ this follows by Taylor expansion in (14) about $`\alpha^0`$, using stationarity there for $`h_0`$ and Lemma 1: the terms other than $`F_v`$ are $`O_{C^1}(\eta^2)`$. On $`[0,s_0]`$ use the local comparison by $`U`$ with $`r_0/R`$ arbitrarily small, selecting $`s_0`$ accordingly. The remaining terms are $`O(U^2)`$ with two derivatives in $`\rho`$ by (11) and (6), and the averaged functions are even in $`\rho`$. This proves (16) by (1).

Put $`J(s)=K F_v(s)/\lambda`$. Equation (15) is the Abel integral
```math
        J(s)=\int_0^s\frac{f(u)}{\sqrt{s-u}}\,du,\qquad
          f(u)=\frac{V(\sqrt u)}{\sqrt{u(1-u)}} .
```
Applying the integral a second time and interchanging gives $`\pi\int_0^s f`$, whence
```math
     \pi f(s)=\frac{J(0)}{\sqrt s}+\int_0^s\frac{J'(u)}{\sqrt{s-u}}\,du .
```
Thus (16) bounds $`v_{\rm ev}`$ by $`C\varepsilon^{2-\zeta}`$ except on arbitrarily short fixed arcs about the two minor tips.

To cross these arcs use a disk of fixed radius $`r<R`$ centered at the left endpoint of a missing arc, with the negative real radius in the known interval. If needed first reduce $`r`$ and then take $`s_1`$ closer to one. On the slit disk, the harmonic measure of the outer boundary from a real point at distance $`\ell<r/4`$ to the right is at most $`C\sqrt{\ell/r}`$. Indeed the square root reduces to a half disk, where the solution vanishing on the diameter is the odd reflection of the Poisson solution with opposite constant values on the two semicircles, hence is Lipschitz near zero. Apply the two-constants estimate to $`\log|v_{\rm ev}|`$, with upper bound $`\log M`$ on the outside and (16)'s bound in logarithms on the slit. Taking $`\zeta`$ small and then the arcs short gives the first line of (2) for $`j=0`$ with arbitrarily small exponent loss. Another application of (1) proves it for every stated $`j`$.

### 6. The single negative sector

We now need the **sign** of the quadratic correction in (14). For the real Hilbert space of holomorphic angle traces in $`L^2`$ with the reality of §2, let $`Q_s`$ be the second variation of (6) for $`h_0`$ at (9). This means the bounded quadratic form obtained first on smooth traces. There are commuting isometric involutions
```math
        \mathcal K B(w)=\overline{B(\bar w)},\qquad
        \mathcal R B(w)=-\overline{B(-\bar w)} .
```
Both preserve the reference functional and fix the reference angle. Use signs in this order on the simultaneous eigenspaces.

**Lemma 2.** For every $`0<s<1`$ the form has zero kernel and exactly one negative direction in the sense of index. Its restriction outside the $`(+,-)`$ sector is positive definite. On the $`(+,-)`$ sector its operator has bounded inverse uniformly on any compact interval $`0\le s\le s_1<1`$, including zero by taking the limiting reference data.

*Proof.* On each edge with $`\alpha^0_\sigma=x+i y`$ the integrand for $`B_\sigma=X+iY`$ is
```math
             h_0''\cosh y\, X^2+2h_0'\sinh y\,XY+h_0\cosh y\,Y^2.    \tag{17}
```
This is $`\tfrac12 R_0(x)\cosh y\,|B_\sigma|^2+\Re(d_\sigma B_\sigma^2)`$ with smooth $`d_\sigma`$. The first part is uniformly positive. For each fixed $`T>0`$ the second part is compact as a form: on either boundary the modes coming from the other edge have an exponentially decreasing multiplier. Among modes growing toward that boundary all frequencies have the same sign. For trigonometric-polynomial coefficients the latter pairing thus has finite rank, and uniform approximation gives compactness. The form is consequently Fredholm with finite negative index.

If $`B`$ is in its kernel, put $`Z_\sigma=\sigma DG_\sigma(\alpha^0_\sigma)B_\sigma`$ with the reference supports. We have $`\Re\sum_\sigma\sigma\langle Z_\sigma W_\sigma\rangle=0`$ for every test trace $`W`$. The products have real mean by reality, so the complex equality holds, then by complex linearity for all holomorphic tests without that symmetry. Testing exponentials gives exactly the trace relations of a single holomorphic function $`Z`$, including the common mean. Now $`(B,Z)`$ solves the homogeneous linear problem of (13) and is zero. Here only $`s>0`$ is required. By the continuous Fourier identification of §4 this is a norm-continuous family of bounded forms on a fixed Hilbert space, locally for $`T>0`$. The involutions retain the same action in those coordinates. Thus the index is constant on each sector for $`0<s<1`$, by invertibility and continuity.

At $`s=0`$ the traces use $`T=A`$, $`\alpha^0=0`$. The two integrands become $`aY^2-(c^2/a)X^2`$. The constant mode is real, strictly negative and in $`(+,-)`$. For each $`n\ge1`$ take a real-valued central mode $`\cos(nt)`$ for even $`n`$, $`\sin(nt)`$ for odd $`n`$, and a purely imaginary central mode $`i\sin(nt)`$ for even $`n`$, $`i\cos(nt)`$ for odd $`n`$. These span the required modes by reality and are orthogonal for the trace norm and the form. The first mode of each pair has sign given by $`\tanh^2(nA)-e^2`$ and the second by $`1-e^2\tanh^2(nA)`$. Hence only $`\sin w`$ is null, in $`(+,+)`$, and the rest of the positive spectrum is bounded away from zero.

To determine which way that eigenvalue moves, let $`u(\rho)`$ be the reference angle in the fixed trace coordinates of §4 and write $`V(u,T)`$ for (6) with $`h_0`$ in these coordinates. In differentiating use smooth traces. We have $`u(\rho)=\rho u_1+O(\rho^3)`$ with $`u_1`$ representing $`\sin w`$ at $`A`$. Along the branch $`V_u=0`$, $`V_T=2I`$ by (7). Differentiation gives
```math
    Q_s[u_\rho,u_\rho]
        =-T_\rho\big(2 I_\rho-V_{TT}T_\rho\big)\ge c_0\rho^2
                          \quad(0<\rho\ll1).                        \tag{18}
```
Indeed $`V_{TT}=O(\rho^2)`$ since $`V(0,T)`$ is constant and $`V_u(0,T)=0`$ for all $`T`$; also $`T_\rho`$ is a negative constant times $`\rho`$ to leading order and $`I_\rho\sim c\rho`$. All these differentiations can be taken on $`H^3`$ and (18) read in $`L^2`$. The operator in (17) differs from its value at zero by $`O(\rho^2)`$ in norm, since $`T-A=O(\rho^2)`$ and the pointwise coefficients are even under $`(x,y)\mapsto(-x,-y)`$. Thus in $`(+,+)`$ the mixed norm between $`u_\rho`$ and the fixed complement of $`u_1`$ is $`O(\rho^2)`$, whose square is absorbed in (18). This proves positivity there at small positive $`s`$. The other sectors retain their indices, proving the lemma. $`\square`$

**A quantitative sign bound.** Let $`B=\alpha^h-\alpha^0`$ and $`B_-`$ denote its projection to $`(+,-)`$. At each reference angle the functional $`D\mathcal V_{v,T}(\alpha^0)`$ restricted to this sector depends only on $`v_{\rm sk}`$. Indeed $`\mathcal K`$ swaps the two supports and $`\mathcal R`$ reflects their arguments, and the derivative is linear in the support. Averaging with these signs gives precisely that projection.

We record the estimates with their order of choices. Given any small $`\ell>0`$, one can choose $`r_0`$, then $`s_0`$, then $`\gamma>0`$ sufficiently small so that on $`0<s\le1-\varepsilon^\gamma`$
```math
    \|B\|_\infty\le C\varepsilon^{1-\ell},\qquad
    \|B_-\|_2\le C\left(\varepsilon^{-\ell}\|v_{\rm sk}\|_{C^m}
                                 +\varepsilon^{2-2\ell}\right).     \tag{19}
```
The first estimate uses (11), (1), then Lemma 1. On $`[s_0,1-\varepsilon^\gamma]`$ the first response $`B_1`$ of the angle solves
```math
              Q_s[B_1,W]=-D\mathcal V_{v,T}(\alpha^0)W ,
```
by differentiating stationarity (initially on smooth tests). Its $`(+,-)`$ projection thus agrees with that of the response to $`v_{\rm sk}`$, by Lemma 2. Lemma 1 and its quadratic error yield (19), absorbing logarithms in (1) by choosing $`\gamma N<\ell/2`$. For $`0<s\le s_0`$ expand stationarity of the actual solution:
```math
        Q_s[B,W]+D\mathcal V_{v,T}(\alpha^0)W
          =O\big((\|B\|_\infty+\|v\|_{C^2})^2\|W\|_2\big).
```
The pointwise derivatives in (6) used here are bounded on a fixed real range. Lemma 2 gives the desired estimate on this last interval too; it is important that the small eigenvalue of (18) is in another sector.

Expanding (14) and using the same stationarity formula tested on $`B`$ gives
```math
         F_v(s)=\tfrac12 Q_s[B,B]+O(\varepsilon^{3-3\ell}).
```
The form in (17) has uniformly bounded norm for all these $`s`$ by (10). Therefore for $`\ell<1/8`$,
```math
 F_v(s)\ge -C\left(\varepsilon^{-2\ell}\|v_{\rm sk}\|_{C^m}^2
                         +\varepsilon^{3-3\ell}\right)
                    \quad (0<s\le1-\varepsilon^\gamma).            \tag{20}
```

### 7. Positive mixing and the real star test

First integrate against the following positive weight:
```math
 \begin{aligned}
   \mathcal M(v)&=\int_0^1\frac{K}{\pi\lambda s\sqrt{1-s}}\,F_v(s)\,ds\\
      &=\int_{-1}^1\frac{V(u)}{\sqrt{1-u^2}\,|u|}\,du
        =\frac12\int_0^{2\pi}\frac{v(x(\phi))}{\sqrt{D(\phi)}|\sin\phi|}
                          \,d\phi .                                 \tag{21}
 \end{aligned}
```
This is (15) and $`\int_{u^2}^1 ds/(s\sqrt{1-s}\sqrt{s-u^2})=\pi/|u|`$, by an elementary sine-squared substitution. The integral with absolute values is finite by tip alignment.

For any given $`\delta>0`$, take $`\ell<\min(1/8,\delta/4)`$ above. Then, for some $`\kappa>0`$,
```math
           \mathcal M(v)\ge -C_\delta\left(
                 \varepsilon^{-\delta}\|v_{\rm sk}\|_\infty^2
                      +\varepsilon^{2+\kappa}\right).               \tag{22}
```
Indeed below $`s=\varepsilon^2`$ use $`|F_v|\le C s\|v\|_{C^2}`$ by tip alignment. In the middle range the integral of the weight is $`O(1+|\log\varepsilon|)`$. Apply (20); the $`C^m`$ norm of $`v_{\rm sk}`$ is at most $`C(\|v_{\rm sk}\|_\infty+\varepsilon^2)(1+|\log\varepsilon|)^m`$ by using this larger real bound in (1). Above $`1-\varepsilon^\gamma`$ use $`|F_v|\le C\|v_{\rm ev}\|_\infty`$ from (15), since the bare kernel integral there is $`2K`$. By §5 this is $`O(\varepsilon^{2-\gamma/4})`$, choosing its loss **after** $`\gamma`$ is fixed. The integrated weight on that tail is $`O(\varepsilon^{\gamma/2}(1+|\log\varepsilon|))`$. These bounds prove (22).

Here is the real test which uses exactly the last measure in (21). On two copies of the real line use angles
```math
 e^{i\phi_j(t)}=(-1)^j(\tanh t-i\operatorname{sech} t),\qquad
 x_j(t)=x(\phi_j(t)),\qquad j=0,1.
```
Pull functions of $`x`$ back by $`x_j(t)`$. Let $`P f(j,t)=f(1-j,t-2A)`$. Define, with $`v'`$ differentiated in the normal angle,
```math
       S=b/\sqrt D,\quad M_1=c|\sin\phi|/\sqrt D,\qquad
       g=(1+P)(S v')+(1-P)(M_1v).                                  \tag{23}
```
Use unnormalized Lebesgue measure on both copies, summed.

**Lemma 3.** Under tip alignment and for small $`\varepsilon`$,
```math
     \Delta_*\ge\frac bA\mathcal M(v)+\frac1{16aA}\|g\|_2^2,\qquad
              \|g\|_2^2\ge c_1\frac{\varepsilon^2}{1+|\log\varepsilon|}.
                                                                      \tag{24}
```

*Proof.* For the first inequality use the maximizing reference polygons of [W, §4, (15)], equivalently the confocal calibration of [S]. Write $`q=2n+1`$, $`m_q=c^2/(a^2-\lambda_q^2)`$ with $`\lambda_q\uparrow b`$, $`K_q=K(m_q)`$ and $`A_q=K_q/q\to A`$. The reference angle $`\phi`$ satisfies
```math
        e^{i\phi}=(\operatorname{sn}-i\operatorname{cn})(t\mid m_q)
```
and the next argument is $`t+2K_q-2A_q`$. Let $`P_q`$ denote this shift in the periodic coordinate. At each vertex the outgoing unit chord direction is
```math
       w=M_q\tau_x-S_q n_x,\qquad
       S_q=\lambda_q/\sqrt D,\quad M_q=\sqrt{D-\lambda_q^2}/\sqrt D ;
```
at the next vertex the same vector is $`(P_q M_q)\tau_{x'}+(P_q S_q)n_{x'}`$, with $`x'`$ the next normal. These are the positive-tangential-momentum confocal formulas ($`w\cdot N=-\lambda_q`$ at departure and $`+\lambda_q`$ at arrival).

Keep the same normal angles on the competitor, an admissible test. Its chord $`z`$ satisfies $`|z|-w\cdot z\ge\det(w,z)^2/(4a)`$ by the common diameter $`2a`$. Substituting the displacement $`v n+v'\tau`$ at the two ends gives
```math
                 \det(w,z)=(1+P_q)(S_q v')+(1-P_q)(M_q v).
```
The linear change $`w\cdot z`$ minus the reference length, summed cyclically, gives $`\sum 2 S_q v`$. Averaging the test in the initial phase multiplies the single-edge integrals by $`q/(4K_q)`$.

Integrate on $`[-K_q,K_q]`$ and its translate by $`2K_q`$. By the half-period sign change these intervals converge in the two-copy parametrization to (23), pointwise for every fixed $`t`$, including the shifted evaluations. For the linear term use dominated convergence: $`|\sin\phi|=|\operatorname{cn}(t\mid m_q)|\le\operatorname{sech} t`$ on the centered interval, by $`\operatorname{sn}'\ge1-\operatorname{sn}^2`$ on $`[0,K_q]`$. The support difference vanishes at both tips. For the squares Fatou suffices. Since $`d\phi_j/dt=\operatorname{sech} t=|\sin\phi_j|`$, this gives the first inequality with (21).

For the second, $`S`$ is bounded below, $`|dx_j/dt|\le C e^{-|t|}`$ and $`M_1\le C e^{-|t|}`$. Write $`D_1=S v'`$ and iterate
```math
            D_1=-P D_1+g-(1-P)(M_1v).
```
For $`t\le0`$ let $`U(t)=\sup_{j\in\{0,1\},\ z\le t}|v(x_j(z))|`$, where the supremum ranges over the two copies and all such $`z`$. Taking $`N_1=\lceil C_2(1+|\log\varepsilon|)\rceil`$ with $`C_2`$ large gives
```math
 |D_1(j,t)|\le\sum_{l=0}^{N_1-1}|(P^l g)(j,t)|
                           +C e^t U(t)+C\varepsilon^3 .             \tag{25}
```
Indeed the terms with $`M_1`$ sum a geometric series and the last $`D_1`$ is bounded by $`C\|v\|_{C^2}e^{t-2AN_1}`$ since $`v'`$ vanishes at the tips. On any interval of length $`2A`$ the first sum has $`L^2`$ norm at most $`\sqrt{N_1}\|g\|_2`$ by Cauchy–Schwarz and disjointness of the shifted intervals. Integrate the derivative of $`v(x_j(t))`$ from $`-\infty`$; the factor $`C e^t`$ makes these interval bounds summable. Hence
```math
 U(t)\le C(\sqrt{N_1}\|g\|_2+\varepsilon^3)
                          +C\int_{-\infty}^t e^{2z}U(z)\,dz .
```
Gronwall bounds the supremum on the negative half. On the positive half apply $`P^{-1}`$ to the recurrence, replacing forward translates by inverse translates and starting the $`g`$ sum with $`P^{-1}g`$; integration from $`+\infty`$ gives the identical bound. These angles cover the circle except the tips. Thus $`\varepsilon\le C(\sqrt{N_1}\|g\|_2+\varepsilon^3)`$, proving the second inequality of (24). $`\square`$

Combining (22) and (24), absorbing the power gain into the positive term, proves Theorem A and therefore Corollary B. The proof uses the projection estimate even in obtaining a sign: the terminal part of (21) need never be reached by the continued annuli. The remaining obstruction for unrestricted asymmetry in a thin strip is the negative sector in Lemma 2, not an assumption about uniqueness of maximizing polygons.
