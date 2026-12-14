# Recognizing an ellipse from arbitrarily sparse stars in a wide analytic strip
## A nonlinear gap from the diameter germ and one homoclinic action

*Research draft. Not externally refereed or formally verified. The implication from sparse data to equality of the local normal forms uses the companion manuscript [F] as an input. The gap theorem below does not depend on [F].*

> **导读**　给定一张非圆椭圆桌，比较附近另一张桌子。这一次不另量宽度，也不假定桌子有任何反射对称。只要变形函数在一个足够宽的固定复条带上有统一上界，就可以从最长五角星、七角星、九角星等周长中的任意无穷子列，在局部认出原椭圆。
>
> 这个条件与“变形归一化后在复条带里仍有界”不同。它允许越来越高频、越来越小的起伏。证明先从最长直径附近的运动读出变形的双轴对称部分，再沿一条来回逼近直径的无限轨道求和。把这个和放到复平面上，围住单独一个零点，所有负频率就都能读出来。
>
> 仍有实质限制：所用的是下文指定的椭圆图坐标，条带宽度有依赖椭圆的门槛，不包含所有实解析小扰动。也没有证明任意两张非椭圆桌子可以互相区分。

### 1. Main results

Fix $`E(\phi)=(a\cos\phi,b\sin\phi)`$ with $`a>b>0`$. Put
```math
 \begin{split}
 X(s,\phi)&=((a\cosh s+b\sinh s)\cos\phi,\,
              (b\cosh s+a\sinh s)\sin\phi),\\
 \Gamma_\mu(\phi)&=X(\mu(\phi),\phi),\qquad
 N=\partial_sX(0,\phi)=(b\cos\phi,a\sin\phi),\\
 D&=|N|^2=b^2\cos^2\phi+a^2\sin^2\phi .
 \end{split}                                                        \tag{1}
```
The height $`\mu`$ is real on the real circle, $`2\pi`$-periodic, holomorphic and bounded on the stated strip. Write $`\|\mu\|_R`$ for its supremum on $`|\operatorname{Im}\phi|<R`$ and $`\varepsilon=\|\mu\|_0`$ for its real supremum. The chart is prescribed, not an arbitrary analytic parametrization.

For odd $`q\ge3`$ let $`L_q`$ be the maximum inscribed perimeter with $`q`$ edges and winding $`(q-1)/2`$, using successive lifted boundary increments in $`[0,2\pi]`$ with that total winding. The odd integers need not be consecutive or prime. We use the ordinary Euclidean lengths and do not assume any invariant caustic on the competitor.

**Theorem A (gap).** There exist $`R=R(E)<\infty`$ and $`0<\alpha<1`$ with the following property. Given any $`M<\infty`$, suppose
```math
        \|\mu\|_R\le M,\qquad 0<\varepsilon<\varepsilon_0(E,M).
```
Suppose $`\Gamma_\mu`$ has the same diameter length as $`E`$, and the two-step billiard return germs at the maximal diameter are symplectically conjugate. It suffices that they have the same formal symplectic normal form. Then
```math
  \liminf_{\substack{q\to\infty\\q\ \mathrm{odd}}}
           \big(L_q(\Gamma_\mu)-L_q(E)\big)
       \ \ge\ \varepsilon^{\,1+\alpha}.                             \tag{2}
```
Lengths in (2) are measured in fixed units; decreasing $`\varepsilon_0`$ absorbs any fixed positive choice of coefficient on the right. All such tables are strictly convex with a unique maximal diameter and hyperbolic return by smallness, as checked below.

**Theorem B (sparse comparison, using [F]).** Under the same strip bound and with $`\varepsilon<\varepsilon_0`$, let $`\mathcal Q`$ be any unbounded set of odd integers. If
```math
 L_q(\Gamma_\mu)-L_q(E)=O_A(e^{-Aq})
 \quad\text{for every }A>0,\qquad q\in\mathcal Q,                    \tag{3}
```
then $`\mu=0`$. In particular, exact equality on that set suffices. If the chart bounds are achieved after a Euclidean motion, the conclusion on the unplaced table is congruence. The neighborhood does not depend on the set $`\mathcal Q`$.

Here the absolute bound allows, for instance, $`\mu_n=e^{-2Rn}\cos(n\phi)`$ for all large $`n`$, though their strip norm divided by their real norm diverges on every positive-width strip. We neither assume a finite-dimensional family nor infer rigidity by compactness of normalized directions. The wide-strip hypothesis in this theorem is not invariant under arbitrary changes in placement. Infinitesimal translations and rotations, when written in (1), involve division by $`D`$ and have complex poles. This matters for the literal conclusion $`\mu=0`$.

**Inputs and context.** [F] is [*A single Farey sequence and the local normal form of a convex billiard*, Theorem 1](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md). We use only its conclusion on a local return germ, not a shape result under symmetry. The confocal formulas below are standard; see [Huang, §2](https://arxiv.org/pdf/2610.24848v3). We do **not** use Huang's linear classification theorem. Related earlier tools include the residue method for a Melnikov sum of analytic planar maps in [Delshams and Ramírez-Ros](https://web.mat.upc.edu/amadeu.delshams/articles/mel2dnon.pdf), the subharmonic sum for an elliptic deformation in [Pinto-de-Carvalho and Ramírez-Ros](https://arxiv.org/abs/1108.5582), and convergence of subharmonic to homoclinic potentials for curvature flow in [Damasceno, Dias Carneiro and Ramírez-Ros](https://arxiv.org/abs/1511.01355). Here we need a *nonlinear*, one-sided estimate for each fixed competitor, and cannot impose an entire extension or either axis symmetry. No priority claim is made.

### 2. A uniform local normal form

For use in the gap argument we record parameter control for a hyperbolic normal form. The key point is a fixed complex neighborhood, not merely equality of each formal coefficient separately. For the classical normal form see also [De Simoi, Kaloshin and Leguil, p. 18](https://arxiv.org/pdf/1905.00890#page=18).

**Lemma 1.** Let $`F_*`$ be an analytic area-preserving surface germ in canonical coordinates with a hyperbolic fixed point and positive eigenvalues $`\lambda_*,\lambda_*^{-1}`$, $`\lambda_*>1`$. For analytic area-preserving $`F`$ uniformly close on a fixed complex neighborhood, the continued fixed point admits a canonical parametrization $`\Psi_F`$ bringing $`F`$ to
```math
                 (x,y)\mapsto (l_F(I)x,l_F(I)^{-1}y),\qquad I=xy,
                                                                    \tag{4}
```
where $`l_F(0)>1`$ for real maps. On a smaller fixed neighborhood the charts and normal forms vary by $`O(\|F-F_*\|)`$ in supremum norm. Formal symplectic conjugacy forces the same scalar $`l_F`$ with this ordering.

*Proof.* Translate the fixed point and use a smoothly varying linear symplectic eigenbasis (analytic in the entries locally). Both steps are controlled by the implicit function theorem and Cauchy estimates. A common small rescaling of both coordinates, undone at the end, puts the map in the form $`D_0+R_0`$ on a bidisk of radius 2, where $`D_0=\operatorname{diag}(\lambda,\lambda^{-1})`$ and $`R_0`$ is small and vanishes through degree one. Smallness can be taken in the norm of absolutely summable power series at radius 2 by using a slightly larger initial bidisk. The simultaneous rescaling conjugates area-preserving maps to area-preserving maps.

Seek $`\chi=\mathrm{id}+h`$ with $`h`$ of order two and with weights $`1,-1`$ absent in its respective components, where weight means the difference of exponents $`i-j`$ of $`x^i y^j`$. For $`N_l`$ as in (4) solve $`\chi\circ N_l-D_0\chi=R_0\circ\chi`$ except possibly at the second resonant component. Projecting by weight $`k`$ gives exactly
```math
 l=\lambda+\frac{[R_{0,1}\circ\chi]_1}{x},\qquad
 [h_a]_k=\frac{[R_{0,a}\circ\chi]_k}{l^k-(D_0)_{aa}}
    \quad (k\ne 1\text{ for }a=1,\quad k\ne -1\text{ for }a=2).
                                                                    \tag{5}
```
Use the coefficient $`\ell^1`$ algebra at radius one; for weight-zero series this is the corresponding algebra in $`I`$. The division by $`x`$ in (5) preserves its norm. For $`l`$ close to $`\lambda_*>1`$ and $`\lambda`$ close to $`\lambda_*`$, the inverse multipliers are analytic and uniformly bounded in this algebra: for large positive $`k`$ factor out $`l^{-k}`$ in the numerator of the inverse, and for large negative $`k`$ expand about $`-(D_0)_{aa}`$ using $`\|l^{-1}\|<1`$. The remaining finitely many denominators are invertible near the constants. This also gives analytic dependence in operator norm by geometric convergence and bounded weight projections with summable component norms. Composition on the right is analytic by the spare radius. At $`R_0=0`$, $`h=0,l=\lambda`$, the derivative of left minus right in these unknowns is the identity. The analytic implicit function theorem proves convergence and local Lipschitz control. Equations for $`\chi\circ N_l`$ are read as germs on a smaller bidisk; the composition need not map the unit bidisk into itself.

We have $`F\circ\chi=\chi\circ N_l+(0,y f(I))`$ in the rescaled coordinates. If the residual has first term $`f(I)=c I^j+\cdots`$, its contribution to the Jacobian determinant at the first affected degree $`2j`$ is $`\lambda(j+1)c I^j`$. The other two terms in the determinant identity are $`\det D\chi`$ and $`(\det D\chi)\circ N_l`$, since both $`F`$ and $`N_l`$ preserve area. Their weight-zero projections agree identically. This contradiction proves $`f=0`$. The invariant Jacobian then equals $`J_0(I)`$, because all nonzero weights have invertible $`1-l^k`$. Precompose $`\chi`$ by $`(x,y g(I))`$ with $`\int_0^{I g(I)} J_0(v)\,dv=I`$ to make it symplectic; replace $`l(I)`$ by $`l(Ig(I))`$. This step is analytic with uniform control after reducing the radius, since $`J_0(0)=1`$. Undo all preliminary changes, restoring the original scale in the argument of $`l`$.

For uniqueness, a symplectic formal conjugacy between two ordered forms has diagonal linear part. Each component can have only its resonant weight: the first nonresonant weight of lowest degree would have to intertwine the diagonal linear maps, as all products of preceding resonant terms contribute only the prescribed weights. Thus the change is $`(xA(I),yB(I))`$. The determinant condition gives $`(I A(I)B(I))'=1`$ and so it fixes $`I`$. Intertwining gives equality of the scalar functions. $`\square`$

### 3. The even projection is quadratically small near the tips

Put
```math
 \mu_{\rm ev}(\phi)=\tfrac14\{\mu(\phi)+\mu(-\phi)
                    +\mu(\pi+\phi)+\mu(\pi-\phi)\}.
```
Below a constant depends only on $`E`$ and fixed auxiliary neighborhoods unless otherwise specified. Let $`U=\|\mu\|_L`$ on a fixed strip of width $`L\ge 4\pi`$. We will enlarge $`L`$ in §5 if necessary. Work for now with $`U`$ sufficiently small. All the local estimates use only a fixed neighborhood of the real circle.

**Lemma 2.** Under the diameter and germ hypotheses of Theorem A, there is a fixed $`r>0`$ such that
```math
              \sup_{|\phi|<r}|\mu_{\rm ev}(\phi)|\le C U^2           \tag{6}
```
on a complex disk.

*Proof.* Near the two endpoints write $`L_\mu(\phi,\psi)=|\Gamma_\mu(\psi)-\Gamma_\mu(\phi)|`$, using the holomorphic square root of the bilinear squared distance near a positive nonzero real value. The billiard equations in canonical coordinates are
```math
                    p=-\partial_1 L_\mu,\qquad p'=\partial_2 L_\mu .
```
At $`(0,\pi)`$ the reference Hessian has diagonal $`A_0=-a+b^2/(2a)`$ and off-diagonal $`B_0=b^2/(2a)`$. It is negative definite; the angular one-step linearization between the two charts has trace $`-2A_0/B_0>2`$, and the same linearization applies in reverse for the next forward step. Thus the two-step return is positively hyperbolic. The unique diameter persists by the implicit function theorem and a compact gap off the two ordered neighborhoods. The mixed derivative is nonzero, so both one-step germs and the return are holomorphic on fixed smaller neighborhoods, within $`O(U)`$ of the reference by Cauchy estimates and analytic implicit inversion.

Use Lemma 1 to represent the two returns by the **same** $`N_l`$ in (4) with canonical charts $`\Psi_\mu,\Psi_0`$ differing by $`O(U)`$. Take a smaller fixed bidisk whenever a composition requires it. From initial $`(x,y)=z`$ let $`(\phi_j,p_j)`$ denote the three reference endpoints in the two steps, starting at $`\Psi_0(z)`$, and let $`(\phi_j+\eta_j,p_j+\zeta_j)`$ be the corresponding perturbed states from $`\Psi_\mu(z)`$. All the displacements are $`O(U)`$. In particular the last states are the initial states evaluated at $`N_l z`$ (up to an angular period). The actual maximal chord is followed at $`z=0`$.

Write $`S_\mu(z)`$ for the sum of the two perturbed chord lengths using these states. Since each step has the indicated generating function,
```math
    dS_\mu=N_l^*(\Psi_\mu^*(p\,d\phi))-\Psi_\mu^*(p\,d\phi).
```
The difference of the one-forms for the two charts is exact on the bidisk by symplecticity. Therefore $`S_\mu-S_0`$ is a coboundary $`B\circ N_l-B`$ plus its value at the origin. The latter is zero by equal diameter lengths. Let $`\Pi`$ denote projection onto weight zero in $`(x,y)`$: for a convergent power series it keeps $`\sum a_{jj}I^j`$, a bounded operation on smaller disks by Cauchy estimates. Then $`\Pi(S_\mu-S_0)=0`$.

The ellipse has the conserved quantity
```math
       \lambda^2=D(\phi)-p^2,\qquad \lambda(0)=b
```
near these states. In fact the unit chord $`w`$ from $`\phi`$ to $`\psi`$ has $`-w\cdot N(\phi)=w\cdot N(\psi)`$ by (1), and $`N,E'`$ are perpendicular of equal length. The positive square root on the real orbit is used. In the common normal coordinates the reference $`\lambda^2`$ depends only on $`I`$ by invariance under the two-step map. Its derivative in $`I`$ is nonzero at zero by the nondegenerate quadratic part $`(a^2-b^2)\phi^2-p^2`$ of $`\lambda^2-b^2`$.

Taylor expansion at the reference orbit, with its middle angular derivative zero by reflection, gives
```math
 S_\mu-S_0=p_2\eta_2-p_0\eta_0+
       \lambda\big(\mu(\phi_0)+2\mu(\phi_1)+\mu(\phi_2)\big)+O(U^2).
                                                                    \tag{7}
```
The bound holds on a fixed complex bidisk: the coordinate shifts and the first derivatives of $`\mu`$ there are $`O(U)`$, and the chord lengths stay away from zero. The endpoint term is itself a coboundary, and $`\Pi\mu(\phi_2)=\Pi\mu(\phi_0)`$. Since $`\lambda`$ is invariant and nonzero, (7) implies on a fixed complex disk in $`I`$ that
```math
               \Pi\{\mu(\phi_0)+\mu(\phi_1)\}=O(U^2).               \tag{8}
```

We detail the conversion of (8) into an ordinary Taylor estimate. Put $`c^2=a^2-b^2`$ and $`\rho^2=(\lambda^2-b^2)/c^2`$, a local coordinate in place of $`I`$. On a fiber $`xy=I\ne0`$, $`\Pi W`$ is the normalized integral of $`W\,dx/x`$ on a small generator loop; this follows by integrating Laurent monomials, for example with $`|x|=|y|=\sqrt{|I|}`$. In either endpoint chart $`dx/x`$ on the fiber is proportional to $`d\phi/p`$, with multiplier depending only on the fiber. Indeed
```math
 dI\wedge(dx/x)=-dx\wedge dy,\qquad
 d(\lambda^2)\wedge(d\phi/p)=2\,d\phi\wedge dp ,
```
and the endpoint charts are symplectic. These identities are used where the forms are nonsingular and extend on the smooth fiber. They show the proportionality, as $`d(\lambda^2)/dI\ne0`$.

For small real $`\rho>0`$ take the loop $`-\rho\le v\le\rho`$, $`v=\sin(\phi-j\pi)`$, $`p=\pm i c\sqrt{\rho^2-v^2}`$, going out on one sheet and back on the other, for $`j=0,1`$. These loops shrink inside the endpoint chart images. In each the integral of $`d\phi/p`$ is nonzero, so they have nonzero winding on the local fiber. The normalization cancels the winding: the expression for $`\Pi`$ is valid on either such loop separately, since both lie inside a bidisk where the Laurent expansion converges. Thus
```math
 \Pi\mu(\phi_j)=
 \frac{\displaystyle\int_{-\rho}^{\rho}
       \frac{\mu(j\pi+\arcsin v)\,dv}
       {\sqrt{1-v^2}\sqrt{\rho^2-v^2}}}
      {\displaystyle\int_{-\rho}^{\rho}
       \frac{dv}{\sqrt{1-v^2}\sqrt{\rho^2-v^2}}}.                   \tag{9}
```
The ratios extend analytically to a fixed disk in $`\rho^2`$ by power series. The denominator has nonzero value $`\pi`$ at zero. For
```math
 \frac{\mu_{\rm ev}(\arcsin v)}{\sqrt{1-v^2}}=\sum_{j\ge0} f_{2j}v^{2j}
```
the sum of the two numerators in (9) equals
```math
 2\pi\sum_{j\ge0} f_{2j}\,\binom{2j}{j}\frac{(\rho^2)^j}{4^j}.
```
By (8) this series is bounded by $`C U^2`$ on a fixed disk in $`\rho^2`$. Cauchy estimates and $`4^j/\binom{2j}j\le 2j+1`$ give (6) on a smaller fixed disk. $`\square`$

**Corollary 3.** For some fixed $`0<\alpha<1`$,
```math
                 \|\mu_{\rm ev}\|_{C^1(\mathbb R/2\pi\mathbb Z)}
                    \le C U^{1+\alpha}.                            \tag{10}
```
Indeed on the complex disk of radius $`3\pi`$ the trivial bound is $`U`$. Apply the three-circles theorem between (6) and that disk to get the intervening estimate on radius $`2\pi`$, and use Cauchy's formula near $`[-\pi,\pi]`$. We may reduce $`r`$ in (6) first.

### 4. Passing to a one-sided infinite-orbit inequality

Write
```math
 e=c/a,\qquad A=\operatorname{arctanh} e,\qquad
 Z(z)=\tanh z-i\operatorname{sech}z=\frac{e^z-i}{e^z+i}.
```
For real $`u`$ let $`\phi_j(u)`$ be the angle modulo $`2\pi`$ given by
```math
                 e^{i\phi_j(u)}=(-1)^j Z(u-2Aj),\qquad j\in\mathbb Z.
                                                                    \tag{11}
```
For a $`C^1`$ function $`v`$ vanishing at $`0,\pi`$, define
```math
                 M_v(u)=\sum_{j\in\mathbb Z}v(\phi_j(u)).
```
This converges exponentially on compact real intervals in $`C^1`$ and is $`4A`$-periodic. For general $`g\in C^1`$ we also define a regularized sum
```math
 \mathcal R_g(u)=\sum_{j\in\mathbb Z}
                  \{g(\phi_j(u))-g(\phi_j(0))\}.                    \tag{12}
```
Its convergence follows from the exponential approach to the same tip in each difference. It is bounded on fixed real intervals by $`C\|g\|_{C^1}`$. When $`g`$ vanishes at the tips it equals $`M_g(u)-M_g(0)`$.

**Lemma 4.** In the setting of Lemma 2 set
```math
 \Delta_*=\liminf_{q\to\infty,\ q\ \mathrm{odd}}
                      (L_q(\Gamma_\mu)-L_q(E)).
```
If $`\Delta_*\le U^{1+\alpha}`$, then
```math
                    \sup_{|u|\le A}|\mathcal R_\mu(u)|
                         \le C U^{1+\alpha/2}.                    \tag{13}
```

*Proof.* The alignment in this argument is made only on the **real** table, not by regraphing the analytic height on a large strip. Move the perturbed diameter to the two reference tips by a translation and rotation of order $`O(U)`$; equal diameter lengths are essential. Precompose its parametrization by a real circle diffeomorphism $`\phi\mapsto\phi+\eta(\phi)`$ of size $`O(U)`$ away from the identity in $`C^2`$, taking $`0,\pi`$ to the arguments of the ordered diameter endpoints. For example use a constant and a cosine in $`\eta`$. Both endpoint shifts are $`O(U)`$ by the nondegenerate maximum. Denote the resulting boundary by $`E+W`$. Then
```math
 W(0)=W(\pi)=0,\qquad \|W\|_{C^1}=O(U),\qquad
 v=\frac{W\cdot N}{D}=\mu+v_{\rm rig}+O_{C^1}(U^2),                 \tag{14}
```
where $`v_{\rm rig}`$ is an infinitesimal Euclidean motion in the graph chart. The reparametrization contributes only a tangential field to first order. In particular $`(v_{\rm rig})_{\rm ev}=0`$: its numerator belongs to the span of $`\cos\phi,\sin\phi,\sin2\phi`$ and $`D`$ is separately even about both axes. Consequently $`v_{\rm ev}`$ vanishes at the tips and has $`C^1`$ norm at most $`C U^{1+\alpha}`$ by (10).

Here are the finite-polygon estimates needed to justify the limit. With $`q=2n+1`$, let $`\lambda_q`$ be the elliptic caustic parameter for rotation $`n/q`$, $`m_q=c^2/(a^2-\lambda_q^2)`$, $`K_q=K(m_q)`$ and
```math
 J_q=F(\arcsin(\lambda_q/b)\mid m_q)=2K_q n/q,\qquad
 A_q=K_q-J_q=K_q/q .
```
The letter $`F`$ here denotes the incomplete elliptic integral of the first kind. We have $`\lambda_q\uparrow b`$, $`m_q\uparrow1`$ and
```math
 A_q=F(\arcsin(e/\sqrt{m_q})\mid m_q)\to A.
```
The last identity follows from $`\operatorname{sn}(K_q-J_q)=\operatorname{cn}(J_q)/\operatorname{dn}(J_q)`$. All reference maximizing polygons are parametrized by
```math
 e^{i\phi_{q,j}(u)}=(-1)^j
  (\operatorname{sn}-i\operatorname{cn})(u-2A_q j\mid m_q),
   \qquad -n\le j\le n .                                           \tag{15}
```
Indeed the step is $`2K_q-2A_q`$, with half-period sign change. The maximality follows from the elementary confocal calibration ([S, §2](which-inscribed-stars-single-out-an-ellipse.md)); the reflection weight against the graph normal $`N`$ is $`2\lambda_q`$.

For bounded $`u`$ there are constants $`c_0>0,C_0`$ such that
```math
    \operatorname{dist}(\phi_{q,j}(u),\{0,\pi\})\le C_0 e^{-c_0|j|}.
                                                                    \tag{16}
```
In fact $`|\operatorname{cn}(x\mid m_q)|`$ is bounded by the hyperbolic secant of the distance to $`2K_q\mathbb Z`$: on $`[0,K_q]`$, $`\operatorname{sn}'=\operatorname{cn}\operatorname{dn}\ge1-\operatorname{sn}^2`$. Since $`2A_q |j|\le K_q`$, the distance in question is at least $`2A_q|j|-|u|`$. For each fixed $`j`$, (15) tends to (11). The estimates also apply to differences of $`g`$ at phases $`u,0`$ for arbitrary $`C^1`$ functions: for large $`|j|`$ the two points are near the **same** tip, by continuity on the intervening bounded interval and (16).

Test the perturbed maximum on the vertices of (15) via $`E+W`$. Their increments remain admissible by the orientation-preserving reparametrization. Reference chords are bounded below uniformly: their normalized inward component is at least $`\lambda_q/a`$, separated from zero, so they stay off the diagonal. Their norm expansions therefore have total quadratic error bounded by
```math
              C\sum_{|j|\le n}|W(\phi_{q,j})|^2\le C' U^2,
```
**without a factor $`q`$**, by (14) and (16). Reflection kills tangential displacements, giving for each bounded phase
```math
 L_q(\Gamma_\mu)-L_q(E)
       \ge 2\lambda_q\sum_{|j|\le n}v(\phi_{q,j}(u))-C' U^2 .
```
The sum converges by (16) to $`M_v(u)`$. This yields $`\Delta_*\ge 2b M_v(u)-C' U^2`$ throughout a full period. Also, each finite sum for $`v_{\rm rig}`$ is zero by infinitesimal invariance of the polygon length. Subtract at $`u`$ and $`0`$ before taking the limit; the difference estimate after (16) gives $`\mathcal R_{v_{\rm rig}}=0`$.

The average of $`M_v`$ over $`4A`$ equals the average of $`M_{v_{\rm ev}}`$. To see this, shifting by $`2A`$ effects the central reflection after reindexing, and replacing $`u`$ by $`-u`$ effects reflection across the vertical axis by reindexing $`j\mapsto-j`$ and $`Z(-u)=-\overline{Z(u)}`$ for real $`u`$. The averaged absolute contribution of $`v_{\rm ev}`$ is $`O(U^{1+\alpha})`$ by its vanishing at both tips. The hypothesis on $`\Delta_*`$ gives $`M_v\le C U^{1+\alpha}`$ pointwise. Hence its $`L^1`$ norm is $`O(U^{1+\alpha})`$, since the mean also has that bound. Its Lipschitz constant is $`O(U)`$ by differentiation of (11). On a fixed circle these two bounds give $`\|M_v\|_\infty\le C U^{1+\alpha/2}`$ by integration around a largest absolute value. Equations (12) and (14) now prove (13). $`\square`$

### 5. One isolated zero reads every negative Fourier coefficient

For a periodic analytic function write $`\mu(\phi)=V(e^{i\phi})`$. It is holomorphic on $`e^{-L}<|w|<e^L`$ with supremum at most $`U`$. We now fix $`L=L(E)`$ large enough **once**, independently of the competitor.

**Lemma 5.** Under the hypotheses of Lemma 4 there exists $`\sigma=\sigma(E)>0`$ such that
```math
                         \varepsilon\le C U^{1+\sigma}.            \tag{17}
```

*Proof.* The function $`Z(z)=(e^z-i)/(e^z+i)`$ has a simple zero at $`z_*=i\pi/2`$. Fix a small $`r_0<\min(A/5,\pi/16)`$ so that on $`|z-z_*|\le 2r_0`$ we have $`|Z(z)|\le\kappa<1`$. Consider the connected region
```math
 \Omega=\{|\operatorname{Re} z|<3r_0,\ 0<\operatorname{Im}z<\pi/2+3r_0,\
                                      |z-z_*|>r_0/2\}.
```
The circle $`\mathcal C:|z-z_*|=r_0`$ lies strictly inside it. On the closure of $`\Omega`$, all arguments $`(-1)^j Z(z-2Aj)`$ lie in a single compact subannulus of $`\mathbb C^\times`$. This is immediate for each of the finitely many central indices from the zeros and poles of $`Z`$, and uniform for the tails since $`Z(z-2Aj)`$ tends to $`+1`$ or $`-1`$ exponentially there. For $`j\ne0`$ the same holds on the **whole** omitted disk. Choose $`L\ge4\pi`$ so this compact subannulus and a neighborhood of it lie inside $`e^{-L}<|w|<e^L`$. All earlier estimates remain valid.

In (12) the $`j`$th term is now
```math
     V((-1)^j Z(z-2Aj))-V((-1)^j Z(-2Aj)).
```
Its tail is bounded by $`C U e^{-2A|j|}`$ there by the Cauchy bound on $`V'`$ near the unit circle. The series is holomorphic on $`\Omega`$, continuous to its boundary and bounded by $`C U`$. All terms except the central one extend across the omitted disk, locally normally. No assertion is made that $`V`$ itself extends to zero.

From (13) on the bottom edge, propagation of smallness gives
```math
                 \sup_{\mathcal C}|\mathcal R_\mu|\le C U^{1+\sigma}
                                                                    \tag{18}
```
for a fixed $`\sigma>0`$, which we may reduce below $`\alpha`$. For an elementary justification, on a small rectangle $`|x|<a_0,\ 0<y<a_0`$ above the edge use the harmonic barrier
```math
 b_0(x,y)=\cos(\pi x/(2a_0))
           \frac{\sinh(\pi(a_0-y)/(2a_0))}{\sinh(\pi/2)}.
```
It is zero on the sides and top and between zero and one on the bottom. The maximum principle applied to $`\log(|\mathcal R_\mu|/(C U))`$ bounds it above by $`b_0(x,y)\cdot(\alpha/2)\log U`$, choosing $`C`$ for both estimates. This gains a fixed positive power on a small interior disk. A finite chain of overlapping disks and the three-circles theorem propagate a positive power to the compact circle $`\mathcal C`$: at each step use the gained bound on a smaller disk and the original bound on a concentric larger disk in $`\Omega`$. Such chains exist by connectedness, with a finite cover of $`\mathcal C`$.

For every integer $`n\ge1`$ integrate
```math
 \frac1{2\pi i}\int_{\mathcal C}
        \mathcal R_\mu(z) Z(z)^{n-1} Z'(z)\,dz
           =\widehat\mu(-n).                                      \tag{19}
```
The circle is positively oriented. The noncentral terms and the constant subtraction integrate to zero. For the central term, change variable to $`w=Z(z)`$ on the contour; it winds once around zero inside the annulus. Laurent coefficient extraction is valid regardless of the missing interior. Thus (18) gives $`|\widehat\mu(-n)|\le C\kappa^{n-1} U^{1+\sigma}`$. Reality controls the other sign and (10) controls the constant coefficient. Summing the geometric series proves (17). $`\square`$

### 6. Conclusion and limitations

Choose a finite $`R>L`$ so large that
```math
                  (1-L/R)(1+\sigma)>1 .
```
By the three-lines theorem $`U\le M^{L/R}\varepsilon^{1-L/R}`$. In particular $`U`$ is small for sufficiently small $`\varepsilon`$. If $`\varepsilon>0`$, (17) is impossible for such $`\varepsilon`$, by the strict power inequality. Consequently under the diameter and germ hypotheses $`\Delta_*>U^{1+\alpha}\ge\varepsilon^{1+\alpha}`$. This proves Theorem A. Equivalently the proof has given a conditional estimate (17) on the **smaller** strip whenever the gap is at most $`U^{1+\alpha}`$.

For Theorem B, $`L_q/q`$ tends to the diameter length for any of the tables: the upper bound is immediate, and one can alternate the diameter for $`q-1`$ edges and repeat the initial vertex once. Hence (3) gives the same diameter length. Smallness yields uniqueness and hyperbolicity as in §3. Theorem 1 of [F] applies at rotation $`1/2`$ with the right Farey sequence $`(n+1)/(2n+1)`$, which by reversal gives our marking $`n/(2n+1)`$. Condition (3) is exactly strong enough for that theorem, since $`q=2n+1`$. The resulting equality of the local symplectic normal forms supplies the second hypothesis of Theorem A. The subsequence in (3) contradicts its positive gap unless $`\varepsilon=0`$.

**Limits of the argument.** The last use of the absolute strip bound requires more than a positive unspecified analyticity radius. The power gained by propagation from the real interval to $`\mathcal C`$ can be very small. In particular this proof is not a uniform statement over all analytic tables, nor an estimate using a fixed finite list of marked lengths without a local-germ hypothesis. It compares an unknown table with one fixed ellipse; the proof does not classify pairs of nonelliptic tables. Theorem B inherits the status of the local-germ theorem [F], independently of the gap estimate proved here.
